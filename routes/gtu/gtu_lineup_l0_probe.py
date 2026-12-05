"""Уровень 0 воронки на уменьшенной выборке для точек, которые меняет линейка по нужной работе (решение владельца
04.12.2026 «Линейка по нужной работе, KV-6 по Mars 100»): было → стало. Предварительно - локальная проба; полный уровень 0 -
задача AWS (routes/gtu/process/README.md, подраздел «Линейка по нужной работе»).

Пары точек (было / стало):
  KV-6 - Titan 130 ген (14.11.2026) / Mars 100 ген (04.12.2026);
  KV-5 - SGT-400 13 МВт ген (14.11.2026, точка процесса) / SGT-300 9,1 МВт привод (04.12.2026);
  KV-3 - Taurus 60 ген (точка, закреплена gtu_lineup.POINT_PIN) / SGT-100 5,7 МВт привод (представитель по правилу, если
         снять закрепление).
Точки регистрируются под своими ключами («KV-6@Titan 130» и т. д.) формулой воронки (funnel_space.target - размеры воронки
KV-1/3/6) или процесса (blocks/_track.extra_target - KV-5): кэш замыкания хранится по ключу точки и не смешивается.

Выборки:
  points        - индексы Соболя 0..N-1 выборки объёма N (зерно funnel_space.SEED); funnel_l0.evaluate_concept в каждой точке;
  simple        - первые K индексов последовательности прогона AWS уровня 0 (n = 100 000, то же зерно), у которых дискретные
                  оси до ремонта (funnel_space._discrete - от точки не зависят) проходят статические правила простого профиля:
                  колесо турбины K418/IN718 литое, горячая часть литая K438/IN625/HastX, колесо компрессора литьё/поковка,
                  масло или магнит, камера кольцевая/выносная, охлаждение U/N/K, без рекуператора; расчёт - тот же; затем
                  каскад funnel/simple/simple_profile.RULES по записям (масло, K; масло или магнит, K);
  simple_v21off - то же с выключенным каталогом v2.1 (make_model.V21_MAT - модель v2, как прогон AWS l0_aws_v3c), пара KV-6.
Допустимость уровня 0 (funnel_space.check) от КПД на стыке не зависит: переключатель funnel_space.ETA_EL_BY_POINT её не меняет.

Запуск: python3 gtu_lineup_l0_probe.py [--n 128] [--k 240] [--workers 4] [--only points,simple,simple_v21off]
        → gtu_lineup_l0_probe_results.json
"""
import argparse
import datetime
import hashlib
import json
import os
import statistics
import sys
import time
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
FUNNEL = os.path.join(HERE, "funnel")
PROCESS = os.path.join(HERE, "process")
for _p in (FUNNEL, os.path.join(FUNNEL, "simple"), PROCESS):
    if _p not in sys.path:
        sys.path.insert(0, _p)

OUT = os.path.join(HERE, "gtu_lineup_l0_probe_results.json")
N_SCAN = 100_000          # объём выборки прогона AWS уровня 0 (l0_aws_v3c): индексы simple - из той же последовательности
# ключ точки: (модель, исполнение, формула точки)
POINTS = {
    "KV-6@Titan 130": ("Titan 130", "генератор", "funnel"),
    "KV-6@Mars 100": ("Mars 100", "генератор", "funnel"),
    "KV-5@SGT-400 13": ("SGT-400 (13 MW version)", "генератор", "process"),
    "KV-5@SGT-300 9.1 MD": ("SGT-300 (9.1 MW)", "привод", "process"),
    "KV-3@Taurus 60": ("Taurus 60", "генератор", "funnel"),
    "KV-3@SGT-100 5.7 MD": ("SGT-100 (5.7 MW)", "привод", "funnel"),
}
PAIRS = [dict(kv="KV-6", before="KV-6@Titan 130", after="KV-6@Mars 100", note="решение 04.12.2026: KV-6 по Mars 100"),
         dict(kv="KV-5", before="KV-5@SGT-400 13", after="KV-5@SGT-300 9.1 MD",
              note="SGT-400 13 МВт - в ветке «с запасом»; точка KV-5 по правилу - SGT-300 9,1 МВт привод"),
         dict(kv="KV-3", before="KV-3@Taurus 60", after="KV-3@SGT-100 5.7 MD",
              note="точка KV-3 закреплена за Taurus 60 (gtu_lineup.POINT_PIN); «стало» - если снять закрепление")]
SIMPLE_V21OFF_POINTS = ("KV-6@Titan 130", "KV-6@Mars 100")
PROFILE_ENV = {"oil_K": dict(SIMPLE_ALLOW_COOLED_CAST="1"),
               "oil_or_mag_K": dict(SIMPLE_ALLOW_COOLED_CAST="1", SIMPLE_ALLOW_MAGNETIC="1")}
KEEP = ("idx", "feasible", "reject", "violation", "case_pick", "mat_tw", "m_tw", "m_hot", "mat_hot", "m_cw", "m_case", "bear",
        "comb", "cool", "recup", "trl_min")


def register(FS, BT, key, model, variant, formula):
    """точка под ключом key: формула воронки (funnel_space.target) или процесса (blocks/_track.extra_target)"""
    if key in FS._TGT:
        return FS._TGT[key]
    if formula == "process":
        return BT.extra_target(FS, key, model, variant)
    FS.KV[key] = (model, variant)
    try:
        return FS.target(key)
    finally:
        FS.KV.pop(key, None)


def _init(v21off=False):
    import funnel_space as FS
    from blocks import _track as BT
    if v21off:
        for k in list(FS.MK.V21_MAT):
            FS.MK.V21_MAT[k] = False
    for key, (m, v, f) in POINTS.items():
        register(FS, BT, key, m, v, f)


def _one(args):
    import funnel_l0 as L0
    i, n, key = args
    t0 = time.process_time()
    try:
        rows = L0.evaluate_concept(i, n, key)
    except Exception as e:  # noqa: BLE001 - сбой концепции - в итог с причиной, не молча
        return dict(i=i, key=key, error=f"{type(e).__name__}: {e}"[:200], cpu_s=time.process_time() - t0)
    return dict(i=i, key=key, rows=[{k: r.get(k) for k in KEEP} for r in rows], cpu_s=time.process_time() - t0)


def simple_candidates(k):
    """первые k индексов последовательности объёма N_SCAN, чьи дискретные оси до ремонта проходят статические правила профиля"""
    import funnel_space as FS
    D = FS.design_matrix(N_SCAN, FS.SEED)
    out, scanned = [], 0
    for i in range(N_SCAN):
        scanned += 1
        u = dict(zip(FS.AXES, D[i]))
        c = FS._discrete(u, FS._pick(u["arch"], FS.ARCH_KEYS))
        if (c["mat_tw"] in ("K418", "IN718") and c["m_tw"] == "литьё" and c["m_hot"] == "литьё"
                and c["mat_hot"] in ("K438", "IN625", "HastX") and c["m_cw"] in ("литьё", "поковка")
                and c["bear"] in ("масло", "магнит") and c["comb"] in ("кольцевая", "выносная") and c["cool"] in ("U", "N", "K")
                and c["recup"] == "нет"):
            out.append(i)
            if len(out) >= k:
                break
    return out, scanned


def profile_cascade(rows):
    """каскад simple_profile.RULES по записям (корпус, TRL, допустимость - из расчёта) для двух вариантов профиля"""
    import simple_profile as SP
    out = {}
    for label, env in PROFILE_ENV.items():
        old = {k: os.environ.get(k) for k in ("SIMPLE_ALLOW_COOLED_CAST", "SIMPLE_ALLOW_MAGNETIC")}
        for k in old:
            os.environ.pop(k, None)
        os.environ.update(env)
        try:
            cur, casc = list(rows), []
            for (name, f) in SP.RULES:
                cur = [r for r in cur if f(r)]
                casc.append([name.split(" (")[0], len(cur), sum(int(bool(r["feasible"])) for r in cur)])
        finally:
            for k, v in old.items():
                if v is None:
                    os.environ.pop(k, None)
                else:
                    os.environ[k] = v
        viol = [float(r["violation"]) for r in cur if r.get("violation") is not None]
        out[label] = dict(cascade=casc, left=len(cur), feasible=sum(int(bool(r["feasible"])) for r in cur),
                          soft_G=sum("soft_G" in str(r.get("reject") or "").split("|") for r in cur),
                          violation_median=round(statistics.median(viol), 3) if viol else None,
                          violation_best=round(min(viol), 4) if viol else None,
                          reject_codes_top=_top(c for r in cur if not r["feasible"] for c in str(r.get("reject") or "").split("|") if c))
    return out


def _top(codes, k=8):
    d = {}
    for c in codes:
        d[c] = d.get(c, 0) + 1
    return sorted(([c, v] for c, v in d.items()), key=lambda t: (-t[1], t[0]))[:k]


def summarize(key, res, simple):
    rows = [r for x in res if "rows" in x for r in x["rows"]]
    feas_idx = sorted({x["i"] for x in res if "rows" in x and any(r["feasible"] for r in x["rows"])})
    m, v, f = POINTS[key]
    out = dict(model=m, variant=v, formula=f, concepts=len(res), rows=len(rows), errors=[x for x in res if "error" in x][:5],
               n_errors=sum(1 for x in res if "error" in x), feasible_rows=sum(int(bool(r["feasible"])) for r in rows),
               feasible_concepts=len(feas_idx), feasible_idx=feas_idx,
               reject_first_top=_top(str(r.get("reject") or "").split("|")[0] for r in rows if not r["feasible"]),
               cpu_s_per_concept=round(sum(x["cpu_s"] for x in res) / max(1, len(res)), 3))
    if simple:
        out["simple_profile"] = profile_cascade(rows)
    return out


def pairs_of(by_point):
    out = {}
    for p in PAIRS:
        if p["before"] not in by_point or p["after"] not in by_point:
            continue
        a, b = set(by_point[p["before"]]["feasible_idx"]), set(by_point[p["after"]]["feasible_idx"])
        out[p["kv"]] = dict(before=p["before"], after=p["after"], note=p["note"], feasible_before=len(a), feasible_after=len(b),
                            both=len(a & b), lost=len(a - b), new=len(b - a))
    return out


def run(idx, n, keys, workers, v21off=False, simple=False):
    with ProcessPoolExecutor(max_workers=workers, initializer=_init, initargs=(v21off,)) as ex:
        res = list(ex.map(_one, [(i, n, k) for i in idx for k in keys], chunksize=2))   # точки вперемешку - одна нагрузка
    by = {k: summarize(k, [x for x in res if x["key"] == k], simple) for k in keys}
    return dict(by_point=by, pairs=pairs_of(by))


def _sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n", type=int, default=128)
    ap.add_argument("--k", type=int, default=240)
    ap.add_argument("--workers", type=int, default=max(1, min(4, os.cpu_count() or 1)))
    ap.add_argument("--only", default="points,simple,simple_v21off")
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args(argv)
    import funnel_space as FS
    import funnel_l0 as L0
    t0 = time.time()
    only = a.only.split(",")
    samples = {}
    if "points" in only:
        samples["points"] = dict(N=a.n, idx=f"0..{a.n - 1}", **run(list(range(a.n)), a.n, list(POINTS), a.workers))
        print("points", json.dumps(samples["points"]["pairs"], ensure_ascii=False), flush=True)
    if "simple" in only or "simple_v21off" in only:
        idx, scanned = simple_candidates(a.k)
        if "simple" in only:
            samples["simple"] = dict(K=a.k, N_SCAN=N_SCAN, scanned=scanned, idx=idx,
                                     **run(idx, N_SCAN, list(POINTS), a.workers, simple=True))
            print("simple", json.dumps(samples["simple"]["pairs"], ensure_ascii=False), flush=True)
        if "simple_v21off" in only:
            samples["simple_v21off"] = dict(K=a.k, N_SCAN=N_SCAN, scanned=scanned, idx=idx,
                                            **run(idx, N_SCAN, list(SIMPLE_V21OFF_POINTS), a.workers, v21off=True, simple=True))
            print("simple_v21off", json.dumps(samples["simple_v21off"]["pairs"], ensure_ascii=False), flush=True)
    res = dict(
        title="Уровень 0 воронки на уменьшенной выборке: точки линейки по нужной работе (решение 04.12.2026), было → стало",
        status="предварительно: локальная проба (N и K - доли процента прогона AWS); полный уровень 0 - задача AWS",
        method=__doc__.split("\n\n")[1].replace("\n", " "),
        software="python3, numpy, scipy (Соболь), cantera - модули воронки",
        date=datetime.date.today().isoformat(),
        script="routes/gtu/gtu_lineup_l0_probe.py",
        inputs=dict(family=dict(file="routes/gtu/gtu_family_results.json", sha256=_sha(os.path.join(HERE, "gtu_family_results.json"))),
                    funnel_l0_code_sha=L0.code_sha(), funnel_lineup=FS.LINEUP, seed=FS.SEED,
                    points_note="точки пар - POINTS этого скрипта (по gtu_lineup_w_results.json: point, representative и состав ветки)"),
        points={k: dict(model=m, variant=v, formula=f) for k, (m, v, f) in POINTS.items()},
        workers=a.workers, wall_s=round(time.time() - t0, 1),
        samples=samples,
    )
    json.dump(res, open(a.out, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("wall", res["wall_s"], "->", a.out)
    return res


if __name__ == "__main__":
    main()
