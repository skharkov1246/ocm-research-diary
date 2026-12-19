"""L07, продолжение (19.12.2026): температура выхлопа одновальных решений семейства после штрафа частоты (оценка).

gtu_family.best_for снижает КПД одновального решения (1В-1Ц, 1В-2Ц) штрафом за несовпадение частоты вала с частотой входа
редуктора пакета (rpm_fit «прямо» - до 1,5 п.; «двусторонний вход колеса» - 0,5 + до 1,5 п.) и с 19.12.2026 считает по нему
расход топлива (fuel_pct). Мощность и расход воздуха при этом прежние, а температура выхлопа (EGT, dEGT) и отбор по допуску
сценария dT - по точке сетки до штрафа. При той же мощности и том же расходе воздуха добавочная теплота топлива уходит с
выхлопом. Здесь это замеряется; отбор gtu_family не меняется (правило сначала меряют, потом применяют).

Два способа (оба - оценка):
  balance - баланс энергии: ΔQ = P_вал·(1/η_после - 1/η_до) уходит с выхлопом при том же расходе; температура - по энтальпии
            продуктов сгорания (funnel_space.FastGas, доля продуктов по расходу топлива точки). Для всех одновальных решений.
  cycle   - штраф как потеря КПД компрессора (так он и задуман: коэффициент расхода колеса не на оптимуме): при том же π
            подбираются политропный КПД компрессора и T41, при которых gtu_cycle.cycle даёт ту же удельную работу (мощность при
            том же расходе воздуха) и КПД после штрафа; выхлоп и T41 - из цикла. Только для решений Taurus 60 (CYCLE_MODELS):
            вложенный подбор - десятки секунд на решение (около 100 расчётов цикла).
Проверка входа: каждое решение пересчитывается gtu_family.best_for из той же точки сетки, поля файла должны совпасть
(file_check); штраф переписан здесь заново (penalty) и сверяется с полем eta файла.

Запуск из корня репозитория (около минуты при 4 процессах --workers, AWS не вызывается):
  python3 routes/gtu/validation/family_rpm_egt.py      # -> routes/gtu/validation/family_rpm_egt.json
"""
import argparse
import datetime
import glob
import hashlib
import json
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
FUN = os.path.join(GTU, "funnel")
for _p in (GTU, FUN):
    if _p not in sys.path:
        sys.path.insert(0, _p)
_cwd = os.getcwd()
import gtu_cycle as GC                # noqa: E402
import gtu_family as F                # noqa: E402  (импорт делает chdir в папку трека)
import funnel_space as FS             # noqa: E402
os.chdir(_cwd)
from scipy.optimize import brentq     # noqa: E402

OUT = os.path.join(HERE, "family_rpm_egt.json")
FAM = os.path.join(GTU, "gtu_family_results.json")
SCEN = dict(F.SCEN, без_ограничения_выхлопа=dict(alpha=0.10, dT=None))     # как в __main__ gtu_family
CLASS_T41 = {"U": 1000.0, "N": 1050.0, "K": 1200.0}                        # верх класса охлаждения (gtu_family.COOL)
CYCLE_MODELS = ("Taurus 60",)


def _sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def cyc(c, eta_pc=None, t41=None):
    """gtu_cycle.cycle с настройками gtu_family._run для решения c (схема, класс охлаждения, π, T41)"""
    a, cl = F.ARCH[c["arch"]], F.COOL[c["cool"]]
    return GC.cycle(c["PR"], c["T41"] if t41 is None else t41, eta_pc=a["eta_pc"] if eta_pc is None else eta_pc,
                    eta_pt_gg=0.865, eta_pt_pt=0.885, x_ngv=cl["xn"], x_rot=cl["xr"], x_leak=0.015, W1=1.0)


def penalty(slot, p, ak):
    """(ветка, k, КПД на валу после штрафа, %) - формула gtu_family.best_for, записанная заново (вторая запись)"""
    G = slot["P_shaft_kW"] / p["w"]
    prs1 = p["PR"] if F.ARCH[ak]["nc"] == 1 else p["PR"] ** 0.5
    k = slot["rpm0"] / F.E.comp_stage(F.E.T0, F.E.P0, prs1, G, "ti")["rpm"]
    if 0.84 <= k <= 1.14:
        return "прямо", k, p["eta"] - 1.5 * abs(math.log(k)) / math.log(1.14)
    if 0.84 * 1.414 <= k <= 1.14 * 1.414:
        return "двусторонний вход колеса", k, p["eta"] - 0.5 - 1.5 * abs(math.log(k / 1.414)) / math.log(1.14)
    return None, k, None


def egt_balance(P_shaft_kW, eta0, eta1, egt_C, G, W_exh, Wf):
    """температура выхлопа после штрафа по балансу энергии: добавочная теплота топлива при той же мощности уходит с выхлопом.
    eta0, eta1 - КПД на валу до и после, %; G - расход воздуха, кг/с; W_exh, Wf - выхлоп и топливо на кг воздуха (gtu_cycle)"""
    E = FS._E()
    dQ = P_shaft_kW * 1e3 * (100.0 / eta1 - 100.0 / eta0)            # Вт
    b = E.bfrac(Wf / (W_exh - Wf))
    T0 = egt_C + 273.15
    return E.T_h(E.h(T0, b) + dQ / (W_exh * G), b) - 273.15, dQ / 1e3


def egt_cycle(c, w_kJkg, eta1):
    """штраф как потеря КПД компрессора: (КПД компрессора, T41, выхлоп °C) при той же удельной работе и КПД eta1 (%)"""
    a = F.ARCH[c["arch"]]

    def t41_for(e):
        return brentq(lambda t: cyc(c, e, t)["sp_work_kJkg"] - w_kJkg, c["T41"] - 50.0, c["T41"] + 400.0, xtol=0.02)

    def g(e):
        return cyc(c, e, t41_for(e))["eff"] * 100 - eta1
    e = brentq(g, a["eta_pc"] - 0.08, a["eta_pc"], xtol=2e-5)
    t = t41_for(e)
    r = cyc(c, e, t)
    return dict(eta_pc=e, d_eta_pc=e - a["eta_pc"], T41_C=t, EGT_C=r["EGT_C"], eff_pct=r["eff"] * 100,
                sp_work_kJkg=r["sp_work_kJkg"])


def one(job):
    slot, s_file, scen, c = job
    sc = SCEN[scen]
    r = cyc(c)
    p = dict(arch=c["arch"], cool=c["cool"], PR=c["PR"], T41=c["T41"], w=r["sp_work_kJkg"], eta=r["eff"] * 100, EGT=r["EGT_C"])
    chk = F.best_for(slot, [p], c["arch"], c["cool"], sc["alpha"], sc["dT"]) or {}
    fields = ("fuel_pct", "eta", "eta_pkg", "rpm_k", "rpm_fit", "EGT", "dEGT", "G", "w")
    file_check = {f: chk.get(f) == c.get(f) for f in fields}
    branch, k, eta1 = penalty(slot, p, c["arch"])
    G = slot["P_shaft_kW"] / p["w"]
    egt1, dQ = egt_balance(slot["P_shaft_kW"], p["eta"], eta1, p["EGT"], G, r["W_exh"], r["Wf"])
    lim = sc["dT"]
    out = dict(model=s_file["model"], variant=s_file["variant"], scenario=scen, arch=c["arch"], cool=c["cool"], PR=c["PR"],
               T41_C=c["T41"], rpm_fit=branch, rpm_k=k, eta_grid_pct=p["eta"], eta_after_pct=eta1, penalty_pp=p["eta"] - eta1,
               fuel_extra_pct=(p["eta"] / eta1 - 1) * 100, G_air_kg_s=G, dQ_kW=dQ,
               EGT_grid_C=p["EGT"], EGT_after_C=egt1, dT_after_K=egt1 - p["EGT"],
               dEGT_grid_K=p["EGT"] - slot["EGT0"], dEGT_after_K=egt1 - slot["EGT0"], dT_limit_K=lim,
               ok_before=None if lim is None else bool(p["EGT"] <= slot["EGT0"] + lim),
               ok_after=None if lim is None else bool(egt1 <= slot["EGT0"] + lim),
               file_check=file_check, penalty_check=bool(branch == c.get("rpm_fit") and round(eta1, 1) == c.get("eta")
                                                          and round(k, 2) == c.get("rpm_k")))
    if s_file["model"] in CYCLE_MODELS:
        cc = egt_cycle(c, p["w"], eta1)
        cc.update(dEGT_K=cc["EGT_C"] - slot["EGT0"], d_vs_balance_K=cc["EGT_C"] - egt1,
                  T41_above_class=bool(cc["T41_C"] > CLASS_T41[c["cool"]]), T41_class_top_C=CLASS_T41[c["cool"]],
                  ok_after=None if lim is None else bool(cc["EGT_C"] <= slot["EGT0"] + lim))
        out["cycle"] = cc
    return out


def jobs(fam, slots_code):
    by = {(s["model"], s["variant"]): s for s in slots_code}
    out = []
    for s in fam["slots"]:
        for scen in SCEN:
            c = s.get(scen)
            if c and c["arch"].startswith("1В"):
                out.append((by[(s["model"], s["variant"])], {k: s[k] for k in ("model", "variant")}, scen, c))
    return out


def summarize(rows, n_single_by_scen):
    out = {}
    for scen in SCEN:
        rs = [r for r in rows if r["scenario"] == scen]
        pen = [r for r in rs if r["penalty_pp"] > 0]
        exc = [r for r in rs if r["ok_before"] and r["ok_after"] is False]
        out[scen] = dict(n_single_shaft=n_single_by_scen[scen], n_penalized=len(pen),
                         dT_after_K=[min(r["dT_after_K"] for r in pen), max(r["dT_after_K"] for r in pen)] if pen else None,
                         fuel_extra_pct=[min(r["fuel_extra_pct"] for r in pen), max(r["fuel_extra_pct"] for r in pen)] if pen else None,
                         n_exceed_after=len(exc), exceed=[f"{r['model']} / {r['variant']}: dEGT {r['dEGT_grid_K']:+.0f} -> "
                                                          f"{r['dEGT_after_K']:+.0f} K при допуске {r['dT_limit_K']} K" for r in exc])
    out["all_scenarios_with_limit"] = dict(
        n=sum(1 for r in rows if r["dT_limit_K"] is not None),
        n_exceed_after=sum(1 for r in rows if r["ok_before"] and r["ok_after"] is False))
    out["file_check_all"] = all(all(r["file_check"].values()) for r in rows)
    out["penalty_check_all"] = all(r["penalty_check"] for r in rows)
    cyc_rows = [r for r in rows if "cycle" in r]
    out["cycle_vs_balance_K"] = [min(r["cycle"]["d_vs_balance_K"] for r in cyc_rows),
                                 max(r["cycle"]["d_vs_balance_K"] for r in cyc_rows)] if cyc_rows else None
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args(argv)
    fam = json.load(open(FAM, encoding="utf-8"))
    paths = sorted(glob.glob(os.path.join(GTU, "fleet", "*.json")))
    slots_code = F.slots(paths)
    js = jobs(fam, slots_code)
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        rows = list(ex.map(one, js))
    n_single = {scen: sum(1 for s in fam["slots"] if s.get(scen) and s[scen]["arch"].startswith("1В")) for scen in SCEN}
    files = [FAM, os.path.join(GTU, "gtu_family.py"), os.path.join(GTU, "gtu_cycle.py"), os.path.join(FUN, "funnel_space.py"),
             os.path.abspath(__file__)] + paths
    res = dict(
        task="L07, продолжение: температура выхлопа одновальных решений gtu_family после штрафа частоты (оценка)",
        date=datetime.date.today().isoformat(),
        software="python " + sys.version.split()[0] + ", cantera " + __import__("cantera").__version__,
        inputs=[dict(file=os.path.relpath(f, GTU), sha256=_sha(f)) for f in files],
        method=dict(
            balance="ΔQ = P_вал·(1/η_после - 1/η_до) уходит с выхлопом при том же расходе воздуха; энтальпия продуктов сгорания - "
                    "funnel_space.FastGas (доля продуктов по расходу топлива точки сетки); оценка",
            cycle="штраф как потеря политропного КПД компрессора при том же π: КПД компрессора и T41 подбираются так, чтобы "
                  "gtu_cycle.cycle дал ту же удельную работу и КПД после штрафа; выхлоп и T41 - из цикла; оценка; только "
                  + ", ".join(CYCLE_MODELS),
            penalty="gtu_family.best_for: «прямо» 1,5·|ln k|/ln 1,14; «двусторонний вход колеса» 0,5 + 1,5·|ln(k/1,414)|/ln 1,14, "
                    "k = частота входа редуктора / частота колеса",
            scope="решения 1В-1Ц и 1В-2Ц файла gtu_family_results.json по всем сценариям; отбор gtu_family не меняется"),
        rows=rows, summary=summarize(rows, n_single))
    json.dump(res, open(a.out, "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
    print(json.dumps(res["summary"], ensure_ascii=False, indent=1, default=float))
    return res


if __name__ == "__main__":
    main()
