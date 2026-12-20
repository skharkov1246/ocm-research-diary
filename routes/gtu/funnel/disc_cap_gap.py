"""Замер перепада «T41 − металл лопатки 1-й ступени» для потолка T41 уровня 0 (L1 v3.6, отложенный патч .agent/held/2026-12-10/0002,
funnel_space.T41_DISC_GAP; поправка 10.12.2026 по ревью: потолок 922 °C был снят в итоговых точках L1 v3.5 и необходимым
условием не был).

Вопрос. Уровень 1 v3.6 пропускает неохлаждаемую осевую турбину на лопатках SC (сборный ротор, диск из поковки IN718), если обод
диска <= 650 °C, обод = Tb − DROP, Tb - металл лопатки 1-й ступени (T_rel_in − 273,15), DROP - перепад «лопатка − обод»
funnel_space.T41_DISC_DROP (150 K до 19.12.2026; 132 K - решение владельца (b), худшая точка локального расчёта продувки
disc_purge_hyb_results_local.json). Уровень 0 Tb не считает и режет окно T41 потолком 650 + DROP + перепад. Чтобы потолок не
отрезал того, что прошло бы уровень 1, перепад должен быть наибольшим, какой уровень 1 может получить при T41 около потолка. Перепад зависит от работы ступени и нагрузки (≈ Δh_ст·(1 − 1/(2ψ))/cp): растёт при меньшем
числе ступеней nt, большей π и нагрузке lt; ограничен правилами ступеней турбины уровня 1 (реактивность >= 0, числа Маха).

Метод. Концепции - строки CSV L1 v3.5 (funnel_l1_KV-3_m3644.csv) этого класса (осевая турбина, лопатки SC, ротор не охлаждается),
одна строка на концепцию (idx; варианты корпуса турбину не меняют): двухвальные - все, одновальные - каждая STRIDE-я. Концепция -
как в L0 v3d (DISC_CAP_V36 = False), оси - из строки CSV, кроме свободных; nt - наименьшее, разрешённое архетипом (по нему берёт
перепад funnel_space.t41_disc_cap; на уровне 1 nt - ось, перепад растёт при меньшем nt). Точка годится, если проходят жёсткие
правила ступеней турбины газогенератора уровня 1 (funnel_l1.ml_rules: tM2, tMw3, tR, tM2h, tRh, tMw3t) - без них точка уровня 1
недопустима; остальные правила уровня 1 (расход, выхлоп, прочность) не проверяются, поэтому перепад оценён сверху.
Перепад концепции G(T41) - наибольший по годным точкам. Обод проходит при T41 − G(T41) − DROP <= 650; наибольшая такая T41 -
неподвижная точка T* = 650 + DROP + G(T*). Подкоманды:
  scan    - сетка (SCAN) при одной T41 (по умолчанию 945 °C) у всех концепций выборки: lt и φт по сетке, π - край по сетке окна и
            деления пополам к первой непроходящей π (перепад растёт с π); части --part/--parts, строки JSONL (продолжение после
            обрыва: уже посчитанные j в папке пропускаются);
  refine  - у первых --top концепций по G scan та же сетка мельче (REFINE) и уточнение около лучшей пары, T41 = 930 и 960 °C;
            T* - линейной интерполяцией; наклон dG/dT41 - для search;
  search  - основной способ у первых --top по refine: случайный поиск по всем осям var_spec (кроме T41 и nt) при одной T41
            (970 °C; при DROP 132 K - ещё слои при 956 °C, у новой неподвижной точки): шаги от лучшей точки refine (или
            --start-from прежнего search; несколько папок через запятую) и равномерные точки окна. Перепад растёт и от
            осей компрессора (φ1, μ1, деление π: хуже КПД компрессора - больше работа турбины), которых сетка не трогает;
  merge   - итог: распределение G (scan), T* по refine и по search (T* = t + F(t)/(1 − s), s - наклон refine), запас
            на сходимость поиска (последняя папка --search - продолжение от лучших точек прежней; наибольший прирост G, не
            меньше 2 K),
            перепад потолка gap_cap_K = ⌈max T* − 650 − DROP + запас⌉ по nt. --drop (по умолчанию funnel_space.T41_DISC_DROP):
            scan, refine и search от DROP не зависят (меряют G = T41 − Tb), от него зависят только T* и потолок; --drop 150
            --date 2026-12-10 --out <файл> повторяет disc_cap_gap.json (замер 10.12.2026 при 150 K) во всех полях, кроме drop_K.
Все числа - оценка (модели уровня 1, выборка концепций L1 v3.5, конечный поиск; не доказательство для концепций вне выборки).

  python3 disc_cap_gap.py scan --part 0 --parts 4 --out <scan>
  python3 disc_cap_gap.py refine --in <scan> --top 60 --part 0 --parts 4 --out <refine>
  python3 disc_cap_gap.py search --refine <refine> --top 60 --t41 970 --n-local 1200 --n-global 300 --part 0 --parts 4 --out <s1>
  python3 disc_cap_gap.py search --refine <scan> --skip 60 --every 11 --top 30 --t41 970 --n-local 1200 --n-global 300 --out <s1c>
  python3 disc_cap_gap.py search --refine <refine> --start-from <s1> --top 8 --t41 970 --n-local 2000 --n-global 0 --out <s2>
  python3 disc_cap_gap.py search --refine <refine> --start-from <s2> --top 4 --t41 970 --n-local 2000 --n-global 0 --out <s3>
  python3 disc_cap_gap.py merge --in <scan> --refine <refine> --search <s1>,<s1c>,<s2>,<s3> --drop 150 --date 2026-12-10 --out disc_cap_gap.json
  # DROP 132 K (19.12.2026): слои при 956 °C от лучших точек слоёв при 970 °C, затем merge по всем слоям (позднее заменяет прежнее)
  python3 disc_cap_gap.py search --refine <refine> --start-from <s1>,<s2>,<s3> --top 60 --t41 956 --n-local 1200 --n-global 300 --part 0 --parts 4 --out <t1>
  python3 disc_cap_gap.py search --refine <scan> --start-from <s1c> --top 23 --t41 956 --n-local 1200 --n-global 300 --out <t1c>
  python3 disc_cap_gap.py search --refine <refine> --start-from <t1> --top 8 --t41 956 --n-local 2000 --n-global 0 --part 0 --parts 4 --out <t2>
  python3 disc_cap_gap.py search --refine <refine> --start-from <t2> --top 4 --t41 956 --n-local 2000 --n-global 0 --part 0 --parts 4 --out <t3>
  python3 disc_cap_gap.py merge --in <scan> --refine <refine> --search <s1>,<s1c>,<s2>,<s3>,<t1>,<t1c>,<t2>,<t3> --out disc_cap_gap_drop132.json
"""
import argparse, glob, itertools, json, math, os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

CSV = os.path.join(HERE, "aws", "l1_v35", "funnel_l1_KV-3_m3644.csv")
OUT = os.path.join(HERE, "disc_cap_gap_drop132.json")      # итог при перепаде 132 K (19.12.2026); при 150 K - disc_cap_gap.json
N, KV, SEED = 200000, "KV-3", 20261114
TCODES = ("tM2_", "tMw3_", "tR_", "tM2h_", "tRh_", "tMw3t_")
# сетки осей: pi - точек по ln π в окне var_spec (плюс π строки), lt - точек в окне var_spec, pi_bisect - делений пополам у края
# по π, fine (refine) - (шаг lt, шагов в каждую сторону, шаг φт) около лучшей пары
SCAN = dict(pi=6, lt=9, phit=[0.45, 0.70], pi_bisect=5)
REFINE = dict(pi=7, lt=9, phit=[0.45, 0.60, 0.80], pi_bisect=7, fine=(0.025, 3, 0.05))
RIM_C = 650.0
DROP_K_0 = 150.0             # перепад «лопатка − обод» замера 10.12.2026 (disc_cap_gap.json); текущий - funnel_space.T41_DISC_DROP
GRID_MARGIN_K = 2.0          # наименьший запас на шаг сетки, K; больше, если поиск search по всем осям превысил сетку refine


def _models():
    import pandas as pd                       # noqa: F401
    import funnel_space as FS, funnel_l1 as L1, make_model as MK
    if hasattr(FS, "DISC_CAP_V36"):
        FS.DISC_CAP_V36 = False               # концепция - как в L0 v3d
    return FS, L1, MK


def population(stride):
    import pandas as pd
    FS, L1, MK = _models()
    rows = [r for r in pd.read_csv(CSV).to_dict("records")
            if r["turb"] == "О" and r["mat_tw"] == "SC" and not MK.rotor_cooled(r["cool"], r["m_tw"])]
    seen, pick = set(), []
    for r in rows:
        if r["idx"] not in seen:
            seen.add(r["idx"])
            pick.append(r)
    one = [r for r in pick if int(r["rotors"]) == 1]
    return rows, [r for r in pick if int(r["rotors"]) == 2] + one[::stride]


def point(base, t41, nt, pi, lt, ph):
    """(перепад T41 − Tb, ψ, lt) в точке, где проходят правила ступеней турбины газогенератора уровня 1, иначе None"""
    FS, L1, MK = _models()
    c = dict(base, t41=t41, nt=nt, pi=pi, lt=lt, phit=ph)
    try:
        s = L1.solve_l1(c, FS.target(KV))
    except (ValueError, ZeroDivisionError, OverflowError):
        return None
    if not s.get("ok"):
        return None
    if any(not q["ok"] and q["code"].startswith(TCODES) for q in L1.ml_rules(c, s)):
        return None
    st = s["tm"]["stages"][0]
    return t41 - (st["T_rel_in"] - 273.15), st["psi"], lt


def concept_base(r):
    FS, L1, MK = _models()
    c0 = FS.apply_case(FS.concept(int(r["idx"]), N, KV, SEED), r["case_arch"])
    spec = L1.var_spec(c0)
    base = dict(c0)
    for name, lo, hi, kind in spec:
        v = r[name]
        base[name] = int(round(v)) if kind == "int" else float(v)
    return c0, base, {s[0]: s for s in spec}


def _pi_edge(base, t41, nt, pis, lt, ph, nbis):
    """при (lt, φт): π по сетке pis, от наибольшей проходящей π - nbis делений пополам (по ln π) к следующей π сетки (перепад растёт
    с π: работа ступени). (перепад, π) лучшей проходящей точки или None; число точек"""
    res = [point(base, t41, nt, pi, lt, ph) for pi in pis]
    ns = len(pis)
    ok = [k for k, g in enumerate(res) if g is not None]
    if not ok:
        return None, ns
    cand = [(res[k], pis[k]) for k in ok]
    k = ok[-1]
    if k + 1 < len(pis):
        lo, hi, g = pis[k], pis[k + 1], res[k]
        for _ in range(nbis):
            mid = math.sqrt(lo * hi)
            ns += 1
            gm = point(base, t41, nt, mid, lt, ph)
            if gm is None:
                hi = mid
            else:
                lo, g = mid, gm
        cand.append((g, lo))
    return max(cand, key=lambda z: z[0][0]), ns


def best_gap(base, t41, nt, pis, lts, phs, nbis, fine=None):
    """наибольший перепад по сетке: на каждой паре (lt, φт) - край по π (_pi_edge). fine = (шаг lt, число шагов в каждую сторону,
    шаг φт): уточнение около лучшей пары - мелкая сетка lt и соседние φт (окно lt - [min lts, max lts])"""
    bst, ns = None, 0

    def take(lt, ph):
        nonlocal bst, ns
        r, n1 = _pi_edge(base, t41, nt, pis, lt, ph, nbis)
        ns += n1
        if r is not None and (bst is None or r[0][0] > bst[0]):
            bst = (round(r[0][0], 3), round(r[1], 4), round(lt, 4), ph, round(r[0][1], 4))

    for lt, ph in itertools.product(lts, phs):
        take(lt, ph)
    if fine and bst is not None:
        dl, nf, dph = fine
        lt0, ph0 = bst[2], bst[3]
        lts_f = sorted({round(min(max(lt0 + dl * k, min(lts)), max(lts)), 4) for k in range(-nf, nf + 1)} - {lt0})
        phs_f = sorted({round(min(max(ph0 + dph * k, min(phs)), max(phs)), 3) for k in (-1, 0, 1)})
        for lt, ph in itertools.product(lts_f, phs_f):
            take(lt, ph)
    return bst, ns


def _grid(lo, hi, n, log=False):
    if log:
        return [round(math.exp(math.log(lo) + (math.log(hi) - math.log(lo)) * k / (n - 1)), 4) for k in range(n)]
    return [round(lo + (hi - lo) * k / (n - 1), 4) for k in range(n)]


def _done(folder):
    out = set()
    for f in glob.glob(os.path.join(folder, "*.jsonl")):
        for line in open(f, encoding="utf-8"):
            try:
                out.add(json.loads(line)["j"])
            except ValueError:
                pass
    return out


def _row_out(r, c0, nts, MK):
    return dict(j=int(r["j"]), idx=int(r["idx"]), case_arch=r["case_arch"], arch=r["arch"], rotors=int(r["rotors"]), nt_csv=int(r["nt"]),
                nts=nts, t41_csv=float(r["t41"]), feasible_csv=int(r["feasible"]),
                tl=MK.t41_limit(c0["turb"], c0["cool"], c0["mat_tw"], c0["m_tw"])[0], best={})


def scan(a):
    FS, L1, MK = _models()
    os.makedirs(a.out, exist_ok=True)
    _, rows = population(a.stride)
    done = _done(a.out)
    rows = [r for r in rows if int(r["j"]) not in done]
    rows = [r for k, r in enumerate(rows) if k % a.parts == a.part]
    fo = open(os.path.join(a.out, f"scan_{a.part:02d}of{a.parts:02d}_{int(time.time())}.jsonl"), "w", encoding="utf-8")
    t0, ns = time.time(), 0
    for r in rows:
        c0, base, sp = concept_base(r)
        nts = sorted(FS._axis_vals(c0, c0["arch"], "nt"))[:1]
        pis = sorted(set(_grid(sp["pi"][1], sp["pi"][2], SCAN["pi"], log=True) + [round(float(r["pi"]), 4)]))
        lts = _grid(sp["lt"][1], sp["lt"][2], SCAN["lt"])
        o = _row_out(r, c0, nts, MK)
        for t41, nt in itertools.product(a.t41, nts):
            o["best"][f"{t41:g}|{nt}"], n1 = best_gap(base, t41, nt, pis, lts, SCAN["phit"], nbis=SCAN["pi_bisect"])
            ns += n1
        fo.write(json.dumps(o, ensure_ascii=False) + "\n")
        fo.flush()
    print(a.part, len(rows), ns, round(time.time() - t0, 1))


def _load(folder):
    R = {}
    for f in sorted(glob.glob(os.path.join(folder, "*.jsonl"))):
        for line in open(f, encoding="utf-8"):
            o = json.loads(line)
            R[o["j"]] = o
    return R


def _G(o, t41):
    b = o["best"].get(f"{t41:g}|{o['nts'][0]}")
    return None if b is None else b[0]


def refine(a):
    FS, L1, MK = _models()
    os.makedirs(a.out, exist_ok=True)
    S = _load(a.inp)
    top = sorted([o for o in S.values() if _G(o, a.t_scan) is not None], key=lambda o: -_G(o, a.t_scan))[:a.top]
    done = _done(a.out)
    import pandas as pd
    rows = {int(r["j"]): r for r in pd.read_csv(CSV).to_dict("records")}
    todo = [o for o in top if o["j"] not in done]
    todo = [o for k, o in enumerate(todo) if k % a.parts == a.part]
    fo = open(os.path.join(a.out, f"refine_{a.part:02d}of{a.parts:02d}_{int(time.time())}.jsonl"), "w", encoding="utf-8")
    t0 = time.time()
    for o0 in todo:
        r = rows[o0["j"]]
        c0, base, sp = concept_base(r)
        pis = sorted(set(_grid(sp["pi"][1], sp["pi"][2], REFINE["pi"], log=True) + [round(float(r["pi"]), 4)]))
        lts = _grid(sp["lt"][1], sp["lt"][2], REFINE["lt"])
        o = _row_out(r, c0, o0["nts"], MK)
        for t41 in a.t41:
            o["best"][f"{t41:g}|{o0['nts'][0]}"], _ = best_gap(base, t41, o0["nts"][0], pis, lts, REFINE["phit"],
                                                               nbis=REFINE["pi_bisect"], fine=REFINE["fine"])
        fo.write(json.dumps(o, ensure_ascii=False) + "\n")
        fo.flush()
    print(a.part, len(todo), round(time.time() - t0, 1))


def search(a):
    """второй способ: случайный поиск по всем осям var_spec (кроме T41 и nt) у первых --top концепций refine при T41 = --t41:
    --n-local шагов от лучшей точки refine (шаг в долях окна оси, от 0,15 до 0,01; целые оси - ±1) и --n-global равномерных точек
    окна. Перепад - наибольший по точкам, где проходят правила ступеней турбины; сравнение с refine при той же T41"""
    import random
    import pandas as pd
    FS, L1, MK = _models()
    os.makedirs(a.out, exist_ok=True)
    R = _load(a.refine)
    tr = sorted({float(k.split("|")[0]) for o in R.values() for k in o["best"]})
    t_ref = min(tr, key=lambda t: abs(t - a.t41))                 # точка старта - лучшая точка refine при ближайшей T41
    prev = {}
    for folder in (a.start_from.split(",") if a.start_from else []):    # несколько папок - по порядку, позднее заменяет прежнее
        prev.update(_load(folder))
    if prev:                                                       # продолжение: первые по перепаду прежнего поиска
        top = sorted([R[j] for j, o in prev.items() if j in R and o.get("G_search") is not None],
                     key=lambda o: -prev[o["j"]]["G_search"])[:a.top]
    else:
        top = sorted([o for o in R.values() if _G(o, t_ref) is not None], key=lambda o: -_G(o, t_ref))
        top = top[a.skip::a.every][:a.top]                         # --skip/--every: проверка охвата за первыми (вход - scan)
    done = _done(a.out)
    rows = {int(r["j"]): r for r in pd.read_csv(CSV).to_dict("records")}
    todo = [o for o in top if o["j"] not in done]
    todo = [o for k, o in enumerate(todo) if k % a.parts == a.part]
    fo = open(os.path.join(a.out, f"search_{a.part:02d}of{a.parts:02d}_{int(time.time())}.jsonl"), "w", encoding="utf-8")
    t0 = time.time()
    for o0 in todo:
        r = rows[o0["j"]]
        c0, base, sp = concept_base(r)
        nt = o0["nts"][0]
        b = o0["best"][f"{t_ref:g}|{nt}"]
        axes = [v for k, v in sp.items() if k not in ("t41", "nt")]
        rng = random.Random(SEED + o0["j"])

        def u(name, x):                               # в долю окна
            _, lo, hi, kind = sp[name]
            return (math.log(x) - math.log(lo)) / (math.log(hi) - math.log(lo)) if kind == "log" else (x - lo) / (hi - lo)

        def x_of(name, q):
            _, lo, hi, kind = sp[name]
            q = min(max(q, 0.0), 1.0)
            if kind == "log":
                return math.exp(math.log(lo) + q * (math.log(hi) - math.log(lo)))
            v = lo + q * (hi - lo)
            return int(round(v)) if kind == "int" else v

        def gap(x):
            g = point(x, a.t41, nt, x["pi"], x["lt"], x["phit"])
            return None if g is None else g[0]

        x_best = dict(base, pi=b[1], lt=b[2], phit=b[3])
        if o0["j"] in prev and prev[o0["j"]].get("at"):           # продолжение: от лучшей точки прежнего поиска
            x_best = dict(base, **prev[o0["j"]]["at"])
        g_best, n_ok, ns = gap(x_best), 0, 1
        for k in range(a.n_local):
            sig = 0.15 * (0.01 / 0.15) ** (k / max(1, a.n_local - 1))
            x = dict(x_best)
            for name, lo, hi, kind in axes:
                if kind == "int":
                    if rng.random() < 0.2:
                        x[name] = int(min(max(x[name] + rng.choice((-1, 1)), lo), hi))
                elif rng.random() < 0.5:
                    x[name] = x_of(name, u(name, x[name]) + rng.gauss(0, sig))
            g = gap(x)
            ns += 1
            if g is not None:
                n_ok += 1
                if g_best is None or g > g_best:
                    g_best, x_best = g, x
        for _ in range(a.n_global):
            x = dict(base)
            for name, lo, hi, kind in axes:
                x[name] = x_of(name, rng.random())
            g = gap(x)
            ns += 1
            if g is not None:
                n_ok += 1
                if g_best is None or g > g_best:
                    g_best, x_best = g, x
        o = dict(j=o0["j"], idx=o0["idx"], arch=o0["arch"], rotors=o0["rotors"], nt=nt, t41=a.t41, t41_refine=t_ref, G_refine=b[0],
                 G_search=None if g_best is None else round(g_best, 3), n_points=ns, n_pass=n_ok,
                 G_refine_all={k.split("|")[0]: (v[0] if v else None) for k, v in o0["best"].items()},
                 start=("search" if o0["j"] in prev else "refine"),
                 at={name: (round(x_best[name], 8) if isinstance(x_best[name], float) else x_best[name]) for name, *_ in axes})
        fo.write(json.dumps(o, ensure_ascii=False) + "\n")
        fo.flush()
    print(a.part, len(todo), round(time.time() - t0, 1))


def drop_default():
    """перепад «лопатка − обод», K: funnel_space.T41_DISC_DROP (один источник с уровнем 1 и потолком уровня 0)"""
    import funnel_space as FS
    return float(FS.T41_DISC_DROP)


def t_star(o, ts, drop):
    """наибольшая T41, при которой обод проходит: F(T) = G(T) − (T − 650 − drop); линейно между ts[0] и ts[1] (за краями -
    экстраполяция)"""
    (t1, t2) = ts
    g1, g2 = _G(o, t1), _G(o, t2)
    if g1 is None and g2 is None:
        return None
    if g1 is None or g2 is None:
        t, g = (t2, g2) if g1 is None else (t1, g1)
        return t + (g - (t - (RIM_C + drop)))             # наклон G по T41 не известен - считать G постоянным (оценка)
    f1, f2 = g1 - (t1 - RIM_C - drop), g2 - (t2 - RIM_C - drop)
    return t1 + (t2 - t1) * f1 / (f1 - f2)


def merge(a):
    import collections as C
    drop = drop_default() if a.drop is None else float(a.drop)
    S = _load(a.inp)
    Rf = _load(a.refine) if a.refine else {}
    rows_all, pop = population(a.stride)
    by_nt = C.defaultdict(list)
    for o in S.values():
        g = _G(o, a.t_scan)
        if g is not None:
            by_nt[o["nts"][0]].append((g, o))
    ref = []
    for o in Rf.values():
        ts = t_star(o, a.t41, drop)
        g0 = _G(S[o["j"]], a.t_scan) if o["j"] in S else None
        g_ref = [_G(o, t) for t in a.t41]
        ref.append(dict(j=o["j"], idx=o["idx"], arch=o["arch"], rotors=o["rotors"], nt=o["nts"][0], G_scan=g0,
                        G_refine={f"{t:g}": g for t, g in zip(a.t41, g_ref)},
                        best_refine={k: v for k, v in o["best"].items()}, T_star=None if ts is None else round(ts, 2)))
    ref.sort(key=lambda x: -(x["T_star"] or 0))
    # основной способ для первых по refine (search): случайный поиск по всем осям var_spec при одной T41 (--search, обычно 970 °C);
    # T* = t + F(t)/(1 − s), F = G − (t − 650 − DROP), наклон s = dG/dT41 той же концепции по refine (930 и 960 °C)
    Sr, layers = {}, []
    for folder in (a.search.split(",") if a.search else []):      # по порядку: поиск, проверка охвата, продолжения (позднее
        layers.append(_load(folder))                               # продолжение той же концепции заменяет прежний итог)
        Sr.update(layers[-1])
    rs = {x["j"]: x for x in ref}

    def slope(x):
        g930, g960 = (x["G_refine"].get(f"{t:g}") for t in a.t41)
        return None if g930 is None or g960 is None else (g960 - g930) / (a.t41[1] - a.t41[0])
    sls = sorted(v for v in (slope(x) for x in ref) if v is not None)
    sl_med = sls[len(sls) // 2] if sls else 0.0                    # концепции вне refine - медианный наклон
    srch = []
    for o in Sr.values():
        x = rs.get(o["j"])
        sl = slope(x) if x else None
        sl = min(max(sl_med if sl is None else sl, -0.2), 0.5)
        ts = None
        if o["G_search"] is not None:
            f = o["G_search"] - (o["t41"] - RIM_C - drop)
            ts = round(o["t41"] + f / (1.0 - sl), 2)
        srch.append(dict(j=o["j"], idx=o["idx"], arch=o["arch"], rotors=o["rotors"], nt=o["nt"], t41=o["t41"], G_search=o["G_search"],
                         in_refine=x is not None,
                         G_refine=x["G_refine"] if x else None, slope=round(sl, 4), T_star=ts,
                         T_star_refine=x["T_star"] if x else None, n_points=o["n_points"], n_pass=o["n_pass"], at=o["at"]))
    srch.sort(key=lambda z: -(z["T_star"] or 0))
    # сходимость поиска: последнее продолжение (последняя папка --search) против прежнего итога той же концепции - прирост G
    conv = []
    prev_of = {}
    for L in layers[:-1]:
        prev_of.update(L)
    for o in (layers[-1].values() if len(layers) > 1 else []):
        o1 = prev_of.get(o["j"])
        if o.get("start") == "search" and o1 and o1["G_search"] is not None and o["G_search"] is not None and o["t41"] == o1["t41"]:
            conv.append(dict(j=o["j"], arch=o["arch"], G1=o1["G_search"], G2=o["G_search"], dG=round(o["G_search"] - o1["G_search"], 3),
                             n_points=o["n_points"]))
    conv.sort(key=lambda z: -z["dG"])
    exc = max([z["dG"] for z in conv], default=0.0)
    steps = []                                                     # прирост каждого продолжения против всего, что было до него
    for k in range(1, len(layers)):
        before = {}
        for L in layers[:k]:
            before.update(L)
        d = [o["G_search"] - before[o["j"]]["G_search"] for o in layers[k].values()
             if o.get("start") == "search" and o["j"] in before and o["G_search"] is not None
             and before[o["j"]]["G_search"] is not None and o["t41"] == before[o["j"]]["t41"]]   # прирост - только при той же T41
        if d:
            steps.append(dict(layer=k, n=len(d), dG_max=round(max(d), 3), dG_min=round(min(d), 3)))
    margin = max(GRID_MARGIN_K, math.ceil(10 * exc) / 10)
    gap_cap = {}
    for nt in sorted({x["nt"] for x in ref} | {x["nt"] for x in srch}):
        ts = max([x["T_star"] for x in ref if x["nt"] == nt and x["T_star"] is not None]
                 + [x["T_star"] for x in srch if x["nt"] == nt and x["T_star"] is not None])
        gap_cap[str(nt)] = float(math.ceil(ts - RIM_C - drop + margin))
    t_all = [x["T_star"] for x in ref + srch if x["T_star"] is not None]
    doc = dict(
        title="Перепад T41 − металл лопатки 1-й ступени у неохлаждаемых осевых SC по свободным осям уровня 1: потолок T41 уровня 0",
        date=a.date or time.strftime("%Y-%m-%d"), status="оценка: модели уровня 1 (solve_l1, ml_rules), сетка осей, выборка концепций L1 v3.5",
        csv="routes/gtu/funnel/aws/l1_v35/funnel_l1_KV-3_m3644.csv",
        population=dict(rows_class=len(rows_all), concepts=len({r["idx"] for r in rows_all}),
                        concepts_two_shaft=len({r["idx"] for r in rows_all if int(r["rotors"]) == 2}),
                        concepts_one_shaft=len({r["idx"] for r in rows_all if int(r["rotors"]) == 1}), sample_plan=len(pop),
                        sample_missing=sum(1 for r in pop if int(r["j"]) not in S),
                        scanned_rows=len(S), scanned_concepts=len({o["idx"] for o in S.values()}),
                        scanned_concepts_two_shaft=len({o["idx"] for o in S.values() if o["rotors"] == 2}),
                        scanned_concepts_one_shaft=len({o["idx"] for o in S.values() if o["rotors"] == 1}), one_shaft_stride=a.stride),
        rules=list(TCODES), axes=dict(nt="наименьшее разрешённое архетипом", scan=SCAN, refine=REFINE,
                                      other="остальные оси - из строки CSV (проверка: search по всем осям, раздел search)"),
        scan_t41=a.t_scan,
        scan=dict({str(nt): dict(n_with_pass=len(v), G_max=max(g for g, _ in v), G_p50=sorted(g for g, _ in v)[len(v) // 2],
                                  G_min=min(g for g, _ in v),
                                  by_arch=dict(C.Counter(o["arch"] for _, o in v).most_common()),
                                  top=[dict(j=o["j"], idx=o["idx"], arch=o["arch"], G=g, at=o["best"][f"{a.t_scan:g}|{nt}"])
                                       for g, o in sorted(v, key=lambda z: -z[0])[:10]])
                   for nt, v in sorted(by_nt.items())},
                  no_pass=dict(n=sum(1 for o in S.values() if _G(o, a.t_scan) is None),
                               by_arch=dict(C.Counter(o["arch"] for o in S.values() if _G(o, a.t_scan) is None).most_common()),
                               by_rotors=dict(C.Counter(o["rotors"] for o in S.values() if _G(o, a.t_scan) is None).most_common()))),
        refine=dict(t41=a.t41, top=len(ref), grid=REFINE,
                    concepts=ref[:20]),
        search=dict(n=len(srch), n_in_refine=sum(x["in_refine"] for x in srch), t41=sorted({x["t41"] for x in srch}),
                    slope_median=round(sl_med, 4), G_range=[min(x["G_search"] for x in srch if x["G_search"] is not None),
                                                           max(x["G_search"] for x in srch if x["G_search"] is not None)],
                    G_max_outside_refine=max([x["G_search"] for x in srch if not x["in_refine"] and x["G_search"] is not None],
                                             default=None),
                    concepts=srch[:20],
                    T_star_by_arch={k: max(x["T_star"] for x in srch if x["arch"] == k and x["T_star"] is not None)
                                    for k in sorted({x["arch"] for x in srch if x["T_star"] is not None})},
                    gain_over_refine_K=dict(
                        min=min([x["T_star"] - x["T_star_refine"] for x in srch if x["T_star"] and x["T_star_refine"]], default=None),
                        max=max([x["T_star"] - x["T_star_refine"] for x in srch if x["T_star"] and x["T_star_refine"]], default=None)),
                    note=("случайный поиск по всем осям var_spec (кроме T41 и nt): шаги от лучшей точки refine и равномерные точки окна; "
                          "перепад растёт и от осей компрессора (φ1, μ1, деление π) - ухудшение КПД компрессора увеличивает работу "
                          "турбины; остальные правила уровня 1 (расход, выхлоп) не проверяются - перепад оценён сверху")),
        convergence=dict(n=len(conv), dG_max=exc, concepts=conv, steps=steps,
                         note=("последнее продолжение поиска от лучших точек прежнего при той же T41; наибольший прирост - запас "
                               "потолка (поиск не доведён до предела: следующее продолжение может добавить ещё)")),
        T_star_max=max(t_all),
        grid_margin_K=margin, gap_cap_K=gap_cap,
        cap_C={k: RIM_C + drop + v for k, v in gap_cap.items()},
        note=(f"потолок T41 уровня 0 = 650 + {drop:g} + gap_cap_K[наименьший nt архетипа] (funnel_space.T41_DISC_GAP); необходимое условие "
              "на выборке и сетке замера: у концепций вне выборки перепад может быть больше; окно T41 уровня 1 потолком не режется"),
        inputs=dict(scan=os.path.relpath(a.inp, HERE), refine=a.refine and os.path.relpath(a.refine, HERE),
                    search=[os.path.relpath(f, HERE) for f in (a.search.split(",") if a.search else [])]),
        code="routes/gtu/funnel/disc_cap_gap.py")
    doc["drop_K"] = drop                                           # поле с 19.12.2026 (в disc_cap_gap.json его нет: там 150 K)
    json.dump(doc, open(a.out, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(json.dumps({k: doc.get(k) for k in ("population", "T_star_max", "gap_cap_K", "cap_C", "drop_K")}, ensure_ascii=False))
    for x in ref[:5]:
        print("refine", x["j"], x["arch"], x["nt"], x["G_scan"], x["G_refine"], x["T_star"])
    for x in srch[:8]:
        print("search", x["j"], x["arch"], x["nt"], x["G_search"], x["slope"], x["T_star"], x["T_star_refine"])
    print("convergence", conv[:5])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("scan")
    s.add_argument("--part", type=int, default=0)
    s.add_argument("--parts", type=int, default=1)
    s.add_argument("--out", required=True)
    s.add_argument("--t41", type=lambda x: [float(v) for v in x.split(",")], default=[945.0])
    s.add_argument("--stride", type=int, default=3)
    s = sub.add_parser("refine")
    s.add_argument("--in", dest="inp", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--top", type=int, default=40)
    s.add_argument("--part", type=int, default=0)
    s.add_argument("--parts", type=int, default=1)
    s.add_argument("--t-scan", type=float, default=945.0)
    s.add_argument("--t41", type=lambda x: [float(v) for v in x.split(",")], default=[930.0, 960.0])
    s = sub.add_parser("search")
    s.add_argument("--refine", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--top", type=int, default=20)
    s.add_argument("--part", type=int, default=0)
    s.add_argument("--parts", type=int, default=1)
    s.add_argument("--t41", type=float, default=930.0)
    s.add_argument("--n-local", type=int, default=600)
    s.add_argument("--start-from", default=None, help="папка (или папки через запятую, позднее заменяет прежнее) прежнего search: "
                                                      "старт от его лучших точек")
    s.add_argument("--skip", type=int, default=0, help="пропустить первых по перепаду (охват: --refine <scan> --skip 60)")
    s.add_argument("--every", type=int, default=1)
    s.add_argument("--n-global", type=int, default=300)
    s = sub.add_parser("merge")
    s.add_argument("--in", dest="inp", required=True)
    s.add_argument("--refine", default=None)
    s.add_argument("--search", default=None, help="папки search через запятую; последняя - продолжение (сходимость, запас)")
    s.add_argument("--out", default=OUT)
    s.add_argument("--stride", type=int, default=3)
    s.add_argument("--t-scan", type=float, default=945.0)
    s.add_argument("--t41", type=lambda x: [float(v) for v in x.split(",")], default=[930.0, 960.0])
    s.add_argument("--drop", type=float, default=None, help="перепад «лопатка − обод», K (по умолчанию funnel_space.T41_DISC_DROP)")
    s.add_argument("--date", default=None, help="дата итога (по умолчанию сегодня; замер 10.12.2026 - 2026-12-10)")
    a = ap.parse_args(argv)
    return dict(scan=scan, refine=refine, search=search, merge=merge)[a.cmd](a) or 0


if __name__ == "__main__":
    sys.exit(main())
