#!/usr/bin/env python3
"""Воронка, уровень 1 v3.6 KV-3: осевые диски турбины газогенератора и силовой турбины в CalculiX. Всё - оценка.

Быстрая модель уровня 1 (strength_l1.disc_axial) проектирует диск осевой ступени равнопрочным по Стодоле в плоском
напряжённом состоянии: σr = σθ = σ_d по всему диску, σ_d = min(σв(T обода)/1,2², длительная прочность за RUPTURE_H при
T обода - dT_cap), толщина обода t_об = F/(2πRσ_d) под тягу лопаток F, профиль t(r) = t_ст·exp(-ρω²r²/(2σ_d)) от оси (диск
сплошной) до R, весь диск - при температуре обода, термических напряжений нет. CalculiX до этого модуля осевые диски не
считал (merge_l1.fea_cases: только колёса компрессора и радиальные колёса турбины, прогон d0ff).

Здесь тот же диск считается осесимметричной моделью ../platform/fea/disk.py (CAX8, ccx 2.21, локально, один поток на
расчёт):
  * профиль - равнопрочный уровня 1 из записи strength.<turb|pt>.disc: t(r) = t_ст·exp(-a·(r/R)²), a = ln(t_ст/t_об) =
    ρω²R²/(2σ_d), N_PROF точек, pchip; ω = U_обода/R, ρ = 2σ_d·a/U² (из самой записи; сверка с make_model.MAT);
  * нагрузка на ободе - тяга лопаток F = 2πR·t_об·σ_d, растягивающее давление p = F/(2πR·t_об) = σ_d на торце обода;
  * материал - как уровень 1: свойства IN-713C из materials.json (E, ν, α, σв без сдвига, как strength_l1._uts), плотность
    диска уровня 1; длительная прочность - кривая уровня 1 strength_l1.rupture_hours при T - dT_cap во всех узлах решения
    (funnel_l2.creep_l1_nodes). disk.py сдвиг кривой не умеет (его LMP подгоняет точки, а сдвиг T точками не выражается -
    funnel_l2.alloy_material), поэтому его собственный ресурс по IN-713C без сдвига записан рядом (life_in713c_h) как справка;
  * поле температур - обод при T_rim_C уровня 1, центр холоднее на перепад Δ по квадрату радиуса:
    T(r) = T_об - Δ·(1 - (r/R)²) (форма - как funnel_l2._axial_disc_case и merge_l1 для радиального колеса). Температуры центра
    в записи уровня 1 нет. Поля (FIELDS): iso - Δ = 0, поле самой быстрой модели; lo, med, hi - наименьший, срединный и
    наибольший перепад «обод - ступица» теплового расчёта disc_thermal.py v1.1 (прогон AWS a5a5) по 97 дискам L2 v3.1 того же
    вида (турбина газогенератора / силовая турбина, колонка solid_purge); l2 - Δ = funnel_l2.T_HUB_DROP (200 K, вердикт L2
    v3.1, оценка frame3). Вердикт (MAIN) - огибающая полосы: наименьшие запас и ресурс из lo, med, hi (как вердикт дисков L2
    v3.2 - огибающая членов, решение d9); iso, med и l2 - чувствительность.

Правила (как merge_l1.apply_fea_results для колёс): запас по разрушающей частоте при 120 % >= FEA_BURST_MIN и местный ресурс
по Мизесу life_local_h >= FEA_LIFE_MIN_H (25 000 ч). Итог диска - в формате funnel_l1_fea_results.json с частями «aturb»
и «apt»; повторное слияние - merge_l1.remerge_csv по итогу d0ff + осевым дискам.

Запуск (денег не тратит: AWS не нужен и не вызывается, ccx - локально):
  python3 fea_axial_l1.py                       план: что будет посчитано, без счёта
  python3 fea_axial_l1.py method-check          проверка способа (равнопрочность при равномерной температуре), ~20 с
  python3 fea_axial_l1.py run --workers 3       полный счёт -> l1_v36_fea_axial.json, l1_v36_fea_axial_results.json,
                                                l1_v36_fea_axial_remerge.json (~10-20 мин на 3 ядрах)
  python3 fea_axial_l1.py verify --n 2          повтор ccx для n случаев итога и сверка с записанным
"""
import argparse, copy, csv, hashlib, json, math, os, shutil, sys, tempfile, time
from collections import Counter, defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(GTU))
FEA = os.path.join(GTU, "platform", "fea")
for _p in (HERE, FEA):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import strength_l1 as ST          # noqa: E402
import funnel_l2 as F2            # noqa: E402
import merge_l1 as MG             # noqa: E402
import disk as DK                 # noqa: E402

VER = "L1 v3.6"
CSV36 = os.path.join(HERE, "aws", "l1_v36", "funnel_l1_KV-3_m3805.csv")
TOP50 = os.path.join(HERE, "aws", "l1_v36", "funnel_l1_top50_KV-3_m3805.json")
FEA36 = os.path.join(HERE, "aws", "l1_v36", "fea_20261219T211455Z-d0ff", "funnel_l1_fea_results.json")
REMERGE36 = os.path.join(HERE, "l1_v36_fea_life_remerge.json")
SELECT_L0 = os.path.join(HERE, "l0_aws_v3e", "funnel_l0_select_KV-3_n200000.json")
JOBS_L1 = os.path.join(HERE, "jobs_l1_v36.json")
THERMAL = os.path.join(FEA, "disc_thermal_l2v31_results.json")
MATERIALS = os.path.join(FEA, "materials.json")
OUT = os.path.join(HERE, "l1_v36_fea_axial.json")
OUT_RESULTS = os.path.join(HERE, "l1_v36_fea_axial_results.json")
OUT_REMERGE = os.path.join(HERE, "l1_v36_fea_axial_remerge.json")

PARTS = (("turb", "aturb"), ("pt", "apt"))      # strength.<вид> уровня 1 -> часть ключа итога (не пересекается с comp*, turb d0ff)
MESH = dict(F2.MESH_L2)                          # 80 × 12, как уровень 2 (уровень 1 для колёс - 40 × 6)
MESH_FINE = dict(nr=160, nz=24)                  # вторая сетка: сходимость
N_PROF = 41                                      # точек равнопрочного профиля (pchip между ними)
THIN_SCALE = 0.02                                # проверка способа: тот же профиль, толщина × 0,02 - тонкий диск (плоское напряжённое)
WEB_FRAC = 0.9                                   # «полотно» для проверки способа: r <= 0,9 R средней плоскости (у обода - ввод нагрузки)
METHOD_TOL = 5e-3                                # допуск проверки способа: |σr - σ_d|, |σθ - σ_d| <= 0,5 % σ_d на полотне тонкого диска
HOOP_TOL = 1e-3                                  # σθ,ср / σ_d - 1 (равновесие полудиска; ворота disk.py - 1e-3)
BURST_ISO_TOL = 1e-3                             # запас при 120 % CalculiX против быстрой модели при равномерной температуре
FIELDS = ("iso", "lo", "med", "hi", "l2")
MAIN = "envelope"                                # вердикт - огибающая полосы BAND (наименьшее из трёх полей)
BAND = ("lo", "med", "hi")
SENS = ("iso", "med", "l2")                      # чувствительность (повторное слияние во временной папке)
ISO_BURST_TOL = F2.SENS_BURST_TOL                # допуск запаса только в поле iso: там запас = быстрой модели по построению (равновесие
#                                                  полудиска), у дисков, выбранных по разрушению, - ровно 1,0; шум ccx (1e-7) - не отказ
THERMAL_COL = "solid_purge"
LIFE_MIN_H = MG.FEA_LIFE_MIN_H
BURST_MIN = MG.FEA_BURST_MIN
FINE_BAND = (0.5, 2.0)                           # вторая сетка - у дисков с ресурсом вердикта в [0,5; 2] × LIFE_MIN_H (поле, давшее
#                                                  наименьший ресурс огибающей)
MIN_CURVE_X2 = 2.0                               # справка: «минимальная ×2» вердикта дисков L2 v3.3 (ресурс / 2 >= LIFE_MIN_H)
CASE_KEEP = ("burst_margin_120", "life_local_h", "life_s1_h", "life_extrapolated", "life_at", "vm_max_MPa", "hoop_mean_MPa",
             "uts_mean_MPa", "life_in713c_h", "equilibrium_ok", "gate_equilibrium", "mid_dev_web", "seconds")
#                                                  поля случая в итоговом JSON (сетка - в method.mesh, пометки disk.py - сводкой flags)
FIELD_TEXT = {
    "iso": "равномерная температура обода (поле быстрой модели уровня 1)",
    "lo": "центр холоднее обода на наименьший перепад теплового расчёта disc_thermal v1.1 по дискам того же вида (L2 v3.1)",
    "med": "центр холоднее обода на срединный перепад теплового расчёта disc_thermal v1.1 по дискам того же вида (L2 v3.1)",
    "hi": "центр холоднее обода на наибольший перепад теплового расчёта disc_thermal v1.1 по дискам того же вида (L2 v3.1)",
    "l2": "центр холоднее обода на funnel_l2.T_HUB_DROP (вердикт L2 v3.1, оценка frame3)",
    "envelope": "огибающая lo, med, hi: наименьшие запас и ресурс (вердикт)",
}


def burst_min_of(field):
    """порог запаса при 120 % поля: в iso - с допуском ISO_BURST_TOL, в остальных - BURST_MIN без допуска"""
    return BURST_MIN - ISO_BURST_TOL if field == "iso" else BURST_MIN


# =========================================================================== вход
def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def rel(p):
    a = os.path.abspath(p)
    return os.path.relpath(a, REPO) if a.startswith(REPO + os.sep) else os.path.basename(p)


def hub_drops(path=THERMAL, col=THERMAL_COL):
    """перепад «обод - ступица» (средняя плоскость), K, теплового расчёта disc_thermal.py по дискам осевых ступеней L2 v3.1:
    наименьший, срединный, наибольший - по виду диска (turb - турбина газогенератора, pt - силовая)"""
    d = json.load(open(path, encoding="utf-8"))
    out = {}
    for kind in ("turb", "pt"):
        xs = sorted(float(x["thermal"][col]["summary"]["dT_rim_hub_K"]) for x in d["discs"] if x["kind"] == kind)
        if not xs:
            raise ValueError(f"{path}: нет дисков вида {kind} в колонке {col}")
        out[kind] = dict(n=len(xs), lo=xs[0], med=float(np.median(xs)), hi=xs[-1])
    return out


def field_drop(field, kind, drops):
    if field == "iso":
        return 0.0
    if field == "l2":
        return float(F2.T_HUB_DROP)
    if field in BAND:
        return float(drops[kind][field])
    raise ValueError(f"поле температур {field!r}: {FIELDS}")


# =========================================================================== случай disk.py
def geometry(disc):
    """равнопрочный диск уровня 1 из записи strength.<turb|pt>.disc: показатель a = ln(t_ст/t_об) = ρω²R²/(2σ_d), ω = U/R,
    ρ = 2σ_d·a/U², тяга лопаток F = 2πR·t_об·σ_d (так уровень 1 выбрал t_об = F/(2πRσ_d)), давление на торце обода p = σ_d"""
    R, sd, U = float(disc["R"]), float(disc["sigma_d_MPa"]) * 1e6, float(disc["U_rim"])
    ratio, t_rim = float(disc["ratio"]), float(disc["t_rim"])
    a = math.log(ratio)
    om = U / R
    F = 2 * math.pi * R * t_rim * sd
    return dict(R=R, sigma_d_Pa=sd, U=U, omega=om, rpm=om * 60 / (2 * math.pi), rho=2 * sd * a / U ** 2, a=a, ratio=ratio,
                t_rim=t_rim, t_hub=t_rim * ratio, F_blades_N=F, p_rim_MPa=F / (2 * math.pi * R * t_rim) / 1e6)


def profile(disc, n=N_PROF, scale_t=1.0):
    g = geometry(disc)
    rs = [g["R"] * k / (n - 1) for k in range(n)]
    return rs, [scale_t * g["t_hub"] * math.exp(-g["a"] * (r / g["R"]) ** 2) for r in rs]


def material(disc, rho):
    """материал как уровень 1: свойства IN-713C (materials.json), плотность диска уровня 1, ползучесть - кривая уровня 1 со
    сдвигом dT_cap (creep_l1, считает funnel_l2.creep_l1_nodes); блок lmp IN-713C оставлен - disk.py пишет по нему свой ресурс
    без сдвига (справка, life_in713c_h)"""
    base = json.load(open(MATERIALS, encoding="utf-8"))["in713c"]
    dT = float(disc["dT_cap"])
    alloy = disc.get("material") or "in713c"
    return dict(key=f"in713c_as_{alloy}", alloy=alloy, density=rho, nu=base["nu"], E_GPa=base["E_GPa"],
                alpha_mean_1e6=base["alpha_mean_1e6"], uts_MPa=base["uts_MPa"], ys_MPa=base["ys_MPa"], lmp=base["lmp"],
                name=f"{alloy} как на уровне 1: свойства IN-713C, плотность {rho:.1f}, ползучесть - кривая уровня 1 при T {-dT:+g} K",
                creep_l1=dict(dT_cap=dT, curve="strength_l1.rupture_hours: кривая IN-713C при T - dT_cap"))


def make_case(disc, drop, name, mesh=None, scale_t=1.0):
    g = geometry(disc)
    rs, t = profile(disc, scale_t=scale_t)
    Tr = float(disc["T_rim_C"])
    T = [Tr - float(drop) * (1 - (r / g["R"]) ** 2) for r in rs]
    return dict(name=name, material=material(disc, g["rho"]), rpm=g["rpm"], profile=dict(r=rs, t=t), profile_interp="pchip",
                blade_fill=0.0, T_C=dict(r=rs, T=T), burst_k=ST.K_BURST, rim=dict(p_MPa=g["p_rim_MPa"]), mesh=dict(mesh or MESH),
                design=dict(sigma_d_MPa=g["sigma_d_Pa"] / 1e6, F_blades_N=g["F_blades_N"], hub_drop_K=float(drop), T_rim_C=Tr,
                            T_hub_C=Tr - float(drop), scale_t=scale_t))


def fast(disc):
    """быстрая модель уровня 1 в точке проекта (σ_d, T обода): запас при 120 % записи и пересчёт; ресурс кривой уровня 1 -
    не меньше RUPTURE_H по построению (ровно RUPTURE_H, если диск выбран по длительной прочности)"""
    sd, T, dT = float(disc["sigma_d_MPa"]), float(disc["T_rim_C"]), float(disc["dT_cap"])
    life, ex = ST.rupture_hours(sd, T, dT)
    uts, _ = ST._uts("in713c", T)
    return dict(burst_margin_120=float(disc["burst_margin_120"]), burst_recalc=math.sqrt(ST.K_BURST * uts / sd) / ST.OVERSPEED,
                life_h=life, life_extrapolated=ex, governed_by=disc.get("governed_by"))


def _sig(x, k=7):
    if x is None or isinstance(x, (bool, str)):
        return x
    x = float(x)
    if not math.isfinite(x):
        return None
    return float(f"{x:.{k}g}")


def midplane_dev(mp, sd_MPa, R_mm, web=WEB_FRAC):
    """наибольшее отклонение σr и σθ средней плоскости от σ_d (доля σ_d): на полотне r <= web·R и по всему радиусу"""
    rows = [(x, max(abs(h - sd_MPa), abs(r - sd_MPa)) / sd_MPa) for x, h, r in zip(mp["r_mm"], mp["hoop_MPa"], mp["radial_MPa"])]
    w = max((q for q in rows if q[0] <= web * R_mm + 1e-9), key=lambda q: q[1])
    a = max(rows, key=lambda q: q[1])
    return dict(web=w[1], web_at_r_mm=w[0], all=a[1], all_at_r_mm=a[0])


def run_one(case, root=None):
    """один случай: disk.py (ccx) + ресурс кривой уровня 1 во всех узлах; рабочая папка удаляется"""
    wd = tempfile.mkdtemp(prefix=case["name"] + "_", dir=root)
    t0 = time.time()
    try:
        r = DK.run_case(case, workdir=wd, keep=True)
        cr = F2.creep_l1_nodes(case, wd, float(case["material"]["creep_l1"]["dT_cap"]))
    finally:
        shutil.rmtree(wd, ignore_errors=True)
    sd = float(case["rim"]["p_MPa"])
    b = r["burst"]["margin"]
    dev = midplane_dev(r["midplane"], sd, float(case["profile"]["r"][-1]) * 1e3)
    out = dict(burst_margin_120=None if b is None else b / ST.OVERSPEED, life_local_h=cr["local_min_h"], life_s1_h=cr["local_s1_min_h"],
               life_extrapolated=cr["local_extrapolated"], life_at=cr["local_at"], life_s1_at=cr["local_s1_at"],
               vm_max_MPa=r["vm_max_node_MPa"], vm_max_at=r["vm_max_at"], hoop_mean_MPa=r["section"]["hoop_mean_ip_MPa"],
               uts_mean_MPa=r["section"]["uts_mean_MPa"], life_in713c_h=(r.get("creep") or {}).get("local_min_h"),
               equilibrium_ok=r["quality"]["passed"], gate_equilibrium=r["quality"]["gate_equilibrium"],
               mid_dev_web=dev["web"], mid_dev_all=dev["all"], mid_dev_all_at_r_mm=dev["all_at_r_mm"], mesh=r["mesh"],
               flags=r["flags"], seconds=round(time.time() - t0, 2))
    return _round(out)


def _round(o):
    if isinstance(o, dict):
        return {k: _round(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_round(v) for v in o]
    if isinstance(o, float):
        return _sig(o)
    return o


def _job(args):
    key, case, root = args
    try:
        return key, run_one(case, root), None
    except Exception as e:                       # noqa: BLE001 - отказ ccx записывается и считается (не молча)
        return key, None, f"{type(e).__name__}: {e}"


def run_jobs(jobs, workers=1, root=None):
    """[(ключ, случай)] -> {ключ: итог}, {ключ: ошибка}; процессы (разбор disk.py - чистый Python), ccx - один поток на расчёт"""
    items = [(k, c, root) for k, c in jobs]
    if workers > 1 and len(items) > 1:
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor
        ctx = mp.get_context("fork") if "fork" in mp.get_all_start_methods() else None
        with ProcessPoolExecutor(workers, mp_context=ctx) as ex:
            got = list(ex.map(_job, items, chunksize=1))
    else:
        got = [_job(it) for it in items]
    return {k: r for k, r, e in got if r is not None}, {k: e for k, r, e in got if e is not None}


# =========================================================================== варианты и записи уровня 1
def flags_v36():
    """флаги уровня 1 (funnel_l1) против rules_v36 файла задач L1 v3.6 - пересчёт точки идёт тем же кодом и с теми же правилами"""
    import funnel_l1 as L1
    import funnel_space as FS
    rv = json.load(open(JOBS_L1, encoding="utf-8"))["rules_v36"]
    now = dict(DISC_V36=L1.DISC_V36, DISC_T_RIM_MAX=L1.DISC_T_RIM_MAX, BLADE2_V36=L1.BLADE2_V36, BLADE2_HARD=L1.BLADE2_HARD,
               T41_DISC_DROP=FS.T41_DISC_DROP, ENV_V36=L1.ENV_V36)
    bad = {k: (v, rv.get(k)) for k, v in now.items() if v != rv.get(k)}
    return dict(now=now, ok=not bad, mismatch=bad)


def feasible_after_d0ff():
    """допустимые после повторного слияния с правилом ресурса по итогу d0ff (l1_v36_fea_life_remerge.json): записи CSV"""
    recs = MG.load_csv_recs(CSV36)
    MG.apply_fea_results(recs, FEA36)
    return [r for r in recs if r["feasible"]]


def stored_strength():
    """j -> strength из funnel_l1_top50 (подробности есть только у 50 отобранных до повторного слияния)"""
    return {int(v["j"]): v["strength"] for v in json.load(open(TOP50, encoding="utf-8"))["selected"]}


_REPLAY = {}


def _replay_init():
    import funnel_l1 as L1
    import funnel_space as FS
    sel = json.load(open(SELECT_L0, encoding="utf-8"))
    L1._prep(int(sel["n"]), int(sel["seed"]), sel["kv"])
    _REPLAY.update(L1=L1, FS=FS, sel=sel, tgt=FS.target(sel["kv"]))


def _replay_one(row):
    """точка уровня 1 по строке CSV: концепция уровня 0 (idx, вариант корпуса) + оси оптимизации из CSV -> evaluate_point.
    Возврат: strength турбин (в округлении записи funnel_l1._clean), правила точки, частоты"""
    if not _REPLAY:
        _replay_init()
    L1, FS, sel, tgt = _REPLAY["L1"], _REPLAY["FS"], _REPLAY["sel"], _REPLAY["tgt"]
    t0 = time.time()
    c0 = FS.apply_case(FS.concept(int(row["idx"]), int(sel["n"]), sel["kv"], int(sel["seed"])), row["case_arch"])
    c = dict(c0)
    for name, lo, hi, kind in L1.var_spec(c0):
        c[name] = int(round(float(row[name]))) if kind == "int" else float(row[name])
    ev = L1.evaluate_point(c, tgt)
    if not ev["ok"]:
        return int(row["j"]), dict(ok=False, bad=[b["code"] for b in ev["bad"]], seconds=round(time.time() - t0, 2))
    stg = {k: L1._clean(ev["strength"].get(k)) if ev["strength"].get(k) else None for k in ("turb", "pt")}
    return int(row["j"]), dict(ok=True, strength=stg, bad=[b["code"] for b in ev["bad"]], n_rpm=float(ev["sol"]["n"]),
                               n_pkg=float(tgt["n_pkg"]), turb=c["turb"], rotors=int(c["rotors"]), seconds=round(time.time() - t0, 2))


def replay(rows, workers=1):
    if workers > 1 and len(rows) > 1:
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor
        _replay_init()                                    # кэши до fork
        ctx = mp.get_context("fork") if "fork" in mp.get_all_start_methods() else None
        with ProcessPoolExecutor(workers, mp_context=ctx) as ex:
            return dict(ex.map(_replay_one, rows, chunksize=1))
    return dict(_replay_one(r) for r in rows)


def disc_diff(a, b):
    """наибольшее относительное расхождение числовых полей двух записей диска (и поле, где оно)"""
    best = (0.0, None)
    for k, v in a.items():
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            if v != b.get(k):
                return (math.inf, k)
            continue
        w = b.get(k)
        d = abs(float(w) - float(v)) / max(abs(float(v)), 1e-12)
        if d > best[0]:
            best = (d, k)
    return best


# =========================================================================== проверка способа
def method_check(disc_by, workers=1, root=None):
    """равнопрочность при равномерной температуре: тонкий диск (толщина × THIN_SCALE - плоское напряжённое состояние, где
    равнопрочность точна) должен дать σr = σθ = σ_d на полотне в пределах METHOD_TOL на обеих сетках; σθ,ср = σ_d (равновесие
    полудиска); запас при 120 % = быстрой модели. Тот же диск настоящей толщины - справка: отклонение от σ_d - эффект толщины,
    которого быстрая модель не видит. disc_by: {подпись: запись диска}"""
    jobs = []
    for lab, disc in disc_by.items():
        for scale in (THIN_SCALE, 1.0):
            for mname, mesh in (("main", MESH), ("fine", MESH_FINE)):
                jobs.append(((lab, scale, mname), make_case(disc, 0.0, f"mc_{lab}_{'thin' if scale < 1 else 'real'}_{mname}", mesh, scale)))
    res, err = run_jobs(jobs, workers, root)
    if err:
        raise RuntimeError(f"проверка способа: ccx без результата {err}")
    rows = []
    for lab, disc in disc_by.items():
        sd = float(disc["sigma_d_MPa"])
        f = fast(disc)
        for scale in (THIN_SCALE, 1.0):
            for mname in ("main", "fine"):
                r = res[(lab, scale, mname)]
                rows.append(dict(disc=lab, thickness_scale=scale, mesh=r["mesh"], sigma_d_MPa=sd,
                                 t_hub_over_R=_sig(float(disc["t_hub"]) * scale / float(disc["R"]), 5),
                                 mid_dev_web=r["mid_dev_web"], mid_dev_all=r["mid_dev_all"], mid_dev_all_at_r_mm=r["mid_dev_all_at_r_mm"],
                                 hoop_mean_over_sigma_d=_sig(r["hoop_mean_MPa"] / sd), vm_max_over_sigma_d=_sig(r["vm_max_MPa"] / sd),
                                 vm_max_at=r["vm_max_at"], burst_margin_120=r["burst_margin_120"], burst_fast=f["burst_margin_120"],
                                 life_local_h=r["life_local_h"], life_fast_h=_sig(f["life_h"]), equilibrium_ok=r["equilibrium_ok"]))
    thin = [x for x in rows if x["thickness_scale"] < 1]
    ok = (all(x["mid_dev_web"] <= METHOD_TOL for x in thin)
          and all(abs(x["hoop_mean_over_sigma_d"] - 1) <= HOOP_TOL for x in rows)
          and all(abs(x["burst_margin_120"] / x["burst_fast"] - 1) <= BURST_ISO_TOL for x in rows)
          and all(x["equilibrium_ok"] for x in rows))
    return dict(passed=bool(ok), tol=dict(mid_dev_web=METHOD_TOL, hoop_mean=HOOP_TOL, burst_vs_fast=BURST_ISO_TOL),
                web=f"средняя плоскость, r <= {WEB_FRAC:g} R", thin_scale=THIN_SCALE,
                max_thin_dev_web=max(x["mid_dev_web"] for x in thin), max_thin_dev_all=max(x["mid_dev_all"] for x in thin),
                rows=rows,
                note=("тонкий диск - профиль уровня 1 с толщиной × THIN_SCALE: в нём равнопрочность Стодолы точна, и CalculiX её "
                      "повторил - построитель случая (профиль, ρ, ω, давление на ободе) верен. Диск настоящей толщины отклоняется от "
                      "σ_d тем сильнее, чем толще ступица относительно радиуса: это не ошибка построителя, а неучтённый быстрой моделью "
                      "эффект толщины (плоское напряжённое состояние не выполняется)"))


# =========================================================================== сводки
def flag_summary(discs):
    """пометки disk.py по всем случаям основного счёта: текст (числа заменены на N) -> число случаев; ключи - если пометка
    была не у всех случаев"""
    import re
    c, where, n = Counter(), defaultdict(list), 0
    for d in discs:
        for f in FIELDS:
            n += 1
            for fl in d["fields"][f].get("flags") or []:
                t = re.sub(r"\d+(?:[.,]\d+)?", "N", fl)
                c[t] += 1
                where[t].append(f"{d['key']}:{f}")
    return dict(n_cases=n, items=[dict(text=t, n=k, cases=None if k == n else where[t][:50]) for t, k in c.most_common()])


def slim_disc(d):
    """диск в итоговый JSON: поля случаев - только CASE_KEEP (+ перепад), запись уровня 1 - последней"""
    out = {k: v for k, v in d.items() if k not in ("disc", "fields")}
    out["fields"] = {f: {k: r[k] for k in CASE_KEEP if k in r} | dict(hub_drop_K=r["hub_drop_K"]) for f, r in d["fields"].items()}
    out["disc"] = d["disc"]
    return out


def _stats(xs):
    xs = sorted(x for x in xs if x is not None)
    if not xs:
        return None
    return dict(n=len(xs), min=_sig(xs[0], 5), median=_sig(float(np.median(xs)), 5), max=_sig(xs[-1], 5))


def disc_pass(res, life_min=LIFE_MIN_H, burst_min=BURST_MIN):
    """(запас проходит, ресурс проходит) - как merge_l1.apply_fea_results: None (бесконечный ресурс) проходит"""
    b = res.get("burst_margin_120")
    life = res.get("life_local_h")
    return (b is None or b >= burst_min), (life is None or life >= life_min)


def envelope(fields_res):
    """огибающая полосы теплового расчёта: наименьший запас и наименьший ресурс из lo, med, hi (и поле, которое их дало)"""
    out = {}
    for what in ("burst_margin_120", "life_local_h"):
        vals = [(fields_res[f].get(what), f) for f in BAND]
        fin = [(v if v is not None else math.inf, f) for v, f in vals]
        v, f = min(fin)
        out[what] = None if v == math.inf else v
        out[what.replace("_margin_120", "").replace("_local_h", "") + "_by"] = f
    return out


def summarize(discs, recs_by, field_list):
    """по каждому полю: диски, не прошедшие ресурс и запас (по видам), варианты с отказом (по архетипам), CalculiX против быстрой
    модели (ресурс, запас, пик Мизеса / σ_d)"""
    out = {}
    for f in field_list:
        rows = [(d, d["fields"][f] if f != "envelope" else d["envelope"]) for d in discs]
        fails = defaultdict(set)
        by_part = {p: Counter() for _, p in PARTS}
        for d, r in rows:
            okb, okl = disc_pass(r, burst_min=burst_min_of(f))
            if r.get("life_local_h") is not None and r["life_local_h"] < MIN_CURVE_X2 * LIFE_MIN_H:
                by_part[d["part"]]["fail_life_x2"] += 1
                fails["life_x2"].add(d["j"])
            by_part[d["part"]]["n"] += 1
            if not okl:
                by_part[d["part"]]["fail_life"] += 1
                fails["life"].add(d["j"])
            if not okb:
                by_part[d["part"]]["fail_burst"] += 1
                fails["burst"].add(d["j"])
        bad = fails["life"] | fails["burst"]
        lr = [r["life_local_h"] / d["fast"]["life_h"] if (r.get("life_local_h") is not None and d["fast"]["life_h"]) else None
              for d, r in rows]
        br = [r["burst_margin_120"] / d["fast"]["burst_margin_120"] for d, r in rows]
        s = dict(discs={p: dict(c) for p, c in by_part.items()},
                 variants_fail=len(bad), variants_fail_life=len(fails["life"]), variants_fail_burst=len(fails["burst"]),
                 burst_min=burst_min_of(f), variants_fail_life_x2=len(fails["life_x2"]),
                 fail_by_arch=dict(Counter(recs_by[j]["arch"] for j in bad).most_common()),
                 fail_j=sorted(bad),
                 life_h=_stats([r.get("life_local_h") for _, r in rows]),
                 life_over_fast=_stats(lr),
                 life_over_fast_by_part={p: _stats([x for (d, _), x in zip(rows, lr) if d["part"] == p]) for _, p in PARTS},
                 discs_life_below_fast=sum(1 for x in lr if x is not None and x < 1),
                 discs_burst_below_fast=sum(1 for x in br if x < 1 - ISO_BURST_TOL),
                 discs_life_extrapolated=sum(1 for d, r in rows if (d["fields"][r["life_by"]] if f == "envelope" else r)
                                             .get("life_extrapolated")),
                 burst_over_fast=_stats(br))
        if f != "envelope":
            s.update(vm_max_over_sigma_d=_stats([r["vm_max_MPa"] / d["sigma_d_MPa"] for d, r in rows]))
        out[f] = s
    return out


def thickness_table(discs, field="iso", edges=(0.0, 0.25, 0.5, 1.0, math.inf)):
    """пик Мизеса / σ_d и отказы по ресурсу при равномерной температуре по отношению толщины ступицы к радиусу t_ст/R"""
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        ds = [d for d in discs if lo <= d["t_hub_over_R"] < hi]
        rows.append(dict(t_hub_over_R=[lo, None if hi == math.inf else hi], n=len(ds),
                         vm_max_over_sigma_d=_stats([d["fields"][field]["vm_max_MPa"] / d["sigma_d_MPa"] for d in ds]),
                         fail_life=sum(1 for d in ds if not disc_pass(d["fields"][field])[1])))
    return rows


def results_doc(discs, field_key, d0ff):
    """итог в формате funnel_l1_fea_results.json: d0ff как есть + осевые диски (части aturb, apt) поля field_key"""
    items = list(d0ff["results"])
    for d in discs:
        r = d["fields"][field_key] if field_key != "envelope" else d["envelope"]
        items.append(dict(key=d["key"], result=dict(burst_margin_120=r["burst_margin_120"], life_local_h=r["life_local_h"],
                                                    field=field_key, source="fea_axial_l1.py")))
    return dict(method=("d0ff (merge_l1.fea_cases: колёса компрессора и радиальные колёса турбины, disk.py) + осевые диски турбины "
                        f"fea_axial_l1.py (части aturb, apt; поле температур {field_key})"), date=time.strftime("%Y-%m-%d"),
                input=dict(d0ff=rel(FEA36), d0ff_sha256=sha(FEA36)), n=len(items), results=items)


def remerge_counts(doc):
    c = doc["counts"]
    keep = ("feasible_before", "feasible_after", "rejected_now", "rejected_life", "rejected_burst", "prior_top50_rejected",
            "selected_after", "overlap", "archetypes_before", "archetypes_after", "niches_before", "niches_after", "mean_score_before",
            "mean_score_after", "positions_worse", "positions_better")
    return dict({k: c[k] for k in keep}, dropped=[r["j"] for r in doc["dropped"]], added=[r["j"] for r in doc["added"]],
                selected_j=[r["j"] for r in doc["selected_after"]])


def vs_life_remerge(counts, prev):
    """отбор после осевых дисков против отбора повторного слияния d0ff (l1_v36_fea_life_remerge.json selected_after)"""
    a, b = [int(x) for x in prev], counts["selected_j"]
    return dict(prev_file=rel(REMERGE36), prev_selected=len(a), overlap=len(set(a) & set(b)),
                dropped=[j for j in a if j not in set(b)], added=[j for j in b if j not in set(a)])


def remerge_tmp(discs, field_key, d0ff, tmp):
    """повторное слияние во временной папке; порог запаса - burst_min_of(поле) (у d0ff отказов по запасу нет ни при 1,0, ни при
    допуске: наименьший запас колёс d0ff записан в итоге - remerge.d0ff_burst_min)"""
    p = os.path.join(tmp, f"res_{field_key}.json")
    json.dump(results_doc(discs, field_key, d0ff), open(p, "w", encoding="utf-8"), ensure_ascii=False)
    return remerge_counts(MG.remerge_csv(CSV36, p, os.path.join(tmp, f"remerge_{field_key}.json"), burst_min=burst_min_of(field_key),
                                         ver=VER))


# =========================================================================== полный счёт
def build_discs(workers=1, log=print, limit=None):
    """варианты (183 допустимых после d0ff), записи дисков (из top50 или пересчётом точки), сверка пересчёта с записанными.
    limit - только первые limit вариантов (проба; итог с limit не пишется)"""
    t0 = time.time()
    recs = feasible_after_d0ff()[:limit]
    raw = {int(r["j"]): r for r in csv.DictReader(open(CSV36, encoding="utf-8"))}
    stored = stored_strength()
    rows = [raw[r["j"]] for r in recs]
    log(f"вариантов {len(recs)}; записи прочности в top50 - у {sum(1 for r in recs if r['j'] in stored)}; пересчёт точек всех {len(rows)}")
    rp = replay(rows, workers)
    t_replay = time.time() - t0
    cmp_rows, bad_rules = [], []
    for r in recs:
        j = r["j"]
        x = rp[j]
        if not x["ok"]:
            raise RuntimeError(f"j{j}: точка уровня 1 по CSV не строится ({x['bad']})")
        if set(x["bad"]) != set(filter(None, str(r.get("reject") or "").split("|"))) - {"fea_life", "fea_burst"}:
            bad_rules.append(dict(j=j, replay=sorted(x["bad"]), csv=r.get("reject") or ""))
        if j in stored:
            for kind, _ in PARTS:
                a = (stored[j].get(kind) or {}).get("disc")
                b = (x["strength"].get(kind) or {}).get("disc")
                if (a is None) != (b is None):
                    raise RuntimeError(f"j{j}: диск {kind} есть только в одной из записей (top50 / пересчёт)")
                if a is not None:
                    d, k = disc_diff(a, b)
                    cmp_rows.append(dict(j=j, kind=kind, max_rel=_sig(d, 4), field=k))
    discs = []
    for r in recs:
        j = r["j"]
        src = "top50" if j in stored else "replay"
        stg = stored[j] if j in stored else rp[j]["strength"]
        for kind, part in PARTS:
            disc = (stg.get(kind) or {}).get("disc")
            if not disc:
                continue
            g = geometry(disc)
            n_exp = rp[j]["n_rpm"] if kind == "turb" else rp[j]["n_pkg"]
            mk = ST.MK.MAT.get(disc.get("material"), {}).get("rho")
            discs.append(dict(key=f"j{j}:{part}", j=j, part=part, kind=kind, arch=r["arch"], source=src, disc=disc,
                              sigma_d_MPa=float(disc["sigma_d_MPa"]), t_hub_over_R=_sig(g["t_hub"] / g["R"], 5),
                              rho=_sig(g["rho"], 6), rho_make_model=mk, rpm=_sig(g["rpm"], 7), rpm_level1=_sig(n_exp, 7),
                              F_blades_N=_sig(g["F_blades_N"], 6), T_blade_C=(stg.get(kind) or {}).get("T_blade_C"),
                              fast={k: _sig(v) for k, v in fast(disc).items()}))
    return dict(recs=recs, discs=discs, replay_cmp=cmp_rows, replay_rule_diff=bad_rules, t_replay=t_replay,
                replay_seconds=_stats([x["seconds"] for x in rp.values()]))


def run_all(workers=3, log=print, write=True, root=None, limit=None):
    """полный счёт; limit - проба на первых вариантах (только без записи: write=False)"""
    if limit is not None and write:
        raise ValueError("проба (limit) не пишет итоги")
    t_all = time.time()
    fl = flags_v36()
    if not fl["ok"]:
        raise SystemExit(f"флаги уровня 1 не те, что у прогона L1 v3.6: {fl['mismatch']}")
    drops = hub_drops()
    B = build_discs(workers, log, limit)
    recs_by = {r["j"]: r for r in B["recs"]}
    discs = B["discs"]
    # --- проверка способа: первый вариант отбора после повторного слияния d0ff (диски турбины и СТ)
    rm36 = json.load(open(REMERGE36, encoding="utf-8"))
    j1 = rm36["selected_after"][0]["j"]
    st1 = stored_strength()[j1]
    mc_discs = {f"j{j1}:{p}": st1[k]["disc"] for k, p in PARTS if (st1.get(k) or {}).get("disc")}
    t0 = time.time()
    mc = method_check(mc_discs, workers, root)
    mc["seconds"] = round(time.time() - t0, 1)
    log(f"проверка способа: {'пройдена' if mc['passed'] else 'НЕ ПРОЙДЕНА'}; тонкий диск - отклонение на полотне до "
        f"{mc['max_thin_dev_web']:.2e}")
    if not mc["passed"]:
        raise SystemExit("проверка способа не пройдена - счёт вариантов не начинается (разбор: method_check)")
    # --- основной счёт
    jobs = []
    for d in discs:
        for f in FIELDS:
            drop = field_drop(f, d["kind"], drops)
            jobs.append(((d["key"], f), make_case(d["disc"], drop, f"{d['key'].replace(':', '_')}_{f}")))
    log(f"дисков {len(discs)}, полей {len(FIELDS)}: случаев ccx {len(jobs)} на {workers} процессах")
    t0 = time.time()
    res, err = run_jobs(jobs, workers, root)
    t_ccx = time.time() - t0
    if err:
        raise SystemExit(f"ccx без результата у {len(err)} случаев: {list(err.items())[:3]}")
    for d in discs:
        d["fields"] = {f: res[(d["key"], f)] for f in FIELDS}
        for f in FIELDS:
            d["fields"][f]["hub_drop_K"] = _sig(field_drop(f, d["kind"], drops), 7)
        d["envelope"] = envelope(d["fields"])
    # --- вторая сетка: диски с ресурсом вердикта в FINE_BAND × LIFE_MIN_H - поле, давшее наименьший ресурс огибающей
    fine_jobs = []
    for d in discs:
        lv = d["envelope"]["life_local_h"]
        if lv is not None and FINE_BAND[0] * LIFE_MIN_H <= lv <= FINE_BAND[1] * LIFE_MIN_H:
            f = d["envelope"]["life_by"]
            fine_jobs.append((d["key"], make_case(d["disc"], field_drop(f, d["kind"], drops), f"{d['key'].replace(':', '_')}_fine",
                                                   MESH_FINE)))
    t0 = time.time()
    fres, ferr = run_jobs(fine_jobs, workers, root)
    t_fine = time.time() - t0
    if ferr:
        raise SystemExit(f"вторая сетка: ccx без результата {ferr}")
    conv = []
    for d in discs:
        if d["key"] in fres:
            a, b = d["fields"][d["envelope"]["life_by"]], fres[d["key"]]
            conv.append(dict(key=d["key"], field=d["envelope"]["life_by"], life_main_h=a["life_local_h"], life_fine_h=b["life_local_h"],
                             life_rel=_sig(b["life_local_h"] / a["life_local_h"] - 1, 4) if a["life_local_h"] and b["life_local_h"] else None,
                             vm_rel=_sig(b["vm_max_MPa"] / a["vm_max_MPa"] - 1, 4),
                             verdict_same=disc_pass(a) == disc_pass(b)))
    # --- сводки
    summ = summarize(discs, recs_by, list(FIELDS) + ["envelope"])
    d0ff = json.load(open(FEA36, encoding="utf-8"))
    tmp = tempfile.mkdtemp(prefix="fea_axial_remerge_")
    try:
        sens = {f: remerge_tmp(discs, f, d0ff, tmp) for f in SENS + (MAIN,)}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    timings = dict(workers=workers, replay_s=round(B["t_replay"], 1), replay_per_variant_s=B["replay_seconds"],
                   method_check_s=mc["seconds"], ccx_s=round(t_ccx, 1), ccx_cases=len(jobs),
                   ccx_case_s=_stats([r["seconds"] for r in res.values()]), fine_s=round(t_fine, 1), fine_cases=len(fine_jobs),
                   total_s=None)
    doc = dict(
        title=f"Уровень 1 {VER} KV-3: осевые диски турбины газогенератора и силовой турбины в CalculiX (disk.py, локально)",
        date=time.strftime("%Y-%m-%d"), status="оценка",
        method=dict(
            text=("равнопрочный диск уровня 1 (strength_l1.disc_axial, запись strength.<turb|pt>.disc) - осесимметричная модель "
                  "disk.py (CAX8, ccx): профиль t(r) = t_ст·exp(-a·(r/R)²), a = ln(t_ст/t_об) = ρω²R²/(2σ_d), от оси (сплошной, как "
                  f"уровень 1) до R, {N_PROF} точек, pchip; ω = U_обода/R; ρ = 2σ_d·a/U²; на торце обода - растягивающее давление p = "
                  "F/(2πR·t_об) = σ_d от тяги лопаток F = 2πR·t_об·σ_d; материал - свойства IN-713C (E, ν, α, σв без сдвига, как "
                  "strength_l1._uts), плотность диска уровня 1, ресурс - кривая уровня 1 strength_l1.rupture_hours при T - dT_cap во "
                  "всех узлах (funnel_l2.creep_l1_nodes), по Мизесу (life_local_h, правило) и по наибольшему главному (life_s1_h, "
                  "справка); поле температур T(r) = T_обода - Δ·(1 - (r/R)²)"),
            mesh=MESH, mesh_fine=MESH_FINE, n_profile=N_PROF, fields={f: FIELD_TEXT[f] for f in FIELDS + (MAIN,)}, main=MAIN,
            iso_burst_tol=ISO_BURST_TOL, min_curve_x2=MIN_CURVE_X2,
            hub_drop_K=dict(band=drops, l2=float(F2.T_HUB_DROP), source=rel(THERMAL), column=THERMAL_COL,
                            note=("перепад «обод - ступица» средней плоскости теплового расчёта disc_thermal.py v1.1 (прогон AWS "
                                  "20261204T023938Z-a5a5) по дискам L2 v3.1 (отбор L1 v3) - не по дискам L1 v3.6: оценка")),
            rule=dict(life_min_h=LIFE_MIN_H, burst_min_120=BURST_MIN, life_basis="merge_l1.FEA_LIFE_MIN_H = strength_l1.RUPTURE_H",
                      verdict=("огибающая полосы lo, med, hi (как вердикт дисков L2 v3.2, решение d9); ресурс - типовая кривая уровня 1 "
                               "без «минимальной ×2» (её отказы - справка variants_fail_life_x2)"),
                      parts={k: p for k, p in PARTS}),
            ccx=DK.ccx_version(),
            in713c_reference=("life_in713c_h - ресурс disk.py по блоку lmp IN-713C без сдвига dT_cap (кривая disk.py: касательное "
                              "продолжение вне данных): справка, сколько даёт сдвиг уровня 1; правило - по life_local_h")),
        method_check=mc,
        variants=dict(n=len(B["recs"]), source=("допустимые после повторного слияния d0ff (merge_l1.apply_fea_results с правилом "
                                                  "ресурса; l1_v36_fea_life_remerge.json counts.feasible_after)"),
                      expected=rm36["counts"]["feasible_after"], turb=dict(Counter(r["turb"] for r in B["recs"])),
                      with_pt=len({d["j"] for d in discs if d["part"] == "apt"}), discs=len(discs),
                      from_top50=len({d["j"] for d in discs if d["source"] == "top50"}),
                      replayed=len({d["j"] for d in discs if d["source"] == "replay"}),
                      dropped=[], dropped_note="ничего не отброшено: посчитаны все допустимые варианты и все их осевые диски"),
        replay=dict(method=("funnel_l1.evaluate_point по строке CSV: концепция уровня 0 (funnel_space.concept(idx), вариант корпуса) + "
                            "оси оптимизации из CSV (6 знаков) - флаги уровня 1 сверены с jobs_l1_v36.json rules_v36"),
                    flags=fl["now"], compared_with_top50=len(B["replay_cmp"]),
                    max_rel_diff=max((x["max_rel"] for x in B["replay_cmp"]), default=None),
                    worst=max(B["replay_cmp"], key=lambda x: x["max_rel"]) if B["replay_cmp"] else None,
                    rule_diff=B["replay_rule_diff"],
                    rule_diff_note=("правила пересчитанной точки, отличные от CSV: точка оптимизатора лежит на границе правила, а оси "
                                    "в CSV округлены до 6 знаков; на диски это не влияет (сверка выше), допустимость - по CSV")),
        summary=summ,
        thickness_iso=thickness_table(discs, "iso"),
        mesh_convergence=dict(rule=f"вторая сетка {MESH_FINE} у дисков с ресурсом вердикта в {FINE_BAND} × {LIFE_MIN_H:.0f} ч",
                              n=len(conv), max_abs_life_rel=_sig(max((abs(c["life_rel"]) for c in conv if c["life_rel"] is not None),
                                                                     default=None), 4),
                              max_abs_vm_rel=_sig(max((abs(c["vm_rel"]) for c in conv), default=None), 4),
                              verdict_flips=sum(1 for c in conv if not c["verdict_same"]), rows=conv),
        remerge=dict(main=sens[MAIN], sensitivity={k: v for k, v in sens.items() if k != MAIN}, field_main=MAIN,
                     vs_life_remerge={k: vs_life_remerge(v, [x["j"] for x in rm36["selected_after"]]) for k, v in sens.items()},
                     baseline_note=("feasible_before, dropped, added, overlap, positions_* - относительно исходного отбора CSV (div_rank, "
                                    "как у merge_l1.remerge_csv); vs_life_remerge - относительно отбора после повторного слияния d0ff"),
                     burst_min={f: burst_min_of(f) for f in SENS + (MAIN,)},
                     d0ff_burst_min=_sig(min(it["result"]["burst_margin_120"] for it in d0ff["results"]
                                             if (it.get("result") or {}).get("burst_margin_120") is not None)),
                     note=("повторное слияние merge_l1.remerge_csv по CSV L1 v3.6 и итогу d0ff + осевые диски: main - поле вердикта "
                           f"({MAIN}, файл l1_v36_fea_axial_remerge.json), остальные - чувствительность (во временных файлах)")),
        caveats=[
            "профиль - условный равнопрочный диск уровня 1 (сплошной, без отверстия, бобышек, пазов замков и ступицы под вал); "
            "лопатки и замки учтены только тягой на торце обода",
            "температура центра диска в записи уровня 1 отсутствует - перепад по квадрату радиуса принят по тепловому расчёту "
            "дисков L2 v3.1 (другие варианты): допущение, нужен тепловой расчёт этих дисков",
            "один диск на турбину - самый горячий (1-я ступень), как уровень 1",
            "свойства IN-713C вместо IN718 (E, α, σв); кривая длительной прочности - уровня 1 (IN-713C со сдвигом dT_cap) - оценка",
            "ресурс - по упругому пику без перераспределения ползучестью (консервативно); термические напряжения под ползучестью "
            "релаксируют",
            "критерий запаса по разрушающей частоте - средние окружные напряжения (k = 1, верхняя оценка)"],
        flags=flag_summary(discs),
        discs=[slim_disc(d) for d in discs],
        inputs=[dict(file=rel(p), sha256=sha(p)) for p in (
            CSV36, TOP50, FEA36, REMERGE36, SELECT_L0, JOBS_L1, THERMAL, MATERIALS, os.path.join(FEA, "disk.py"),
            os.path.join(HERE, "strength_l1.py"), os.path.join(HERE, "funnel_l2.py"), os.path.join(HERE, "merge_l1.py"),
            os.path.join(HERE, "funnel_l1.py"), os.path.join(HERE, "funnel_space.py"), os.path.join(HERE, "make_model.py"),
            os.path.abspath(__file__))],
        timings=timings,
        note="все числа - оценка уровня 1 и CalculiX disk.py (осесимметричный диск, условный профиль); AWS не вызывался")
    if write:
        json.dump(results_doc(discs, MAIN, d0ff), open(OUT_RESULTS, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        rmd = MG.remerge_csv(CSV36, OUT_RESULTS, OUT_REMERGE, ver=VER)
        if remerge_counts(rmd) != sens[MAIN]:
            raise SystemExit("повторное слияние по записанному итогу не совпало со счётом во временной папке")
        doc["outputs"] = dict(results=dict(file=rel(OUT_RESULTS), sha256=sha(OUT_RESULTS)),
                              remerge=dict(file=rel(OUT_REMERGE), sha256=sha(OUT_REMERGE)))
    timings["total_s"] = round(time.time() - t_all, 1)
    if write:
        with open(OUT, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
            fh.write("\n")
    return doc


# =========================================================================== повтор
def verify(n=2, path=OUT, fields=("iso", "med"), keys=None, rel_tol=1e-5):
    """повтор ccx для n дисков итога (по умолчанию - первые n по ключу) и сверка запаса, ресурса и пика с записанными"""
    doc = json.load(open(path, encoding="utf-8"))
    drops = doc["method"]["hub_drop_K"]["band"]
    discs = [d for d in doc["discs"] if keys is None or d["key"] in keys][: (None if keys else n)]
    out = []
    for d in discs:
        for f in fields:
            c = make_case(d["disc"], field_drop(f, d["kind"], drops), f"verify_{d['key'].replace(':', '_')}_{f}")
            r = run_one(c)
            w = d["fields"][f]
            diffs = {}
            for k in ("burst_margin_120", "life_local_h", "life_s1_h", "vm_max_MPa"):
                a, b = w.get(k), r.get(k)
                diffs[k] = 0.0 if (a is None and b is None) else (math.inf if (a is None or b is None) else abs(b - a) / max(abs(a), 1e-12))
            out.append(dict(key=d["key"], field=f, max_rel=max(diffs.values()), diffs=diffs, ok=max(diffs.values()) <= rel_tol))
    return out


def plan():
    recs = feasible_after_d0ff()
    stored = stored_strength()
    n_pt = sum(1 for r in recs if int(r["rotors"]) == 2)
    print(f"вариантов (допустимые после d0ff): {len(recs)}; осевая турбина у {sum(1 for r in recs if r['turb'] == 'О')}; "
          f"двухвальных (диск СТ) {n_pt}; записи прочности в top50 - у {sum(1 for r in recs if r['j'] in stored)}, остальные - "
          "пересчёт точки уровня 1 по CSV")
    print(f"поля температур {FIELDS} (вердикт {MAIN}); сетка {MESH}, вторая {MESH_FINE} у дисков с ресурсом в {FINE_BAND} × "
          f"{LIFE_MIN_H:.0f} ч; случаев ccx около {(len(recs) + n_pt) * len(FIELDS)}")
    print("счёт - локально (ccx), AWS не нужен; запуск: python3 fea_axial_l1.py run --workers 3")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd")
    sub.add_parser("plan", help="что будет посчитано (по умолчанию)")
    m = sub.add_parser("method-check", help="проверка способа на дисках первого варианта отбора")
    m.add_argument("--workers", type=int, default=1)
    r = sub.add_parser("run", help="полный счёт и запись итогов")
    r.add_argument("--workers", type=int, default=3)
    v = sub.add_parser("verify", help="повтор ccx для n дисков итога")
    v.add_argument("--n", type=int, default=2)
    a = ap.parse_args(argv)
    if a.cmd in (None, "plan"):
        return plan()
    if a.cmd == "method-check":
        st = stored_strength()
        j1 = json.load(open(REMERGE36, encoding="utf-8"))["selected_after"][0]["j"]
        mc = method_check({f"j{j1}:{p}": st[j1][k]["disc"] for k, p in PARTS if (st[j1].get(k) or {}).get("disc")}, a.workers)
        print(json.dumps({k: v for k, v in mc.items() if k != "rows"}, ensure_ascii=False, indent=1))
        for x in mc["rows"]:
            print(x["disc"], x["thickness_scale"], x["mesh"], f"полотно {x['mid_dev_web']:.2e}", f"пик/σ_d {x['vm_max_over_sigma_d']:.4f}")
        return 0 if mc["passed"] else 2
    if a.cmd == "run":
        if a.workers > 3:
            print("предупреждение: на общей машине - не больше 3 процессов ccx", file=sys.stderr)
        doc = run_all(a.workers)
        s = doc["summary"][MAIN]
        print(f"готово за {doc['timings']['total_s']} с: дисков {len(doc['discs'])}, вариантов с отказом (поле {MAIN}) {s['variants_fail']}; "
              f"повторное слияние: отсеяно {doc['remerge']['main']['rejected_now']}, отобрано {doc['remerge']['main']['selected_after']}")
        return 0
    if a.cmd == "verify":
        out = verify(a.n)
        for x in out:
            print(x["key"], x["field"], f"{x['max_rel']:.2e}", "ok" if x["ok"] else "РАСХОЖДЕНИЕ")
        return 0 if all(x["ok"] for x in out) else 2
    return 1


if __name__ == "__main__":
    sys.exit(main())
