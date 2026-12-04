"""Блок 4. Турбина газогенератора и силовая турбина: архитектуры воронки (осевая О / радиальная Р, число ступеней),
классы охлаждения U / N / K / P / C и материалы.

Модели воронки: КПД - funnel_space.quick_perf (осевая - eta_axial по нагрузке ψ и потеря с выходной скоростью; радиальная -
по U/C0 и быстроходности, funnel_l0.corrections), пределы - make_model (t41_limit, u_limit_turb, COOL_AIR, NGV_T41),
размеры и правила - funnel_space.derive / check. Число ступеней «auto» - наименьшее, при котором нагрузка в хорошем окне
(concept.PSI_AUTO, NU_AUTO; оценка по frame3). Охлаждение повторной ступени (подогрев) - тем же классом (оценка).
"""
import math

from . import _track as T
from .concept import NU_AUTO, PSI_AUTO

COOL = {
    "U": "без охлаждения (литые неохлаждаемые лопатки; точка KV-3)",
    "N": "охлаждаемый сопловой аппарат, рабочие лопатки без охлаждения",
    "K": "охлаждаемые сопловой аппарат и рабочие лопатки (монокристалл - до 1200 °C); 1-я ступень (gtu_family), K2 - две ступени",
    "P": "печатные каналы охлаждения у стенки (сопловой аппарат; колесо - если напечатано)",
    "C": "керамика (Si3N4 колесо, CMC статор) без охлаждения",
}


# =========================================================================== v2 (03.12.2026): ресурс горячей части и класс K2
# Решение владельца 03.12.2026 (README трека, «Решения 03.12.2026», п. 4): ресурс горячей части не ниже 25 000 ч - ограничение
# включено. План рычагов упрощения, model_fixes п. 5: ресурс - по каждой ступени, с явным числом охлаждаемых ступеней (класс K -
# сопловой аппарат и рабочая лопатка только 1-й ступени, gtu_family.py; K2 - двух, evo/blades/turb_v2 N_COOLED); раньше
# funnel_l1.creep_bl брал напряжение ступени с наибольшим AN², а температуру - 1-й (охлаждаемой) ступени, а в переборе процесса
# ресурса не было вовсе.
LIFE_MIN = 25000.0       # ч - решение владельца 03.12.2026 «ресурс горячей части не ниже 25 000 ч» (= strength_l1.RUPTURE_H)
V2_LIFE = True           # правила life_hot и ngv_T (False - как до v2: ресурс не проверяется)
K2_AIR = 0.11            # доля воздуха на вторую охлаждаемую ступень (СА + лопатка) класса K2, в обход работы (как воздух ротора):
#                          как первая ступень класса K (gtu_family 5,5 % + 5,5 %) = наибольший расход ряда трека
#                          evo/blades/turb_v2.X_ROW_MAX 0,055 на ряд × 2 ряда - верхняя граница (вторая ступень холоднее, её
#                          воздух частично работает в ступени 2 - здесь не учтено, оценка)


# v2, ревью 04.12.2026 (README process, раздел v2, «Ревью: ступени турбины по цепочке»): ресурс, M2 и AN² по ступеням считались
# от T41 на всю работу турбины быстрого цикла воронки - межтурбинная камера одновального подогрева не видна (металл ступеней за
# подогревом холоднее на 79-188 K), воздух охлаждения ротора 1-й ступени подмешивался только за всей турбиной (газ перед 2-й
# ступенью класса K горячее на 11-41 K), вход ступеней ГГ - быстрого цикла, а не цепочки (работа до +3 %, у свободной СТ до +17 %).
V2_STAGES_CHAIN = True   # ступени ГГ и СТ - по сечениям цепочки (chain.run sections): свой вход, работа и число ступеней до и после подогрева
V2_DILUTE = True         # воздух охлаждения ротора k (и соплового аппарата k+1 у K2) выходит в проточную часть перед ступенью k+1
X_MIX_FRAC = 1.0         # доля этого воздуха, смешиваемая перед следующей ступенью (оценка: воздух лопаток выходит через кромку и
#                          торец пера, воздух полости диска - у втулки за сопловым аппаратом; радиальная неравномерность
#                          температуры газа RTDF - обратный по знаку член - не моделируется)
V2_RADIAL_WHEELS = True  # ресурс каждого колеса радиальной турбины ГГ (прежде - только 1-го)
V2_LIFE_NODATA = True    # колесо без кривой длительной прочности (Si3N4): ресурс не проверен - жёсткий отказ life_hot_nodata


def n_cooled(C, nt=None):
    """охлаждаемых ступеней турбины газогенератора (сопловой аппарат + рабочая лопатка): 0, если ротор не охлаждается;
    класс K - ген ncool (1 или 2, не больше числа ступеней); P с печатным колесом - 1"""
    MK = T.MK()
    t = C["turbine"]
    if not MK.rotor_cooled(t["cool"], t["make"]):
        return 0
    n = int(t.get("n_cool") or 1) if t["cool"] == "K" else 1
    nt = nt or t.get("nt_used") or (t["nt"] if t["nt"] != "auto" else None)
    return min(n, int(nt)) if nt else n


def n_ngv_cooled(C, nt=None):
    """охлаждаемых сопловых аппаратов: U, C - 0; N, P - 1-й ступени; K - как рабочих лопаток (1 или 2)"""
    cool = C["turbine"]["cool"]
    if cool in ("U", "C"):
        return 0
    return max(1, n_cooled(C, nt)) if cool == "K" else 1


def cool_fracs(C):
    """доли воздуха охлаждения (сопловой аппарат, ротор) основной и повторной ступени - make_model.COOL_AIR; класс K2 -
    плюс K2_AIR к воздуху ротора (v2)"""
    MK = T.MK()
    t = C["turbine"]
    xn, xr = MK.COOL_AIR[t["cool"]]
    if not MK.rotor_cooled(t["cool"], t["make"]):
        xr = 0.0
    elif t["cool"] == "K" and n_cooled(C) >= 2:
        xr += K2_AIR
    xn2 = xr2 = 0.0
    if C["hx"]["reheat"] and t["cool"] != "U":
        xn2, xr2 = xn, xr
    return xn, xr, xn2, xr2


def t41_limit(C):
    t = C["turbine"]
    return T.MK().t41_limit(t["type"], t["cool"], t["mat"], t["make"], t.get("hot_mat"))     # v2.1: класс U - предел сплава СА


def static_rules(C):
    t = C["turbine"]
    FS = T.FS()
    R = []
    if t["mat"] not in FS.MAT_TW.get(t["make"], []):
        R.append(dict(code="turb_mat_make", hard=True, ok=False,
                      text=f"сплав {t['mat']} не изготавливается способом «{t['make']}» (funnel_space.MAT_TW)"))
    if t["cool"] == "C" and not (t["type"] == "Р" and t["mat"] == "Si3N4" and t["make"] == "керамика"):
        R.append(dict(code="cool_C", hard=True, ok=False,
                      text="класс C - керамическое радиальное колесо Si3N4 (CGT302; осевых керамических колёс в треке нет, "
                           "make_model.CERAMIC: только turb_radial)"))
    if t["cool"] != "C" and t["make"] == "керамика":
        R.append(dict(code="ceramic_class", hard=True, ok=False, text="керамическое колесо - только класс C"))
    if t["cool"] == "P" and t["hot_make"] != "печать":
        R.append(dict(code="cool_P_print", hard=True, ok=False,
                      text="класс P - печатные каналы в сопловом аппарате: горячая часть печатная (make_model.COOL_AIR_BASIS)"))
    if t["mat"] == "SC" and t["type"] != "О":
        R.append(dict(code="sc_axial", hard=True, ok=False, text="монокристаллические лопатки - осевая турбина (make_model.MAT['SC'])"))
    if t["hot_mat"] not in FS.MAT_HOT.get(t["hot_make"], []) + T.MK().MAT_NGV_V21.get(t["hot_make"], []):     # v2.1: ген nmat
        R.append(dict(code="hot_mat_make", hard=True, ok=False,
                      text=f"сплав горячей части {t['hot_mat']} не изготавливается способом «{t['hot_make']}» (funnel_space.MAT_HOT)"))
    tl, tb = t41_limit(C)
    R.append(dict(code="T41_class", hard=True, ok=t["t41"] <= tl + 1e-6, val=t["t41"], lim=tl,
                  text=f"T41 по классу охлаждения {t['cool']} и сплаву {t['mat']}: {tb}"))
    if C["hx"]["reheat"]:
        R.append(dict(code="T41_reheat", hard=True, ok=C["hx"]["t_rh"] <= tl + 1e-6, val=C["hx"]["t_rh"], lim=tl,
                      text="газ после межтурбинной камеры - тот же предел класса охлаждения (оценка)"))
        if C["rotors"] == 1 and t["nt"] != "auto" and int(t["nt"]) < 2:
            R.append(dict(code="reheat_stages", hard=True, ok=False,
                          text="подогрев на одном валу делит расширение: нужны не меньше двух ступеней турбины"))
    return R


def nt_auto(C, w_turb, U_max, dhs_fn=None):
    """число ступеней турбины газогенератора «auto»: осевая - наименьшее с ψ = w/(nt·U²) <= PSI_AUTO при пределе U;
    радиальная - наименьшее с U/C0 >= NU_AUTO (C0 по перепаду ступени)"""
    t = C["turbine"]
    if t["nt"] != "auto":
        return int(t["nt"])
    lo = 2 if (C["hx"]["reheat"] and C["rotors"] == 1) else 1
    if t["type"] == "О":
        return max(lo, min(3, math.ceil(w_turb / (PSI_AUTO * U_max ** 2) - 1e-9)))
    for nt in range(lo, 3):
        dhs = dhs_fn(nt) if dhs_fn else w_turb / nt / 0.86
        if U_max / math.sqrt(2 * max(dhs, 1.0)) >= NU_AUTO:
            return nt
    return 2


def npt_auto(C, w_pt, U_pt):
    t = C["turbine"]
    if C["rotors"] != 2:
        return 0
    if t["npt"] != "auto":
        return int(t["npt"])
    return max(1, min(3, math.ceil(w_pt / (PSI_AUTO * U_pt ** 2) - 1e-9)))


def _row_air(C, nc):
    """воздух охлаждения, выходящий в проточную часть за ротором ступени k = 1..nc (доли от 1 кг/с воздуха): ротор 1-й
    ступени - make_model.COOL_AIR[класс][1]; у K2 - ещё K2_AIR пополам: сопловой аппарат 2-й ступени (перед её ротором -
    т. е. за ротором 1-й) и ротор 2-й ступени. Сумма = воздух ротора цепочки (cool_fracs)"""
    MK = T.MK()
    t = C["turbine"]
    if nc <= 0:
        return []
    x1 = MK.COOL_AIR[t["cool"]][1]
    if nc >= 2:
        return [x1 + K2_AIR / 2, K2_AIR / 2]
    return [x1]


def _add_purge(E, mix, purge, T_p, m_sec, nst):
    """v2.2: к воздуху за ротором ступени k (mix: пары (доля от газа входа сечения, T)) - продувка полости диска k (purge: доли от
    1 кг/с воздуха, T_p): одна пара на ступень, температура смеси - по энтальпии воздуха"""
    out = []
    for k in range(nst):
        x_c, T_c = mix[k] if (mix and k < len(mix)) else (0.0, None)
        x_p = purge[k] / m_sec if k < len(purge) else 0.0
        if x_p <= 0.0:
            out.append((x_c, T_c))
        elif x_c <= 0.0:
            out.append((x_p, T_p))
        else:
            out.append((x_c + x_p, E.T_h((x_c * E.h(T_c, 0.0) + x_p * E.h(T_p, 0.0)) / (x_c + x_p), 0.0)))
    return out


def _section_axial(FS, sec, nst, U, phi, eta_p, p_exit, air, T2c, G_core, n, purge=None, T_p=None):
    mix = None
    if V2_DILUTE and air:
        mix = [(X_MIX_FRAC * x / sec["m"], T2c) for x in air]
    if purge:                                     # v2.2: продувка полостей дисков (chain.run purge) - за ротором своей ступени
        mix = _add_purge(FS._E(), mix, purge, T_p, sec["m"], nst)
    return FS.axial_stages(sec["T_in"], sec["p_in"], sec["b"], sec["w"], nst, U, phi, eta_p, p_exit,
                           m=sec["m"] * G_core if n else None, n=n, mix=mix)


def chain_stages(C, fc, perf, g, ch, G):
    """ступени осевой турбины ГГ и СТ по сечениям цепочки блоков (v2, ревью 04.12.2026) - для M2, AN² и ресурса.
    Одновальная без подогрева - сечение «турбина» (T41, p4, работа и расход цепочки); одновальная с подогревом - «до подогрева»
    и «после подогрева» со своими входом и работой, ступени делятся по доле работы (не меньше одной на сечение); свободная СТ -
    «турбина газогенератора» и «силовая турбина» (вход СТ - после смешения воздуха ротора и межтурбинной камеры). Воздух
    охлаждения ротора охлаждаемых ступеней - к газу перед следующей ступенью (V2_DILUTE). У каждой ступени: section, cooled
    (охлаждаемая рабочая лопатка), ngv_cooled, first (первая ступень сечения - её газ ограничен T41_class / T41_reheat).
    Возврат dict(gg, pt, sections) в формате funnel_space.turb_stages; радиальная ГГ - gg None, колёса - в gg_radial"""
    FS = T.FS()
    secs = ch["sections"]
    T2c, p_exit = ch["T2"], ch["p_exit"]
    nt = int(fc["nt"])
    nc, nn = n_cooled(C, nt), n_ngv_cooled(C, nt)
    xn, xr, xn2, xr2 = cool_fracs(C)
    n = g["n"] if g else None
    G_core = G / fc["cores"]
    out = dict(gg=None, pt=None, gg_radial=None, sections=[], chain=True)
    pg = ch.get("purge")                          # v2.2: продувка дисков - только если её считала цепочка (blocks/rotor.py)
    if pg and pg.get("lost"):                     # ревью 04.12.2026: воздух потерян - за последней турбиной, по ступеням не подмешивается
        pg = None
    p_gg = list(pg["gg"]) if pg else []
    p_pt = list(pg["pt"]) if pg else []
    single = C["rotors"] == 1
    gg_secs = secs if single else secs[:1]
    if single and len(gg_secs) == 2:
        W = [s["m"] * s["w"] for s in gg_secs]
        n1 = max(1, min(nt - 1, int(round(nt * W[0] / sum(W))))) if nt >= 2 else 1
        split = [n1, max(1, nt - n1)]
    else:
        split = [nt]
    cool_sec = [(nc, nn)] + [((nc if xr2 > 0 else 0), (nn if xn2 > 0 else 0))]
    if fc["turb"] == "О":
        st = []
        k0 = 0
        for j, (sec, ns) in enumerate(zip(gg_secs, split)):
            ncj, nnj = cool_sec[min(j, 1)]
            rows = _section_axial(FS, sec, ns, perf["Ut"], fc["phit"], perf["eta_gg"], sec["p_out"], _row_air(C, ncj), T2c, G_core, n,
                                  purge=p_gg[k0:k0 + ns], T_p=pg["T_gg"] if pg else None)
            k0 += ns
            for q in rows:
                q.update(section=sec["name"], stage_in_section=q["stage"], cooled=q["stage"] <= ncj, ngv_cooled=q["stage"] <= max(nnj, 0),
                         first=q["stage"] == 1)
            st += rows
        for k, q in enumerate(st):
            q["stage"] = k + 1
        out["gg"] = st
    else:
        wh = []
        k0 = 0
        for j, (sec, ns) in enumerate(zip(gg_secs, split)):
            ncj, _ = cool_sec[min(j, 1)]
            air = _row_air(C, ncj) if V2_DILUTE else []
            E = FS._E()
            T01, bk, mu = sec["T_in"], sec["b"], 1.0
            for k in range(ns):
                wh.append(dict(section=sec["name"], stage_in_section=k + 1, T01=T01, b=bk, cooled=k + 1 <= ncj, first=k == 0))
                T03 = E.T_h(E.h(T01, bk) - sec["w"] / ns / mu, bk)
                if k < len(air) and air[k] > 0:
                    x = X_MIX_FRAC * air[k] / sec["m"]
                    H = mu * E.h(T03, bk) + x * E.h(T2c, 0.0)
                    bk = mu * bk / (mu + x)
                    mu += x
                    T03 = E.T_h(H / mu, bk)
                if pg and k0 + k < len(p_gg) and p_gg[k0 + k] > 0:      # v2.2: продувка задней полости колеса
                    x = p_gg[k0 + k] / sec["m"]
                    H = mu * E.h(T03, bk) + x * E.h(pg["T_gg"], 0.0)
                    bk = mu * bk / (mu + x)
                    mu += x
                    T03 = E.T_h(H / mu, bk)
                T01 = T03
            k0 += ns
        for k, q in enumerate(wh):
            q["stage"] = k + 1
        out["gg_radial"] = wh
    if not single and C["rotors"] == 2 and len(secs) >= 2:
        sec = secs[-1]
        npt = int(fc["npt"])
        ncp = nc if (C["hx"]["reheat"] and xr2 > 0) else 0
        nnp = nn if (C["hx"]["reheat"] and xn2 > 0) else 0
        n_pt = 60 * g["pt"]["U"] / (math.pi * g["pt"]["D"]) if g and g.get("pt") else None
        rows = _section_axial(FS, sec, npt, perf["Upt"], fc["phipt"], perf["eta_pt"], p_exit, _row_air(C, ncp), T2c, G, n_pt,
                              purge=p_pt, T_p=pg["T_pt"] if pg else None)
        for q in rows:
            q.update(section=sec["name"], stage_in_section=q["stage"], cooled=q["stage"] <= ncp, ngv_cooled=q["stage"] <= nnp,
                     first=q["stage"] == 1)
        out["pt"] = rows
    out["sections"] = [dict(name=s["name"], n_stages=ns) for s, ns in zip(gg_secs, split)]
    if out["pt"]:
        out["sections"].append(dict(name=secs[-1]["name"], n_stages=int(fc["npt"])))
    return out


def life_hot(C, fc, perf, g, ch=None, G=None):
    """ресурс горячей части по длительной прочности лопаток (strength_l1: Ларсон - Миллер IN-713C со сдвигом сплава), по
    каждой ступени. Осевая турбина газогенератора: напряжение в корне лопатки ступени k - blade_root(ρ, AN²_k) (K_T по frame3),
    металл - T_rel на входе в ротор ступени k минус DT_COOL 175 K у охлаждаемых ступеней; ступени и AN² - по сечениям цепочки
    (chain_stages: подогрев, воздух охлаждения перед следующей ступенью; v2, ревью 04.12.2026), без цепочки - funnel_space.
    turb_stages по быстрому циклу. Радиальная - обод каждого колеса (T_rel обода = T01 колеса - U²/2cp, напряжение - как
    funnel_l1.strength по U колеса; прежде - только 1-го колеса). Силовая турбина - K418 (печатное колесо - сплав колеса
    турбины), ρ 8000; охлаждается только за межтурбинной камерой, если цикл даёт ей воздух ротора (xr2). Керамика Si3N4 - кривой
    длительной прочности нет: ступени ГГ в unchecked (правило life_hot_nodata - жёсткий отказ, V2_LIFE_NODATA).
    Сопловые аппараты за охлаждаемыми - газ на входе не выше make_model.NGV_T41['U'] (1000 °C, неохлаждаемый СА); первая
    ступень каждого сечения - правила T41_class и T41_reheat.
    Возврат: dict(h - наименьший ресурс посчитанных ступеней, ч (None - не считался), stages, ngv, unchecked, note)"""
    FS, MK, ST = T.FS(), T.MK(), T.ST()
    nt = int(fc["nt"])
    nc, nn = n_cooled(C, nt), n_ngv_cooled(C, nt)
    out = dict(h=None, n_cooled=nc, n_ngv_cooled=nn, stages=[], ngv=[], unchecked=[], limit_h=LIFE_MIN,
               basis="strength_l1.rupture_hours (Ларсон - Миллер IN-713C, сдвиг сплава creep_material), blade_root (K_T frame3), "
                     f"DT_COOL {ST.DT_COOL:.0f} K у охлаждаемых ступеней; LIFE_MIN - решение владельца 03.12.2026")
    if g is None or perf is None:
        return out
    use_chain = V2_STAGES_CHAIN and ch is not None and ch.get("ok") and G
    if use_chain:
        pre = perf.get("turb_stages")
        ts = pre if (pre and pre.get("chain")) else chain_stages(C, fc, perf, g, ch, G)
    else:
        ts = FS.turb_stages(fc, perf, g)
        ts = dict(ts, gg_radial=None)
        for q in ts["gg"] or []:
            q.setdefault("cooled", q["stage"] <= nc)
            q.setdefault("ngv_cooled", q["stage"] <= nn)
            q.setdefault("first", q["stage"] == 1)
        for q in ts["pt"] or []:
            q.setdefault("cooled", False)
            q.setdefault("ngv_cooled", False)
            q.setdefault("first", q["stage"] == 1)
    out["chain"] = bool(use_chain)
    ngv_lim, ngv_basis = MK.ngv_limit(fc.get("mat_hot"))          # v2.1: металл неохлаждаемого СА по сплаву (было класс U, 1000 °C)
    ngv_b = {} if ngv_lim == MK.NGV_T41["U"][0] else dict(basis=ngv_basis)
    mat = fc["mat_tw"]
    dT, basis = ST.creep_material(mat)
    lives = []
    if fc["turb"] == "О" and ts["gg"]:
        rho = MK.rho(mat, 8000.0)
        for s in ts["gg"]:
            k = s["stage"]
            if s["T_rel_in"] is None:
                out["stages"].append(dict(turbine="ГГ", stage=k, life_h=0.0, note="скорость за соплом больше перепада",
                                          section=s.get("section")))
                lives.append(0.0)
                continue
            Tb = s["T_rel_in"] - 273.15 - (ST.DT_COOL if s["cooled"] else 0.0)
            sig = ST.blade_root(rho, s["AN2"])
            life, extr = ST.rupture_hours(sig, Tb, dT)
            life = 0.0 if life is None else life
            out["stages"].append(dict(turbine="ГГ", stage=k, cooled=bool(s["cooled"]), T_metal_C=round(Tb, 1), sigma_MPa=round(sig, 1),
                                      AN2=round(s["AN2"], 0), life_h=_r(life), extrapolated=extr, mat=mat, section=s.get("section"),
                                      T_gas_C=round(s["T01"] - 273.15, 1)))
            lives.append(life)
        for s in ts["gg"]:
            if s["first"] or s["ngv_cooled"]:            # 1-я ступень сечения - правила T41_class / T41_reheat (предел класса)
                continue
            out["ngv"].append(dict(stage=s["stage"], T_gas_C=round(s["T01"] - 273.15, 1), limit_C=ngv_lim, turbine="ГГ", **ngv_b))
    elif fc["turb"] == "Р" and mat == "Si3N4":
        out["unchecked"].append("ГГ (радиальная, Si3N4): кривой длительной прочности керамики нет - ресурс не проверен")
    elif fc["turb"] == "Р":
        E = FS._E()
        U = g["tg"]["U"]
        rho = MK.rho(mat, 8000.0)
        ex = ST._data()["cases"]["turb130_in713c"]["result"]
        if ts.get("gg_radial") and V2_RADIAL_WHEELS:
            wheels = ts["gg_radial"]
        else:
            wheels = [dict(stage=1, T01=fc["t41"] + 273.15, b=perf["r"]["t"]["b"], cooled=nc >= 1, section=None)]
            if not use_chain:
                wheels[0]["T01"] = fc["t41"] + 273.15
        for wv in wheels:
            Tg = wv["T01"]
            bq = wv.get("b", perf["r"]["t"]["b"])
            cpg = (E.h(Tg + 1, bq) - E.h(Tg - 1, bq)) / 2
            T_rim = Tg - 273.15 - U ** 2 / (2 * cpg) - (ST.DT_COOL if wv["cooled"] else 0.0)
            w = ST.wheel("rturb", mat, rho, U, T_rim - 200.0, solid=True)
            s_rim = ex["creep"]["local_at"]["vm_MPa"] * w["scale_stress"]
            life, extr = ST.rupture_hours(s_rim, T_rim, dT)
            life = 0.0 if life is None else life
            out["stages"].append(dict(turbine="ГГ (радиальная)", stage=wv["stage"], cooled=bool(wv["cooled"]), T_metal_C=round(T_rim, 1),
                                      sigma_MPa=round(s_rim, 1), life_h=_r(life), extrapolated=extr, mat=mat, section=wv.get("section"),
                                      T_gas_C=round(Tg - 273.15, 1)))
            lives.append(life)
    if ts["pt"]:
        mpt = fc["m_tw"] if fc["m_tw"] != "керамика" else "литьё"
        matpt = fc["mat_tw"] if mpt == "печать" else "K418"
        dTp, _ = ST.creep_material(matpt)
        for s in ts["pt"]:
            if s["T_rel_in"] is None:
                out["stages"].append(dict(turbine="СТ", stage=s["stage"], life_h=0.0, note="скорость за соплом больше перепада"))
                lives.append(0.0)
                continue
            Tb = s["T_rel_in"] - 273.15 - (ST.DT_COOL if s.get("cooled") else 0.0)
            sig = ST.blade_root(8000.0, s["AN2"])
            life, extr = ST.rupture_hours(sig, Tb, dTp)
            life = 0.0 if life is None else life
            out["stages"].append(dict(turbine="СТ", stage=s["stage"], cooled=bool(s.get("cooled")), T_metal_C=round(Tb, 1),
                                      sigma_MPa=round(sig, 1), AN2=round(s["AN2"], 0), life_h=_r(life), extrapolated=extr, mat=matpt,
                                      T_gas_C=round(s["T01"] - 273.15, 1)))
            lives.append(life)
        if use_chain:
            for s in ts["pt"]:
                if s["first"] or s.get("ngv_cooled"):
                    continue
                out["ngv"].append(dict(stage=s["stage"], T_gas_C=round(s["T01"] - 273.15, 1), limit_C=ngv_lim, turbine="СТ", **ngv_b))
    if lives:
        out["h"] = _r(min(lives))
    out["note"] = f"охлаждаемых ступеней ГГ {nc}, сопловых аппаратов {nn}; {basis}" + \
        ("; ступени по сечениям цепочки" + (", воздух охлаждения перед следующей ступенью" if V2_DILUTE else "") if use_chain else "")
    return out


def _r(x):
    return None if x is None else (1e12 if x == float("inf") or x > 1e12 else round(float(x), 1))


def life_rules(C, lf):
    """правила ресурса горячей части (жёсткие, группа «ресурс»)"""
    if not V2_LIFE:
        return []
    R = []
    if lf["h"] is not None:
        worst = min(lf["stages"], key=lambda s: s["life_h"])
        R.append(dict(code="life_hot", hard=True, ok=lf["h"] >= LIFE_MIN, val=lf["h"], lim=LIFE_MIN, group="ресурс",
                      text=f"ресурс горячей части по длительной прочности лопаток, наименьший по ступеням ({worst['turbine']} "
                           f"ступень {worst['stage']}), ч - не ниже 25 000 ч (решение владельца 03.12.2026)"))
    if lf.get("unchecked") and V2_LIFE_NODATA:
        R.append(dict(code="life_hot_nodata", hard=True, ok=False, group="ресурс",
                      text="ресурс горячей части не проверен: " + "; ".join(lf["unchecked"]) + " (решение владельца 03.12.2026 - "
                           "ресурс не ниже 25 000 ч; до данных о ползучести колесо не засчитывается)"))
    for s in lf["ngv"]:
        pre = "pt_ngv_T" if s.get("turbine") == "СТ" else "ngv_T"
        txt = (f"газ перед неохлаждаемым сопловым аппаратом ступени {s['stage']} не выше 1000 °C (make_model.NGV_T41['U']: класс U "
               "gtu_family)") if not s.get("basis") else \
              f"газ перед неохлаждаемым сопловым аппаратом ступени {s['stage']} не выше {s['limit_C']:.0f} °C - {s['basis']}"
        R.append(dict(code=f"{pre}{s['stage']}", hard=True, ok=s["T_gas_C"] <= s["limit_C"] + 1e-6, val=s["T_gas_C"], lim=s["limit_C"],
                      group="ресурс", text=txt))
    return R


def trl_items(C):
    return []


def report(C, ch, g, etas, nt, npt):
    t = C["turbine"]
    tl, tb = t41_limit(C)
    xn, xr, xn2, xr2 = cool_fracs(C)
    out = dict(variant=f"{t['type']}×{nt}" + (f" + СТ×{npt}" if C["rotors"] == 2 else ""), cool=t["cool"], cool_name=COOL[t["cool"]],
               mat=t["mat"], make=t["make"], hot=f"{t['hot_make']} {t['hot_mat']}", t41_C=t["t41"], t41_limit_C=tl, t41_basis=tb,
               x_cool=dict(ngv=xn, rotor=xr, ngv_rh=xn2, rotor_rh=xr2), n_cooled=n_cooled(C, nt), eta_gg_p=round(etas["gg"], 4),
               eta_pt_p=round(etas["pt"], 4) if etas.get("pt") else None, nt=nt, npt=npt)
    if ch.get("ok"):
        out["sections"] = [dict(name=s["name"], T_in_C=round(s["T_in"] - 273.15, 1), T_out_C=round(s["T_out"] - 273.15, 1),
                                p_in_bar=round(s["p_in"] / 1e5, 3), p_out_bar=round(s["p_out"] / 1e5, 3), ER=round(s["p_in"] / s["p_out"], 4),
                                w_kJkg=round(s["w"] / 1e3, 2)) for s in ch["sections"]]
    if g:
        tg = g["tg"]
        out["geometry"] = dict(D_m=round(tg["D"], 4), Dtip_m=round(tg["Dtip"], 4), U_ms=round(tg["U"], 1),
                               h_last_m=round(tg["h"], 4) if tg.get("h") else None, psi=round(tg["psi"], 3) if tg.get("psi") else None,
                               nu=round(tg["nu"], 3) if tg.get("nu") else None, AN2=round(tg["AN2"], 0) if tg.get("AN2") else None)
        if g["pt"]:
            p = g["pt"]
            out["pt_geometry"] = dict(D_m=round(p["D"], 4), Dtip_m=round(p["Dtip"], 4), U_ms=round(p["U"], 1), h_last_m=round(p["h"], 4),
                                      psi=round(p["psi"], 3), AN2=round(p["AN2"], 0))
    return out
