"""L04 (19.12.2026): цепочка оценки концепций KV на серийных машинах с паспортами - насколько можно верить
«+2…+5 п. п. КПД против Solar/Siemens».

Вопрос. КПД концепций KV (финалист KV-3 GG1 - 35,49-35,81 % на клеммах, архив 82 вариантов - 32,1-41,6 %) посчитан нашими
моделями и сравнивается с паспортом Taurus 60 GS (31,50 %). Если те же модели на серийной машине дают не паспортный КПД, разница
«KV минус паспорт» содержит ошибку инструмента. Здесь та же цепочка прогоняется на машинах с паспортами (fleet/*.json) в их
паспортной точке: известны π, расход выхлопа, мощность и устройство (число ступеней, валов, частота), неизвестна T41 - она
подбирается под паспортную мощность (как в отборе концепций: мощность задана, КПД - вывод). Сравнение - КПД (на клеммах у
генераторных исполнений, на валу у приводных), температура и расход выхлопа.

Цепочки (всё, кроме паспортных чисел, - оценка):
  cal     - практика калибровки трека (навык gtu-cycle): КПД узлов и доли охлаждения - gtu_study_results.json → T60 (калибровка
            по приводному Taurus 60; validate_fleet - тот же набор для расхода до 21,63 кг/с), двухвальная схема для всех (как
            validate_fleet и gtu_family); ядро - funnel_space._core (расхождение ядра с gtu_cycle.cycle не больше 0,06 п. п. -
            funnel/README.md; здесь проверяется тестом).
  family  - настройки отбора семейства gtu_family._run: gtu_cycle.cycle, КПД компрессора 0,855 (одно центробежное колесо - для
            осевого компрессора серийной машины это перенос чужого числа, показывается как есть), турбины 0,865/0,885, классы
            охлаждения U/N/K по T41. Рекуперативные машины семейство не считает.
  L0      - формулы воронки (funnel_space, их же берут блоки процесса process/blocks): ступени осевого компрессора -
            eta_comp('О', π ступени) при паспортном числе ступеней; турбины - eta_axial(ψ) при окружной скорости по пределу воронки
            (ГГ - 420 м/с, make_model.u_limit_turb('О'); СТ - 380 м/с) и паспортном числе ступеней, ca/U на выходе 0,5 (без
            потери с выходной скоростью); классы охлаждения U/N/K (make_model.COOL_AIR); схема валов - паспортная; рекуператор -
            ядро воронки (потери 2,5 % / 3,5 %, точный баланс температуры за рекуператором).
  L1      - как L0, но КПД осевых турбин - одномерная модель уровня 1 (meanline_l1.ax_turbine: Kacker & Okapuu с привязкой
            AX_SHIFT) при паспортной частоте вала, той же окружной скорости (средний диаметр Dm = 60U/(πn)), φ 0,5 и числе лопаток
            по Цвейфелю при удлинении опорной ступени 1,3. Компрессор - как L0: осевой одномерной модели на уровне 1 нет
            (meanline_l1 считает только центробежные и диагональные ступени).
  L1raw   - как L1, но сырой КПД модели потерь (eta_p_model, без привязки AX_SHIFT) - тот же выбор, что у числа KV-3 'raw'.
Числа KV-3 (market/gg_fixed_geometry.json, turbine_model 'ko') записаны market/gg_fixed_geometry.py. 'calibrated'
(local_section_match.calibrated_design) - точка market/gg_offdesign_backpressure (режим 'fixed') на проекте победителя
market/gg_match_margin.json, который market/gg_match.py сопряг с КПД турбин eta_p уровня 1 (meanline_l1.ax_turbine с привязкой
AX_SHIFT; ядро воронки - process/blocks/chain повторяет funnel_space._core). 'raw' (raw_fixed_power) - КПД турбин пересчитан
моделью потерь рядов meanline_l1 без привязки на замороженных проточных частях этого проекта, затем точка вне расчётного
режима gg_offdesign_backpressure (режим 'governed', та же мощность). Ближайшие записи здесь - L1 (eta_p) и L1raw (eta_p_model):
запись gg_match 'raw' (eta_p_model, обороты подбираются) берётся из gg_match_margin.json для сверки (claim.gg1.eff_el_gg_match_*).
Поэтому «KV-3 минус Taurus 60 GS той же моделью» есть только у L1 (calibrated) и L1raw (raw); у cal и L0 разность с KV-3
смешивает две модели (cross_model в вердикте) и сравнением той же моделью не является. Компрессор и у L1 разный: у KV-3 -
осевые ступени и центробежная ступень уровня 1 (market/gg_warnings.json), у серийных машин - осевые ступени по формуле уровня 0.
Устройство ядра (допущение, не чувствительность): у одновального ядра funnel_space._core воздух охлаждения ротора
подмешивается за турбиной и работы не даёт; у gtu_cycle.cycle (и у двухвального ядра) он работает в силовой турбине. Разность
двух записей при той же T41 и тех же КПД узлов считается для каждой точки (structure_vs_gtu_cycle).
Прочность уровня 1 (strength_l1) на серийных машинах не прогоняется: ей нужны геометрия дисков и лопаток, которой в открытых
паспортах нет (вход «нет данных», а не допущение) - см. md.

Допущения, которые меняют ответ (чувствительность считается): КПД ступеней компрессора (−0,012 - поправка ETA_NOM['comp']
воронки), окружная скорость турбин (×0,9), расход воздуха (выхлоп / 1,017 - правило семейства - против напечатанного расхода
на входе), степень регенерации (Mercury 50 - не опубликована).

Запуск из корня репозитория (около двух минут на одном ядре, AWS не вызывается):
  python3 routes/gtu/validation/l1_on_oem_passports.py            # -> routes/gtu/validation/l1_on_oem_passports.json
Раздел «Вывод для заявки KV-3» в l1_on_oem_passports.md (между метками MD_BEGIN и MD_END) пишется этим же запуском из итога
(md_conclusion); тест сверяет его с JSON.
"""
import argparse
import datetime
import hashlib
import json
import math
import os
import re
import statistics
import sys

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
import make_model as MK               # noqa: E402
import meanline_l1 as ML              # noqa: E402
os.chdir(_cwd)
from scipy.optimize import brentq     # noqa: E402

OUT = os.path.join(HERE, "l1_on_oem_passports.json")
FLEET = os.path.join(GTU, "fleet")

# Машины задания L04 (паспорта fleet/*.json). rpm: частота вала турбины ГГ (одновальная - вала двигателя) и СТ, об/мин, с источником;
# частота нужна только уровню 1 (средний диаметр при заданной окружной скорости).
MACHINES = [
    dict(id="taurus60:GS", file="gtu_fleet_taurus60.json", variant="GS", model=None,
         rpm=(14950, None), rpm_src="паспорт: out_rpm 14950 max (наибольшая; вал двигателя = вход редуктора, номинал не напечатан)"),
    dict(id="taurus60:MD", file="gtu_fleet_taurus60.json", variant="MD", model=None,
         rpm=(15000, 14300), rpm_src="паспорт: extra.gp_max_rpm 15000, extra.pt_max_rpm 14300 (наибольшие; номинальные не опубликованы)"),
    dict(id="taurus65:GS", file="gtu_fleet_taurus65.json", variant="GS", model=None,
         rpm=(14950, None), rpm_src="допущение: в паспорте частоты нет; взята частота Taurus 60 GS (тот же класс)"),
    dict(id="sgta05:KB5S", file="gtu_fleet_sgta05.json", variant="PG", model="SGT-A05 KB5S",
         rpm=(14200, None), rpm_src="паспорт: out_rpm 14200"),
    dict(id="sgta05:KB7S", file="gtu_fleet_sgta05.json", variant="PG", model="SGT-A05 KB7S",
         rpm=(14600, None), rpm_src="паспорт: out_rpm 14600"),
    dict(id="sgta05:KB7HE", file="gtu_fleet_sgta05.json", variant="PG", model="SGT-A05 KB7HE",
         rpm=(14600, None), rpm_src="паспорт: out_rpm 14600"),
    dict(id="sgt100:PG5.1", file="gtu_fleet_sgt100.json", variant="PG 5.1 MW", model=None,
         rpm=(17384, None), rpm_src="паспорт: out_rpm 17384"),
    dict(id="sgt100:PG5.4", file="gtu_fleet_sgt100.json", variant="PG 5.4 MW", model=None,
         rpm=(17384, None), rpm_src="паспорт: out_rpm 17384"),
    dict(id="sgt100:MD5.7", file="gtu_fleet_sgt100.json", variant="MD 5.7 MW", model=None,
         rpm=(17384, 13000), rpm_src="СТ - паспорт (13000 номинал); ГГ - допущение: частота одновального PG (в паспорте MD нет)"),
    dict(id="saturn20:GS", file="gtu_fleet_saturn20.json", variant="GS", model=None,
         rpm=(22300, None), rpm_src="паспорт: out_rpm 22300 (наибольшая)"),
    dict(id="saturn20:MD", file="gtu_fleet_saturn20.json", variant="MD", model=None,
         rpm=(22300, 15000), rpm_alt=(15000, 22300),
         rpm_src="конфликт (extra.speed_conflict): паспорт DS20MD/1109 печатает ГГ 15000 и СТ 22300 (наибольшие); взято обратно "
                 "подписям, как у одновального GS с тем же компрессором: ГГ 22300, СТ 15000 (допущение); по подписям паспорта - "
                 "sens.L1_rpm_alt, sens.L1raw_rpm_alt"),
    dict(id="mercury50:GS", file="gtu_fleet_mercury50.json", variant="GS", model=None,
         rpm=(14179, None), rpm_src="предварительно: extra.out_rpm_unverified 14179 (выдержка поиска, документ не открыт)"),
]

U_GG = MK.u_limit_turb("О", None, 1000.0)[0]          # 420 м/с - предел воронки для осевой турбины ГГ (средний диаметр)
U_PT = MK.u_limit_turb("О", None, 1000.0, pt=True)[0]  # 380 м/с - силовая турбина
PHI_T = FS.CX_T                                         # 0,5 - ca/U на выходе (без потери с выходной скоростью)
CLASSES = (("U", 1000.0), ("N", 1050.0), ("K", 1200.0))  # классы охлаждения gtu_family.COOL / make_model.COOL_AIR
T41_MAX_K_EXTRAP = 1500.0                                # выше 1200 °C - класс K за пределом (пометка)
SENS = dict(comp=FS.ETA_NOM["comp"], U=0.9)
# чувствительность -> основная запись той же цепочки (для «было → стало» на тех же точках)
SENS_BASE = {"L0_comp_minus_0.012": "L0", "L0_U_x0.9": "L0", "L1_U_x0.9": "L1", "L0_cool_K": "L0", "L1_cool_K": "L1",
             "L0_air_printed": "L0", "cal_kv3_turb": "cal"}
L1_FIELD = {"L1": "eta_p", "L1raw": "eta_p_model"}      # КПД турбины уровня 1: как market/gg_match.section ('calibrated' / 'raw')
CHAINS = ("cal", "family", "L0", "L1", "L1raw")


def _sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


# ------------------------------------------------------------------------------------------------ паспорт
def turb_split(s, shafts):
    """(ступени турбины ГГ или единой турбины одновального, ступени СТ) из строки паспорта turb_stages"""
    s = str(s or "")
    if shafts == "single":
        return F.stages_sum(s), 0
    gg = re.search(r"(?:GP|CT|GG)\s*(\d+)|(\d+)\s*(?:CT|GP|GG)", s)
    pt = re.search(r"PT\s*(\d+)|(\d+)\s*PT", s)
    if not (gg and pt):
        raise ValueError(f"turb_stages двухвальной машины не разобраны: {s!r}")
    return int(gg.group(1) or gg.group(2)), int(pt.group(1) or pt.group(2))


def shafts_of(rec):
    s = str(rec.get("shafts") or "").lower()
    return "single" if s.startswith("single") else "two"


IC_RE = re.compile(r"intercool|inter-cool|промохлад|промежуточн\w* охлажд", re.I)


def passport(m, pairs):
    d = json.load(open(os.path.join(FLEET, m["file"]), encoding="utf-8"))
    recs = [r for r in d["records"] if r["variant"] == m["variant"] and (m["model"] is None or r.get("model") == m["model"])]
    if len(recs) != 1:
        raise ValueError(f"{m['id']}: найдено записей {len(recs)}")
    r = recs[0]
    model = r.get("model") or d.get("model")
    gen = str(r["variant"]).upper().startswith(("GS", "PG"))
    eg, eg_src = F.eta_gen_of(model, pairs) if gen else (1.0, "привод: мощность на валу")
    sh = shafts_of(r)
    ngg, npt = turb_split(r["turb_stages"], sh)
    ex = r.get("extra") or {}
    air = F.num(ex.get("inlet_airflow_kg_s"))
    return dict(id=m["id"], file=m["file"], model=model, variant=r["variant"], generator=gen,
                P_kW=float(r["power_kW"]), HR_kJ_kWh=float(r["heat_rate_kJ_kWh"]), eff_printed_pct=float(r["eff_pct"]),
                eff_pct=360000.0 / float(r["heat_rate_kJ_kWh"]), PR=float(r["PR"]), W_exh=float(r["exh_flow_kg_s"]),
                EGT_C=float(r["exh_temp_C"]), shafts=sh, n_comp=F.stages_sum(r["comp_stages"]), n_gg=ngg, n_pt=npt,
                comp_stages_src=r["comp_stages"], turb_stages_src=r["turb_stages"], rpm=m["rpm"], rpm_src=m["rpm_src"],
                rpm_alt=m.get("rpm_alt"),
                eta_gen=eg, eta_gen_src=eg_src, P_shaft_kW=float(r["power_kW"]) / eg,
                air_printed_kg_s=air, air_kg_s=float(r["exh_flow_kg_s"]) / (1 + F.FAR),
                recup="Mercury" in str(model),
                # промохладитель компрессора (у KV-3 он есть): упоминание в записи паспорта; у машин задания L04 его нет
                intercooler=bool(IC_RE.search(json.dumps(r, ensure_ascii=False))))


# ------------------------------------------------------------------------------------------------ ядро воронки
def core(pp, t41, eta_c, eg, ep, xn, xr, rotors, eps=None):
    """funnel_space._core при заданных КПД (политропных) и долях охлаждения; компрессор - pp['n_comp'] одинаковых ступеней"""
    nst = pp["n_comp"]
    pis = pp["PR"] ** (1.0 / nst)
    etas = eta_c if isinstance(eta_c, (list, tuple)) else [eta_c] * nst
    comp = FS._comp(list(zip([pis] * nst, etas)))
    c = dict(cool="-", m_tw="-", cores=1, comb="кольцевая", rotors=rotors, t41=t41,
             recup="печатный" if eps is not None else "нет", eps_rec=eps or 0.0)
    old = FS.cool_air
    FS.cool_air = lambda _c: (xn, xr)          # доли охлаждения цепочки (у воронки - по классу из make_model.COOL_AIR)
    try:
        return FS._core(c, comp, eg, ep)
    finally:
        FS.cool_air = old


def comp_etas(pp, d=0.0):
    pis = pp["PR"] ** (1.0 / pp["n_comp"])
    return [FS.eta_comp("О", pis, "Ti64", k, "одно") + d for k in range(pp["n_comp"])]


def zweifel(phi, psi, H2, H3, Dm):
    """число лопаток соплового аппарата и ротора по Цвейфелю при удлинении опорной ступени (как meanline_l1.ax_reference)"""
    a2, b2, b3 = math.atan(psi / phi), math.atan((psi - 1) / phi), math.atan(1 / phi)
    zs = []
    for a_in, a_out, H in ((0.0, a2, H2), (b2, b3, H3)):
        bx = H / ML.AX_REF_AR
        s = bx * ML.ZW / (2 * math.cos(a_out) ** 2 * (math.tan(a_in) + math.tan(a_out)))
        zs.append(max(8, round(math.pi * Dm / s)))
    return zs


def l1_turbine(t, G, U, n, nst):
    """КПД (политропный) осевой турбины уровня 1 в точке ядра t (поля T_in, p_in, b, m, w) при расходе воздуха G"""
    m = t["m"] * G
    r0 = ML.ax_turbine(t["T_in"], t["p_in"], t["b"], m, U, n, t["w"], nst, PHI_T, 40, 60)
    s0 = r0["stages"][0]
    zn, zt = zweifel(PHI_T, r0["psi"], s0["H2"], s0["H3"], r0["Dm"])
    r = ML.ax_turbine(t["T_in"], t["p_in"], t["b"], m, U, n, t["w"], nst, PHI_T, zn, zt)
    st = r["stages"]
    return dict(eta_p=r["eta_p"], eta_p_model=r["eta_p_model"], psi=r["psi"], Dm=r["Dm"], zn=zn, zt=zt,
                M2_max=max(s["M2"] for s in st), M2_hub_max=max(s["M2_hub"] for s in st),
                reaction_hub_min=min(s["reaction_hub"] for s in st), H_last=r["H_last"], AR_R_min=min(s["AR_R"] for s in st))


class Chain:
    """КПД узлов и охлаждение цепочки; solve(pp) - T41 под паспортную мощность на валу"""

    def __init__(self, key, d_comp=0.0, kU=1.0, air="family", eps=None, cool=None, turb=None):
        self.key, self.d_comp, self.kU, self.air, self.eps, self.cool = key, d_comp, kU, air, eps, cool
        self.turb = turb          # (КПД турбины ГГ, СТ) вместо калибровочных - только для cal (чувствительность)
        st = json.load(open(os.path.join(GTU, "gtu_study_results.json"), encoding="utf-8"))["T60"]
        self.cal = {k: st[k] for k in ("eta_pc", "eta_pt_gg", "eta_pt_pt", "x_ngv", "x_rot", "x_leak")}

    def G(self, pp):
        if self.air == "printed":
            if not pp["air_printed_kg_s"]:
                raise ValueError("расход воздуха на входе не напечатан")
            return pp["air_printed_kg_s"]
        return pp["air_kg_s"]

    # --- одна точка T41: (результат ядра, служебные величины)
    def point(self, pp, t41, cls=None):
        G = self.G(pp)
        if self.key == "family":
            a = F.ARCH["1В-1Ц"]
            c = F.COOL[cls]
            r = GC.cycle(pp["PR"], t41, eta_pc=a["eta_pc"], eta_pt_gg=0.865, eta_pt_pt=0.885, x_ngv=c["xn"], x_rot=c["xr"],
                         x_leak=0.015, W1=1.0)
            return dict(wnet=r["sp_work_kJkg"] * 1e3, eta=r["eff"], Tout=r["EGT_C"], exh=r["W_exh"],
                        f=r["Wf"]), dict(eta_c=a["eta_pc"], eta_gg=0.865, eta_pt=0.885, xn=c["xn"], xr=c["xr"])
        if self.key == "cal":
            k = self.cal
            eg, ep = self.turb or (k["eta_pt_gg"], k["eta_pt_pt"])
            r = core(pp, t41, k["eta_pc"] + self.d_comp, eg, ep, k["x_ngv"], k["x_rot"], 2, self.eps)
            return self._wrap(r), dict(eta_c=k["eta_pc"] + self.d_comp, eta_gg=eg, eta_pt=ep, xn=k["x_ngv"], xr=k["x_rot"])
        xn, xr = MK.COOL_AIR[cls]
        etas = comp_etas(pp, self.d_comp)
        rot = 1 if pp["shafts"] == "single" else 2
        Ug, Up = U_GG * self.kU, U_PT * self.kU
        E = FS._E()
        eg, ep, aux = 0.885, 0.885, {}
        for _ in range(12):
            r = core(pp, t41, etas, eg, ep, xn, xr, rot, self.eps)
            if "fail" in r:
                return r, None
            if self.key == "L0":
                eg_n = E.eta_axial(r["t"]["w"] / (pp["n_gg"] * Ug ** 2))
                ep_n = E.eta_axial(r["pt"]["w"] / (pp["n_pt"] * Up ** 2)) if r["pt"] else ep
                aux = dict(psi_gg=r["t"]["w"] / (pp["n_gg"] * Ug ** 2),
                           psi_pt=r["pt"]["w"] / (pp["n_pt"] * Up ** 2) if r["pt"] else None)
            else:
                lg = l1_turbine(r["t"], G, Ug, pp["rpm"][0], pp["n_gg"])
                lp = l1_turbine(r["pt"], G, Up, pp["rpm"][1], pp["n_pt"]) if r["pt"] else None
                fld = L1_FIELD[self.key]       # L1 - eta_p (с привязкой AX_SHIFT), L1raw - eta_p_model (как KV-3 'raw')
                eg_n, ep_n = lg[fld], (lp[fld] if lp else ep)
                aux = dict(l1_gg=lg, l1_pt=lp, l1_field=fld)
            if abs(eg_n - eg) < 1e-5 and abs(ep_n - ep) < 1e-5:
                eg, ep = eg_n, ep_n
                break
            eg, ep = eg_n, ep_n
        return self._wrap(r), dict(eta_c=sum(etas) / len(etas), eta_gg=eg, eta_pt=ep if r["pt"] else None, xn=xn, xr=xr, **aux)

    @staticmethod
    def _wrap(r):
        if "fail" in r:
            return r
        exh = 1 - r["xl"] + r["f"]            # выхлоп на кг воздуха: воздух минус утечка плюс топливо
        return dict(wnet=r["wnet"], eta=r["eta"], Tout=r["Tstack"] - 273.15, exh=exh, f=r["f"])

    def solve(self, pp):
        G = self.G(pp)
        target = pp["P_shaft_kW"] * 1e3 / G
        classes = [(None, 1450.0)] if self.key == "cal" else ([(self.cool, 1200.0)] if self.cool else list(CLASSES))
        lo = 700.0
        for i, (cls, hi) in enumerate(classes):
            last = i == len(classes) - 1
            top = T41_MAX_K_EXTRAP if last and cls else hi

            def f(t):
                r, _ = self.point(pp, t, cls)
                return (r["wnet"] if "fail" not in r else -1e6) - target
            if f(top) < 0:
                if last:
                    return dict(status="нет решения", reason=f"мощность не набирается до T41 {top:g} °C")
                lo = hi
                continue
            flo = f(lo)
            if flo > 0:
                t = lo
            else:
                t = brentq(f, lo, top, xtol=0.01)
            r, aux = self.point(pp, t, cls)
            out = dict(status="ok", T41_C=t, cool=cls, above_class=bool(cls and t > hi), eta_shaft_pct=r["eta"] * 100,
                       eta_iface_pct=r["eta"] * 100 * pp["eta_gen"], EGT_C=r["Tout"], W_exh_kg_s=r["exh"] * G, G_air_kg_s=G,
                       Wf_kg_s=r["f"] * G, aux=aux)
            out.update(err(pp, out))
            return out


def structure_vs_gtu_cycle(pp, o):
    """вторая запись цикла в той же точке: gtu_cycle.cycle при T41, КПД узлов и долях охлаждения решения o (цепочки L0, L1,
    L1raw); у одновальной машины без потери переходного канала (dp_duct 0 - у одновального ядра её нет). Разность КПД на стыке
    «gtu_cycle минус ядро» показывает вклад устройства ядра: у одновального ядра воздух охлаждения ротора подмешивается за
    турбиной и работы не даёт, у gtu_cycle - работает в силовой турбине (оценка)"""
    if o.get("status") != "ok" or not o.get("aux"):
        return None
    a = o["aux"]
    single = pp["shafts"] == "single"
    c = GC.cycle(pp["PR"], o["T41_C"], eta_pc=a["eta_c"], eta_pt_gg=a["eta_gg"], eta_pt_pt=a["eta_pt"] or a["eta_gg"],
                 x_ngv=a["xn"], x_rot=a["xr"], x_leak=0.015, dp_duct=0.0 if single else 0.01, W1=1.0)
    eta = c["eff"] * 100 * pp["eta_gen"]
    return dict(eta_iface_pct=eta, d_vs_core_pp=eta - o["eta_iface_pct"], d_EGT_K=c["EGT_C"] - o["EGT_C"], cool=o["cool"],
                xr=a["xr"], shafts=pp["shafts"], dp_duct=0.0 if single else 0.01)


def err(pp, o):
    return dict(d_eta_pp=o["eta_iface_pct"] - pp["eff_pct"], d_eta_rel_pct=(o["eta_iface_pct"] / pp["eff_pct"] - 1) * 100,
                d_fuel_pct=(pp["eff_pct"] / o["eta_iface_pct"] - 1) * 100, d_EGT_K=o["EGT_C"] - pp["EGT_C"],
                d_W_exh_pct=(o["W_exh_kg_s"] / pp["W_exh"] - 1) * 100)


EPS_SWEEP = (0.80, 0.85, 0.90, 0.95)                    # степень регенерации Mercury 50 не опубликована - перебор (оценка)


def recup_eps(chain_key, pp, target, what, eps_lo=0.5, eps_hi=0.98):
    """рекуперативная машина: степень регенерации, при которой цепочка (T41 - под паспортную мощность) даёт паспортный КПД
    (what='eta') или паспортную температуру за рекуператором (what='EGT'); None - нет корня в [eps_lo, eps_hi] (с причиной)"""
    key = "eta_iface_pct" if what == "eta" else "EGT_C"

    def g(eps):
        o = Chain(chain_key, eps=eps).solve(pp)
        return o, (o[key] - target) if o.get("status") == "ok" else None
    o_lo, d_lo = g(eps_lo)
    o_hi, d_hi = g(eps_hi)
    if d_lo is None or d_hi is None or d_lo * d_hi > 0:
        dd = ["нет решения цепочки" if x is None else f"{x:+.1f}" for x in (d_lo, d_hi)]
        return dict(status="нет решения", d_at_eps_lo=d_lo, d_at_eps_hi=d_hi,      # отклонения - числами (сверка теста)
                    reason=f"{what}: при ε {eps_lo} и {eps_hi} отклонение от паспорта {dd[0]} и {dd[1]}, корня нет")
    e = brentq(lambda x: g(x)[1], eps_lo, eps_hi, xtol=1e-4)
    o = g(e)[0]
    o.update(eps=e)
    return o


def recup_block(chain_key, pp, kv_eps):
    o = dict(eps_kv3=Chain(chain_key, eps=kv_eps).solve(pp))
    o["eps_kv3"]["eps"] = kv_eps
    o["sweep"] = []
    for e in EPS_SWEEP:
        r = Chain(chain_key, eps=e).solve(pp)
        r["eps"] = e
        o["sweep"].append(r)
    o["eps_for_passport_eta"] = recup_eps(chain_key, pp, pp["eff_pct"], "eta")
    o["eps_for_passport_EGT"] = recup_eps(chain_key, pp, pp["EGT_C"], "EGT")
    return o


def stats(v):
    v = [x for x in v if x is not None]
    if not v:
        return None
    n = len(v)
    m = sum(v) / n
    sd = math.sqrt(sum((x - m) ** 2 for x in v) / (n - 1)) if n > 1 else 0.0
    return dict(n=n, bias=m, mean_abs=sum(abs(x) for x in v) / n, max_abs=max(abs(x) for x in v), min=min(v), max=max(v), sd=sd)


IC_FILES = dict(decoded="market/k1_trade_evidence.json", point="market/gg_offdesign_backpressure.csv",
                catalog="process/blocks/blocks_results.json")


def kv3_intercooler(win, wc):
    """промохладитель компрессора KV-3: где стоит (геном родителя победителя, decoded.compressor), эффективность и мощность
    вентилятора в номинальной точке (gg_offdesign_backpressure: +0 кПа, режим 'fixed'), потеря полного давления (каталог блоков
    process/blocks - её берёт blocks.chain.run). У машин задания L04 промохладителя нет - этот блок KV-3 паспортами не проверяется"""
    import csv
    ev = json.load(open(os.path.join(GTU, IC_FILES["decoded"]), encoding="utf-8"))["source"]
    cmp_ = ev[win["parent"]]["decoded"]["compressor"]
    if cmp_["n_ax"] != wc["axial_compressor_stages_fixed_in_matching"]:
        raise ValueError(f"осевых ступеней KV-3: {cmp_['n_ax']} в геноме и {wc['axial_compressor_stages_fixed_in_matching']} в "
                         "gg_warnings.json")
    rows = [r for r in csv.DictReader(open(os.path.join(GTU, IC_FILES["point"]), encoding="utf-8"))
            if r["id"] == win["id"] and float(r["added_kPa"]) == 0.0 and r["control"] == "fixed"]
    if len(rows) != 1:
        raise ValueError(f"номинальная точка {win['id']} в {IC_FILES['point']}: {len(rows)} строк")
    cat = json.load(open(os.path.join(GTU, IC_FILES["catalog"]), encoding="utf-8"))["catalog"]["blocks"]["compressor"]["intercooler"]
    return dict(kind=cmp_["intercool"], after_axial_stage=cmp_["ic_after"] + 1, n_axial=cmp_["n_ax"],
                eps=float(rows[0]["ic_eps"]), fan_kW=float(rows[0]["fan_kW"]), dp=cat["dp"],
                src=f"{IC_FILES['decoded']} → source[{win['parent']}].decoded.compressor (intercool, ic_after - номер ступени "
                    f"с нуля); {IC_FILES['point']} → ic_eps, fan_kW (номинал: +0 кПа, fixed); {IC_FILES['catalog']} → "
                    "catalog.blocks.compressor.intercooler.dp")


def claim():
    """заявленное преимущество KV-3 (файлы рынка) против паспорта Taurus 60 GS"""
    gg = json.load(open(os.path.join(GTU, "market", "gg_fixed_geometry.json"), encoding="utf-8"))
    ls = gg["local_section_match"]
    import csv
    rows = list(csv.DictReader(open(os.path.join(GTU, "market", "fit_screen.csv"), encoding="utf-8")))
    arc = sorted(float(x["eta_el_model_pct"]) for x in rows)
    cyc = json.load(open(os.path.join(GTU, "market", "gg_redesign_cycles.json"), encoding="utf-8"))["selected"]
    eps = sorted(v["spec"]["eps"] for v in cyc.values())
    win = json.load(open(os.path.join(GTU, "market", "gg_match_margin.json"), encoding="utf-8"))["winner"]
    wrn = json.load(open(os.path.join(GTU, "market", "gg_warnings.json"), encoding="utf-8"))
    if not (win["id"] == wrn["id"] == gg["id"]):
        raise ValueError(f"разные проекты KV-3: {gg['id']}, {win['id']}, {wrn['id']}")
    wc = wrn["models"]["calibrated"]
    ic = kv3_intercooler(win, wc)
    return dict(
        gg1=dict(id=gg["id"], eff_el_calibrated_pct=ls["calibrated_design"]["eff_el_pct"],
                 eff_el_raw_pct=ls["raw_fixed_power"]["eff_el_pct"], T41_C=ls["calibrated_design"]["T41_C"],
                 eta_turb_calibrated=gg["calibrated_eta_anchor"], eta_turb_raw=gg["raw_fixed_annulus_eta_anchor"],
                 eff_el_gg_match_calibrated_pct=win["models"]["calibrated"]["eff_el"],
                 eff_el_gg_match_raw_pct=win["models"]["raw"]["eff_el"],
                 comp_axial_stages=wc["axial_compressor_stages_fixed_in_matching"],
                 comp_centrifugal_eta=wc["centrifugal_eta_used"], comp_centrifugal_eta_internal=wc["centrifugal_eta_internal"],
                 intercooler=ic,
                 src="market/gg_fixed_geometry.json (пишет market/gg_fixed_geometry.py) → local_section_match.calibrated_design / "
                     "raw_fixed_power .eff_el_pct; calibrated_eta_anchor, raw_fixed_annulus_eta_anchor (политропные КПД турбин ГГ и "
                     "СТ); сверка - market/gg_match_margin.json → winner.models.calibrated / raw .eff_el (запись gg_match: eta_p / "
                     "eta_p_model, обороты подбираются); компрессор - market/gg_warnings.json → models.calibrated "
                     ".axial_compressor_stages_fixed_in_matching, .centrifugal_eta_used, .centrifugal_eta_internal"),
        archive82=dict(n=len(arc), min=arc[0], median=statistics.median(arc), max=arc[-1],
                       src="market/fit_screen.csv → eta_el_model_pct (82 рекуперативных варианта)"),
        kv3_eps=dict(min=eps[0], max=eps[-1], src="market/gg_redesign_cycles.json → selected.*.spec.eps"))


def sens_runs(pp):
    """чувствительности точки простого цикла: ключ -> (цепочка, точка паспорта); порядок ключей - порядок записи в итог"""
    out = {"L0_comp_minus_0.012": (Chain("L0", d_comp=SENS["comp"]), pp),
           "L0_U_x0.9": (Chain("L0", kU=SENS["U"]), pp),
           "L1_U_x0.9": (Chain("L1", kU=SENS["U"]), pp),
           "L0_cool_K": (Chain("L0", cool="K"), pp),
           "cal_kv3_turb": (Chain("cal", turb=tuple(claim()["gg1"]["eta_turb_calibrated"])), pp),
           "L1_cool_K": (Chain("L1", cool="K"), pp)}
    if pp["rpm_alt"]:                  # частоты валов спорны (Saturn 20 MD): уровень 1 при другой их принадлежности
        for key in ("L1", "L1raw"):
            out[f"{key}_rpm_alt"] = (Chain(key), dict(pp, rpm=pp["rpm_alt"]))
    if pp["air_printed_kg_s"]:
        out["L0_air_printed"] = (Chain("L0", air="printed"), pp)
    return out


def run(ids=None):
    import glob
    pairs = F.eta_gen_pairs(sorted(glob.glob(os.path.join(FLEET, "*.json"))))
    pps = [passport(m, pairs) for m in MACHINES if ids is None or m["id"] in ids]
    recs = []
    for pp in pps:
        row = dict(passport={k: v for k, v in pp.items()}, chains={}, sens={})
        if pp["recup"]:
            kv_eps = claim()["kv3_eps"]["max"]
            for key in ("cal", "L0", "L1", "L1raw"):
                row["chains"][key] = recup_block(key, pp, kv_eps)
            row["chains"]["family"] = dict(status="не считается", reason="gtu_family рекуперативные установки не считает (RECUP)")
        else:
            for key in CHAINS:
                row["chains"][key] = Chain(key).solve(pp)
            for key, (ch, p) in sens_runs(pp).items():
                row["sens"][key] = ch.solve(p)
            row["structure_vs_gtu_cycle"] = {k: structure_vs_gtu_cycle(pp, row["chains"][k]) for k in ("L0", "L1", "L1raw")}
            row["structure_vs_gtu_cycle"]["L0_cool_K"] = structure_vs_gtu_cycle(pp, row["sens"]["L0_cool_K"])
        recs.append(row)
    return pps, recs


def summarize(recs):
    simple = [r for r in recs if not r["passport"]["recup"]]
    out = {}
    for key in CHAINS:
        ok = [r for r in simple if r["chains"][key].get("status") == "ok"]
        sel = dict(all_simple=ok, independent=[r for r in ok if not r["passport"]["id"].startswith("taurus60")])
        out[key] = {k: dict(d_eta_pp=stats([r["chains"][key]["d_eta_pp"] for r in v]),
                            d_EGT_K=stats([r["chains"][key]["d_EGT_K"] for r in v]),
                            d_W_exh_pct=stats([r["chains"][key]["d_W_exh_pct"] for r in v]),
                            ids=[r["passport"]["id"] for r in v]) for k, v in sel.items()}
    sens, paired = {}, {}
    for k, base in SENS_BASE.items():
        v = [r["sens"][k]["d_eta_pp"] for r in simple if r["sens"].get(k, {}).get("status") == "ok"]
        sens[k] = stats(v)
        # «было → стало» на одних и тех же точках: основная запись цепочки и чувствительность решены обе
        pr = [(r["passport"]["id"], r["chains"][base]["d_eta_pp"], r["sens"][k]["d_eta_pp"]) for r in simple
              if r["sens"].get(k, {}).get("status") == "ok" and r["chains"][base].get("status") == "ok"]
        paired[k] = dict(base_chain=base, ids=[i for i, _, _ in pr], base=stats([a for _, a, _ in pr]),
                         sens=stats([b for _, _, b in pr]), shift=stats([b - a for _, a, b in pr]))
    out["sensitivity_L0_L1_d_eta_pp"] = sens
    out["sensitivity_paired_d_eta_pp"] = paired
    # устройство ядра: gtu_cycle минус ядро при той же T41 (structure_vs_gtu_cycle) - по схеме валов и классу охлаждения
    grp = dict(single_K=lambda v: v["shafts"] == "single" and v["xr"] > 0,
               single_no_rotor_air=lambda v: v["shafts"] == "single" and not v["xr"] > 0, two=lambda v: v["shafts"] == "two")
    st = {}
    for k in ("L0", "L1", "L1raw", "L0_cool_K"):
        vals = [(r["passport"]["id"], r["structure_vs_gtu_cycle"][k]) for r in simple if r.get("structure_vs_gtu_cycle", {}).get(k)]
        st[k] = {g: dict(d_vs_core_pp=stats([v["d_vs_core_pp"] for _, v in vals if f(v)]), ids=[i for i, v in vals if f(v)])
                 for g, f in grp.items()}
    # охлаждение «всем класс K» при записи gtu_cycle (воздух ротора работает): сдвиг L0_cool_K плюс разность устройства в той же T41
    # (оценка - в той же T41, а не в той же мощности)
    v = [r["sens"]["L0_cool_K"]["d_eta_pp"] + r["structure_vs_gtu_cycle"]["L0_cool_K"]["d_vs_core_pp"] for r in simple
         if r["sens"].get("L0_cool_K", {}).get("status") == "ok" and r.get("structure_vs_gtu_cycle", {}).get("L0_cool_K")]
    st["L0_cool_K_gtu_cycle_estimate_d_eta_pp"] = stats(v)
    for k in ("L0", "L1", "L1raw"):
        v = [r["chains"][k]["d_eta_pp"] + r["structure_vs_gtu_cycle"][k]["d_vs_core_pp"] for r in simple
             if r.get("structure_vs_gtu_cycle", {}).get(k)]
        st[f"{k}_gtu_cycle_estimate_d_eta_pp"] = stats(v)
    out["structure_vs_gtu_cycle"] = st
    return out


def l1_anchor():
    """опорная ступень привязки уровня 1 (meanline_l1.ax_reference): высота лопаток, потеря на радиальный зазор, сдвиг AX_SHIFT -
    чтобы видеть, к каким лопаткам привязан уровень КПД осевой турбины уровня 1"""
    ref = ML.ax_reference()
    E = FS._E()
    b = E.bfrac(0.02)
    U, Dm, psi, phi = 400.0, 0.6, 1.2, 0.5
    n = 60 * U / (math.pi * Dm)
    r = ML.ax_turbine(1273.15, 1.2e6, b, 30.0, U, n, psi * U * U, 1, phi, ref["zn"], ref["zt"], shift=0.0)
    r0 = ML.ax_turbine(1273.15, 1.2e6, b, 30.0, U, n, psi * U * U, 1, phi, ref["zn"], ref["zt"], k_cl=0.0, shift=0.0)
    st = r["stages"][0]
    return dict(shift=ML.ax_shift(), target=ref["target"], eta_p_model=ref["eta_p_model"], H2_m=st["H2"], H3_m=st["H3"],
                k_cl_m=st["k_cl"], d_eta_tc=st["d_eta_tc"], eta_p_model_no_clearance=r0["eta_p_model"], M2=st["M2"],
                src="meanline_l1.ax_reference / ax_turbine: ψ 1,2, φ 0,5, U 400 м/с, Dm 0,6 м, T0 1273 K, p0 1,2 МПа, 30 кг/с")


# число KV-3 -> ближайшая цепочка здесь (запись market/gg_match.section: 'calibrated' - eta_p, 'raw' - eta_p_model; число 'raw'
# файла gg_fixed_geometry.json - пересчёт потерь рядов на замороженной проточной части, сверка с gg_match - CLAIM_GG_MATCH)
CLAIM_CHAIN = (("calibrated", "eff_el_calibrated_pct", "L1"), ("raw", "eff_el_raw_pct", "L1raw"))
CLAIM_GG_MATCH = {"calibrated": "eff_el_gg_match_calibrated_pct", "raw": "eff_el_gg_match_raw_pct"}
BAND_SAMPLE = "independent"      # полосы ошибки всех цепочек - по одной выборке: без Taurus 60 GS и MD (сравниваемая машина)
# пороги отличия от нуля: две ско ошибки модели; 2·√2 ско - разность двух независимых ошибок модели с одним ско (на KV-3 и на
# Taurus 60 GS): ско разности √2·σ
K2SD, K2SQ2SD = 2.0, 2.0 * math.sqrt(2.0)
CMP = {True: "больше", False: "меньше"}
IC_KIND = {"воздух": "воздух-воздух"}                   # промохладитель KV-3 по охлаждающей среде (decoded.compressor.intercool)
ORD_GEN = {1: "первой", 2: "второй", 3: "третьей", 4: "четвёртой"}
MD = os.path.join(HERE, "l1_on_oem_passports.md")
MD_BEGIN = "<!-- l04-conclusion:begin — раздел пишет l1_on_oem_passports.py (md_conclusion) из итога; правка вручную перезапишется -->"
MD_END = "<!-- l04-conclusion:end -->"


def _n(x, d=2, sign=True):
    """число для текста: десятичная запятая, минус U+2212"""
    s = f"{x:+.{d}f}" if sign else f"{x:.{d}f}"
    return s.replace("-", "−").replace(".", ",")


def _name(pp):
    """короткое имя машины для текста: модель и исполнение («SGT-100 MD 5,7»)"""
    v = str(pp["variant"]).replace(" MW", "").replace(".", ",")
    m = re.sub(r"\s*\(.*?\)", "", str(pp["model"]))
    return f"{m} {v}"


def _pair(fl):
    return f"обе {CMP[fl[0]]}" if fl[0] == fl[1] else f"{CMP[fl[0]]} / {CMP[fl[1]]}"


def verdict(recs, summ, cl):
    """заявленное преимущество KV-3 против паспорта Taurus 60 GS (оценка). Числа KV-3 посчитаны моделью уровня 1 (ядро воронки
    + meanline_l1.ax_turbine; запись - см. CLAIM_CHAIN и докстроку модуля), поэтому «KV-3 минус Taurus 60 GS той же моделью» -
    только calibrated/L1 и raw/L1raw (claim). Разности KV-3 с Taurus 60 GS по cal и L0 смешивают две модели (cross_model) и в
    вывод не входят; полосы ошибки cal, family, L0 - для сведения (bands). conclusion - предложения вывода, собранные из полей
    этого же словаря (их же пишет md_conclusion в md)."""
    t60 = next(r for r in recs if r["passport"]["id"] == "taurus60:GS")
    gs_pass = t60["passport"]["eff_pct"]
    byid = {r["passport"]["id"]: r for r in recs}
    bands = {}
    for key in CHAINS:
        s, a = summ[key][BAND_SAMPLE]["d_eta_pp"], summ[key]["all_simple"]["d_eta_pp"]
        ids = summ[key][BAND_SAMPLE]["ids"]
        c = t60["chains"][key]
        # без точки с наибольшей по модулю ошибкой (одна точка может задавать ско - проверка, не держится ли вывод на ней)
        worst = max(ids, key=lambda i: abs(byid[i]["chains"][key]["d_eta_pp"]))
        s1 = stats([byid[i]["chains"][key]["d_eta_pp"] for i in ids if i != worst])
        bands[key] = dict(sample=BAND_SAMPLE, n=s["n"], band_pp=[s["min"], s["max"]], bias_pp=s["bias"], sd_pp=s["sd"],
                          max_abs_pp=s["max_abs"], ids=ids,
                          all_simple=dict(n=a["n"], band_pp=[a["min"], a["max"]], bias_pp=a["bias"], sd_pp=a["sd"]),
                          without_max_abs=dict(dropped=worst, dropped_name=_name(byid[worst]["passport"]), n=s1["n"],
                                               band_pp=[s1["min"], s1["max"]], bias_pp=s1["bias"], sd_pp=s1["sd"]),
                          taurus60_gs_model_pct=c.get("eta_iface_pct"), taurus60_gs_err_pp=c.get("d_eta_pp"))
    claim_rows = {}
    for form, fld, key in CLAIM_CHAIN:
        kv = cl["gg1"][fld]
        c = t60["chains"][key]
        b = bands[key]
        b1 = b["without_max_abs"]
        sd, sd1 = b["sd_pp"], b1["sd_pp"]
        adv = kv - gs_pass
        like = kv - c["eta_iface_pct"]
        hi_all = b["all_simple"]["band_pp"][1]
        res7, res_all = adv - b["band_pp"][1], adv - hi_all

        def tests(x, sd=sd, sd1=sd1):
            """[> 2 ско, > 2 ско без точки, > 2·√2 ско, > 2·√2 ско без точки]"""
            return [bool(x - K2SD * sd > 0), bool(x - K2SD * sd1 > 0), bool(x > K2SQ2SD * sd), bool(x > K2SQ2SD * sd1)]
        kvm = cl["gg1"].get(CLAIM_GG_MATCH[form])
        likem = None if kvm is None else kvm - c["eta_iface_pct"]
        claim_rows[form] = dict(
            kv3_pct=kv, kv3_src=f"claim.gg1.{fld}", chain=key, taurus60_gs_passport_pct=gs_pass,
            taurus60_gs_model_pct=c["eta_iface_pct"], taurus60_gs_err_pp=c["d_eta_pp"],
            adv_vs_passport_pp=adv, like_for_like_adv_pp=like,
            tool_err_band_pp=b["band_pp"], tool_err_bias_pp=b["bias_pp"], tool_err_sd_pp=sd, tool_err_n=b["n"],
            tool_err_n_all_simple=b["all_simple"]["n"],
            adv_minus_worst_optimism_pp=res7, adv_minus_worst_optimism_all_simple_pp=res_all,
            claimed_above_worst_optimism=bool(res7 > 0),
            # остаток «заявка минус наибольший оптимизм» (n точек / все точки) против ско: по n точкам и без точки с наибольшей ошибкой
            worst_optimism_residual_above_sd=[bool(res7 > sd), bool(res_all > sd)],
            worst_optimism_residual_above_sd_without_max_abs=[bool(res7 > sd1), bool(res_all > sd1)],
            adv_minus_bias_pp=adv - b["bias_pp"],
            two_sd_pp=K2SD * sd, two_sqrt2_sd_pp=K2SQ2SD * sd,
            like_for_like_above_2sd=tests(like)[0], like_for_like_above_2sqrt2sd=tests(like)[2],
            without_max_abs=dict(dropped=b1["dropped"], dropped_name=b1["dropped_name"], n=b1["n"], sd_pp=sd1,
                                 adv_minus_bias_pp=adv - b1["bias_pp"], two_sd_pp=K2SD * sd1, two_sqrt2_sd_pp=K2SQ2SD * sd1,
                                 like_for_like_above_2sd=tests(like)[1], like_for_like_above_2sqrt2sd=tests(like)[3]),
            # сверка записи числа KV-3: то же, но число KV-3 - запись market/gg_match (gg_match_margin.json)
            kv3_gg_match_pct=kvm, like_for_like_gg_match_pp=likem,
            gg_match_same_tests=None if likem is None else tests(likem) == tests(like))
    cross = {}
    for key in ("cal", "L0"):
        c = t60["chains"][key]
        cross[key] = dict(taurus60_gs_model_pct=c["eta_iface_pct"], taurus60_gs_err_pp=c["d_eta_pp"],
                          kv3_minus_taurus60_model_pp=[cl["gg1"][f] - c["eta_iface_pct"] for _, f, _ in CLAIM_CHAIN],
                          like_for_like=False)
    likes = [v["like_for_like_adv_pp"] for v in claim_rows.values()]
    above = [v["like_for_like_above_2sd"] for v in claim_rows.values()]
    above1 = [v["without_max_abs"]["like_for_like_above_2sd"] for v in claim_rows.values()]
    above22 = [v["like_for_like_above_2sqrt2sd"] for v in claim_rows.values()]
    above22_1 = [v["without_max_abs"]["like_for_like_above_2sqrt2sd"] for v in claim_rows.values()]
    yn = {True: "да", False: "нет"}
    checks = ", ".join(f"{f} — {yn[a]} / {yn[b]}" for f, a, b in zip(claim_rows, above, above1))
    checks22 = ", ".join(f"{f} — {yn[a]} / {yn[b]}" for f, a, b in zip(claim_rows, above22, above22_1))
    if all(above22) and all(above22_1):
        concl = "это больше 2·√2 ско ошибки модели на паспортах серийных машин во всех проверках — преимущество от нуля отличается"
        short = "это больше ошибки модели на паспортах серийных машин"
    elif any(above) or any(above1):
        concl = (f"больше двух ско ошибки модели на паспортах (выборка {BAND_SAMPLE} / без точки с наибольшей ошибкой): {checks}; "
                 f"больше 2·√2 ско (разность двух ошибок модели): {checks22} — надёжно от нуля не отличается")
        short = "надёжно от ошибки модели на паспортах серийных машин это не отличается"
    else:
        concl = ("это меньше двух ско ошибки модели на паспортах серийных машин — преимущество расчётом не подтверждено и не "
                 "опровергнуто")
        short = "это в пределах ошибки модели на паспортах серийных машин"
    g = cl["gg1"]
    eta_c_t60 = t60["chains"]["L1"]["aux"]["eta_c"]
    # промохладитель KV-3 (claim.gg1.intercooler) и паспортные машины с промохладителем (passport.intercooler)
    ic = g.get("intercooler")
    ic_pass = [_name(r["passport"]) for r in recs if r["passport"].get("intercooler")]
    ic_txt = (f"промохладитель {IC_KIND.get(ic['kind'], ic['kind'])} после {ORD_GEN[ic['after_axial_stage']]} из них " if ic else "")
    ic_unchecked = bool(ic) and not ic_pass
    ic_where = (f"промохладителя нет ни у одной из {len(recs)} паспортных машин" if not ic_pass else
                "промохладитель есть у " + ", ".join(ic_pass))
    comp = (f"компрессор в моделях разный: у KV-3 — осевые ступени ({g['comp_axial_stages']}), {ic_txt}и центробежная ступень "
            f"уровня 1 с политропным КПД {_n(g['comp_centrifugal_eta'], 3, False)} (по внутренней модели "
            f"{_n(g['comp_centrifugal_eta_internal'], 3, False)}), у Taurus 60 GS — осевые ступени ({t60['passport']['n_comp']}) "
            f"по формуле уровня 0 с КПД {_n(eta_c_t60, 3, False)}")
    unchecked = ("рекуперативная часть и промохладитель на серийной машине не проверены: " + ic_where if ic_unchecked else
                 "рекуперативная часть на серийной машине не проверена")
    lo, hi = min(likes), max(likes)
    if lo > 0:
        head = (f"По нашей модели уровня 1 КПД KV-3 на клеммах на {_n(lo, 1, False)}…{_n(hi, 1, False)} п. п. выше, чем у "
                "Taurus 60 GS, посчитанного той же моделью турбин и тем же ядром цикла (оценка)")
    else:
        head = (f"По нашей модели уровня 1 разность КПД KV-3 на клеммах и Taurus 60 GS, посчитанного той же моделью турбин и тем же "
                f"ядром цикла, — {_n(lo, 1)}…{_n(hi, 1)} п. п. (оценка)")
    out = dict(
        claim=claim_rows, bands=bands, cross_model=cross,
        cross_model_note="KV-3 посчитан моделью уровня 1, Taurus 60 GS здесь — цепочкой cal или L0: разность смешивает две модели, "
                         "ошибка модели на Taurus 60 GS не вычитается; это не сравнение той же моделью. Чтобы сравнить по cal и L0, "
                         "нужно пересчитать сам KV-3 этими цепочками (не сделано). Числа KV-3 записаны market/gg_fixed_geometry.py "
                         "(claim.gg1.src)",
        same_model_scope=f"одна модель турбин (meanline_l1.ax_turbine, Kacker & Okapuu) и одно ядро цикла; {comp} (осевой модели "
                         "уровня 1 нет); у KV-3 рекуператор, у Taurus 60 GS — нет"
                         + (f"; промохладитель KV-3: эффективность {_n(ic['eps'], 2, False)}, потеря полного давления "
                            f"{_n(ic['dp'] * 100, 0, False)} %, вентилятор {_n(ic['fan_kW'], 1, False)} кВт (claim.gg1.intercooler), "
                            f"{ic_where}" + (" — этот блок паспортами не проверен" if ic_unchecked else "") if ic else ""),
        publish=dict(
            like_for_like_range_pp=[lo, hi], like_for_like_above_2sd_any=any(above),
            like_for_like_above_2sd_without_max_abs=above1,
            like_for_like_above_2sqrt2sd=above22, like_for_like_above_2sqrt2sd_without_max_abs=above22_1,
            rule="разность «KV-3 минус Taurus 60 GS» той же моделью уровня 1: calibrated — L1 (eta_p), raw — L1raw (eta_p_model); "
                 "сравнивается с двумя ско ошибки этой модели на паспортах (выборка independent и без точки с наибольшей ошибкой) "
                 "и с 2·√2 ско (разность двух независимых ошибок модели с одним ско); отличие от нуля — только если разность больше "
                 "2·√2 ско во всех проверках; оценка",
            checks=concl,
            text=f"{head}; {comp}; {short}; {unchecked}",
            intercooler_unchecked=ic_unchecked, passports_with_intercooler=ic_pass, n_passports=len(recs),
            note="рекуперативная часть (у KV-3 рекуператор) на паспорте не проверена: Mercury 50 — единственная рекуперативная "
                 "машина, её степень регенерации не опубликована (records[mercury50:GS])"
                 + (f"; промохладитель KV-3 не проверен: {ic_where} (records[*].passport.intercooler)" if ic_unchecked else "")))
    out["conclusion"] = conclusion(out, t60, summ, cl)
    return out


def conclusion(v, t60, summ, cl):
    """предложения раздела «Вывод для заявки KV-3»: каждое число и каждое «больше/меньше» - из полей вердикта и сводки"""
    rows = v["claim"]
    it = list(rows.items())
    out = []
    out.append("Разность КПД KV-3 и Taurus 60 GS той же моделью (like_for_like_adv_pp, оценка): "
               + ", ".join(f"{f} ({r['chain']}) {_n(r['like_for_like_adv_pp'])}" for f, r in it) + " п. п.")
    out.append(f"Порог «две ско ошибки модели» на паспортах выборки {BAND_SAMPLE}: "
               + "; ".join(f"{f} {_n(r['like_for_like_adv_pp'])} — {CMP[r['like_for_like_above_2sd']]} "
                           f"{_n(r['two_sd_pp'], 2, False)} (ско {_n(r['tool_err_sd_pp'], 2, False)}, {r['tool_err_n']} точек)"
                           for f, r in it) + ".")
    out.append("Без точки с наибольшей ошибкой: "
               + "; ".join(f"{f} {_n(r['like_for_like_adv_pp'])} — {CMP[r['without_max_abs']['like_for_like_above_2sd']]} "
                           f"{_n(r['without_max_abs']['two_sd_pp'], 2, False)} (без {r['without_max_abs']['dropped_name']}: ско "
                           f"{_n(r['without_max_abs']['sd_pp'], 2, False)}, {r['without_max_abs']['n']} точек)" for f, r in it) + ".")
    out.append("В разности «KV-3 минус Taurus 60 GS» две ошибки модели (на KV-3 и на Taurus 60 GS); если они независимы и с одним "
               "ско, ско разности в √2 раз больше и порог — 2·√2 ско: "
               + "; ".join(f"{f} {_n(r['like_for_like_adv_pp'])} — {CMP[r['like_for_like_above_2sqrt2sd']]} "
                           f"{_n(r['two_sqrt2_sd_pp'], 2, False)} ({r['tool_err_n']} точек) и "
                           f"{CMP[r['without_max_abs']['like_for_like_above_2sqrt2sd']]} "
                           f"{_n(r['without_max_abs']['two_sqrt2_sd_pp'], 2, False)} (без "
                           f"{r['without_max_abs']['dropped_name']})" for f, r in it) + ".")
    p = v["publish"]
    tests = [p["like_for_like_above_2sd_without_max_abs"], [r["like_for_like_above_2sd"] for _, r in it]]
    dep = []
    if any(a != b for a, b in zip(*tests)):
        dep.append("от одной точки (" + ", ".join(sorted({r["without_max_abs"]["dropped_name"] for _, r in it})) + ")")
    if any(len(set(t)) > 1 for t in tests):
        dep.append("от записи модели потерь (calibrated или raw)")
    out.append("Итог: " + p["checks"] + (("; ответ по двум ско зависит " + " и ".join(dep)) if dep else "") + ".")
    out.append("Заявка против паспорта (adv_vs_passport_pp): "
               + ", ".join(f"{f} {_n(r['adv_vs_passport_pp'])}" for f, r in it)
               + " п. п.; в ней оптимизм модели уровня 1 на самом Taurus 60 GS: "
               + ", ".join(f"{_n(r['taurus60_gs_err_pp'])} ({r['chain']})" for f, r in it) + " п. п.")
    out.append("За вычетом наибольшего оптимизма модели на других машинах (adv_minus_worst_optimism_pp, по выборке "
               f"{BAND_SAMPLE} / по всем точкам простого цикла) остаётся: "
               + "; ".join(f"{f} {_n(r['adv_minus_worst_optimism_pp'])} / {_n(r['adv_minus_worst_optimism_all_simple_pp'])} "
                           f"({r['tool_err_n']} / {r['tool_err_n_all_simple']} точек) — {_pair(r['worst_optimism_residual_above_sd'])} "
                           f"ско по выборке ({_n(r['tool_err_sd_pp'], 2, False)}) и "
                           f"{_pair(r['worst_optimism_residual_above_sd_without_max_abs'])} ско без "
                           f"{r['without_max_abs']['dropped_name']} ({_n(r['without_max_abs']['sd_pp'], 2, False)})"
                           for f, r in it) + ".")
    gm = [(f, r) for f, r in it if r["kv3_gg_match_pct"] is not None]
    if gm:
        same = all(r["gg_match_same_tests"] for _, r in gm)
        out.append("Сверка записи чисел KV-3 (claim.gg1.src): "
                   + "; ".join(f"{f} {_n(r['kv3_pct'], 2, False)} (gg_fixed_geometry.json) и {_n(r['kv3_gg_match_pct'], 2, False)} "
                               f"(gg_match_margin.json), разность той же моделью {_n(r['like_for_like_adv_pp'])} и "
                               f"{_n(r['like_for_like_gg_match_pp'])}" for f, r in gm)
                   + (" — проверки двух и 2·√2 ско дают тот же ответ." if same else " — проверки двух и 2·√2 ско дают другой ответ."))
    cm, bd = v["cross_model"], v["bands"]
    out.append("Разности KV-3 с Taurus 60 GS по "
               + " и ".join(f"{k} ({_n(min(c['kv3_minus_taurus60_model_pp']))}…{_n(max(c['kv3_minus_taurus60_model_pp']))})"
                            for k, c in cm.items())
               + " (cross_model) смешивают две модели: KV-3 этими цепочками не считался, поэтому и их полосы ошибки ("
               + ", ".join(f"{k} {_n(bd[k]['band_pp'][0])}…{_n(bd[k]['band_pp'][1])}" for k in cm)
               + ") к числам KV-3 не применимы; чтобы сравнить по ним, нужно пересчитать сам KV-3 этими цепочками — не сделано.")
    sh = summ["sensitivity_paired_d_eta_pp"]["cal_kv3_turb"]["shift"]
    ca = t60["chains"]["cal"]["aux"]
    tk = cl["gg1"]["eta_turb_calibrated"]
    if sh:
        out.append(f"Часть преимущества — допущения KV-3: политропный КПД турбин GG1 {_n(tk[0], 3, False)} / {_n(tk[1], 3, False)} "
                   f"против калибровки T60 {_n(ca['eta_gg'], 3, False)} / {_n(ca['eta_pt'], 3, False)} (ГГ / СТ); у цепочки cal "
                   f"на серийных точках это {_n(sh['min'])}…{_n(sh['max'])} п. п. к каждой точке "
                   "(summary.sensitivity_paired_d_eta_pp.cal_kv3_turb.shift).")
    out.append(v["same_model_scope"][0].upper() + v["same_model_scope"][1:]
               + "; рекуперативная часть паспортом не подтверждена (Mercury 50 — степень регенерации не опубликована).")
    return out


def md_conclusion(res):
    """раздел md «Вывод для заявки KV-3» из итога (res - словарь l1_on_oem_passports.json): таблица, пункты verdict.conclusion,
    фраза для публикации verdict.publish.text"""
    v = res["verdict"]
    it = list(v["claim"].items())
    L = [MD_BEGIN, "## Вывод для заявки KV-3", "",
         "Той же моделью, что и KV-3 (`verdict.claim`; полосы ошибки — выборка `independent`). Таблица и пункты записаны скриптом "
         "из итога (`verdict.conclusion`, `verdict.publish.text`); тест сверяет раздел с JSON.", "",
         "| число KV-3, % | цепочка | Taurus 60 GS: модель / паспорт, % | ошибка модели на Taurus 60 GS, п. п. | KV-3 минус "
         "Taurus 60 GS той же моделью, п. п. | ско ошибки модели, п. п. (точек; без точки с наибольшей ошибкой) | 2 ско / 2·√2 ско, "
         "п. п. (без точки) | заявка минус наибольший оптимизм модели, п. п. (выборка / все точки) |",
         "|---|---|---|---:|---:|---|---|---|"]
    for f, r in it:
        w = r["without_max_abs"]
        L.append(f"| {f} {_n(r['kv3_pct'], 2, False)} | {r['chain']} | {_n(r['taurus60_gs_model_pct'], 2, False)} / "
                 f"{_n(r['taurus60_gs_passport_pct'], 2, False)} | {_n(r['taurus60_gs_err_pp'])} | {_n(r['like_for_like_adv_pp'])} | "
                 f"{_n(r['tool_err_sd_pp'], 2, False)} ({r['tool_err_n']}; без {w['dropped_name']} — {_n(w['sd_pp'], 2, False)}, "
                 f"{w['n']}) | {_n(r['two_sd_pp'], 2, False)} / {_n(r['two_sqrt2_sd_pp'], 2, False)} "
                 f"({_n(w['two_sd_pp'], 2, False)} / {_n(w['two_sqrt2_sd_pp'], 2, False)}) | "
                 f"{_n(r['adv_minus_worst_optimism_pp'])} / {_n(r['adv_minus_worst_optimism_all_simple_pp'])} |")
    L.append("")
    L += [f"- {s}" for s in v["conclusion"]]
    adv = [r["adv_vs_passport_pp"] for _, r in it]
    cal_hi = max(v["cross_model"]["cal"]["kv3_minus_taurus60_model_pp"])
    L += ["", f"**Публиковать:** «{v['publish']['text']}».", "",
          f"Не публиковать «+{_n(sum(adv) / len(adv), 0, False)} п. п.» (заявка против паспорта, {_n(min(adv))}…{_n(max(adv))}) и "
          f"«1…5 п. п.»: верхняя граница прежней формулировки ({_n(cal_hi)}) получена вычитанием числа другой модели (cal) и "
          "сравнением той же моделью не является.", MD_END]
    return "\n".join(L)


def write_md(res, path=MD):
    """заменить в md раздел между MD_BEGIN и MD_END на md_conclusion(res)"""
    s = open(path, encoding="utf-8").read()
    i, j = s.find(MD_BEGIN), s.find(MD_END)
    if i < 0 or j < i:
        raise ValueError(f"{path}: нет меток раздела вывода")
    s = s[:i] + md_conclusion(res) + s[j + len(MD_END):]
    open(path, "w", encoding="utf-8").write(s)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--ids", nargs="*")
    a = ap.parse_args(argv)
    pps, recs = run(a.ids)
    summ = summarize(recs) if not a.ids else None
    cl = claim()
    ver = verdict(recs, summ, cl) if summ else None
    files = [os.path.join(GTU, p) for p in ("gtu_cycle.py", "gtu_family.py", "gtu_study_results.json", "funnel/funnel_space.py",
                                            "funnel/make_model.py", "funnel/meanline_l1.py", "market/gg_fixed_geometry.json",
                                            "market/fit_screen.csv", "market/gg_redesign_cycles.json",
                                            "market/gg_match_margin.json", "market/gg_warnings.json", *IC_FILES.values())]
    files += sorted({os.path.join(FLEET, m["file"]) for m in MACHINES}) + [os.path.abspath(__file__)]
    res = dict(
        task="L04: цепочка оценки концепций KV на серийных машинах с паспортами (оценка)",
        date=datetime.date.today().isoformat(),
        software="python " + sys.version.split()[0] + ", cantera " + __import__("cantera").__version__,
        inputs=[dict(file=os.path.relpath(f, GTU), sha256=_sha(f)) for f in files],
        method=dict(cal="gtu_study_results.json → T60 (КПД узлов, охлаждение 4,5 % + 4,5 %), двухвальная схема, funnel_space._core",
                    family="gtu_family._run: gtu_cycle.cycle, eta_pc 0,855, турбины 0,865/0,885, классы U/N/K",
                    L0=f"funnel_space: eta_comp('О'), eta_axial(ψ) при U ГГ {U_GG:g} и СТ {U_PT:g} м/с, ca/U {PHI_T}, классы U/N/K, "
                       "паспортные ступени и схема валов",
                    L1="как L0, турбины - meanline_l1.ax_turbine при паспортной частоте (Dm = 60U/(πn)), φ 0,5, Цвейфель при H/b 1,3; "
                       "КПД турбины - eta_p (с привязкой AX_SHIFT), как у числа KV-3 'calibrated'",
                    L1raw="как L1, КПД турбины - eta_p_model (без привязки), как у числа KV-3 'raw' (market/gg_match.section)",
                    structure="structure_vs_gtu_cycle: gtu_cycle.cycle в T41 и при КПД узлов решения (одновальная - без потери "
                              "переходного канала); у одновального ядра funnel_space._core воздух охлаждения ротора подмешивается "
                              "за турбиной и работы не даёт, у gtu_cycle - работает в силовой турбине",
                    point="π и расход выхлопа - паспорт; расход воздуха = выхлоп / 1,017 (gtu_family.FAR); мощность на валу = "
                          "паспорт / КПД генератора с редуктором (gtu_family.eta_gen_of); T41 - под мощность; КПД сравнивается на "
                          "стыке пакета (клеммы у генератора, вал у привода); КПД паспорта = 360 000 / удельный расход тепла",
                    strength_l1="не прогонялась: нужны размеры дисков и лопаток, их нет в открытых паспортах"),
        assumptions=dict(U_gg_m_s=U_GG, U_pt_m_s=U_PT, phi_t=PHI_T, l1_zweifel_ar=ML.AX_REF_AR, classes=CLASSES, sens=SENS,
                         t41_above_class_note=f"T41 выше 1200 °C - класс K за пределом (above_class), счёт до {T41_MAX_K_EXTRAP:g} °C"),
        claim=cl, l1_anchor=l1_anchor(), records=recs, summary=summ, verdict=ver)
    json.dump(res, open(a.out, "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
    if ver and os.path.abspath(a.out) == OUT:          # раздел вывода в md - из записанного итога (те же числа, что в JSON)
        write_md(json.load(open(OUT, encoding="utf-8")))
    for r in recs:
        p = r["passport"]
        line = f"{p['id']:14s} паспорт {p['eff_pct']:.2f} %, {p['EGT_C']:.0f} °C |"
        for k, c in r["chains"].items():
            if "eps_kv3" in c:
                c = c["eps_kv3"]
            if c.get("status") == "ok":
                line += f" {k}: {c['eta_iface_pct']:.2f} ({c['d_eta_pp']:+.2f} п. п.) {c['EGT_C']:.0f} °C T41 {c['T41_C']:.0f} |"
            else:
                line += f" {k}: — |"
        print(line)
    if ver:
        print(json.dumps(ver, ensure_ascii=False, indent=1, default=float))
    return res


if __name__ == "__main__":
    main()
