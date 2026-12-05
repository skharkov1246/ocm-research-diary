"""v2.2 (04.12.2026): стык сборного ротора газогенератора (ген rjoint) и продувка полостей дисков турбин (статья цикла).

Основание - тепловой расчёт дисков уровня 2 v3.2 (routes/gtu/platform/fea/README.md, «Тепловой расчёт диска»;
routes/gtu/funnel/README.md, уровень 2 v3.2, «Следствие 1» и «Следствие 2»):
  * диск турбины газогенератора с отверстием 0,2 R не проходит ни у одного из 47 вариантов (запас 0,882-0,903): сквозной
    центральной стяжки через горячие диски нет - стяжка кончается в цапфе диска; стяжка, кончающаяся в цапфе 1-го диска, 2-й не
    держит, а parts_model считал у сборного ротора одну центральную стяжку и ни одного стыка между дисками;
  * без продувки полостей проходят 28 вариантов из 50, ресурс диска падает до 44 ч - продувка обязательна, а в цикле процесса
    её отдельной статьёй не было (только утечка xl 0,015 и охлаждение по классу; входит ли продувка в xl, основание xl не говорит).

Ген rjoint (process_space) - стык сборного ротора (join «сборный»; при «сварке» и «заодно» ротор и так одна деталь, ген не действует):
  «стяжка до цапфы»  - стяжка через колёса компрессора кончается в цапфе 1-го диска турбины (горячие диски без отверстия); при
                       двух и более горячих дисках между ними - Hirth + болты по окружности (V22['rjoint_hot']);
  «Hirth + болты»    - без стяжки: каждое колесо и диск - на торцевых зубьях Hirth с кольцом болтов на фланцах;
  «сварка трением»   - горячие диски сварены в барабан (стяжка - до цапфы барабана); только пары сплавов каталога (WELD_PAIRS);
  «блиск»            - ступени турбины одной отливкой (печатью) с цапфой; только цельные колёса (блиски) и предел размера литья.
Продувка: доля воздуха на диск - как в тепловом расчёте (disc_thermal.PURGE_DEFAULT, решения d2 и d10), отбор - за компрессором
(d3), возврат - у обода диска в проточную часть (энтальпийный баланс, как funnel_space.axial_stages(mix=...)).
Все переключатели - V22 (по умолчанию включены; все выключены - числа v2.1: 2466 элит baseline_all - отличий 0, README процесса).
"""
import math

from . import _track as T
from . import turbine

V22 = dict(
    rjoint=True,       # ген rjoint действует: детали, крепёж, швы, масса фланцев, TRL, инструмент, правила вида стыка (False - ген
    #                    не действует: «стяжка до цапфы», т. е. прежняя центральная стяжка, и флаг стяжки СТ не ставится)
    rjoint_hot=True,   # «стяжка до цапфы» при двух и более горячих дисках: между ними Hirth + болты (False - одна стяжка, как v2.1)
    purge=True,        # продувка полостей дисков турбин - статья цикла (chain.run) и подмес за ротором ступени (turbine.chain_stages)
    # ---- ревью 04.12.2026 (решения владельца d011e1f, routes/gtu/README.md)
    purge_lost=True,   # «воздух считается потерянным»: продувка ГГ и СТ подмешивается за последней турбиной и работы не совершает
    #                    (было: продувка ГГ работала в СТ / после повторного подогрева и подмешивалась по ступеням)
    purge_cavity=True, # доля по полостям: n дисков - n + 1 полостей по PURGE_DEFAULT/2 (передняя полость охлаждаемого 1-го диска - воздух
    #                    лопаток, F1), радиальное колесо - одна задняя полость; 1-3 диска - 0,5-1 % (решение владельца). Было -
    #                    PURGE_DEFAULT на каждый диск (3 диска - 1,5 %)
    purge_pt_d12=True, # продувка СТ - отбор за 1-й ступенью компрессора (решение d12) с проверкой давления: p_отбора·(1 - BLEED_PATH_LOSS)
    #                    >= p45·(1 + CAV_MARGIN) (как disc_thermal.bleed_check; полное p45 вместо статического полости - с запасом);
    #                    не хватает - наименьшая проходящая ступень и мягкий флаг purge_pt_stage1. Было - за последней ступенью (d3)
    rj_notes=True,     # записи стыка: статус TRL - в основании; стыки радиальных колёс ГГ - «оценка, перенос с осевых дисков»; проверка
    #                    литого блиска и длина печатного - с пометкой; записи продувки: место возврата по схеме (mix_text, F23) и
    #                    основание доли с xl / xr (PURGE_SRC_RV, F15) (текст, числа не меняются; выключено - тексты v2.2)
)

RJ_TIE, RJ_HIRTH, RJ_WELD, RJ_BLISK = "стяжка до цапфы", "Hirth + болты", "сварка трением", "блиск"
RJOINTS = (RJ_TIE, RJ_HIRTH, RJ_WELD, RJ_BLISK)

# ---------------------------------------------------------------------------- стык ротора: крепёж и фланцы (оценка без источника)
ROTOR_BOLT_PITCH = 0.05    # м, шаг болтов по окружности фланца стыка ротора - оценка
ROTOR_BOLTS_MIN = 8        # наименьшее число болтов стыка - оценка
K_BC = 0.40                # диаметр окружности болтов / диаметр диска (колеса) - оценка
K_FW, K_FT = 0.04, 0.03    # радиальная ширина и осевая толщина фланца (на сторону) в долях диаметра диска - оценка
TOOL_TIE = "гидравлический натяжитель стяжного болта"          # как funnel_space.model_inputs (модуль «ротор»)
TOOL_BOLTS = "ключ с контролем вытяжки болтов фланцев ротора"
DISC_FORGED = "IN718"      # диск осевой ступени с лопатками в замках - поковка IN718 (funnel_space._parts_for_make)

# пары сплавов для сварки трением - только из каталога материалов (routes/gtu/materials/materials_catalog.json). Пары литой Ni-колесо +
# сталь 42CrMo4 (ТК) и литые Ni-сплавы между собой в каталоге нет (позиции proc-friction-weld и shaft-42CrMo-swa-friction-weld
# исключены: «в перебор KV не включать»); Ti + Ti инерционной сваркой - не проверено
WELD_PAIRS = {
    (DISC_FORGED, DISC_FORGED): dict(what="кованые диски IN718 в барабан (инерционная сварка)", status="по выдержке поиска",
                                     src="каталог tiebolt-IN718: «допускает сварку трением и электронным лучом», барабаны роторов "
                                         "компрессоров авиадвигателей - инерционная сварка 718 (apps.dtic.mil AD0869963, по выдержке "
                                         "поиска); для класса KV не подтверждено"),
}

# записи TRL вида стыка: (TRL, основание, статус)
TRL_V22 = {
    RJ_TIE: (9, "сборный ротор на стяжке с торцевыми зубьями Hirth / Curvic, стяжка кончается в цапфе диска турбины (каталог "
                "rotor-tiebolt-hirth-curvic: TRL 9 - по выдержке поиска; AD 2006-13-06 по Model 250 - 11 разрушений стяжки: "
                "обязательный контроль затяжки)", "по выдержке поиска"),
    RJ_HIRTH: (8, "торцевые зубья Hirth с кольцом болтов на фланцах дисков: в каталоге - только Hirth / Curvic со стяжкой (TRL 9); "
                  "болтовые фланцы дисков - практика авиадвигателей, в классе ГТУ до 20 МВт не подтверждено - соглашение модели для "
                  "позиций B: TRL класса - 1", "оценка"),
    RJ_WELD: (8, "барабан кованых дисков IN718 сваркой трением: авиа - TRL 9 по выдержке поиска (каталог tiebolt-IN718), для KV - "
                 "не подтверждено (скептик proc-friction-weld: «барабаны в перебор не включать» - поэтому вариант только во всём "
                 "пространстве, не в профилях) - соглашение модели для позиций B: TRL класса - 1", "оценка"),
    "сварка_вне_каталога": (6, "сварка трением пары сплавов, которой нет в каталоге (литые Ni-сплавы) - как make_model.TRL "
                               "сварка_трением_отливок 6 (не проверено)", "оценка"),
    RJ_BLISK: (5, "ступени турбины газогенератора одной отливкой с цапфой: литой блиск одной ступени - TRL 6 (D <= 0,30 м) и 5 "
                  "(0,30-0,50 м) по каталогу (по выдержке поиска); несколько ступеней одной отливкой - прецедентов в треке нет: не "
                  "выше 5", "оценка"),
}

# ---------------------------------------------------------------------------- продувка полостей дисков
PURGE_DEFAULT = 0.005      # доля G ядра на диск без охлаждения ротора, на обе грани: disc_thermal.PURGE_DEFAULT (решение d2;
#                            нижняя граница 0,5-1 %)
PURGE_F3 = 0.5 * PURGE_DEFAULT   # диск с охлаждаемыми рабочими лопатками: воздух лопаток идёт по грани F1, по F3 - PURGE_DEFAULT/2
#                                  (решение d10); радиальное колесо - одна задняя грань (как F3) - оценка
PURGE_PER_DISC = True      # на каждый диск турбины (как граничные условия disc_thermal - «на диск»); False - один диск на турбину,
#                            как в задании теплового расчёта (47 дисков ГГ + 50 СТ: итог 0,75 % G у 42 вариантов) - чувствительность
PURGE_PT_STAGE = None      # отбор продувки СТ: None - за последней ступенью компрессора (решение d3, как тепловой расчёт); k - за
#                            ступенью k + 1 (0 - за 1-й: чувствительность tcool_stage1, давление отбора не проверено) - чувствительность
PURGE_P_MARGIN = 1.10      # промежуточный отбор: давление за ступенью / давление на входе СТ не меньше 1,10 (уплотнения, трубы) - оценка
BLEED_PATH_LOSS = 0.15     # потеря давления тракта отбора продувки СТ: platform/fea/disc_thermal.BLEED_PATH_LOSS (оценка)
CAV_MARGIN = 0.05          # запас давления подачи над давлением полости: disc_thermal.CAV_MARGIN (оценка)
PURGE_IN_XLXR = False      # чувствительность (ревью 04.12.2026): продувка входит в утечку xl и охлаждение ротора xr - в цикле только
#                            превышение суммы над xl, охлаждаемые диски класса K (PURGE_F3) не считаются; False - отдельная статья
PURGE_SRC = ("disc_thermal.PURGE_DEFAULT 0,005 G ядра на диск без охлаждения ротора (решение d2, нижняя граница 0,5-1 %); у диска "
             "с охлаждаемыми лопатками - PURGE_DEFAULT/2 по грани F3 сверх воздуха лопаток (d10); радиальное колесо - PURGE_DEFAULT/2 "
             "(одна задняя грань, оценка); сумма по дискам многоступенчатой турбины - оценка; отбор - за компрессором (d3); сверх "
             "утечки xl (входит ли продувка в xl, основание xl не говорит)")
# ревью 04.12.2026 (V22['rj_notes'], F15): основание доли - с тем, что говорят xl и xr самого репозитория
PURGE_SRC_RV = ("доли по полостям дисков (purge_cavity: PURGE_DEFAULT/2 на полость, 1-3 диска - 0,5-1 % G, решение владельца) или "
                "disc_thermal.PURGE_DEFAULT 0,005 G на диск (решение d2); отбор продувки ГГ - за компрессором (d3), СТ - за 1-й ступенью "
                "с проверкой давления (d12, purge_pt_d12); статья сверх утечки xl 0,015 (gtu_cycle: «утечки/уплотнения, потеряны») и "
                "охлаждения ротора xr класса K (gtu_family.COOL: «охлаждение ротора/дисков») - возможен двойной счёт с ними, калибровка "
                "КПД узлов и T41 подобрана с прежними долями; чувствительность - PURGE_IN_XLXR (оценка)")
MIX_V22 = ("ГГ - у обода дисков, в цикле - за турбиной ГГ вместе с воздухом охлаждения ротора (работает в СТ); СТ - за СТ "
           "(работы не совершает); по ступеням - за ротором своей ступени (turbine.chain_stages)")      # текст v2.2 (rj_notes выключен)


def space_key():
    """переключатели и постоянные v2.2 - в отпечаток пространства (process_space.space_hash)"""
    return dict(v22=dict(V22), rjoints=RJOINTS, bolt=(ROTOR_BOLT_PITCH, ROTOR_BOLTS_MIN, K_BC, K_FW, K_FT),
                weld=sorted("+".join(k) for k in WELD_PAIRS), trl={k: v[0] for k, v in TRL_V22.items()},
                purge=(PURGE_DEFAULT, PURGE_F3, PURGE_PER_DISC, PURGE_PT_STAGE, PURGE_P_MARGIN)
                + ((BLEED_PATH_LOSS, CAV_MARGIN, PURGE_IN_XLXR) if any(V22[k] for k in ("purge_cavity", "purge_pt_d12")) or PURGE_IN_XLXR
                   else ()))


# =========================================================================== продувка
def purge_fracs(C, nt, npt):
    """доли воздуха продувки по дискам (от 1 кг/с воздуха на входе компрессора): (ГГ [по дискам], СТ [по дискам]).
    Осевая ГГ: охлаждаемая ступень (n_cooled) - PURGE_F3, прочие - PURGE_DEFAULT; радиальная - PURGE_F3 на колесо; СТ - PURGE_DEFAULT
    (охлаждаемые ступени СТ за межтурбинной камерой - PURGE_F3)"""
    t = C["turbine"]
    nt = max(1, int(nt))
    nc = turbine.n_cooled(C, nt)
    cav = V22["purge_cavity"]
    if t["type"] == "О":
        gg = _cavity(nt, nc) if cav else [PURGE_F3 if k < nc else PURGE_DEFAULT for k in range(nt)]
    else:
        gg = [PURGE_F3] * nt
    pt = []
    ncp = 0
    if C["rotors"] == 2 and npt:
        _xn, _xr, _xn2, xr2 = turbine.cool_fracs(C)
        ncp = nc if (C["hx"]["reheat"] and xr2 > 0) else 0
        pt = _cavity(int(npt), ncp) if cav else [PURGE_F3 if k < ncp else PURGE_DEFAULT for k in range(int(npt))]
    if not PURGE_PER_DISC:
        gg, pt = gg[:1], pt[:1]
    if PURGE_IN_XLXR:                 # чувствительность: охлаждаемые диски - в xr, остальное - сверх xl
        gg = [0.0 if (t["type"] == "О" and k < nc) else f for k, f in enumerate(gg)]
        pt = [0.0 if k < ncp else f for k, f in enumerate(pt)]
        tot = sum(gg) + sum(pt)
        xl = 0.015 + (0.01 if C["build"]["cores"] > 1 else 0.0)
        k_ex = max(0.0, tot - xl) / tot if tot > 0 else 0.0
        gg, pt = [f * k_ex for f in gg], [f * k_ex for f in pt]
    return gg, pt


def _cavity(n, n_cooled):
    """ревью 04.12.2026 (purge_cavity): по полостям - каждый диск даёт заднюю полость PURGE_DEFAULT/2, 1-й диск - ещё переднюю
    (у охлаждаемого 1-го диска передняя грань F1 питается воздухом лопаток - не считается): n + 1 полостей у неохлаждаемой турбины"""
    out = [0.5 * PURGE_DEFAULT] * n
    if n_cooled < 1:
        out[0] += 0.5 * PURGE_DEFAULT
    return out


def _n_used(C, key, fallback):
    t = C["turbine"]
    v = t.get(key + "_used")
    if v:
        return int(v)
    v = t.get(key)
    return int(v) if (v not in (None, "auto")) else fallback


def purge_spec(C, nt=None, npt=None):
    """ключ purge спецификации цепочки (chain.run): доли по дискам и место отбора продувки СТ"""
    nt = int(nt) if nt else _n_used(C, "nt", 1)
    npt = (int(npt) if npt else _n_used(C, "npt", 1)) if C["rotors"] == 2 else 0
    gg, pt = purge_fracs(C, nt, npt)
    d = dict(gg=gg, pt=pt, pt_stage=PURGE_PT_STAGE)
    if V22["purge_lost"]:
        d["lost"] = True
    if V22["purge_pt_d12"] and PURGE_PT_STAGE is None:
        d["pt_d12"] = dict(loss=BLEED_PATH_LOSS, margin=CAV_MARGIN)
    return d


def _f(v, nd):
    """обычное число Python (не numpy) - запись идёт в JSON элит"""
    return round(float(v), nd)


def purge_record(ch, ch0, k_el):
    """запись продувки для итога блоков: доли, место отбора и возврата, потеря КПД против той же цепочки без продувки"""
    pg = ch["purge"]
    out = dict(x_gg=_f(sum(pg["gg"]), 5), x_pt=_f(sum(pg["pt"]), 5), x_total=_f(sum(pg["gg"]) + sum(pg["pt"]), 5),
               discs_gg=len(pg["gg"]), discs_pt=len(pg["pt"]), per_disc=PURGE_PER_DISC,
               extract_gg="за компрессором (d3)",
               extract_pt=("за компрессором (d3)" if pg.get("pt_stage") is None else f"за ступенью компрессора {pg['pt_stage'] + 1}"),
               T_gg_C=_f(pg["T_gg"] - 273.15, 2), T_pt_C=_f(pg["T_pt"] - 273.15, 2) if pg["pt"] else None,
               p_ratio_pt=(_f(pg["p_ratio_pt"], 4) if pg.get("p_ratio_pt") else None),
               mix=mix_text(ch), source=PURGE_SRC_RV if V22["rj_notes"] else PURGE_SRC, status="оценка")
    if pg.get("pt_check"):
        out["pt_check"] = {k: (_f(v, 4) if isinstance(v, float) else v) for k, v in pg["pt_check"].items()}
    if ch0 and ch0.get("ok"):
        out["d_eff_el_pp"] = _f((ch["eff"] - ch0["eff"]) * 100 * k_el, 4)
        out["d_w_pct"] = _f((ch["wnet"] / ch0["wnet"] - 1) * 100, 4)
    return out


def mix_text(ch):
    """куда возвращается продувка - по схеме цепочки (ревью 04.12.2026: текст был один для всех схем)"""
    pg = ch.get("purge") or {}
    free = any(s.get("name") == "силовая турбина" for s in ch.get("sections") or [])
    reheat = any(s.get("name") == "турбина после подогрева" for s in ch.get("sections") or [])
    if pg.get("lost"):
        return ("воздух потерян (решение владельца): продувка ГГ" + (" и СТ" if pg.get("pt") else "") + " подмешивается за последней "
                "турбиной и работы не совершает; по ступеням не подмешивается")
    if not V22["rj_notes"]:
        return MIX_V22
    if free:
        return ("ГГ - у обода дисков, за турбиной ГГ вместе с воздухом охлаждения ротора (работает в СТ); СТ - за СТ (работы не "
                "совершает); по ступеням - за ротором своей ступени (turbine.chain_stages)")
    if reheat:
        return ("одновальная с повторным подогревом: продувка - до камеры подогрева вместе с воздухом охлаждения ротора (работает "
                "в турбине после подогрева); по ступеням - за ротором своей ступени")
    return "одновальная: продувка - за турбиной вместе с воздухом охлаждения ротора (работы не совершает); по ступеням - за ротором своей ступени"


def purge_rules(C, ch):
    """промежуточный отбор продувки СТ: давление за ступенью отбора против входа СТ - мягкое (PURGE_PT_STAGE - чувствительность;
    ревью 04.12.2026, purge_pt_d12 - отбор за 1-й ступенью: не хватает давления - мягкий флаг purge_pt_stage1)"""
    pg = ch.get("purge") or {}
    chk = pg.get("pt_check")
    if chk:
        ok = bool(chk["stage1_ok"])
        return [dict(code="purge_pt_stage1", hard=False, soft=True, ok=ok, val=_f(chk["supply1_bar"], 4), lim=_f(chk["need_bar"], 4),
                     group="цикл",
                     text=("продувка СТ: давление за 1-й ступенью компрессора с потерей тракта "
                           f"{chk['supply1_bar']:.2f} бар меньше нужного {chk['need_bar']:.2f} бар (вход СТ + {CAV_MARGIN:.0%}) - отбор за "
                           f"ступенью {chk['stage'] + 1}" + ("" if chk["found"] else " (не хватает ни одной - за компрессором)")
                           + " (оценка; решение d12 - отбор за 1-й ступенью)"))]
    if pg.get("pt_stage") is None or not pg.get("pt") or pg.get("p_ratio_pt") is None:
        return []
    ok = pg["p_ratio_pt"] >= PURGE_P_MARGIN
    return [dict(code="purge_pt_pressure", hard=False, ok=ok, val=_f(pg["p_ratio_pt"], 4), lim=PURGE_P_MARGIN, group="цикл",
                 text=f"продувка СТ за ступенью компрессора {pg['pt_stage'] + 1}: давление отбора / вход СТ не меньше {PURGE_P_MARGIN} "
                      "(оценка; давление полости не проверено)")]


# =========================================================================== стык ротора
def _bolts(D):
    return max(ROTOR_BOLTS_MIN, math.ceil(math.pi * K_BC * D / ROTOR_BOLT_PITCH))


def _flange_kg(rho, D):
    """два фланца стыка (по одному на каждой детали): кольцо K_FW·D × K_FT·D на окружности болтов K_BC·D - оценка"""
    return rho * math.pi * K_BC * D * 2.0 * (K_FW * D) * (K_FT * D)


def _disc_mat(fc, blisk_k):
    if fc["turb"] == "О" and not blisk_k:
        return DISC_FORGED
    return fc["mat_tw"]


def _trl(key):
    """(TRL, основание) записи стыка; ревью 04.12.2026 (rj_notes) - статус числа в основании (было - статус терялся)"""
    trl, basis, st = TRL_V22[key]
    return (trl, f"{basis} (статус: {st})") if V22["rj_notes"] else (trl, basis)


def joint(C, fc, g, nt):
    """вид стыка сборного ротора газогенератора по гену rjoint и геометрии воронки (derive). Возврат None (не сборный ротор,
    переключатели выключены) или dict: gene, used, n_hot, joints (болтовые стыки: где, D, болтов), bom (поправка ведомости
    parts_model.count), flanges (строки массы), rules, trl, notes"""
    if g is None or not (V22["rjoint"] or V22["rjoint_hot"]):
        return None
    b = C["build"]
    if b.get("rotor_join") != "сборный":
        return None
    MK = T.MK()
    gene = (b.get("rjoint") or RJ_TIE) if V22["rjoint"] else RJ_TIE
    used = gene
    n_h = max(1, int(nt))
    axial = fc["turb"] == "О"
    blisk = (list(g.get("blisk") or [False] * n_h) + [False] * n_h)[:n_h] if axial else [True] * n_h
    mats = [_disc_mat(fc, bk) for bk in blisk]
    tg = g.get("tg") or {}
    D_hot = float((tg.get("D", 0.0) - (tg.get("h") or 0.0)) if axial else tg.get("Dtip", 0.0))
    cores = int(fc.get("cores") or 1)
    notes, rules, trl = [], [], []
    if gene in (RJ_WELD, RJ_BLISK) and n_h < 2:
        used = RJ_TIE
        notes.append(f"{gene}: один горячий диск - соединять нечего (колесо с валом сваркой трением - пара литой Ni + 42CrMo4 в "
                     "перебор не входит, каталог) -> стяжка до цапфы")
    tie, merged, welds, joints = True, 0, 0, []
    hot_rho = MK.rho(mats[0], 8190.0) if mats else 8190.0
    if used == RJ_TIE:
        if n_h >= 2 and V22["rjoint_hot"]:
            joints += [dict(where=f"диски турбины {k + 1}-{k + 2}", D=D_hot, rho=hot_rho, hot=True) for k in range(n_h - 1)]
            notes.append(f"стяжка кончается в цапфе 1-го диска (отверстие 0,2 R в горячем диске - отказ у 47 из 47, funnel README "
                         f"v3.2): {n_h - 1} стык(а) между дисками турбины - Hirth + болты по окружности")
    if joints and not axial and V22["rj_notes"]:
        notes.append("радиальные колёса газогенератора: отказ отверстия 0,2 R посчитан для осевых дисков ГГ (47 из 47) - стыки Hirth + "
                     "болты у радиальных колёс - оценка, перенос с осевых дисков (расчёта радиального колеса с отверстием нет)")
    elif used == RJ_HIRTH:
        tie = False
        st = g.get("stages") or []
        joints += [dict(where=f"колесо компрессора {k + 1}", D=float(s["D"]), rho=MK.rho(s.get("mat"), 4430.0), hot=False)
                   for k, s in enumerate(st)]
        joints += [dict(where=f"диск турбины {k + 1}", D=D_hot, rho=hot_rho, hot=True) for k in range(n_h)]
    elif used == RJ_WELD:
        merged = welds = n_h - 1
        pairs = [tuple(sorted((mats[k], mats[k + 1]))) for k in range(n_h - 1)]
        ok = all(p in WELD_PAIRS for p in pairs)
        rules.append(dict(code="rjoint_weld_pair", hard=True, ok=ok, group="сборка",
                          text="сварка трением дисков турбины: только пары сплавов каталога ("
                               + "; ".join(f"{'+'.join(k)} - {v['what']}, {v['status']}" for k, v in WELD_PAIRS.items())
                               + f"); у концепции - {', '.join('+'.join(p) for p in sorted(set(pairs)))}"))
        trl.append(("ротор: барабан дисков турбины сваркой трением", *_trl(RJ_WELD)) if ok else
                   ("ротор: сварка трением дисков вне каталога", *_trl("сварка_вне_каталога")))
    elif used == RJ_BLISK:
        merged = n_h - 1
        mt = fc["m_tw"]
        Dtip = float(tg.get("Dtip", 0.0))
        if not axial:
            ok, why = False, "две радиальные ступени одной отливкой в треке не рассматриваются"
        elif not all(blisk):
            ok, why = False, "ступени с лопатками в замках - не блиски (литой блиск - Dtip до предела литья)"
        elif mt == "литьё":
            lim = MK.cast_lim("turb_axial_blisk")["max"]
            ok, why = Dtip <= lim + 1e-9, f"литые ступени одной отливкой: Dtip {Dtip:.3f} м, предел {lim} м (make_model.cast_lim)"
            if V22["rj_notes"]:
                why += ("; проверка повторяет воронку (блиск ступени уже ограничен пределом литья в funnel_space), длина отливки "
                        "нескольких ступеней не проверяется - оценка")
        elif mt == "печать":
            ok = bool(MK.printers_for(Dtip, n_h * 0.15 * float(tg.get("D", Dtip)), True))
            why = f"печатные ступени одной деталью: камера принтера для Dtip {Dtip:.3f} м и длины {n_h} ступеней"
            if V22["rj_notes"]:
                why += " (длина ступени 0,15·D - оценка)"
        else:
            ok, why = False, f"способ колеса «{mt}»: ступени одной деталью - только литьё или печать"
        rules.append(dict(code="rjoint_blisk", hard=True, ok=ok, val=_f(Dtip, 4), group="сборка",
                          text=f"блиск (ступени турбины заодно): {why}"))
        trl.append(("ротор: ступени турбины одной деталью (блиск заодно)", *_trl(RJ_BLISK)))
    if tie:
        trl.insert(0, ("ротор: стяжка до цапфы диска турбины", *_trl(RJ_TIE)))
    if joints:
        trl.append((f"ротор: Hirth + болты по окружности ({len(joints)} стык.)", *_trl(RJ_HIRTH)))
        rules.append(dict(code="rjoint_bolt_holes", hard=False, ok=False, group="сборка",
                          text="отверстия болтов фланцев дисков - свои концентраторы напряжений: нужен расчёт фланца стыка (уровень 3)"))
    for j in joints:
        j["n_bolts"] = _bolts(j["D"])
        j["flange_kg"] = _f(_flange_kg(j["rho"], j["D"]), 3)
    fast = 2 * sum(j["n_bolts"] for j in joints)                 # болт + гайка
    rule = (f"стык ротора «{used}»: " + ("стяжка до цапфы 1-го диска турбины" if tie else "без стяжки")
            + (f"; {len(joints)} стык(ов) Hirth + болты (болт и гайка: {fast} ед. крепежа)" if joints else "")
            + (f"; {welds} шв. сварки трением дисков (-{merged} дет.)" if welds else "")
            + (f"; ступени турбины одной деталью (-{merged} дет.)" if (merged and not welds) else ""))
    flanges = [dict(name=f"фланец стыка ротора: {j['where']} (Hirth + болты)", mass_kg=_f(j["flange_kg"] * cores, 3),
                    D_b=_f(K_BC * j["D"], 4),
                    basis=f"два фланца кольцом {K_FW}·D × {K_FT}·D на окружности болтов {K_BC}·D, D {j['D']:.3f} м - оценка без источника"
                          + (f"; на {cores} ядра" if cores > 1 else "")) for j in joints]
    return dict(gene=gene, used=used, n_hot=n_h, disc_mats=mats, tie=tie, merged=merged, welds=welds,
                joints=[{k: (_f(v, 4) if isinstance(v, float) else v) for k, v in j.items() if k != "rho"} for j in joints],
                bom=dict(tie=tie, merged=merged, welds=welds, fasteners=fast, rule=rule),
                flanges=flanges, flange_kg=_f(sum(f["mass_kg"] for f in flanges), 3), rules=rules, trl=trl, notes=notes,
                status="оценка: число болтов, фланцы и TRL вариантов без стяжки - оценки (README процесса, v2.2)")


def service_fix(sv, rj):
    """модуль замены «ротор» (корпус без картриджа): специнструмент по виду стыка - натяжитель стяжки, ключ болтов фланцев"""
    if not rj:
        return sv
    mods = []
    for m in sv["modules"]:
        if m.get("name") == "ротор":
            tools = [x for x in (m.get("tools") or []) if x != TOOL_TIE or rj["tie"]]
            if rj["joints"] and TOOL_BOLTS not in tools:
                tools.append(TOOL_BOLTS)
            m = dict(m, tools=tools)
        mods.append(m)
    return dict(sv, modules=mods)


def pt_rules(C, npt):
    """силовая турбина из двух и более ступеней на центральной стяжке (parts_model: «стяжка при 2 ступенях»): проход диска СТ с
    отверстием не решён (ресурс за данными кривой у всех 50 дисков, funnel README v3.2) - мягкий флаг"""
    if not V22["rjoint"] or C["rotors"] != 2 or int(npt or 0) < 2:
        return []
    return [dict(code="rjoint_pt_bore", hard=False, ok=False, group="сборка",
                 text="силовая турбина на центральной стяжке через отверстия дисков: проход диска СТ с отверстием 0,2 R не решён "
                      "(ресурс за данными кривой у всех 50 дисков, уровень 2 v3.2) - нужен расчёт или стяжка до цапфы")]
