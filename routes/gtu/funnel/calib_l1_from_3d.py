"""Калибровка правил прочности колёс компрессора уровня 1 (v3.5, strength_l1_3d) по итогам 3D (fea_mass): l1_calib_3d.json.

По каждому колесу компрессора, посчитанному 3D (статика при 100 % частоты, «осреднённый пик» post3d):
  * корень выходной кромки: C = σ_лопатки,3D / (ρU2²·(b2/D2)²·sin β2л) - ρ, D2, b2, β2л и частота - из сетки 3D (mesh, materials);
  * ступица (решение D2 07.12.2026): k_yr = yr_3D / yr_L1 - отношение ЗАПАСОВ, в той же базе, что правило yield_cN:
    yr_3D = σ_ступицы,3D/σ0,2(T у пика) (post3d yield_ratio_avg; у цельного колеса - с поправкой Ламе, см. ниже), yr_L1 =
    σ_L1/σ0,2(T1) - strength_l1_3d.hub_yield_L1, та же функция, что у правила: σ_L1 = σ_мех + c_th·σ_th (strength_l1_3d.hub_sigma_L1;
    σ_мех - Мизес примера disk_results.json в масштабе ρU², плотность и сплав колеса как 3D; σ_th - тепловое напряжение у расточки
    по сплаву, strength_l1_3d.sigma_th); σ0,2 при T входа колеса - решение D3 09.12.2026: пик 3D у расточки лежит при T входа - по
    допущению поля температур 3D, T у оси = T входа, - и в k_yr = k_L1 = σ_3D/σ_L1 нет температурного множителя σ0,2 сплава.
    c_th подбирается здесь же (fit_c_th): наименьшая сумма квадратов отклонений ln k_yr от среднего своего класса колеса
    (двустороннее / одностороннее) по разным колёсам оценки (по одному на twin_key), сетка c_th 0…C_TH_MAX с шагом C_TH_STEP;
    класс - отдельный множитель, поэтому подбор c_th не смешивает класс со сплавом. Сплав от геометрии данные отделяют только в
    двустороннем классе (Al и Ti64 - оба на стяжке): в одностороннем все никелевые колёса оценки цельные (g = 1/4, поправка Ламе),
    все Ti64 - на стяжке, и c_th одностороннего класса не отделяется от поправки Ламе (thermal.by_class_alloy.*.confounded,
    thermal.lame_sensitivity - подбор при показателе множителя Ламе 0…1,5). Правило yr_L1 <= 1/k_hub при k_hub = k_yr колеса
    даёт ровно yr_3D <= 1.
    Отношения напряжений k_L1 = σ_3D/σ_L1 и (если есть итог L2, disk.py) k_L2 = σ_3D/σ_L2 (σ_L2 приведено к плотности 3D: в L2
    никелевое колесо - IN-713C, 7916) - справочно.
Пометки артефактов 3D - таблица ARTIFACTS (правило 4 - порог и формула таблицей). Пометка действует на ту величину, которую
калибрует область пика (пик ступицы -> k_hub, пик лопатки -> C_te), и ищется в той точке, где взята калибруемая величина (поле at:
ступица - yield_at, точка наибольшего yield_ratio_avg, лопатка - at, пик Мизеса, по которому считается C): action "exclude" -
колесо исключается из оценки этой величины, action "correct" - величина колеса делится на множитель формулы (поправка Ламе на
ложное отверстие цельного колеса; пик сетки fine у недоразрешённого пика ступицы), action "note" - пометка без влияния на оценку.
Колесо с пометкой пишется в файл со своими числами (yr_3D до и после поправки). Оценка - наибольшее по колёсам без исключающих
пометок, общее для всех сплавов и классов колёс (правило одно; сплав - через тепловой член c_th·σ_th); по группам сплава (Ti64 /
Ni / Al) и по классу колеса (двустороннее 1-й ступени / одностороннее) - справочно (by_group, by_class, k_hub_by_class,
thermal.by_class_alloy); по всем колёсам без поправок и исключений - справочно (reference.all_wheels). Пометка сходимости пика
ступицы (conv - изменение пика Мизеса на сетке fine) применяется, только если пик Мизеса и пик запаса (yield_at) ступицы - одна
точка; иначе колесо на разбор (review) без поправки и исключения. Это оценка на сетке base, как вердикт 3D L3 (post3d), а
не верхняя оценка против сошедшегося по сетке 3D: пик зависит от сетки (радиус осреднения 1,5 элемента, галтелей нет); изменение пика на сетке fine -
conv_fine у каждого колеса, константы по пикам fine - mesh_basis. Несоответствие с вердиктом 3D L3 у цельных колёс (вердикт - по
сырому yr с ложным отверстием) - поле l3_gate. Почти одинаковые колёса двух отборов (тот же выход и ступица: D2, b2, β2л, частота,
сплав, расточка, поле температур; различаются только углы входа) - поле twin_of; status называет число концепций и разных колёс.

Вход: слитые итоги 3D (fea3d_results_*.json.gz: поля cases и variants) или части (*.json.gz: cases_file и results) - любые файлы
с этими полями; файлы случаев (fea3d_cases_l3_v33.json, *_v34_choke.json) - по имени из итога. Одна и та же деталь берётся один
раз: повтор определяется по отпечатку входа 3D (input_fp: сетка без времени, материалы, поле температур, частота, код fea_mass) -
так и часть со слитым итогом одного прогона, и колесо, посчитанное в двух отборах с одинаковой геометрией (args_fp отборов
различаются полем incidence None / 0,0, сетка та же); повтор - в поле duplicates (берётся первый по порядку файлов).

  python3 routes/gtu/funnel/calib_l1_from_3d.py                       # итоги bfd5 (v3.3) и ef60 (v3.4) -> routes/gtu/funnel/l1_calib_3d.json
  python3 routes/gtu/funnel/calib_l1_from_3d.py --results 'routes/gtu/fea_mass/**/fea3d_results_*.json.gz' --dry-run
"""
import argparse
import collections
import copy
import datetime
import glob
import gzip
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(GTU))
FEA_MASS = os.path.join(GTU, "fea_mass")
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import strength_l1 as ST         # noqa: E402
import strength_l1_3d as S3      # noqa: E402

DEFAULT_RESULTS = ("routes/gtu/fea_mass/l3_v33/fea3d_results_l3_v33.json.gz",                 # 3D L3 v3.3, прогон 20261206T225216Z-bfd5
                   "routes/gtu/fea_mass/l3_v34_choke/fea3d_results_l3_v34_choke.json.gz")     # 3D L3 v3.4 choke, прогон 20261207T004104Z-ef60
DEFAULT_L2 = "routes/gtu/funnel/aws/l2_v31/funnel_l2_results.json"
L2_RHO = {"ti64": "ti64", "in713c": "in713c"}       # плотность L2 (disk.py) - materials.json по ключу данных


def lame_mises(r_peak, r_bore):
    """множитель Ламе по Мизесу у отверстия радиуса a во вращающемся тонком диске при a << r << r2 (плоское напряжение):
    σθ = S·(1 + a²/r²), σr = S·(1 − a²/r²) против σθ = σr = S у сплошного диска -> σ_Мизес/S = √(1 + 3·(a/r)⁴). Оценка: колесо - не
    тонкий диск, член r²/r2² отброшен (у пиков 3D r/r2 <= 0,1, поправка ≤ 1 %)"""
    x = (float(r_bore) / max(float(r_peak), float(r_bore))) ** 2
    return math.sqrt(1.0 + 3.0 * x * x)


def fine_mesh(conv):
    """множитель, на который делится yr_3D сетки base, чтобы получить пик сетки fine: 1/(1 + conv), conv = σ_fine/σ_base − 1"""
    return 1.0 / (1.0 + float(conv))


# формула поправки: (множитель от места пика и сходимости, текст); yr_3D делится на множитель
CORRECTIONS = {"lame_mises": (lambda x: lame_mises(x["r_peak"], x["r_bore"]),
                              "yr_3D / √(1 + 3·(r_отв/r_пика)⁴) - множитель Ламе по Мизесу у отверстия (тонкий диск, r_отв << r_пика << "
                              "r2; оценка)"),
               "fine_mesh": (lambda x: fine_mesh(x["conv"]),
                             "yr_3D·(1 + conv) - пик сетки fine (base его занижает: пик не разрешён); колесо - на разбор (review)")}
MESH_CONV_LIM = 0.15     # порог сходимости пика по сетке conv = σ_fine/σ_base − 1, односторонний: conv < −0,15 - исключение (base
#                          завышает пик), conv > +0,15 - пик сетки fine ×(1 + conv) и разбор (оценка: у колёс оценки ступица до +0,10)
C_TH_MAX = 3.0           # сетка подбора c_th: 0…C_TH_MAX (оценка теории тонкого диска - около 1/k одностороннего колеса)
C_TH_STEP = 0.001

# Пометки артефактов 3D (правило 4 - порог и формула таблицей). region - область пика post3d, at - точка пика, в которой ищется
# пометка (yield_at - наибольший yield_ratio_avg, по нему калибруется k_hub; at - пик Мизеса, по нему - C), measure - величина
# пика, op/lim - условие пометки (op None - всегда, если выполнено when), when - условие применимости по сетке, affects -
# калибруемая величина, action - exclude (колесо исключается из оценки affects), correct (величина колеса делится на множитель
# formula) или note (только пометка), review - колесо на разбор. Пороги - оценка по 32 колёсам bfd5 и ef60: пик ступицы у
# расточки - r/r2 <= 0,1, на ободе - 1,000; у ложного отверстия - 2,0-2,24 r_отв при исключении fea_mass 2·r_отв (fea_mass.py:270),
# там его объясняет Ламе (+6-9 % по Мизесу), а не ложная концентрация целиком; сходимость пика ступицы на сетке fine (conv =
# σ_fine/σ_base − 1) - у колёс оценки +0,004…+0,10, у пиков у расточки, где base завышает, −0,43…−0,50, у пиков на ободе
# +0,25…+0,65; пик лопатки у корня кромки - r/r2 0,96-1,0, в середине пера - 0,37-0,57, conv лопатки у колёс оценки до +0,19.
# Знак сходимости: conv < −0,15 - base завышает пик (ложная концентрация), колесо исключается; conv > +0,15 - base занижает пик,
# это худший случай, его нельзя исключать: yr_3D берётся с сетки fine (×(1 + conv)), колесо - на разбор.
ARTIFACTS = (
    dict(code="bore_edge", region="hub", at="yield_at", action="correct", affects="k_hub", measure="r_peak/r_bore", op=None, lim=None,
         when="bore == core", formula="lame_mises",
         text="цельное колесо (bore = core): у 3D-сетки ложное технологическое отверстие r_отв (geom3d core_bore_r1h; fea_mass "
              "исключает 2·r_отв) - пик ступицы у его границы завышен на множитель Ламе по Мизесу; yr_3D делится на него (до 09.12 - "
              "исключение пика целиком, хотя отверстие объясняет 6-9 %). Вердикт 3D L3 (post3d) этой поправки не делает - l3_gate"),
    dict(code="hub_unconverged", region="hub", at="yield_at", measure_at="at", action="exclude", affects="k_hub",
         measure="conv vm_hub_avg", op="<", lim=-MESH_CONV_LIM, when=None, formula=None,
         text="пик ступицы на сетке fine ниже base более чем на 15 % (conv vm_hub_avg итога 3D < −0,15): base завышает пик - "
              "колесо исключается из оценки. conv - сходимость пика Мизеса ступицы (fea_mass vm_peak_avg_MPa), пометка - в yield_at: "
              "применяется, только если это одна точка, иначе колесо на разбор без исключения"),
    dict(code="hub_underresolved", region="hub", at="yield_at", measure_at="at", action="correct", affects="k_hub",
         measure="conv vm_hub_avg", op=">", lim=MESH_CONV_LIM, when=None, formula="fine_mesh", review=True,
         text="пик ступицы на сетке fine выше base более чем на 15 % (conv > +0,15): base занижает пик - это худший случай, исключать "
              "нельзя; yr_3D берётся с сетки fine (×(1 + conv)), колесо - на разбор. conv - сходимость пика Мизеса ступицы, поправка - "
              "в yield_at: только если это одна точка, иначе колесо на разбор без поправки"),
    dict(code="hub_rim", region="hub", at="yield_at", action="exclude", affects="k_hub", measure="r_peak/r2", op=">=", lim=0.95,
         when=None, formula=None, text="пик «ступицы» на ободе r = r2 (у выходной кромки, а не у расточки: правило текучести ступицы "
                                       "его не описывает)"),
    dict(code="blade_mid", region="blade", at="at", action="exclude", affects="C_te", measure="r_peak/r2", op="<", lim=0.9, when=None,
         formula=None, text="пик лопатки в середине пера, а не у корня выходной кромки: правило te_cN его не описывает - yr лопатки "
                            "таких колёс выше предсказания te_c (отношение - blade_mid_check); своего правила нет, в записи колеса "
                            "уровня 1 - оценка blade_mid_est «не проверено»"),
    dict(code="blade_mesh", region="blade", at="at", action="note", affects="C_te", measure="conv vm_blade_avg", op=">",
         lim=MESH_CONV_LIM, when=None, formula=None,
         text="пик лопатки на сетке fine выше base более чем на 15 %: у корня кромки галтели нет, пик угла растёт со сгущением сетки - "
              "C_te намеренно калибруется по сетке base, как вердикт 3D (post3d); C_te по пикам fine - mesh_basis; колесо не "
              "исключается и не поправляется"),
)
# решение владельца по вердикту 3D L3 цельных колёс (l3_gate): None - не принято (сборка L1 v3.5 отказывает); иначе - вариант из
# L3_GATE_OPTIONS (l3_gate.options по порядку), любое другое значение - ошибка (ValueError). Решение 10.12.2026 - вариант c, принято
# как рекомендованное (распоряжение владельца: принимать рекомендованный вариант, без окна)
L3_GATE_OPTIONS = ("a", "b", "c")
L3_GATE_DECISION = "c"
L3_GATE_DECIDED = "принято как рекомендованное (10.12.2026)"
L3_GATE_WHY = ("единственный вариант, при котором непроверенная оценка Ламе (тонкий диск) не несёт правило цельных колёс на L1, и он "
               "судит цельные колёса так же, как закреплённый вердикт 3D L3 (post3d, сырой yr)")
# вариант b: номер задачи 3D цельного колеса без ложного отверстия (готовится отдельно - проверка поправки Ламе). Пока не записан -
# вариант b сборку L1 v3.5 не открывает (l3_gate_problems)
L3_GATE_PENDING_3D = None
# вариант b: номер задачи - только задача из файла задач fea_mass в ветке (поле jobs[].name); круг 5 (10.12.2026)
FEA_MASS_JOBS_GLOB = "routes/gtu/fea_mass/**/jobs*.json"
# вариант a: файлы отбора и задач L3 (сторона L3). Вердикт L3 цельных колёс с поправкой Ламе считается применённым, только если такой
# файл в ветке ссылается на reverdict_l3_solid_KV-3.json (поле solid_verdict: file и sha256 = текущему файлу) и
# reverdict_l3_solid.APPLIED_TO_L3; одного объявленного флага мало (круг 5, 10.12.2026)
L3_SIDE_GLOBS = ("routes/gtu/funnel/aws/l3_v3/l3_select_*.json", "routes/gtu/funnel/jobs_l3*.json")
# какой k_mode правила (strength_l1_3d.HUB_K_MODE) требует вариант: a и b - правило с поправкой Ламе (общий k_hub; "by_class" -
# отдельное решение), c - у цельных колёс k_hub_l3raw
L3_GATE_K_MODES = {"a": ("common", "by_class"), "b": ("common", "by_class"), "c": ("l3raw_solid",)}
# чувствительность к поправке Ламе (тонкий диск, не проверено 3D): yr_3D цельного колеса делится на множитель Ламе в степени p
# (p = 1 - действует); подбор c_th и k_hub - при каждом p (thermal.lame_sensitivity). LAME_BAND - диапазон p полосы переноса k_hub
# на одностороннее колесо без колёс оценки (оценка: поправка Ламе тонкого диска - от половины до 1,25 своей величины)
LAME_EXPS = (1.5, 1.25, 1.0, 0.75, 0.5, 0.0)
LAME_BAND = (0.5, 1.25)
LAME_TRANSFER_CLASS = "single"
_OPS = {"<=": lambda x, y: x <= y, ">=": lambda x, y: x >= y, "<": lambda x, y: x < y, ">": lambda x, y: x > y}


def _rel(p):
    return os.path.relpath(os.path.realpath(p), REPO)


def _sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def _load(p):
    with (gzip.open(p, "rt", encoding="utf-8") if p.endswith(".gz") else open(p, encoding="utf-8")) as fh:
        return json.load(fh)


def _r(x, k=5):
    return float(f"{x:.{k}g}") if isinstance(x, float) and math.isfinite(x) else x


def _step100(part):
    for st in (part.get("static") or {}).get("steps") or []:
        if abs(float(st.get("rpm_frac", 0.0)) - 1.0) < 1e-9:
            return st
    return None


def _at(reg, at="at"):
    """точка пика области post3d: at - пик Мизеса, yield_at - наибольший yield_ratio_avg (нет yield_at - пик Мизеса)"""
    return reg.get(at) or reg["at"]


def _same_point(p, q, tol=1e-9):
    """одна ли точка сетки: r и z (если есть) совпадают"""
    return all(abs(float(p.get(k) or 0.0) - float(q.get(k) or 0.0)) <= tol for k in ("r", "z"))


POINT_MISMATCH = ("conv - сходимость пика Мизеса области, а пик запаса (yield_at) - в другой точке: пометка не применена (ни "
                  "исключения, ни поправки), колесо на разбор")


def _measure(name, mesh, reg, conv=None, at="at"):
    """величина пика для таблицы ARTIFACTS (None - не определена у этой сетки или нет данных сходимости); at - точка пика для мер
    по месту (r_peak/...); conv - сходимость пика Мизеса области итога 3D, от at не зависит (точку проверяет artifact_flags по
    полю measure_at таблицы)"""
    if name.startswith("conv "):
        c = (conv or {}).get(name.split()[1])
        return float(c) if isinstance(c, (int, float)) else None
    r = float(_at(reg, at)["r"])
    if name == "r_peak/r2":
        return r / float(mesh["r2"])
    if name == "r_peak/r_bore":
        return r / float(mesh["r_bore"]) if mesh.get("r_bore") else None
    raise KeyError(name)


def artifact_flags(mesh, regions, table=ARTIFACTS, conv=None):
    """пометки артефактов 3D колеса по таблице: [dict(code, region, action, affects, measure, value, op, lim, formula, factor, text)].
    conv - сходимость детали по сетке итога 3D (fine/base − 1; conv[part_id])"""
    out = []
    for a in table:
        if a["when"] == "bore == core" and mesh.get("bore") != "core":
            continue
        reg = regions.get(a["region"])
        if not reg:
            continue
        at = a.get("at", "at")
        x = _measure(a["measure"], mesh, reg, conv, at)
        if x is None or (a["op"] is not None and not _OPS[a["op"]](x, a["lim"])):
            continue
        ma = a.get("measure_at")
        if ma and ma != at and not _same_point(_at(reg, ma), _at(reg, at)):      # мера - в другой точке, чем калибруемая величина
            out.append(dict(code=a["code"], region=a["region"], at=at, measure_at=ma, action="note", affects=a["affects"],
                            measure=a["measure"], value=_r(x, 4), op=a["op"], lim=a["lim"], formula=None, review=True,
                            point_mismatch=True, text=a["text"] + "; " + POINT_MISMATCH))
            continue
        f = dict(code=a["code"], region=a["region"], at=at, action=a["action"], affects=a["affects"], measure=a["measure"],
                 value=_r(x, 4), op=a["op"], lim=a["lim"], formula=a.get("formula"), text=a["text"])
        if ma:
            f["measure_at"] = ma
        if a.get("review"):
            f["review"] = True
        if a.get("formula"):
            c = (conv or {}).get(a["measure"].split()[1]) if a["measure"].startswith("conv ") else None
            ctx = dict(r_peak=float(_at(reg, at)["r"]), r_bore=float(mesh["r_bore"]) if mesh.get("r_bore") else None, conv=c)
            f["factor"] = _r(CORRECTIONS[a["formula"]][0](ctx), 6)
        out.append(f)
    return out


def correction(flags, what, skip=()):
    """произведение множителей поправок (action correct) колеса для калибруемой величины what; skip - формулы, которые не учитывать"""
    k = 1.0
    for f in flags:
        if f.get("action") == "correct" and f["affects"] == what and f.get("formula") not in skip:
            k *= float(f["factor"])
    return k


def input_fp(part, code_sha=None):
    """отпечаток входа 3D детали: сетка (без времени построения), материалы, поле температур, частота, ступень и код fea_mass.
    Одинаковый отпечаток - та же деталь, посчитанная дважды (часть и слитый итог; два отбора с той же геометрией колеса)"""
    mesh = {k: v for k, v in (part.get("mesh") or {}).items() if not k.startswith("t_")}
    d = dict(mesh=mesh, materials=part.get("materials"), T_field=(part.get("T_field") or {}).get("spec"), rpm=part.get("rpm"),
             stage=part.get("stage"), role=part.get("role"), kind=part.get("kind"), alloy=part.get("alloy"), code_sha=code_sha)
    return hashlib.sha256(json.dumps(d, sort_keys=True, ensure_ascii=False).encode()).hexdigest()[:16]


def twin_key(part):
    """ключ почти одинаковых колёс: выход и ступица (D2, b2, β2л), частота, сплав, расточка, поле температур - у колёс одной
    концепции двух отборов различаются только углы входа (beta1h, beta1s) и то, что от них зависит (объём, узлы сетки)"""
    m = part.get("mesh") or {}
    d = dict(D2=m.get("D2"), b2=m.get("b2"), beta2b=m.get("beta2b"), rpm=part.get("rpm"), alloy=part.get("alloy"), bore=m.get("bore"),
             double_sided=m.get("double_sided"), T_field=(part.get("T_field") or {}).get("spec"))
    return hashlib.sha256(json.dumps(d, sort_keys=True, ensure_ascii=False).encode()).hexdigest()[:16]


def _run_label(cases_file):
    """короткая метка отбора по имени файла случаев: fea3d_cases_l3_v33.json -> l3_v33"""
    b = os.path.basename(cases_file)
    return b[len("fea3d_cases_"):-len(".json")] if b.startswith("fea3d_cases_") and b.endswith(".json") else b


def _doc_parts(doc):
    """(файл случаев, итоги вариантов) части (cases_file, results) или слитого итога (cases, variants)"""
    cf = doc.get("cases_file") or (doc.get("cases") if isinstance(doc.get("cases"), str) else None)
    return cf, (doc.get("results") if doc.get("results") is not None else doc.get("variants")) or []


def wheel_rows(results_paths, l2_path=None, cases_dir=None, duplicates=None):
    """колёса компрессора 3D -> строки калибровки; источники (файлы и sha256). Файл случаев - по имени из итога в cases_dir
    (по умолчанию routes/gtu/fea_mass). duplicates (список) - куда записать повторы (тот же input_fp)"""
    cases_cache, rows, seen, sources = {}, [], {}, []
    dup = duplicates if duplicates is not None else []
    l2 = {}
    if l2_path and os.path.isfile(l2_path):
        l2 = {r["key"]: r for r in _load(l2_path).get("rows") or []}
        sources.append(dict(file=_rel(l2_path), sha256=_sha(l2_path), what="итог L2 (disk.py): rows[key].fea[compN].vm_max_MPa - справочно"))
    mats = ST._data()["mats"]
    for p in results_paths:
        doc = _load(p)
        cf, results = _doc_parts(doc)
        if not cf:
            continue
        cpath = os.path.join(cases_dir or FEA_MASS, os.path.basename(cf))
        if cpath not in cases_cache:
            cd = _load(cpath)
            cases_cache[cpath] = {c["key"]: c for c in cd["cases"]}
            sources.append(dict(file=_rel(cpath), sha256=_sha(cpath), what="файл случаев 3D (концепция, прочность уровня 1, колёса)"))
        cases = cases_cache[cpath]
        run = _run_label(cf)
        used = False
        for res in results:
            c = cases.get(res.get("key"))
            if c is None:
                continue
            solid = c["concept"].get("rotor_join") in ("заодно", "сварка")
            conv = res.get("conv") or {}
            for part in res.get("parts") or []:
                if part.get("role") != "comp" or part.get("kind") != "wheel":
                    continue
                st = _step100(part)
                if not st or "blade" not in st.get("regions", {}) or "hub" not in st.get("regions", {}):
                    continue
                fp = input_fp(part, doc.get("code_sha"))
                here = dict(source=_rel(p), run=run, key=res["key"], part=part["id"], args_fp=part.get("args_fp"))
                if fp in seen:
                    first = seen[fp]
                    same = first["static"] == st["regions"]
                    dup.append(dict(input_fp=fp, kept={k: first[k] for k in ("source", "run", "key", "part", "args_fp")}, dropped=here,
                                    same_static_100=same,
                                    note=("та же деталь (тот же отпечаток входа 3D): числа статики 100 % совпадают" if same else
                                          "тот же отпечаток входа 3D, но числа статики различаются - взята первая")))
                    continue
                seen[fp] = dict(here, static=st["regions"])
                used = True
                m, reg = part["mesh"], st["regions"]
                pconv = conv.get(part["id"]) or {}
                hat, bat = _at(reg["hub"], "yield_at"), _at(reg["blade"], "at")     # точки калибруемых величин (ARTIFACTS at)
                k = int(part["stage"]) - 1
                sc = next((w for w in c["strength"]["comp"] if int(w.get("stage") or 0) == k + 1), None) or c["strength"]["comp"][k]
                T1, T2 = float(sc["T_in_C"]), float(sc["T_out_C"])
                rho_b = float(part["materials"]["BLADE"]["rho"])
                rho_h = float(part["materials"]["HUB"]["rho"])
                D2, b2, beta = float(m["D2"]), float(m["b2"]), float(m["beta2b"])
                U2 = math.pi * D2 * float(part["rpm"]) / 60.0
                f_te = rho_b * U2 ** 2 * (b2 / D2) ** 2 * math.sin(math.radians(abs(beta))) / 1e6
                sb, sh = float(reg["blade"]["vm_peak_avg_MPa"]), float(reg["hub"]["vm_peak_avg_MPa"])
                hy = S3.hub_yield_L1(sc.get("mat") or c["concept"].get("mat_cw"), c["concept"].get("mat_tw"), U2, T1, T2, solid)
                flags = artifact_flags(m, reg, conv=pconv)
                f_hub = correction(flags, "k_hub")
                yr3 = reg["hub"].get("yield_ratio_avg")
                ch, cb = pconv.get("vm_hub_avg"), pconv.get("vm_blade_avg")
                dbl = m.get("double_sided")
                yb = reg["blade"].get("yield_at") or {}
                vb_y = reg["blade"].get("vm_avg_at_yield_MPa")
                ys_2, _ = S3.ys_wheel(hy["key"], T2)
                row = dict(source=_rel(p), run=run, cases_file=os.path.basename(cf), key=res["key"], part=part["id"],
                           alloy=part.get("alloy"), group=hy["group"], input_fp=fp, args_fp=part.get("args_fp"), twin_key=twin_key(part),
                           twin_of=None, double_sided=dbl, wheel_class=S3.wheel_class(dbl),
                           t_back_r2=_r(float(m["t_back"]) / float(m["r2"])) if m.get("t_back") and m.get("r2") else None,
                           rho_3d=rho_b, solid=solid, bore=m.get("bore"), r_bore=m.get("r_bore"), r2=m.get("r2"), rpm=float(part["rpm"]),
                           D2=D2, b2_D2=_r(b2 / D2), beta2b=beta, U2=_r(U2), T_in_C=_r(T1), T_out_C=_r(T2),
                           blade=dict(sigma_3d_MPa=sb, at_r_r2=_r(float(bat["r"]) / float(m["r2"])),
                                      yr_3d=reg["blade"].get("yield_ratio_avg"), formula_MPa=_r(f_te), C=_r(sb / f_te),
                                      yield_at_r_r2=_r(float(yb["r"]) / float(m["r2"])) if yb.get("r") is not None else None,
                                      C_at_yield=_r(float(vb_y) / f_te) if vb_y is not None else None, ys_T2_MPa=ys_2,
                                      conv_fine=cb, C_fine=_r(sb / f_te * (1.0 + float(cb))) if isinstance(cb, (int, float)) else None),
                           hub=dict(sigma_3d_MPa=sh, at_r_m=float(hat["r"]), at_r_r2=_r(float(hat["r"]) / float(m["r2"])),
                                    vm_peak_at_r_r2=_r(float(reg["hub"]["at"]["r"]) / float(m["r2"])),
                                    yr_3d=yr3, yr_node_3d=reg["hub"].get("yield_ratio_node"), T_at_C=hat.get("T_C"), correction=_r(f_hub, 6),
                                    sigma_mech_MPa=hy["sigma_mech_MPa"], sigma_th_MPa=hy["sigma_th_MPa"],
                                    th_d_eps=_r(hy["th"].get("d_eps"), 6), th_E_MPa=_r(hy["th"].get("E_MPa")), th_geom=hy["th"].get("geom"),
                                    rho_L1=hy["rho"], T_ys_C=_r(hy["T_hub_C"]), ys_L1_MPa=hy["ys_hub_MPa"], ys_basis=hy["ys_basis"],
                                    conv_fine=ch),
                           flags=flags)
                _hub_dep(row, 0.0)
                l2v = ((l2.get(res["key"]) or {}).get("fea") or {}).get(part["id"]) or {}
                if l2v.get("vm_max_MPa") and hy["key"] in L2_RHO and run == "l3_v33":
                    rho_l2 = float(mats[L2_RHO[hy["key"]]]["density"])
                    s2 = float(l2v["vm_max_MPa"]) * rho_h / rho_l2
                    row["hub"].update(sigma_L2_MPa=float(l2v["vm_max_MPa"]), rho_L2=rho_l2, sigma_L2_at_rho3d_MPa=_r(s2), k_L2=_r(sh / s2))
                rows.append(row)
        if used:
            sources.append(dict(file=_rel(p), sha256=_sha(p), code_sha_fea_mass=doc.get("code_sha"), run=doc.get("opts", {}).get("level"),
                                what="итог 3D (fea_mass): колёса компрессора, статика 100 %"))
    first = {}
    for r in rows:                                   # почти одинаковое колесо - первое по порядку файлов
        r["twin_of"] = first.get(r["twin_key"])
        first.setdefault(r["twin_key"], _name(r))
    return rows, sources


def _hub_dep(row, c_th):
    """поля ступицы строки калибровки, зависящие от c_th: σ_L1 = σ_мех + c_th·σ_th (strength_l1_3d.hub_sigma_L1 - формула правила),
    yr_L1 = σ_L1/σ0,2(T1); k_yr - после поправок таблицы ARTIFACTS, k_yr_raw - без них (база вердикта 3D L3), k_yr_c0 - при c_th = 0
    (справочно: без теплового члена); k_L1 = σ_3D/σ_L1 (k_L1_corr - после поправок; при σ0,2(T1) k_L1_corr = k_yr), k_L1_mech -
    σ_3D/σ_мех; k_yr_fine - по пику сетки fine (×(1 + conv), без поправки fine_mesh таблицы). Строки без σ_мех (FIXTURE) не меняются"""
    h = row["hub"]
    if "sigma_mech_MPa" not in h:
        return row
    ys, yr3, ch = h.get("ys_L1_MPa"), h.get("yr_3d"), h.get("conv_fine")
    s_l1 = S3.hub_sigma_L1(h["sigma_mech_MPa"], h.get("sigma_th_MPa"), c_th)
    yrl = s_l1 / float(ys) if ys else None
    f_hub = correction(row["flags"], "k_hub")
    f_base = correction(row["flags"], "k_hub", skip=("fine_mesh",))
    yr3c = float(yr3) / f_hub if yr3 is not None else None
    ok = bool(yrl) and yr3c is not None
    sh = float(h["sigma_3d_MPa"])
    h.update(c_th=c_th, sigma_L1_MPa=_r(s_l1), yr_L1=_r(yrl), yr_3d_corr=_r(yr3c), k_yr=_r(yr3c / yrl) if ok else None,
             k_yr_raw=_r(float(yr3) / yrl) if ok else None,
             k_yr_c0=_r(yr3c * float(ys) / float(h["sigma_mech_MPa"])) if ok else None,
             k_L1=_r(sh / s_l1), k_L1_corr=_r(sh / f_hub / s_l1), k_L1_mech=_r(sh / f_hub / float(h["sigma_mech_MPa"])),
             k_yr_fine=(_r(float(yr3) / f_base * (1.0 + float(ch)) / yrl) if ok and isinstance(ch, (int, float)) else None),
             no_k_yr=None if ok else (f"{row.get('alloy')}: {h.get('ys_basis')}" if not yrl else "нет yield_ratio_avg ступицы в итоге 3D"))
    return row


def fit_c_th(rows, c_max=C_TH_MAX, step=C_TH_STEP):
    """c_th теплового члена σ_L1 = σ_мех + c_th·σ_th: наименьшая сумма квадратов отклонений ln k_yr(c) от среднего своего класса
    колеса по разным колёсам оценки k_hub (без исключающих пометок, по одному на twin_key - первое по порядку файлов), сетка
    0…c_max с шагом step (при равенстве - меньшее c). k_yr(c) = σ_3D/σ_L1(c), σ_3D = yr_3D после поправок ·σ0,2(T1). Класс - свой
    средний (класс не смешивается со сплавом); в подборе - классы с двумя колёсами и больше. per_class - c, подобранный по одному
    классу (чувствительность). None - строк с σ_мех нет"""
    seen, fit = set(), []
    for r in rows:
        h = r["hub"]
        if ("sigma_mech_MPa" not in h or not h.get("ys_L1_MPa") or h.get("yr_3d") is None or not r.get("wheel_class")
                or _excluded(r, "k_hub")):
            continue
        t = r.get("twin_key") or _name(r)
        if t not in seen:
            seen.add(t)
            fit.append(r)
    if not fit:
        return None
    by = collections.defaultdict(list)
    for r in fit:
        h = r["hub"]
        y = float(h["yr_3d"]) / correction(r["flags"], "k_hub") * float(h["ys_L1_MPa"])
        by[r["wheel_class"]].append((y, float(h["sigma_mech_MPa"]), float(h.get("sigma_th_MPa") or 0.0)))

    def obj(c, gs):
        tot = 0.0
        for g in gs:
            xs = [math.log(y / S3.hub_sigma_L1(m, t, c)) for y, m, t in g]
            mu = sum(xs) / len(xs)
            tot += sum((x - mu) ** 2 for x in xs)
        return tot

    n = int(round(c_max / step))

    def best(gs):
        return min((obj(i * step, gs), round(i * step, 6)) for i in range(n + 1)) if gs else (None, 0.0)
    gs = [g for g in by.values() if len(g) >= 2]
    o, c = best(gs)
    return dict(c_th=c, objective=_r(o, 6) if o is not None else None, objective_c0=_r(obj(0.0, gs), 6) if gs else None,
                per_class={cl: best([g])[1] for cl, g in sorted(by.items()) if len(g) >= 2},
                classes={cl: len(g) for cl, g in sorted(by.items())}, n_wheels=len(fit), wheels=[_name(r) for r in fit],
                at_bound=c >= c_max - step / 2, grid=dict(min=0.0, max=c_max, step=step),
                rule=("наименьшая сумма квадратов отклонений ln k_yr от среднего своего класса колеса (двустороннее / одностороннее) по "
                      "разным колёсам оценки k_hub; k_yr(c) = σ_3D/(σ_мех + c·σ_th)"))


def _plural(n, forms):
    """1 колесо, 2 колеса, 5 колёс"""
    n10, n100 = n % 10, n % 100
    return forms[0] if n10 == 1 and n100 != 11 else (forms[1] if 2 <= n10 <= 4 and not 12 <= n100 <= 14 else forms[2])


def _spread(xs):
    xs = [x for x in xs if isinstance(x, (int, float))]
    if not xs:
        return None
    return dict(min=_r(min(xs)), max=_r(max(xs)), mean=_r(sum(xs) / len(xs)), n=len(xs))


def _name(r):
    return f"{r.get('run') or _run_label(r.get('cases_file') or '')}:{r['key']}/{r['part']}"


def _excluded(r, what):
    """коды пометок колеса, исключающих его из оценки what (C_te | k_hub)"""
    return [f["code"] for f in r["flags"] if f["affects"] == what and f.get("action", "exclude") == "exclude"]


def upper(rows, what, value):
    """оценка what по колёсам без исключающих пометок: (наибольшее, колесо, использованные, исключённые, без значения).
    value(row) -> число или None"""
    used, excl, none = [], [], []
    for r in rows:
        v = value(r)
        if v is None:
            none.append(_name(r))
        elif _excluded(r, what):
            excl.append(dict(wheel=_name(r), value=v, flags=_excluded(r, what)))
        else:
            used.append((v, _name(r)))
    if not used:
        return None, None, [], excl, none
    v, who = max(used)
    return v, who, [n for _, n in used], excl, none


def _distinct(rows, names=None):
    """число разных колёс (по twin_key) среди строк (или среди строк с именами names)"""
    return len({r.get("twin_key") or _name(r) for r in rows if names is None or _name(r) in names})


def _summary_of(rg):
    """оценки C_te и k_hub по набору строк - тем же правилом исключений, с числом разных колёс (twin_key)"""
    C, Cf, Cu, _, _ = upper(rg, "C_te", lambda r: r["blade"]["C"])
    K, Kf, Ku, _, _ = upper(rg, "k_hub", lambda r: r["hub"].get("k_yr"))
    ku = set(Ku)
    return dict(n_wheels=len(rg), n_distinct=_distinct(rg), C_te=C, C_te_from=Cf, n_used_C_te=len(Cu),
                n_used_C_te_distinct=_distinct(rg, set(Cu)), k_hub=K, k_hub_from=Kf, n_used_k_hub=len(Ku),
                n_used_k_hub_distinct=_distinct(rg, ku),
                k_yr_used=_spread([r["hub"]["k_yr"] for r in rg if _name(r) in ku]),
                k_L1_over_k_yr=_spread([r["hub"]["k_L1_corr"] / r["hub"]["k_yr"] for r in rg if _name(r) in ku]))


def by_group(rows):
    """справочно: оценки C_te и k_hub по группам сплава (Ti64 / Ni / Al) - тем же правилом исключений; классы колёс в группе"""
    out = {}
    for g in sorted({r.get("group") for r in rows if r.get("group")}):
        rg = [r for r in rows if r.get("group") == g]
        out[g] = dict(_summary_of(rg), classes=dict(sorted(collections.Counter(r.get("wheel_class") for r in rg).items())),
                      classes_used_k_hub=sorted({r.get("wheel_class") for r in rg if _name(r) in set(upper(
                          rg, "k_hub", lambda r: r["hub"].get("k_yr"))[2])}))
    return out


CLASS_TEXT = {"double": "двустороннее колесо 1-й ступени (вход «двух»: общий диск, t_back вдвое тоньше - geom3d.py:419-423)",
              "single": "одностороннее колесо"}


def by_class(rows):
    """справочно: оценки C_te и k_hub по классу колеса (двустороннее / одностороннее) - тем же правилом исключений; сплавы в
    классе"""
    out = {}
    for c in sorted({r.get("wheel_class") for r in rows if r.get("wheel_class")}):
        rc = [r for r in rows if r.get("wheel_class") == c]
        ku = set(upper(rc, "k_hub", lambda r: r["hub"].get("k_yr"))[2])
        out[c] = dict(_summary_of(rc), what=CLASS_TEXT.get(c, c),
                      groups=dict(sorted(collections.Counter(r.get("group") for r in rc).items())),
                      groups_used_k_hub=dict(sorted(collections.Counter(r.get("group") for r in rc if _name(r) in ku).items())),
                      t_back_r2=_spread([r.get("t_back_r2") for r in rc]))
    return out


def _ratio_range(k, xs):
    """(k/наибольшее, k/наименьшее) - во сколько раз общий k строже 3D у колёс xs"""
    xs = [x for x in xs if isinstance(x, (int, float)) and x > 0]
    return [_r(k / max(xs), 4), _r(k / min(xs), 4)] if xs and k else None


def k_hub_by_class(rows, k_hub):
    """справочно (не принято): k_hub по классу колеса - наибольшее k_yr колёс класса без исключающих пометок; во сколько раз
    общий k_hub строже 3D у колёс класса (over_common)"""
    out = {}
    for c, v in by_class(rows).items():
        ku = [r for r in rows if r.get("wheel_class") == c and _name(r) in set(
            upper([x for x in rows if x.get("wheel_class") == c], "k_hub", lambda r: r["hub"].get("k_yr"))[2])]
        out[c] = dict(k_hub=v["k_hub"], k_hub_from=v["k_hub_from"], n_used=v["n_used_k_hub"], n_used_distinct=v["n_used_k_hub_distinct"],
                      groups_used=v["groups_used_k_hub"], what=v["what"],
                      over_common=_ratio_range(k_hub, [r["hub"]["k_yr"] for r in ku]),
                      status=(f"предварительно: {v['n_used_k_hub']} {_plural(v['n_used_k_hub'], ('колесо', 'колеса', 'колёс'))}, "
                              f"{v['n_used_k_hub_distinct']} разных; наибольшее в классе"))
    return out


def _rng(xs):
    xs = [x for x in xs if isinstance(x, (int, float))]
    return f"{_r(min(xs), 4)}" if xs and min(xs) == max(xs) else (f"{_r(min(xs), 4)}-{_r(max(xs), 4)}" if xs else "-")


def _join(r):
    """соединение колеса для разбора смешения: "solid" - цельное (bore = core: g = 1/4 теплового члена, поправка Ламе), "tie" - на
    стяжке (g = 1/2, без поправки)"""
    return "solid" if r.get("bore") == "core" else "tie"


def by_class_alloy(rows, k_used):
    """справочно: k_yr колёс оценки по классу колеса и группе сплава - при c_th калибровки (k_yr) и без теплового члена (k_yr_c0);
    сдвиг сплава внутри класса - отношение наибольшего среднего k_yr группы к наименьшему, минус 1. Соединение колёс группы (joins:
    solid - цельное, g = 1/4 и поправка Ламе; tie - на стяжке) и смешение: сплав отделяется от соединения, только если хотя бы
    одно соединение есть у двух групп и больше (separable_by); иначе confounded - сдвиг сплава класса смешан с g и поправкой Ламе"""
    used = set(k_used)
    out = {}
    for c in sorted({r.get("wheel_class") for r in rows if r.get("wheel_class") and _name(r) in used}):
        g = {}
        for grp in sorted({r.get("group") for r in rows if r.get("wheel_class") == c and _name(r) in used}):
            rr = [r for r in rows if r.get("wheel_class") == c and r.get("group") == grp and _name(r) in used]
            g[grp] = dict(n=len(rr), n_distinct=_distinct(rr), k_yr=_spread([r["hub"].get("k_yr") for r in rr]),
                          k_yr_c0=_spread([r["hub"].get("k_yr_c0") for r in rr]),
                          th_share=_spread([r["hub"].get("sigma_th_MPa") / r["hub"]["sigma_mech_MPa"] for r in rr
                                            if r["hub"].get("sigma_mech_MPa") and r["hub"].get("sigma_th_MPa") is not None]),
                          joins=dict(sorted(collections.Counter(_join(r) for r in rr).items())),
                          n_lame=sum(1 for r in rr if any(f["code"] == "bore_edge" and f.get("action") == "correct" for f in r["flags"])))

        def shift(key):
            m = [v[key]["mean"] for v in g.values() if v.get(key)]
            return _r(max(m) / min(m) - 1.0, 4) if len(m) > 1 else None
        sep = sorted(j for j in ("solid", "tie") if sum(1 for v in g.values() if v["joins"].get(j)) >= 2)
        out[c] = dict(groups=g, alloy_shift=shift("k_yr"), alloy_shift_c0=shift("k_yr_c0"), separable_by=sep,
                      confounded=len(g) > 1 and not sep)
    return out


def _class_effect(cls, kbc, bca, thermal):
    """текст из данных: k_yr колёс оценки по классу и сплаву (колёс, разных), сдвиг сплава внутри класса без теплового члена и с ним,
    сочетания класса и сплава без колёс оценки, во сколько раз общий k_hub строже 3D у двусторонних"""
    names = {"double": "двустороннее колесо 1-й ступени", "single": "одностороннее колесо"}
    parts = []
    for c, v in bca.items():
        gs = "; ".join(f"{g} {_rng([x['k_yr']['min'], x['k_yr']['max']])} ({x['n']} {_plural(x['n'], ('колесо', 'колеса', 'колёс'))}, "
                       f"{x['n_distinct']} {_plural(x['n_distinct'], ('разное', 'разных', 'разных'))})"
                       for g, x in v["groups"].items() if x.get("k_yr"))
        sh = (f"; сдвиг сплава внутри класса {v['alloy_shift_c0']:.1%} без теплового члена, {v['alloy_shift']:.1%} с ним"
              if v.get("alloy_shift") is not None and v.get("alloy_shift_c0") is not None else "; сплав в классе один")
        jn = {"solid": "цельные (g 1/4, поправка Ламе)", "tie": "на стяжке (g 1/2)"}
        if v.get("confounded"):
            sh += (" - сплав смешан с соединением ротора: " + ", ".join(f"{g} - {', '.join(jn[j] for j in x['joins'])}"
                                                                       for g, x in v["groups"].items()) +
                   "; сдвиг сплава не отделяется от g и поправки Ламе")
        elif v.get("separable_by") and len(v["groups"]) > 1:
            sh += f" - сплав отделяется: у групп одно соединение ({', '.join(jn[j] for j in v['separable_by'])})"
        parts.append(f"{names.get(c, c)} - k_yr {gs}{sh}")
    c_th = (thermal or {}).get("c_th")
    nc = (thermal or {}).get("not_covered") or []
    oc = (kbc.get("double") or {}).get("over_common")
    return ((f"k_yr колёс оценки при c_th {c_th}: " if c_th is not None else "k_yr колёс оценки: ") + "; ".join(parts) +
            (". Без колёс оценки (k_hub переносится по тепловому члену, оценка): " + ", ".join(nc) if nc else "") +
            (f". Общий k_hub к двусторонним колёсам оценки строже 3D в {oc[0]}-{oc[1]} раза" if oc else ""))


def _k_yr_at(r, c):
    """k_yr строки при тепловом коэффициенте c (поправки - по пометкам строки): yr_3D,испр·σ0,2(T1)/(σ_мех + c·σ_th); None - нет данных"""
    h = r["hub"]
    if "sigma_mech_MPa" not in h or not h.get("ys_L1_MPa") or h.get("yr_3d") is None:
        return None
    return (float(h["yr_3d"]) / correction(r["flags"], "k_hub") * float(h["ys_L1_MPa"])
            / S3.hub_sigma_L1(h["sigma_mech_MPa"], h.get("sigma_th_MPa"), c))


def _lame_pow(rows, p):
    """копия строк, в которой множитель Ламе пометки bore_edge возведён в степень p (p = 1 - как есть, 0 - без поправки)"""
    out = copy.deepcopy(rows)
    for r in out:
        for f in r["flags"]:
            if f["code"] == "bore_edge" and f.get("factor"):
                f["factor"] = float(f["factor"]) ** p
    return out


def lame_sensitivity(rows, c_th, k_hub):
    """чувствительность к поправке Ламе (тонкий диск, не проверено 3D): yr_3D цельных колёс делится на множитель Ламе в степени p
    (LAME_EXPS; 1 - действует). При каждом p: c_th подбора по обоим классам; по каждому классу отдельно - c_th класса, k_hub класса
    (наибольшее k_yr при этом c_th) и c_th·k_hub; k_hub при c_th калибровки (общий) и наибольшее k_yr никелевых колёс при нём.
    Полоса переноса k_hub на колесо класса LAME_TRANSFER_CLASS без колёс оценки - strength_l1_3d.transfer_band по p в LAME_BAND"""
    by = []
    for p in LAME_EXPS:
        rp = _lame_pow(rows, p)
        fit = fit_c_th(rp)
        x = dict(lame_exp=p, c_th=fit["c_th"] if fit else None)
        for cl in ("double", "single"):
            rc = [r for r in rp if r.get("wheel_class") == cl]
            f1 = fit_c_th(rc)
            if not f1:
                continue
            k, kf, *_ = upper(rc, "k_hub", lambda r, c=f1["c_th"]: _k_yr_at(r, c))
            x[cl] = dict(c_th=f1["c_th"], at_bound=f1["at_bound"], k_hub=_r(k), k_hub_from=kf, c_k=_r(f1["c_th"] * k, 4) if k else None)
        kc, kcf, *_ = upper(rp, "k_hub", lambda r: _k_yr_at(r, c_th))
        kn, knf, *_ = upper([r for r in rp if r.get("group") == "Ni"], "k_hub", lambda r: _k_yr_at(r, c_th))
        x.update(k_hub_at_c_th=_r(kc), k_hub_at_c_th_from=kcf, ni_k_yr_max_at_c_th=_r(kn), ni_from=knf)
        by.append(x)
    return dict(exps=list(LAME_EXPS), band_exp=list(LAME_BAND), transfer_class=LAME_TRANSFER_CLASS, by_exp=by,
                rule=("yr_3D цельного колеса / множитель Ламе^p; c_th - подбор fit_c_th (по обоим классам и по одному классу); k_hub - "
                      "наибольшее k_yr колёс оценки при этом c_th; c_k = c_th·k_hub класса"),
                note=("оценка: в одностороннем классе все никелевые колёса оценки цельные (поправка Ламе), все Ti64 - на стяжке, поэтому "
                      "c_th класса зависит от показателя Ламе; полоса переноса k_hub на одностороннее Al-колесо (пометка k_hub_transfer) "
                      "- по p от band_exp[0] до band_exp[1]"))


def ni_margin(ls, k_hub):
    """запас общего k_hub над наибольшим k_yr никелевых колёс оценки (при c_th калибровки) и то же при половине поправки Ламе"""
    by = {x["lame_exp"]: x for x in ls["by_exp"]}
    a, h = by.get(1.0) or {}, by.get(0.5) or {}
    kn = a.get("ni_k_yr_max_at_c_th")
    if not kn or not k_hub:
        return None
    kh = h.get("ni_k_yr_max_at_c_th")
    return dict(k_hub=k_hub, ni_k_yr_max=kn, ni_from=a.get("ni_from"), margin=_r(k_hub / kn - 1.0, 4),
                ni_k_yr_max_half_lame=kh, ni_sets_k_hub_half_lame=bool(kh and kh > k_hub),
                note=("никель держит общий k_hub с запасом margin; при половине поправки Ламе (p = 0,5) наибольшее k_yr никеля - "
                      "ni_k_yr_max_half_lame, и при нём никель задал бы общий k_hub (колёса на стяжке) - оценка"))


def thin_disk_check(ls, c_th, kbc):
    """сверка теплового члена с тонким диском (оценка): σ_3D ≈ k·(σ_мех + c·σ_th), тепловая часть 3D / σ_th тонкого диска = c·k;
    тонкий диск дал бы 1. По классу: c_th калибровки × k_hub класса и c_th своего класса × k_hub класса при нём (p = 1)"""
    a = next((x for x in ls["by_exp"] if x["lame_exp"] == 1.0), {})
    out = {}
    for cl, v in sorted((kbc or {}).items()):
        if v.get("k_hub") is None:
            continue
        out[cl] = dict(c_th=c_th, k_hub=v["k_hub"], c_k=_r(c_th * v["k_hub"], 4), c_th_class=(a.get(cl) or {}).get("c_th"),
                       k_hub_class=(a.get(cl) or {}).get("k_hub"), c_k_class=(a.get(cl) or {}).get("c_k"))
    return dict(by_class=out, note=("c·k - во сколько раз тепловое напряжение у расточки в 3D больше оценки тонкого диска (тонкий диск "
                                    "дал бы 1): односторонние близко к 1, двусторонние - около 2/3; у односторонних c_th не отделяется "
                                    "от поправки Ламе (lame_sensitivity) - подтверждением теории это не служит, оценка"))


def thermal_block(rows, k_used, fit, c_th, k_hub=None, kbc=None):
    """тепловой член правила: c_th, формула, подбор, сочетания класса и сплава с колёсами оценки (covered) и без них;
    чувствительность к поправке Ламе (lame_sensitivity), запас никеля (ni_margin), сверка с тонким диском (thin_disk_check)"""
    used = set(k_used)
    cov = sorted({f"{r['wheel_class']}/{r['group']}" for r in rows if _name(r) in used and r.get("wheel_class") and r.get("group")})
    allc = [f"{c}/{g}" for c in ("double", "single") for g in sorted(set(S3.GROUPS.values()))]
    ls = lame_sensitivity(rows, c_th, k_hub) if k_hub and any("sigma_mech_MPa" in r["hub"] for r in rows) else None
    return dict(model=S3.HUB_MODEL, c_th=c_th,
                formula=("σ_L1 = σ_мех + c_th·σ_th (strength_l1_3d.hub_sigma_L1); σ_th = g·E(T_ср)·Δε, Δε = α(T2)(T2 − 20) − α(T1)(T1 − 20), "
                         "g = 1/2 у отверстия (сборный ротор), 1/4 у сплошного центра (цельный; strength_l1_3d.sigma_th) - тонкий диск, "
                         "поле 3D; таблицы E и КТР - как 3D; оценка"),
                fit=fit, covered=cov, not_covered=[x for x in allc if x not in cov],
                by_class_alloy=by_class_alloy(rows, k_used), lame_sensitivity=ls, ni_margin=ni_margin(ls, k_hub) if ls else None,
                thin_disk_check=thin_disk_check(ls, c_th, kbc) if ls else None,
                note=("c_th подобран по разным колёсам оценки внутри класса колеса; per_class - подбор по одному классу "
                      "(чувствительность). Сплав от геометрии отделяется только в двустороннем классе (by_class_alloy.*.confounded): там "
                      "c_th стоит на одной геометрии Al-колеса; в одностороннем c_th не отделяется от поправки Ламе (lame_sensitivity). "
                      "Сочетания not_covered (класс/сплав) колёс оценки не имеют: для них k_hub перенесён по тепловому члену - оценка, в "
                      "записи колеса уровня 1 пометка k_hub_transfer (у одностороннего - с полосой переноса по показателю Ламе)"))


def blade_mid_check(rows, C_te):
    """пик лопатки в середине пера (пометка blade_mid) против правила te_c: отношение yr лопатки 3D (наибольший yield_ratio_avg
    области) к предсказанию te_c при C_te калибровки (C_te·ρU2²(b2/D2)² sin β2л / σ0,2(T2)); ratio_max - наибольшее"""
    out = []
    for r in rows:
        b = r["blade"]
        if not any(f["code"] == "blade_mid" for f in r["flags"]) or not b.get("ys_T2_MPa") or b.get("yr_3d") is None or not C_te:
            continue
        te = C_te * float(b["formula_MPa"]) / float(b["ys_T2_MPa"])
        out.append(dict(wheel=_name(r), group=r.get("group"), yr_blade_3d=b["yr_3d"], te_pred=_r(te, 4), ratio=_r(b["yr_3d"] / te, 4),
                        C_needed=_r(float(b["yr_3d"]) * float(b["ys_T2_MPa"]) / float(b["formula_MPa"])), at_r_r2=b["at_r_r2"],
                        yield_at_r_r2=b.get("yield_at_r_r2")))
    top = max(out, key=lambda x: x["ratio"]) if out else None
    return dict(wheels=out, ratio_max=top["ratio"] if top else None, ratio_max_from=top["wheel"] if top else None,
                yr_blade_max=_r(max(x["yr_blade_3d"] for x in out), 4) if out else None,
                rule=("ratio = yr лопатки 3D / (C_te·ρU2²(b2/D2)² sin β2л / σ0,2(T2)) у колёс с пометкой blade_mid (C_needed - C, при "
                      "котором te_c дал бы yr лопатки 3D)"),
                note=("правила пика в середине пера нет: te_c его не описывает, на этих колёсах yr лопатки 3D выше предсказания te_c "
                      "(до ratio_max раз). В записи колеса уровня 1 - оценка blade_mid_est = te_ratio·ratio_max с пометкой «не проверено»; "
                      "правилом не применяется"))


def rim_check(rows):
    """пик «ступицы» на ободе (пометка hub_rim, исключён из k_hub): yr по сетке base и fine (×(1 + conv) при conv > 0) против yr
    лопатки 3D (наибольший yield_ratio_avg области, у кромки r/r2 >= 0,95) - пик обода покрывает правило te_c, если yr лопатки у
    кромки не ниже yr обода по сетке fine"""
    out = []
    for r in rows:
        if not any(f["code"] == "hub_rim" for f in r["flags"]):
            continue
        h, b = r["hub"], r["blade"]
        c = h.get("conv_fine")
        fine = float(h["yr_3d"]) * (1.0 + float(c)) if isinstance(c, (int, float)) and c > 0 else float(h["yr_3d"])
        at = b.get("yield_at_r_r2")
        yn, yl = h.get("yr_node_3d"), h.get("yr_L1")
        out.append(dict(wheel=_name(r), group=r.get("group"), wheel_class=r.get("wheel_class"), hub_yr_base=h["yr_3d"], conv=c,
                        hub_yr_fine=_r(fine, 4), hub_yr_node=_r(yn, 4) if isinstance(yn, (int, float)) else None,
                        bore_yr=None, bore_k_yr_upper=_r(float(yn) / float(yl), 4) if isinstance(yn, (int, float)) and yl else None,
                        blade_yr=b.get("yr_3d"), blade_yield_at_r_r2=at,
                        covered=b.get("yr_3d") is not None and at is not None and at >= 0.95 and float(b["yr_3d"]) >= fine))
    ku = [x["bore_k_yr_upper"] for x in out if x.get("bore_k_yr_upper") is not None]
    combos = sorted({f"{x['wheel_class']}/{x['group']}" for x in out})
    bore = {k: [r for r in rows if f"{r.get('wheel_class')}/{r.get('group')}" == k and r["hub"].get("yr_3d") is not None
                and not any(f["code"] == "hub_rim" for f in r["flags"])] for k in combos}
    unconv = lambda r: any(f["code"] == "hub_unconverged" for f in r["flags"])          # noqa: E731
    return dict(wheels=out, n=len(out), n_hub_fine_over_1=sum(1 for x in out if x["hub_yr_fine"] > 1.0),
                hub_yr_fine_max=max((x["hub_yr_fine"] for x in out), default=None), all_covered=all(x["covered"] for x in out),
                bore_yr_known=False, bore_k_yr_upper_range=[min(ku), max(ku)] if ku else None,
                rim_combos=combos, bore_peak_wheels={k: [_name(r) for r in v] for k, v in bore.items()},
                no_bore_data=[k for k in combos if not bore[k]],
                bore_unconverged_only=[k for k in combos if bore[k] and all(unconv(r) for r in bore[k])],
                note=("пик «ступицы» на ободе (r = r2, у выходной кромки) правило текучести ступицы не описывает - колесо исключено из "
                      "k_hub (hub_rim); пик обода покрывает te_c: у каждого такого колеса yr лопатки у кромки (r/r2 >= 0,95) не ниже yr "
                      "обода по сетке fine (covered). Это покрытие ПИКА ОБОДА, а не расточки: post3d осредняет в узле наибольшего "
                      "σ/σ0,2 области (угол обода), yr у расточки этих колёс не записан - не известен (bore_yr None). Узловой максимум "
                      "области (hub_yr_node) даёт только верхнюю оценку k_yr расточки (bore_k_yr_upper = hub_yr_node / yr_L1) - она выше "
                      "k_hub, так что расточка может быть и строже, и мягче калибровки. При оценке, строже ли правило 3D, эти колёса "
                      "не считаются «3D прошло» (rule_vs_3d: bore_unknown). Сочетания класса и сплава этих колёс - rim_combos; у "
                      "сочетания есть данные у расточки, если у него есть колесо с пиком ступицы не на ободе (bore_peak_wheels). Без "
                      "данных у расточки - no_bore_data; только с несошедшимся пиком (hub_unconverged) - bore_unconverged_only. "
                      "Проверка - перечитать сохранённые .frd с окном у расточки (на стороне воронки, fea_mass закреплён) - не сделано"))


def mesh_basis(rows, C_used, k_used, C_te, k_hub):
    """константы - по пикам сетки base, как вердикт 3D (post3d); те же колёса по пикам сетки fine (×(1 + conv)) - справочно"""
    def mx(names, val):
        xs = [(val(r), _name(r)) for r in rows if _name(r) in names and val(r) is not None]
        return max(xs) if xs else (None, None)
    kf, kf_from = mx(set(k_used), lambda r: r["hub"].get("k_yr_fine"))
    cf, cf_from = mx(set(C_used), lambda r: r["blade"].get("C_fine"))
    ch = [r["hub"].get("conv_fine") for r in rows if _name(r) in set(k_used)]
    cb = [r["blade"].get("conv_fine") for r in rows if _name(r) in set(C_used)]
    return dict(basis="base", same_as="post3d.verdict - вердикт 3D L3 судит пики сетки base",
                k_hub_fine=kf, k_hub_fine_from=kf_from, k_hub_fine_over_base=_r(kf / k_hub, 4) if kf and k_hub else None,
                C_te_fine=cf, C_te_fine_from=cf_from, C_te_fine_over_base=_r(cf / C_te, 4) if cf and C_te else None,
                conv_hub_used=dict(_spread(ch) or {}, n_positive=sum(1 for x in ch if isinstance(x, (int, float)) and x > 0)),
                conv_blade_used=dict(_spread(cb) or {}, n_positive=sum(1 for x in cb if isinstance(x, (int, float)) and x > 0)),
                note=("k_hub и C_te подогнаны к пикам сетки base - как вердикт 3D L3 (тот же post3d на той же сетке); это не верхняя "
                      "оценка против сошедшегося по сетке 3D: по пикам сетки fine (×(1 + conv) у тех же колёс) k_hub и C_te выше "
                      "(k_hub_fine, C_te_fine). Пик лопатки у корня кромки без галтели растёт со сгущением (особенность угла) - для C_te "
                      "база base выбрана намеренно (пометка blade_mesh); пик ступицы у расточки, недоразрешённый более чем на 15 %, берётся "
                      "с сетки fine (hub_underresolved)"))


def rule_vs_3d(rows, k_hub, k_l3raw, mode, k_used=None, solid_set=None):
    """правило текучести ступицы на колёсах 3D против вердикта 3D L3 (сырой yr сетки base, как post3d): u = yr_L1·k (k - по режиму
    mode: "l3raw_solid" - у цельных колёс k_l3raw, "common" - общий k_hub) против yr_3D без поправок. Классы: fail_both, pass_both,
    rule_stricter (правило отказывает, 3D проходит), rule_softer (правило пропускает, 3D отказывает - опасно); пик на ободе (hub_rim)
    - bore_unknown: yr у расточки не известен, «3D прошло» не считается. min_rule_over_3d - наименьшее u/yr_3D по группе сплава.
    in_k_set - колесо входит в множество, по которому взят его k (k_used - колёса оценки k_hub, solid_set - цельные колёса l3_gate для
    k_hub_l3raw): у таких колёс u >= yr_3D по построению (k - наибольшее по ним же; при общем k_hub у цельных колёс - только против
    исправленного yr, поэтому в "common" цельные колёса не в множестве); out_of_k_set - колёса вне множества (не bore_unknown)"""
    used, sset = set(k_used or ()), set(solid_set or ())
    cats, per, ratio = collections.Counter(), [], collections.defaultdict(list)
    for r in rows:
        h = r["hub"]
        if h.get("yr_L1") is None or h.get("yr_3d") is None:
            continue
        sol = r.get("bore") == "core"
        k = k_l3raw if (mode == "l3raw_solid" and sol and k_l3raw) else k_hub
        u, y = float(h["yr_L1"]) * float(k), float(h["yr_3d"])
        if any(f["code"] == "hub_rim" for f in r["flags"]):
            cat = "bore_unknown"
        else:
            cat = ("fail_both" if u > 1 and y > 1 else "pass_both" if u <= 1 and y <= 1 else "rule_stricter" if u > 1 else "rule_softer")
            ratio[r.get("group")].append(u / y)
        cats[cat] += 1
        ink = (_name(r) in sset) if (sol and mode == "l3raw_solid" and k_l3raw) else (not sol and _name(r) in used)
        per.append(dict(wheel=_name(r), group=r.get("group"), solid=sol, k=_r(k), u=_r(u, 4), yr_3d_raw=_r(y, 4), category=cat,
                        in_k_set=ink))
    return dict(mode=mode, counts=dict(sorted(cats.items())), wheels=per,
                min_rule_over_3d={g: _r(min(v), 4) for g, v in sorted(ratio.items()) if g},
                out_of_k_set=[x["wheel"] for x in per if x["category"] != "bore_unknown" and not x["in_k_set"]],
                note=("вердикт 3D L3 - сырой yr сетки base (post3d, без поправок); u = yr_L1·k правила; колёса с пиком на ободе "
                      "(hub_rim) - bore_unknown, не «3D прошло». rule_softer = 0 у колёс in_k_set выполняется по построению (k - "
                      "наибольшее по этим же колёсам, u >= yr_3D) и проверкой вне выборки не служит; опровергнуть его могут только "
                      "колёса out_of_k_set и новые итоги 3D"))


def l3_gate_code(decision=None):
    """код решения l3_gate: None (не принято) или вариант из L3_GATE_OPTIONS; любое другое значение - ValueError"""
    d = L3_GATE_DECISION if decision is None else decision
    if d is not None and d not in L3_GATE_OPTIONS:
        raise ValueError(f"L3_GATE_DECISION {d!r}: допустимо None или {L3_GATE_OPTIONS}")
    return d


def fea_mass_job_names(pattern=None):
    """имена задач (jobs[].name) файлов задач fea_mass в ветке -> {имя: файл}; pattern - glob от корня репозитория (по умолчанию
    FEA_MASS_JOBS_GLOB)"""
    out = {}
    for p in sorted(glob.glob(os.path.join(REPO, pattern or FEA_MASS_JOBS_GLOB), recursive=True)):
        try:
            d = json.load(open(p, encoding="utf-8"))
        except (OSError, ValueError):
            continue
        for j in d.get("jobs") or [] if isinstance(d, dict) else []:
            if isinstance(j, dict) and isinstance(j.get("name"), str):
                out.setdefault(j["name"], _rel(p))
    return out


def l3_side_applied(globs=None):
    """вариант a, сторона L3 по фактическому состоянию: файлы отбора и задач L3 (L3_SIDE_GLOBS), которые ссылаются на вердикт L3
    цельных колёс с поправкой Ламе - поле solid_verdict {file: reverdict_l3_solid.OUT, sha256: sha256 текущего файла}. Возвращает
    (применён ли: есть ссылка и reverdict_l3_solid.APPLIED_TO_L3, список файлов со ссылкой, почему нет)"""
    import reverdict_l3_solid as RV      # noqa: E402  (тянет post3d fea_mass - только чтение, только для варианта a)
    want = os.path.join(REPO, RV.OUT)
    sha = _sha(want) if os.path.isfile(want) else None
    refs = []
    for g in globs or L3_SIDE_GLOBS:
        for p in sorted(glob.glob(os.path.join(REPO, g))):
            try:
                sv = (json.load(open(p, encoding="utf-8")) or {}).get("solid_verdict")
            except (OSError, ValueError, AttributeError):
                continue
            if isinstance(sv, dict) and sv.get("file") == RV.OUT and sha and sv.get("sha256") == sha:
                refs.append(_rel(p))
    why = []
    if not RV.APPLIED_TO_L3:
        why.append("reverdict_l3_solid.APPLIED_TO_L3 = False")
    if not refs:
        why.append(f"ни один файл отбора или задач L3 ({', '.join(globs or L3_SIDE_GLOBS)}) не ссылается на {RV.OUT} с текущим sha256 "
                   "(поле solid_verdict)")
    return (not why), refs, why


def l3_gate_problems(decision, k_mode=None, l3_applied=None, pending_3d=None, fea_jobs=None):
    """согласованность решения l3_gate с кодом (причины отказа сборки L1 v3.5, пустой список - согласовано). decision - код решения
    (None - не принято); k_mode - режим k_hub правила (по умолчанию strength_l1_3d.HUB_K_MODE); l3_applied - вердикт L3 цельных
    колёс с поправкой Ламе применяется в отборе L3 (по умолчанию - по фактическому состоянию, l3_side_applied: флаг
    reverdict_l3_solid.APPLIED_TO_L3 и ссылка файла отбора или задач L3); pending_3d - номер задачи 3D цельного колеса без ложного
    отверстия (по умолчанию L3_GATE_PENDING_3D); fea_jobs - имена задач fea_mass (по умолчанию fea_mass_job_names()). Неизвестный код -
    ValueError:
      c - нужен HUB_K_MODE "l3raw_solid" (у цельных колёс k_hub_l3raw);
      a - правило с поправкой Ламе (HUB_K_MODE не "l3raw_solid") и вердикт L3 цельных колёс с той же поправкой на стороне L3;
      b - правило с поправкой Ламе и номер задачи 3D цельного колеса без ложного отверстия - задача из файла задач fea_mass в ветке"""
    if decision is None:
        return ["l3_gate не решён: вердикт 3D L3 судит цельные колёса по сырому yr (с ложным отверстием); решение записать в "
                "calib_l1_from_3d.L3_GATE_DECISION и пересобрать калибровку"]
    if decision not in L3_GATE_OPTIONS:
        raise ValueError(f"решение l3_gate {decision!r}: допустимо {L3_GATE_OPTIONS}")
    mode = k_mode or S3.HUB_K_MODE
    why = []
    if mode not in L3_GATE_K_MODES[decision]:
        why.append(f"l3_gate = {decision!r}, а strength_l1_3d.HUB_K_MODE = {mode!r}: вариант {decision} требует "
                   f"{' или '.join(repr(x) for x in L3_GATE_K_MODES[decision])}")
    if decision == "a":
        miss = []
        if l3_applied is None:
            l3_applied, _, miss = l3_side_applied()
        if not l3_applied:
            why.append("l3_gate = 'a': вердикт L3 цельных колёс с поправкой Ламе (reverdict_l3_solid.py) на стороне L3 не применяется "
                       f"({'; '.join(miss) or 'APPLIED_TO_L3'}) - L3 по-прежнему судит сырой yr post3d")
    if decision == "b":
        job = L3_GATE_PENDING_3D if pending_3d is None else pending_3d
        if not (isinstance(job, str) and job.strip()):
            why.append("l3_gate = 'b': задача 3D цельного колеса без ложного отверстия не записана (calib_l1_from_3d.L3_GATE_PENDING_3D)")
        else:
            names = fea_mass_job_names() if fea_jobs is None else fea_jobs
            if job.strip() not in names:
                why.append(f"l3_gate = 'b': задачи {job.strip()!r} (L3_GATE_PENDING_3D) нет в файлах задач fea_mass ветки "
                           f"({FEA_MASS_JOBS_GLOB}) - номер должен называть закоммиченную задачу")
    return why


def l3_gate(rows, k_used, k_hub):
    """несоответствие правила v3.5 и вердикта 3D L3 у цельных колёс: правило с общим k_hub калибровано по yr_3D с поправкой Ламе,
    вердикт 3D (post3d.verdict, CRIT yield_ratio_max = 1) - по сырому yr сетки base с ложным отверстием. Цельное колесо на пределе
    правила с общим k_hub (yr_L1·k_hub = 1) даёт в 3D yr = множитель Ламе. Строже - k_hub в базе вердикта L3 у цельных колёс
    (k_hub_l3raw): наибольшее сырое k_yr (без поправок, сетка base) по всем цельным колёсам, которые вердикт L3 судит по сырому yr, -
    и с пометкой hub_unconverged (вердикт её не знает); без пиков на ободе (hub_rim: правило текучести ступицы их не описывает, их
    покрывает te_c - rim_check). Применяется только к цельным колёсам (strength_l1_3d.HUB_K_MODE "l3raw_solid") - решение
    10.12.2026, вариант c (L3_GATE_DECISION)"""
    code = l3_gate_code()
    used = set(k_used)
    solid = [r for r in rows if r.get("bore") == "core" and any(f["code"] == "bore_edge" for f in r["flags"])
             and not any(f["code"] == "hub_rim" for f in r["flags"])]
    fac = [dict(wheel=_name(r), factor=next(f["factor"] for f in r["flags"] if f["code"] == "bore_edge"), used=_name(r) in used,
                k_yr_raw=r["hub"].get("k_yr_raw"), k_yr=r["hub"].get("k_yr"),
                flags=[f["code"] for f in r["flags"] if f["affects"] == "k_hub" and f["code"] != "bore_edge"])
           for r in solid]
    raw = [(r["hub"]["k_yr_raw"], _name(r)) for r in solid if r["hub"].get("k_yr_raw") is not None]
    kr, kr_from = max(raw) if raw else (None, None)
    fs = [x["factor"] for x in fac]
    options = {"a": ("правило v3.5 с общим k_hub (поправка Ламе) + вердикт L3 цельных колёс с той же поправкой (reverdict_l3_solid.py, "
                     "сторона воронки; fea_mass закреплён): оценка Ламе (тонкий диск) несёт и правило L1, и вердикт L3 - без проверки"),
               "b": ("правило v3.5 с общим k_hub + 3D цельного колеса без ложного отверстия (новый прогон 3D): единственный вариант, "
                     "который проверяет оценку Ламе"),
               "c": ("строже: у цельных колёс правило в базе вердикта L3 - k_hub_l3raw (strength_l1_3d.HUB_K_MODE \"l3raw_solid\"; "
                     "recheck_l1_rules.py, набор v35 с 10.12.2026; прежнее правило - набор v35_common)")}
    return dict(
        verdict="post3d.verdict: σ/σ0,2 осреднённого пика при 100 % (yield_ratio_avg_max) <= CRIT yield_ratio_max = 1 - по сырому yr "
                "сетки base, с ложным отверстием цельного колеса; поправки Ламе в fea_mass нет (код fea_mass закреплён)",
        mismatch=(f"цельное колесо на пределе правила v3.5 с общим k_hub (yr_L1·k_hub = 1) в 3D даст yr = множитель Ламе "
                  f"{_r(min(fs), 4)}-{_r(max(fs), 4)} > 1 - отказ 3D L3 при допуске L1" if fs else None),
        solid_wheels=fac, factor_range=[_r(min(fs), 6), _r(max(fs), 6)] if fs else None,
        k_hub_l3raw=_r(kr), k_hub_l3raw_from=kr_from, k_hub_l3raw_over_common=_r(kr / k_hub, 4) if kr and k_hub else None,
        k_hub_l3raw_rule=("наибольшее сырое k_yr (yr_3D сетки base без поправок / yr_L1) по цельным колёсам (bore = core), включая "
                          "hub_unconverged (вердикт L3 судит их по тем же сырым пикам), без hub_rim (пик на ободе - te_c); применяется "
                          "только к цельным колёсам"),
        applies_to="цельные колёса (bore = core, rotor_join «заодно» или «сварка»); у сборных - общий k_hub",
        options=[f"{k}: {v}" for k, v in options.items()], option_codes=list(L3_GATE_OPTIONS),
        k_modes={k: list(v) for k, v in L3_GATE_K_MODES.items()},
        decided=code is not None, decision_code=code,
        decision=("решение не принято; до него сборка L1 v3.5 отказывает (make_jobs_l1.v35_ready)" if code is None else
                  f"вариант {code}: {options[code]} - {L3_GATE_DECIDED}; почему: {L3_GATE_WHY}"),
        decided_how=L3_GATE_DECIDED if code is not None else None,
        pending_3d=L3_GATE_PENDING_3D,
        lame_note=("только вариант b (3D цельного колеса без ложного отверстия) проверяет оценку Ламе; вариант a делает её несущей и на "
                   "L1, и на L3 без проверки. Если 3D подтвердит поправку Ламе, правило цельных колёс смягчается до общего k_hub "
                   "(вариант a). При варианте c оценка Ламе остаётся в c_th и общем k_hub (никелевые цельные колёса - в их подборе): "
                   "колёса на стяжке её чувствуют - thermal.lame_sensitivity"))


def calibrate(rows, sources, duplicates=None, c_th=None):
    """строки колёс -> документ калибровки. c_th - тепловой коэффициент σ_L1 (None - подбор fit_c_th по строкам); поля ступицы,
    зависящие от него, пересчитываются в строках (_hub_dep)"""
    if not rows:
        raise SystemExit("нет колёс компрессора в итогах 3D - калибровать нечем")
    fit = fit_c_th(rows) if c_th is None else None
    c = float(c_th) if c_th is not None else (fit["c_th"] if fit else 0.0)
    for r in rows:
        _hub_dep(r, c)
    C_te, C_from, C_used, C_excl, _ = upper(rows, "C_te", lambda r: r["blade"]["C"])
    k_hub, k_from, k_used, k_excl, k_none = upper(rows, "k_hub", lambda r: r["hub"].get("k_yr"))
    all_C = max(rows, key=lambda r: r["blade"]["C"])
    with_k = [r for r in rows if r["hub"].get("k_yr_raw") is not None]
    all_k = max(with_k, key=lambda r: r["hub"]["k_yr_raw"]) if with_k else None
    used_set = set(k_used)
    k_s_used = [r["hub"]["k_L1_corr"] for r in rows if _name(r) in used_set]
    corrected = [dict(wheel=_name(r), factor=r["hub"]["correction"], formulas=[f["formula"] for f in r["flags"]
                                                                                if f.get("action") == "correct"],
                      yr_3d=r["hub"]["yr_3d"], yr_3d_corr=r["hub"]["yr_3d_corr"], k_yr_raw=r["hub"]["k_yr_raw"], k_yr=r["hub"]["k_yr"],
                      used=_name(r) in used_set)
                 for r in rows if r["hub"].get("correction") not in (None, 1.0)]
    n = len(rows)
    nvar = len({(r["cases_file"], r["key"]) for r in rows})
    ncon = len({r["key"] for r in rows})
    ndist = _distinct(rows)
    runs = sorted({r.get("run") for r in rows if r.get("run")})
    grp = by_group(rows)
    cls = by_class(rows)
    kbc = k_hub_by_class(rows, k_hub)
    th = thermal_block(rows, k_used, fit, c, k_hub, kbc)
    gate = l3_gate(rows, k_used, k_hub)
    code = ["routes/gtu/funnel/calib_l1_from_3d.py", "routes/gtu/funnel/strength_l1_3d.py", "routes/gtu/funnel/strength_l1.py",
            "routes/gtu/platform/fea/disk_results.json", "routes/gtu/platform/fea/materials.json"]
    kf = next((r for r in rows if _name(r) == k_from), None)
    twins = [dict(wheel=_name(r), twin_of=r["twin_of"]) for r in rows if r.get("twin_of")]
    review = [dict(wheel=_name(r), flags=[f["code"] for f in r["flags"] if f.get("review")]) for r in rows
              if any(f.get("review") for f in r["flags"])]
    return dict(
        title="Калибровка правил прочности колёс компрессора уровня 1 (v3.5) по 3D",
        date=datetime.date.today().isoformat(),
        status=(f"предварительно, {n} {_plural(n, ('колесо', 'колеса', 'колёс'))} "
                f"({nvar} {_plural(nvar, ('вариант', 'варианта', 'вариантов'))}, {ncon} "
                f"{_plural(ncon, ('концепция', 'концепции', 'концепций'))}, {ndist} "
                f"{_plural(ndist, ('разное колесо', 'разных колеса', 'разных колёс'))} по выходу и ступице; {', '.join(runs)})"),
        n_wheels=n, n_variants=nvar, n_concepts=ncon, n_distinct_wheels=ndist, runs=runs,
        C_te=C_te, C_te_from=C_from, k_hub=k_hub, k_hub_from=k_from, k_hub_from_group=kf.get("group") if kf else None,
        k_hub_from_class=kf.get("wheel_class") if kf else None,
        k_hub_basis=S3.HUB_BASIS, k_hub_ys_T=S3.HUB_YS_T, k_hub_model=S3.HUB_MODEL, c_th=c,
        n_used=dict(C_te=len(C_used), k_hub=len(k_used), C_te_distinct=_distinct(rows, set(C_used)),
                    k_hub_distinct=_distinct(rows, used_set)),
        excluded=dict(C_te=C_excl, k_hub=k_excl, k_hub_no_value=k_none,
                      rule="пометка с action exclude исключает колесо из оценки величины, которую калибрует область пика (ARTIFACTS: "
                           "пик ступицы -> k_hub, пик лопатки -> C_te); k_hub_no_value - нет σ0,2 сплава или yr_3D"),
        corrected=dict(k_hub=corrected, rule="пометка с action correct: yr_3D колеса делится на множитель формулы (ARTIFACTS, "
                                             "CORRECTIONS); k_yr - после поправки, k_yr_raw - до"),
        review=review,
        duplicates=list(duplicates or []),
        twins=dict(wheels=twins, key="twin_key: D2, b2, β2л, частота, сплав, расточка, двусторонность, поле температур (сетка 3D)",
                   note="почти одинаковые колёса двух отборов одной концепции: выход и ступица те же, различаются только углы входа "
                        "(beta1h, beta1s) и зависящее от них (объём, узлы сетки) - не независимые данные"),
        artifacts=[{k: a.get(k) for k in ("code", "region", "at", "action", "affects", "measure", "op", "lim", "when", "formula",
                                          "review", "text")} for a in ARTIFACTS],
        corrections={k: v[1] for k, v in CORRECTIONS.items()},
        rule=dict(te="σ_te = C_te·ρU2²·(b2/D2)²·sin β2л <= σ0,2(T2) (strength_l1_3d.wheel_rules, te_cN)",
                  hub=("yr_L1 = (σ_мех + c_th·σ_th)/σ0,2(T1) <= 1/k_hub (yield_cN; strength_l1_3d.hub_yield_L1 - та же функция, что "
                       "у калибровки; σ_th - тепловое напряжение у расточки по сплаву, strength_l1_3d.sigma_th); k_hub в базе запасов при "
                       "σ0,2(T1): k_yr = yr_3D/yr_L1, yr_3D = σ_3D/σ0,2(T у пика) (у цельных колёс - с поправкой Ламе) - yr_L1·k_hub = "
                       "yr_3D колеса оценки; c_th - подбор fit_c_th (thermal.fit); k_hub по strength_l1_3d.HUB_K_MODE: с 10.12.2026 "
                       "(l3_gate, вариант c) у цельных колёс - l3_gate.k_hub_l3raw, у колёс на стяжке - общий k_hub"),
                  decisions="D2 (07.12.2026): текучесть ступицы - жёсткое правило в базе запасов, артефакты 3D - не в оценке; D3 "
                            "(09.12.2026, принято как рекомендованное): σ0,2 правила и калибровки - при T1 (там пик 3D - по допущению "
                            "поля температур 3D: T у оси = T входа, не проверено), поправка Ламе вместо исключения пика у ложного "
                            "отверстия, исключение - только пик, который base завышает (conv < −0,15); Al - таблица σ0,2 "
                            "materials3d.AL (не проверено, оценка). Тепловой член c_th·σ_th (10.12.2026) - исправление замечания "
                            "проверки (сплав колеса в σ_L1), не решение владельца. l3_gate (вердикт L3 цельных колёс) - вариант c, "
                            "принято как рекомендованное (10.12.2026): у цельных колёс k_hub_l3raw. Не принято: k_hub по классу колеса "
                            "(k_hub_by_class)"),
        how=("оценка - наибольшее по колёсам без исключающих пометок артефакта 3D, общее для всех сплавов и классов колёс (сплав - через "
             "тепловой член c_th·σ_th, c_th - подбор внутри класса колеса); C = σ_лопатки,3D/(ρU2²(b2/D2)² sin β2л), k_yr = "
             "yr_3D/yr_L1; σ_3D - «осреднённый пик» post3d при 100 % частоты на сетке base (радиус 1,5 элемента, галтелей нет - "
             "зависит от сетки; изменение на fine - conv_fine у каждого колеса, константы по fine - mesh_basis), как вердикт 3D L3. "
             "Оценка"),
        by_group=grp,
        by_class=cls,
        k_hub_by_class=kbc,
        thermal=th,
        class_effect=_class_effect(cls, kbc, th["by_class_alloy"], th),
        mesh_basis=mesh_basis(rows, C_used, k_used, C_te, k_hub),
        l3_gate=gate,
        blade_mid_check=blade_mid_check(rows, C_te),
        rim_check=rim_check(rows),
        rule_vs_3d={m: rule_vs_3d(rows, k_hub, gate.get("k_hub_l3raw"), m, k_used, [x["wheel"] for x in gate.get("solid_wheels") or []])
                    for m in ("l3raw_solid", "common")},
        spread=dict(C=_spread([r["blade"]["C"] for r in rows]), k_yr=_spread([r["hub"].get("k_yr") for r in rows]),
                    k_L1=_spread([r["hub"].get("k_L1") for r in rows]), k_L2=_spread([r["hub"].get("k_L2") for r in rows]),
                    k_L1_over_k_yr=_spread([r["hub"]["k_L1_corr"] / r["hub"]["k_yr"] for r in rows if r["hub"].get("k_yr")]),
                    k_yr_c0_used=_spread([r["hub"].get("k_yr_c0") for r in rows if _name(r) in used_set]),
                    C_used=_spread([r["blade"]["C"] for r in rows if _name(r) in set(C_used)]),
                    k_yr_used=_spread([r["hub"]["k_yr"] for r in rows if _name(r) in used_set])),
        reference=dict(
            all_wheels=dict(C_te=all_C["blade"]["C"], C_te_from=_name(all_C), k_hub=all_k["hub"]["k_yr_raw"] if all_k else None,
                            k_hub_from=_name(all_k) if all_k else None,
                            note="справочно: наибольшее по всем колёсам, с пометками, без поправок и исключений (recheck_l1_rules.py, "
                                 "набор v35_all)"),
            stress_basis=dict(k_L1_max_used=_r(max(k_s_used)) if k_s_used else None,
                              note="справочно: отношение напряжений σ_3D/σ_L1 (σ_L1 = σ_мех + c_th·σ_th; после поправки Ламе) по тем "
                                   "же колёсам - при σ0,2(T1) k_yr ≈ k_L1 (пик 3D при T1); правилом не используется")),
        wheels=rows, sources=sources,
        code=[dict(file=f, sha256=_sha(os.path.join(REPO, f))) for f in code],
        note=("перезаписывается по слитым итогам 3D: python3 routes/gtu/funnel/calib_l1_from_3d.py [--results <fea3d_results_*.json.gz> "
              "...]; правила v3.5 читают C_te, k_hub, k_hub_basis, k_hub_ys_T, k_hub_model, c_th (и k_hub_by_class при HUB_K_MODE "
              "by_class, l3_gate.k_hub_l3raw при l3raw_solid - действует с 10.12.2026, thermal.covered, thermal.lame_sensitivity и "
              "blade_mid_check - пометки записи) из этого файла (нет "
              "файла - правила выключены; k_hub в другой базе, при другой температуре σ0,2 или по другой модели σ_L1 - правило "
              "текучести ступицы выключено); отпечаток уровня 1 (funnel_l1.code_sha) - по полям strength_l1_3d.CALIB_RULE_FIELDS, "
              "дата и sha256 кода его не меняют"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--results", nargs="*", default=list(DEFAULT_RESULTS), help="итоги 3D (glob, относительно корня репозитория)")
    ap.add_argument("--l2", default=DEFAULT_L2, help="итог L2 с fea.compN.vm_max_MPa ('' - без L2)")
    ap.add_argument("--out", default=S3.CALIB_FILE)
    ap.add_argument("--dry-run", action="store_true", help="только напечатать, файл не писать")
    a = ap.parse_args(argv)
    paths = []
    for g in a.results:
        for p in sorted(glob.glob(os.path.join(REPO, g) if not os.path.isabs(g) else g, recursive=True)):
            if os.path.realpath(p) not in paths:
                paths.append(os.path.realpath(p))
    dups = []
    rows, sources = wheel_rows(paths, os.path.join(REPO, a.l2) if a.l2 else None, duplicates=dups)
    doc = calibrate(rows, sources, dups)
    for r in rows:
        print(f"{_name(r)} {r['alloy']}: C {r['blade']['C']:.1f}, k_yr {r['hub'].get('k_yr')} (без поправки {r['hub'].get('k_yr_raw')}), "
              f"k_L1 {r['hub']['k_L1']:.3f}, пометки {','.join(f['code'] for f in r['flags']) or '-'}")
    for d in dups:
        print(f"повтор: {d['dropped']['run']}:{d['dropped']['key']}/{d['dropped']['part']} = {d['kept']['run']}:{d['kept']['key']}/"
              f"{d['kept']['part']} (input_fp {d['input_fp']}, статика совпадает: {d['same_static_100']})")
    print(f"C_te {doc['C_te']} ({doc['C_te_from']}, колёс {doc['n_used']['C_te']}), k_hub {doc['k_hub']} ({doc['k_hub_from']}, "
          f"колёс {doc['n_used']['k_hub']}, база {doc['k_hub_basis']} при σ0,2({doc['k_hub_ys_T']}), c_th {doc['c_th']}); по группам: "
          + "; ".join(f"{g} C_te {v['C_te']} k_hub {v['k_hub']}" for g, v in doc["by_group"].items())
          + f"; по всем: C_te {doc['reference']['all_wheels']['C_te']}, k_hub {doc['reference']['all_wheels']['k_hub']}; {doc['status']}")
    if not a.dry_run:
        with open(a.out, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
            fh.write("\n")
        print("->", _rel(a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
