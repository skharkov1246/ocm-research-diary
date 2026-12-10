#!/usr/bin/env python3
"""Пространство сквозных концепций «от топлива до вала» (уровень облика): геном, декодирование в концепцию блоков,
дескрипторы ниш MAP-Elites, генератор концепций по индексу с делением на части.

Зачем. Фокус владельца 15.11.2026: «подбираем топовые конструкции всего процесса — от поступления топлива до вала;
глубже в расчёты не погружаемся; концентрируемся на геометрии, которая даст наибольшую эффективность и значительно
повысит КПД на тонну агрегата». Здесь — пространство поиска: дискретные выборы шести блоков (process/blocks) и способа
изготовления плюс непрерывные параметры облика (π и её распределение, T41 по классу охлаждения, эффективность
рекуператора, деление расширения при подогреве, доля риформинга, коэффициенты работы ступеней, нагрузка турбины).

Геном — вектор x в [0, 1)^D (D = len(GENES)). Дискретный ген: вариант = по накопленным весам (веса — доля начальной
выборки, оценка; MAP-Elites их не использует). Непрерывный ген: величина ВНУТРИ окна, которое зависит от уже выбранных
блоков (π - в диапазоне типа компрессора funnel_space.PI_RANGE, T41 - от 850 °C до предела класса охлаждения и сплава
make_model.t41_limit и т. д.), поэтому каждое значение гена осмысленно. Декодирование детерминировано; где выбор
бессмыслен по построению (класс P при литой горячей части, оболочка без печатного корпуса), он заменяется ближайшим
осмысленным с записью в repairs. Правила совместимости блоков (compat) здесь не применяются - их проверяет оценка.

Дескрипторы ниш (сетка 32 × 6 × 24 × 4 = 18 432): топология цикла (рекуператор, промохлаждение, повторный подогрев, IBC,
химическая рекуперация — 2^5), схема камеры (6), архитектура (компрессор 4 × турбина 2 × вал 3), изготовление (4).

Генератор по индексу: концепция i точки KV — строка i последовательности Соболя (scipy.stats.qmc.Sobol, scramble, сид
SEED + номер точки; scipy закреплён 1.18.1, как у задач воронки — скремблирование зависит от версии). Часть k из P
получает индексы [k·N//P, (k+1)·N//P) — разбиение ровно одно, не зависит от числа процессов и машин.

  python3 process_space.py --describe            # гены, варианты, окна, сетка ниш (JSON в stdout)
  python3 process_space.py --sample 5 --kv KV-3  # первые концепции генератора
Всё - оценка уровня облика; окна и веса - принятые величины трека (ссылки в GENES) и собственные оценки.
"""
import argparse
import hashlib
import json
import math
import os
import re
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from blocks import _track as T  # noqa: E402
from blocks import rotor as ROT  # noqa: E402
from blocks import turbine as TURB  # noqa: E402

SEED = 20261115
KV_INDEX = {"KV-1": 1, "KV-2": 2, "KV-3": 3, "KV-4": 4, "KV-5": 5, "KV-6": 6, "KV-7": 7}   # AWS v2: KV-2, 4, 5, 7 - блоки/_track.KV_EXTRA
SC_INDEX = {f"KVS-{k}": 7 + k for k in range(1, 6)}   # v2.3: точки ветки «с запасом» (blocks/_track.SC_POINTS) - зёрна 8-12

# =========================================================================== изготовление (ось ниши)
# Семья задаёт способ и сплавы колёс, горячей части, камеры и корпусов в концепции блоков и способ корпусов в модели массы
# (process/mass PROCESS_SETS; «гибрид» регистрируется process_eval: холодная часть - точное литьё КНР, горячая и камера - LPBF).
# Сплавы - списки воронки funnel_space.MAT_TW / MAT_HOT по способу.
MAKE = {
    "традиционная": dict(name="литьё в песок, кованые колёса компрессора (опорная практика Solar)", comp_make="поковка", turb_make="литьё",
                         hot_make="литьё", comb_make="обработка", case_make="литьё", mass_process="cast_sand"),
    "литьё КНР": dict(name="точное литьё КНР: колёса, корпуса, горячая часть (навык casting-spec)", comp_make="литьё", turb_make="литьё",
                      hot_make="литьё", comb_make="литьё", case_make="литьё", mass_process="cast_invest"),
    "гибрид": dict(name="гибрид: литые колёса и корпуса КНР + печатная горячая часть и камера LPBF", comp_make="литьё",
                   turb_make="литьё", hot_make="печать", comb_make="печать", case_make="литьё", mass_process="hybrid"),
    "печать": dict(name="печать LPBF: колёса, горячая часть, камера, корпуса (оболочка возможна)", comp_make="печать",
                   turb_make="печать", hot_make="печать", comb_make="печать", case_make="печать", mass_process="lpbf"),
    # v2 (03.12.2026), план рычагов, kv6_path шаг 3: кованые колёса компрессора + корпуса, камера и горячая часть точного литья КНР
    # (без печати). Литьё КНР в KV-6 не проходит по размеру литого колеса компрессора (> 0,6 м, make_model.CAST); кованое колесо
    # этого предела не имеет, корпуса - тонкостенные точного литья. Ген make прежний (4 семьи, отображение генов архивов не
    # сдвигается): семья выбирается геном forge при make = «литьё КНР»; в нише «изготовление» - пятый столбец.
    "ковка + литьё КНР": dict(name="кованые колёса компрессора + корпуса, камера и горячая часть точного литья КНР (без печати)",
                              comp_make="поковка", turb_make="литьё", hot_make="литьё", comb_make="литьё", case_make="литьё",
                              mass_process="forged_invest"),
    # v2.1 (04.12.2026), каталог материалов (routes/gtu/materials): турбокомпрессорная практика - позиции уровней A и B. Ген make
    # прежний: семья выбирается геном tc при make = «традиционная» (только радиальная неохлаждаемая турбина, класс U); в нише
    # «изготовление» - шестой столбец. Соединение колеса с валом сваркой трением (join «ТК») в перебор не входит (каталог
    # proc-friction-weld: «в перебор KV не включать») - колесо на стяжке («сборный»).
    "ТК-практика": dict(name="турбокомпрессорная практика: кованое колесо компрессора Al 2618 или Ti64 (фрезерование), литое радиальное "
                             "колесо турбины K418 (D <= 0,40 м) на стяжке, корпус компрессора ВЧШГ, корпуса камеры и турбины WC6, листовая "
                             "жаровая труба Hastelloy X (каталог материалов v2.1)",
                        comp_make="поковка", turb_make="литьё", hot_make="литьё", comb_make="обработка", case_make="литьё",
                        mass_process="tc_practice"),
}
MAKE_KEYS = list(MAKE)
MAKE_GENE = MAKE_KEYS[:4]          # варианты гена make (прежние 4 семьи); «ковка + литьё КНР» - через ген forge
FORGED_INVEST = "ковка + литьё КНР"
TC_PRACTICE = "ТК-практика"

# =========================================================================== гены
# kind: "cat" - варианты opts (веса w - доля начальной выборки, оценка); "cont" - доля окна (окно строит decode)
GENES = [
    # ---- топология цикла и топливо (блоки 1, 2, 5)
    dict(id="recup", kind="cat", opts=[0, 1], w=[0.5, 0.5], block="hx", what="рекуператор: нет / есть (ε - ген eps)"),
    dict(id="ic", kind="cat", opts=["нет", "воздух"], w=[0.6, 0.4], block="compressor", what="промохлаждение воздух-воздух"),
    dict(id="rh", kind="cat", opts=[0, 1], w=[0.6, 0.4], block="hx", what="повторный подогрев (межтурбинная камера)"),
    dict(id="ibc", kind="cat", opts=[0, 1], w=[0.85, 0.15], block="hx", what="обращённый цикл Брайтона на выхлопе"),
    dict(id="fuel", kind="cat", opts=["нет", "подогрев", "паровой риформинг", "сухой риформинг"], w=[0.4, 0.3, 0.2, 0.1],
         block="fuel", what="подготовка топлива"),
    # ---- камера (блок 3)
    dict(id="scheme", kind="cat", opts=["LPP", "FLOX", "TVC", "CAT", "RDC", "ВР"], w=None, block="combustor",
         what="схема камеры (LPP - пассивный пилот при одном клапане, решение владельца 15.11.2026)"),
    dict(id="chamber", kind="cat", opts=["кольцевая", "выносная"], w=[0.7, 0.3], block="combustor", what="тип камеры"),
    # ---- архитектура (блоки 2, 4, 6)
    dict(id="comp", kind="cat", opts=["1Ц", "2Ц", "Д", "ОЦ"], w=None, block="compressor", what="компрессор: архитектура воронки"),
    dict(id="n_ax", kind="cat", opts=[1, 2, 3], w=None, block="compressor", what="осевых ступеней (только ОЦ)"),
    dict(id="inlet", kind="cat", opts=["одно", "двух"], w=[0.6, 0.4], block="compressor", what="вход колеса одно- / двусторонний"),
    dict(id="turb", kind="cat", opts=["О", "Р"], w=None, block="turbine", what="турбина газогенератора: осевая / радиальная"),
    dict(id="nt", kind="cat", opts=["auto", 1, 2, 3], w=[0.55, 0.15, 0.15, 0.15], block="turbine",
         what="ступеней турбины («auto» - наименьшее при ψ <= 1,6 / U/C0 >= 0,6; радиальная - не больше 2)"),
    dict(id="cool", kind="cat", opts=["U", "N", "K", "P", "C"], w=[0.25, 0.2, 0.2, 0.2, 0.15], block="turbine",
         what="класс охлаждения (C - керамика Si3N4 / CMC, радиальная)"),
    dict(id="drive", kind="cat", opts=["прямой", "свободная СТ", "быстроходный"], w=None, block="shaft", what="вал и стык пакета"),
    # ---- изготовление и материалы
    dict(id="make", kind="cat", opts=MAKE_GENE, w=None, block="build", what="семья изготовления (ось ниши; пятая - ген forge)"),
    dict(id="tmat", kind="cont", block="turbine", what="сплав колеса турбины: индекс в списке способа (funnel_space.MAT_TW)"),
    dict(id="hmat", kind="cont", block="turbine", what="сплав горячей части: индекс в списке способа (funnel_space.MAT_HOT)"),
    dict(id="cmat", kind="cat", opts=["Ti64", "Al", "Ni"], w=[0.6, 0.25, 0.15], block="compressor", what="материал колёс компрессора"),
    dict(id="join", kind="cat", opts=["сборный", "сварка", "заодно"], w=None, block="build", what="соединение ротора"),
    dict(id="bear", kind="cat", opts=["масло", "магнит"], w=[0.6, 0.4], block="build", what="подшипники"),
    dict(id="case", kind="cat", opts=["картридж", "оболочка", "разъём"], w=[0.5, 0.3, 0.2], block="build",
         what="корпус (оболочка - только печатный корпус LPBF)"),
    dict(id="rmake", kind="cat", opts=["фольга", "печать"], w=[0.5, 0.5], block="hx", what="рекуператор: фольга первичной поверхности / LPBF"),
    dict(id="icpos", kind="cont", block="compressor", what="место промохладителя: после ступени k (индекс среди возможных)"),
    # ---- непрерывные параметры облика
    dict(id="pi", kind="cont", block="compressor", what="π: доля ln-диапазона типа компрессора (funnel_space.PI_RANGE)"),
    dict(id="split", kind="cont", block="compressor", what="распределение π: доля ln π первой ступени (2Ц 0,35-0,65) / осевой части (ОЦ 0,12-0,60)"),
    dict(id="t41", kind="cont", block="turbine", what="T41 по классу: от предела минус 200 K (не ниже 850 °C) до предела класса и сплава (make_model.t41_limit)"),
    dict(id="eps", kind="cont", block="hx", what="ε рекуператора 0,70-0,92 (диапазон блока hx.RECUP_EPS)"),
    dict(id="xrh", kind="cont", block="hx", what="подогрев: доля ln p до межтурбинной камеры 0,35-0,65 (organic/cycles A x_rh)"),
    dict(id="trh", kind="cont", block="hx", what="подогрев: температура после камеры от max(850, T41-150) до предела класса"),
    dict(id="reform", kind="cont", block="fuel", what="доля риформинга: S/C 1,5-3,0 (паровой) / рециркуляция R 0,5-4 по ln (сухой) - organic/cycles A"),
    dict(id="mu1", kind="cont", block="compressor", what="коэффициент работы первой (ОЦ - осевых) ступени: окно funnel_space.MU_RANGE"),
    dict(id="mu2", kind="cont", block="compressor", what="коэффициент работы последней ступени"),
    dict(id="kcm", kind="cont", block="compressor", what="cm2/U2 на выходе колеса (ширина b2) 0,20-0,35 (funnel_space CONT kcm)"),
    dict(id="lt", kind="cont", block="turbine", what="нагрузка турбины: осевая ψ 1,2-2,3 / радиальная U/C0 0,62-0,78 (CONT lt)"),
    dict(id="phit", kind="cont", block="turbine", what="ca/U на выходе турбины газогенератора 0,45-0,80 (CONT phit)"),
    dict(id="kUpt", kind="cont", block="turbine", what="окружная скорость силовой турбины в долях 380 м/с: 0,85-1,00 (CONT kUpt)"),
    dict(id="phipt", kind="cont", block="turbine", what="ca/U на выходе силовой турбины 0,45-0,80 (CONT phipt)"),
    dict(id="kD", kind="cont", block="build", what="диаметр корпуса / наибольший D2 1,7-2,1 (CONT kD_case)"),
    # ---- v2 (03.12.2026): новые гены - в конец списка (геномы прежних архивов переносятся по именам, новый ген - первый вариант)
    dict(id="exh", kind="cat", opts=["свой", "пакетный"], w=None, block="build",
         what="граница поставки по выхлопу: свой выхлопной диффузор / диффузор пакета остаётся (масса без диффузора, рама короче; "
              "помечается «нужны размеры пакета») - решение владельца 03.12.2026 «Считать оба варианта»"),
    dict(id="ncool", kind="cat", opts=[1, 2], w=None, block="turbine",
         what="охлаждаемых ступеней турбины газогенератора при классе K: 1 - сопловой аппарат и рабочая лопатка 1-й ступени (класс K "
              "gtu_family), 2 - двух ступеней (класс K2, evo/blades/turb_v2 N_COOLED); при других классах не действует - v2, ресурс "
              "горячей части не ниже 25 000 ч (решение владельца 03.12.2026)"),
    # ---- v2 (03.12.2026), рычаги упрощения (levers_plan.json ranked): первый вариант каждого гена - «как сейчас»
    dict(id="conn", kind="cat", opts=["болты", "быстроразъём"], w=None, block="build",
         what="стыки (pnp-1): болтовые фланцы / хомутовые быстроразъёмы на фланцах корпусов и кодированные разъёмы обвязки; хомут - "
              "только корпус D <= 1,2 м без горизонтального разъёма (правило conn_clamp)"),
    dict(id="oil", kind="cat", opts=["трубы", "литые каналы"], w=None, block="build",
         what="масло холодной передней опоры (bearings-2): трубы / литые каналы в корпусе опоры; горячие опоры - трубы всегда "
              "(масло коксуется около 316 °C); только при подшипниках на масле"),
    dict(id="support", kind="cat", opts=["межопорная", "консольная"], w=None, block="build",
         what="турбина газогенератора (bearings-3, rotor-1, structure-3): между опорами / консольно (задняя опора ГГ - между "
              "компрессором и турбиной); консоль - при nt <= 2 с блисками или радиальной турбине (правило oh_compact), флаг "
              "«нужна роторная динамика»"),
    dict(id="mount", kind="cat", opts=["рама", "лапы"], w=None, block="build",
         what="крепление (pnp-4, structure-4): своя рама модуля / лапы на штатных точках опоры пакета (Plug&Play +0,4 - только "
              "при известных точках опор пакета)"),
    dict(id="hotcase", kind="cat", opts=["раздельно", "моноблок"], w=None, block="build",
         what="наружный корпус камеры и корпус турбины ГГ (structure-1): раздельно / стальной моноблок без СА (только кольцевая "
              "камера; сопловой аппарат остаётся отдельным)"),
    dict(id="fuelman", kind="cat", opts=["трубы", "литой коллектор"], w=None, block="build",
         what="топливный коллектор (combustor-3, сокращённый): наружный трубный / литой в корпусе камеры, форсунки сменные (только "
              "кольцевая камера без печати)"),
    dict(id="npt", kind="cat", opts=["auto", 1], w=None, block="turbine",
         what="ступеней силовой турбины (rotor-2): «auto» (по нагрузке и M2) / 1 - только при свободной СТ, под правилом M2 <= 1,2; "
              "флаг «нужен SU2» (TRL 5)"),
    dict(id="foil", kind="cat", opts=["нет", "лепестковые"], w=None, block="build",
         what="газодинамические (лепестковые) подшипники вместо магнитных (bearings-1): действует при bear = магнит; отказ при "
              "роторе тяжелее 150 кг, 65-150 кг - «вне опыта»; TRL 4"),
    dict(id="forge", kind="cat", opts=["нет", "кованые колёса"], w=None, block="build",
         what="кованые колёса компрессора при семье «литьё КНР» -> семья «ковка + литьё КНР» (kv6_path шаг 3; без печати)"),
    # ---- v2.1 (04.12.2026): каталог материалов (первый вариант каждого гена - «как сейчас»; V21_MAT)
    dict(id="tc", kind="cat", opts=["нет", TC_PRACTICE], w=None, block="build",
         what="турбокомпрессорная практика при семье «традиционная» -> семья «ТК-практика» (радиальная турбина, класс U, K418)"),
    dict(id="cwlast", kind="cat", opts=["как cmat", "Ti6242", "PH"], w=None, block="compressor",
         what="сплав колеса последней ступени компрессора: Ti-6Al-2Sn-4Zr-2Mo (450 °C) или 17-4PH (315 °C) - только кованые колёса, "
              "уровень B (каталог)"),
    dict(id="nmat", kind="cat", opts=["K438", "K418", "IN939", "FSX414", "X40", "MARM509", "K417G", "ZhS6U"], w=None, block="turbine",
         what="сплав литого соплового аппарата (горячей части; make_model.MAT_NGV_V21) - предел неохлаждаемого СА по сплаву"),
    # ---- v2.2 (04.12.2026): стык сборного ротора (blocks/rotor.py; первый вариант - «как сейчас»: стяжка, горячие диски без отверстия)
    dict(id="rjoint", kind="cat", opts=list(ROT.RJOINTS), w=None, block="build",
         what="стык сборного ротора: стяжка до цапфы 1-го диска турбины (центральная стяжка через горячие диски запрещена - отверстие "
              "0,2 R не проходит у 47 из 47 дисков ГГ; при двух и более горячих дисках между ними Hirth + болты) / Hirth + болты по "
              "окружности на всех стыках без стяжки / сварка трением дисков турбины в барабан (только пары сплавов каталога) / блиск "
              "(ступени турбины одной отливкой, предел размера литья); при «сварке» и «заодно» не действует"),
]
GENE_IDS = [g["id"] for g in GENES]

# =========================================================================== профили ограничений
# Профиль сужает дискретные выборы до разрешённых (декодирование отображает ген равномерно на разрешённый список) и
# сплавы - до списка профиля. Задаётся переменной окружения GTU_PROCESS_PROFILE (наследуют процессы пула); пустой - всё
# пространство. Непустой профиль входит в отпечаток пространства: части разных профилей не сливаются.
# «simple» - решение владельца 03.12.2026: «простые материалы, надёжная конструкция, минимальное количество деталей, максимальная
# простота изготовления; plug-and-play в любом месте, с любым уровнем персонала» - простой цикл без теплообменников и
# подготовки топлива, камера с пассивным пилотом / без вращающейся детонации, литьё (КНР или в песок), колесо турбины K418,
# горячая часть K438, охлаждение U / N / K (литая охлаждаемая лопатка), подшипники на масле, корпус картридж (v2; до v2 - картридж
# или разъём).
# «simple_plus» - то же, плюс магнитные подшипники и литой CM247LC (равноосный) - чтобы видеть, что даёт каждое послабление.
# v2 (03.12.2026): в simple корпус - только картридж (план рычагов, pnp-1: «В профиле simple корпус только картридж»;
# газогенератор меняется целиком - «с любым уровнем персонала»); новые гены рычагов упрощения - оба варианта, поиск выбирает;
# лепестковые подшипники - только simple_plus (TRL 4); «ковка + литьё КНР» (ген forge) - в обоих (kv6_path шаг 3).
_V2G_PROF = dict(conn=["болты", "быстроразъём"], oil=["трубы", "литые каналы"], support=["межопорная", "консольная"],
                 mount=["рама", "лапы"], hotcase=["раздельно", "моноблок"], fuelman=["трубы", "литой коллектор"], npt=["auto", 1],
                 forge=["нет", "кованые колёса"])
# ревью 04.12.2026: решение владельца 03.12.2026 п. 5 (простой профиль - «надёжно испытанные варианты, простые, как 3 рубля»):
# в simple нет вариантов с TRL ниже 8 по оценке самого трека - сварки колеса Ti64 с никелевой турбиной (TRL 4, blocks/compressor
# TRL_WELD_TI_NI), консольной турбины ГГ (две осевые ступени - TRL 7, ranked[4]; радиальная 8 - отдельно не выделяется), одноступенчатой
# СТ (TRL <= 5 до SU2, ranked rotor-2), литого коллектора топлива (TRL 6-8, ranked combustor-3). В simple_plus и всём пространстве -
# остаются, с записями TRL. V2_SIMPLE_TRL8 = False - профиль simple как до ревью (для замера «у скольких хуже»).
V2_SIMPLE_TRL8 = True
# v2.1 (план встраивания каталога, п. 3): simple - сплав СА K438 и K418 (уровень A), «ТК-практика»; simple_plus - и кобальтовые FSX-414,
# X-40 (A). Колёса последней ступени Ti6242 / PH (уровень B, TRL 9 только вне класса ГТУ) - только всё пространство.
_V21_PROF_SIMPLE = dict(tc=["нет", TC_PRACTICE], cwlast=["как cmat"], nmat=["K438", "K418"])
_V21_PROF_PLUS = dict(tc=["нет", TC_PRACTICE], cwlast=["как cmat"], nmat=["K438", "K418", "FSX414", "X40"])
_SIMPLE_TRL8 = dict(join=["сборный", "заодно"], support=["межопорная"], npt=["auto"], fuelman=["трубы"])
# v2.2: стык сборного ротора - simple: стяжка до цапфы (TRL 9) и Hirth + болты (8); simple_plus - и блиск заодно (5); сварка трением
# дисков (8 по соглашению B; скептик каталога: «барабаны в перебор не включать») - только всё пространство
_V22_PROF_SIMPLE = dict(rjoint=[ROT.RJ_TIE, ROT.RJ_HIRTH])
_V22_PROF_PLUS = dict(rjoint=[ROT.RJ_TIE, ROT.RJ_HIRTH, ROT.RJ_BLISK])
PROFILES = {
    "simple": dict(recup=[0], ic=["нет"], rh=[0], ibc=[0], fuel=["нет"], scheme=["LPP", "FLOX", "TVC", "CAT"],
                   make=["литьё КНР", "традиционная"], cool=["U", "N", "K"], bear=["масло"], case=["картридж"],
                   tmat=["K418"], hmat=["K438"], exh=["свой", "пакетный"], foil=["нет"], **_V21_PROF_SIMPLE, **_V22_PROF_SIMPLE,
                   **dict(_V2G_PROF, **(_SIMPLE_TRL8 if V2_SIMPLE_TRL8 else {}))),
    "simple_plus": dict(recup=[0], ic=["нет"], rh=[0], ibc=[0], fuel=["нет"], scheme=["LPP", "FLOX", "TVC", "CAT"],
                        make=["литьё КНР", "традиционная"], cool=["U", "N", "K"], bear=["масло", "магнит"],
                        case=["картридж", "разъём"], tmat=["K418", "CM247LC"], hmat=["K438"], exh=["свой", "пакетный"],
                        foil=["нет", "лепестковые"], **_V2G_PROF, **_V21_PROF_PLUS, **_V22_PROF_PLUS),
}
# v2.3 (04.12.2026), решение владельца (d), журнал решений routes/gtu/README.md (второе окно 04.12): члены линейки с нужной удельной
# работой выше предела простой машины - Titan 130, Taurus 65, Taurus 70, SGT-400 13/15 МВт - в ветку «с запасом»: охлаждаемая
# монокристаллическая 1-я ступень турбины ГГ, T41 +25…+50 K (blocks/turbine.SC_T41_DT, t41_limit_t). Профиль «sc» - поверх
# simple_plus: осевая турбина, класс K (K2 - ген ncool), колесо K418 (CM247LC - только в simple_plus); st1 - не ген: сплав рабочей
# лопатки 1-й ступени (decode -> turbine.mat_st1; переключатель blocks/turbine.V23['sc_st1']). Точки ветки - KVS-1…KVS-5
# (blocks/_track.SC_POINTS, не зависят от раскладки линейки); задания sc считаются на них (make_jobs_process.py --v23)
_V23_PROF_SC = dict(turb=["О"], cool=["K"], tmat=["K418"], st1=["SC"])
PROFILES["sc"] = dict(PROFILES["simple_plus"], **_V23_PROF_SC)
# Лейн КПД KV-3 (06.12.2026): «простая литая машина, сплавы КНР (K418), класс K - не больше одной охлаждаемой ступени» - simple с
# одной охлаждаемой ступенью (ген ncool = 1: класс K2 исключён). Прочие профили и их отпечатки не меняются (в отпечаток входят правила
# только действующего профиля)
PROFILES["simple_k1"] = dict(PROFILES["simple"], ncool=[1])
# Лейн КПД с рекуператором KV-3 (06.12.2026): simple_k1 (литьё, K418/K438, класс K - одна охлаждаемая ступень, без SC и K2), но
# топология - только с рекуператором (ниши «Р…»); открыты промохлаждение (TRL 6), повторный подогрев (TRL 5) и подогрев топлива
# (TRL 8) - organic/cycles TRL. Закрыто то, что ниже TRL 5 и всё равно отсекается GTU_PROCESS_MIN_TRL=5: IBC (4), риформинг (4 / 3),
# печатный рекуператор (make_model.TRL печать_рекуператор 4), лепестковые подшипники (4); RDC и ВР в simple и так нет. Подшипники -
# масло (как simple): в цепочке КПД подшипники не участвуют, магнитные дали бы только массу и детали
PROFILES["recup_k1"] = dict(PROFILES["simple_k1"], recup=[1], ic=["нет", "воздух"], rh=[0, 1], fuel=["нет", "подогрев"],
                            rmake=["фольга"])
PROFILE = os.environ.get("GTU_PROCESS_PROFILE", "")
if PROFILE and PROFILE not in PROFILES:
    raise SystemExit(f"GTU_PROCESS_PROFILE={PROFILE!r}: нет такого профиля (есть: {', '.join(PROFILES)})")

# Цель отбора и нижний TRL - по выбору (лейн КПД KV-3, 06.12.2026). По умолчанию (пусто, 0) - как прежде: цель MAP-Elites - «КПД на
# тонну», TRL не отсеивает, отпечаток пространства прежний. GTU_PROCESS_OBJECTIVE=eff - цель «КПД на клеммах» (лучшая точка ниши -
# по КПД; КПД на тонну остаётся в записи, kpd_per_t / kpt): показывает, сколько КПД модель допускает, когда масса не входит в цель.
# GTU_PROCESS_MIN_TRL=n - концепция с наименьшим TRL ниже n недопустима (отказ trl_min). Непустые значения входят в отпечаток
# пространства (space_hash): части разных целей не сливаются, задание на коде без этих флагов выходит с кодом 3
OBJECTIVES = {"": "КПД на тонну (по умолчанию)", "eff": "КПД на клеммах"}
OBJECTIVE = os.environ.get("GTU_PROCESS_OBJECTIVE", "")
if OBJECTIVE not in OBJECTIVES:
    raise SystemExit(f"GTU_PROCESS_OBJECTIVE={OBJECTIVE!r}: нет такой цели (есть: {', '.join(repr(k) for k in OBJECTIVES)})")
_min_trl = os.environ.get("GTU_PROCESS_MIN_TRL", "").strip()
if _min_trl and not (_min_trl.isdigit() and 0 <= int(_min_trl) <= 9):
    raise SystemExit(f"GTU_PROCESS_MIN_TRL={_min_trl!r}: нужно целое 0-9")
MIN_TRL = int(_min_trl or 0)

GI = {g: i for i, g in enumerate(GENE_IDS)}
D = len(GENES)

# v2 (03.12.2026), план рычагов упрощения, model_fixes: починки декодирования (каждая - с записью в repairs) и ген ncool.
# Переключатели - чтобы мерить «до» и «после» на одном коде (замер «у скольких элит стало хуже» - README, раздел v2).
#   mono_alloy (п. 4): ротор «заодно» - одна отливка, один сплав: колесо компрессора Ti64 / Al при «заодно» -> сборный ротор;
#                      сварка алюминиевого колеса с никелевой турбиной -> сборный (сварка Ti64 с никелем остаётся, TRL 4 -
#                      blocks/compressor.trl_items); раньше funnel_space.concept ставил Ni при «заодно» и «сварке», а здесь
#                      «заодно + Ti/Al» проходило (неизготовимые элиты: KV-1 simple 330 из 642 - исследование рычагов);
#   ni_wheel (п. 8):   никелевое колесо компрессора на сборном роторе -> Ti64 (Ni - только заодно или сваркой с турбиной,
#                      make_model.MAT['Ni']); раньше - статический отказ ni_wheel_join (47 % оценок острова AWS simple KV-6);
#   ncool (п. 5):      ген ncool задаёт число охлаждаемых ступеней при классе K (2 - класс K2); выключено - всегда 1.
V2_DECODE = dict(mono_alloy=True, ni_wheel=True, ncool=True)
# v2.1 (04.12.2026), каталог материалов: гены tc, cwlast, nmat действуют только при своём ключе (выключено - вариант «как сейчас»;
# все выключены - декодирование v2). Пределы и TRL каталога - make_model.V21_MAT, массы - mass_model.V21_FIXES.
V21_MAT = dict(tc_practice=True, cwlast=True, nmat=True)

RANGES = dict(
    eps=(0.70, 0.92), xrh=(0.35, 0.65), sc=(1.5, 3.0), R_egr=(0.5, 4.0), kcm=(0.20, 0.35), lt_ax=(1.2, 2.3), lt_rad=(0.62, 0.78),
    phit=(0.45, 0.80), kUpt=(0.85, 1.00), phipt=(0.45, 0.80), kD=(1.7, 2.1), trh_below=150.0, t41_below=200.0,
    basis="окна непрерывных осей воронки (funnel_space.CONT: kcm, lt, phit, kUpt, phipt, kD_case), блока hx (ε 0,70-0,92), "
          "перебора циклов (organic/cycles A: x_rh 0,35-0,65, sc 1,5-3, R_egr 0,5-4); T41 - от предела класса минус 200 K (не ниже 850 °C, "
          "funnel_space.T41_MIN) до предела: ниже удельной работы не хватает на допуск расхода +20 % (проба 300 концепций: 49 % отказов "
          "по расходу) - оценка; trh - на 150 K ниже T41 до предела класса (оценка)",
)

# =========================================================================== ниши
TOPO_BITS = (("recup", "Р"), ("ic", "ПО"), ("rh", "ПП"), ("ibc", "IBC"), ("tcr", "ХР"))
TOPO_LABELS = []
for _k in range(32):
    _s = [lab for b, (_, lab) in enumerate(TOPO_BITS) if _k >> b & 1]
    TOPO_LABELS.append("+".join(_s) if _s else "простой")
SCHEMES = ["LPP", "FLOX", "TVC", "CAT", "RDC", "ВР"]
COMPS, TURBS, DRIVES = ["1Ц", "2Ц", "Д", "ОЦ"], ["О", "Р"], ["прямой", "свободная СТ", "быстроходный"]
ARCH_LABELS = [f"{c}/{t}/{d}" for c in COMPS for t in TURBS for d in DRIVES]
DESC_NAMES = ["топология", "камера", "архитектура", "изготовление"]
DESC_LABELS = [TOPO_LABELS, SCHEMES, ARCH_LABELS, MAKE_KEYS]
DESC_BINS = [len(x) for x in DESC_LABELS]
N_CELLS = int(np.prod(DESC_BINS))
DESC_NOTE = ("топология: Р - рекуператор, ПО - промохлаждение, ПП - повторный подогрев, IBC - обращённый Брайтон, ХР - химическая "
             "рекуперация (паровой или сухой риформинг); подогрев топлива - вариант внутри ниши; архитектура: компрессор/турбина/вал")


def grid_dict():
    """сетка дескрипторов в формате evo/core/archive.GridSpec (целые бины: границы k-0,5)"""
    return dict(names=DESC_NAMES, edges=[[k - 0.5 for k in range(b + 1)] for b in DESC_BINS], labels=DESC_LABELS)


def descriptors(C):
    """номера бинов ниши по концепции блоков (после decode)"""
    topo = 0
    hx, cb = C["hx"], C["combustor"]
    flags = dict(recup=bool(hx.get("recup")), ic=C["compressor"].get("intercool", "нет") != "нет", rh=bool(hx.get("reheat")),
                 ibc=bool(hx.get("ibc")), tcr=C["fuel"].get("prep") in ("паровой риформинг", "сухой риформинг"))
    for b, (k, _) in enumerate(TOPO_BITS):
        if flags[k]:
            topo |= 1 << b
    arch = (COMPS.index(C["compressor"]["arch"]) * len(TURBS) + TURBS.index(C["turbine"]["type"])) * len(DRIVES) + \
        DRIVES.index(C["shaft"]["drive"])
    return (topo, SCHEMES.index(cb["scheme"]), arch, MAKE_KEYS.index(C["_make"]))


def cell_label(cell):
    return " | ".join(DESC_LABELS[j][int(c)] for j, c in enumerate(cell))


def cell_index(cell):
    i = 0
    for c, b in zip(cell, DESC_BINS):
        i = i * b + int(c)
    return i


# =========================================================================== декодирование
def _cat(g, x):
    opts = g["opts"]
    w = g.get("w")
    if not w:
        return opts[min(int(x * len(opts)), len(opts) - 1)]
    cw = np.cumsum(w) / float(sum(w))
    return opts[min(int(np.searchsorted(cw, x, side="right")), len(opts) - 1)]


def _lin(f, lo, hi):
    return lo + float(f) * (hi - lo)


def _log(f, lo, hi):
    return math.exp(math.log(lo) + float(f) * (math.log(hi) - math.log(lo)))


def _pick(lst, f):
    return lst[min(int(float(f) * len(lst)), len(lst) - 1)]


def decode(x, kv="KV-3"):
    """геном -> концепция блоков (dict для blocks.evaluate) с полями _make, _mass_process, _repairs, _genes.
    Ошибки схемы не возникают по построению: каждый ген отображается в допустимое по описанию значение."""
    FS, MK = T.FS(), T.MK()
    x = np.clip(np.asarray(x, float), 0.0, 1.0 - 1e-12)
    if x.shape != (D,):
        raise ValueError(f"геном: длина {x.shape}, нужно {D}")
    v = {g["id"]: (_cat(g, x[i]) if g["kind"] == "cat" else float(x[i])) for i, g in enumerate(GENES)}
    prof = PROFILES.get(PROFILE, {})
    for gid, allowed in prof.items():
        if gid in GI and GENES[GI[gid]]["kind"] == "cat":
            v[gid] = _pick(list(allowed), x[GI[gid]])
    rep = []
    if v["make"] == "литьё КНР" and v["forge"] == "кованые колёса":
        v["make"] = FORGED_INVEST           # v2 (kv6_path шаг 3): кованые колёса компрессора + точное литьё КНР
    if V21_MAT["tc_practice"] and v["make"] == "традиционная" and v["tc"] == TC_PRACTICE:
        if v["turb"] == "Р" and v["cool"] == "U":
            v["make"] = TC_PRACTICE         # v2.1: турбокомпрессорная практика (каталог материалов)
        else:
            rep.append("ТК-практика: только радиальная неохлаждаемая турбина (класс U) -> традиционная")
    mk = MAKE[v["make"]]
    # ---- турбина: тип, класс, способ и сплавы
    ttype, cool = v["turb"], v["cool"]
    if cool == "C":
        ttype, t_make, h_make = "Р", "керамика", "керамика"
    else:
        t_make, h_make = mk["turb_make"], mk["hot_make"]
    if cool == "P" and h_make != "печать":
        cool = "N"
        rep.append("класс P при литой горячей части -> N (печатные каналы только в печатном сопловом аппарате)")
    tmats = [m for m in FS.MAT_TW[t_make] if not (m == "SC" and ttype == "Р")]
    tmats = [m for m in tmats if m in prof.get("tmat", tmats)] or tmats
    tmat = _pick(tmats, v["tmat"])
    hmats = [m for m in FS.MAT_HOT[h_make] if m in prof.get("hmat", FS.MAT_HOT[h_make])] or FS.MAT_HOT[h_make]
    hmat = _pick(hmats, v["hmat"])
    if v["make"] == TC_PRACTICE and tmat != "K418":
        tmat = "K418"
        rep.append("ТК-практика: колесо турбины K418 (литое радиальное колесо ТК)")
    if V21_MAT["nmat"] and h_make == "литьё":
        hmat = v["nmat"]                     # v2.1: сплав литого СА (горячей части) - ген nmat (первый вариант K438 - как MAT_HOT)
    nt = v["nt"]
    if nt != "auto" and ttype == "Р" and nt > 2:
        nt = 2
        rep.append("радиальная турбина: не больше 2 ступеней")
    st1 = None                               # v2.3: монокристаллическая 1-я ступень (профиль «sc»; blocks/turbine.mat_st1_t)
    if prof.get("st1") and TURB.V23["sc_st1"] and ttype == "О" and cool == "K":
        st1 = prof["st1"][0]
    tl = TURB.t41_limit_t(dict(type=ttype, cool=cool, mat=tmat, make=t_make, hot_mat=hmat, mat_st1=st1))[0]
    t41_lo = max(FS.T41_MIN, tl - RANGES["t41_below"])
    t41 = round(_lin(v["t41"], t41_lo, max(tl, t41_lo)), 1)
    # ---- компрессор
    arch = v["comp"]
    n_ax = int(v["n_ax"]) if arch == "ОЦ" else 0
    lo, hi = FS.PI_RANGE[(arch, n_ax)] if arch == "ОЦ" else FS.PI_RANGE[arch]
    pi = round(_log(v["pi"], lo, hi), 4)
    stypes = {"1Ц": ["Ц"], "Д": ["Д"], "2Ц": ["Ц", "Ц"], "ОЦ": ["О"] * n_ax + ["Ц"]}[arch]
    split = None
    if arch in FS.SPLIT_RANGE:
        split = round(_lin(v["split"], *FS.SPLIT_RANGE[arch]), 4)
    mu_lo1, mu_hi1 = FS.MU_RANGE[stypes[0]]
    mu_lo2, mu_hi2 = FS.MU_RANGE[stypes[-1]]
    mu1 = round(_lin(v["mu1"], mu_lo1, mu_hi1), 4)
    mu2 = round(_lin(v["mu2"], mu_lo2, mu_hi2), 4)
    mus = [mu1] * (len(stypes) - 1) + [mu2] if len(stypes) > 1 else [mu1]
    ic = v["ic"]
    ic_after = None
    if ic != "нет":
        if len(stypes) < 2:
            ic = "нет"
            rep.append("промохлаждение при одной ступени сжатия (1Ц, Д) -> нет (охладителю негде стоять)")
        else:
            ic_after = _pick(list(range(len(stypes) - 1)), v["icpos"])
    cmat = v["cmat"]
    join = v["join"]
    if V2_DECODE["mono_alloy"] and join == "заодно" and cmat != "Ni":
        join = "сборный"
        rep.append(f"ротор заодно при колесе компрессора {cmat} -> сборный (одна отливка - один сплав: заодно только с Ni; v2 п. 4)")
    elif V2_DECODE["mono_alloy"] and join == "сварка" and cmat == "Al":
        join = "сборный"
        rep.append("сварка алюминиевого колеса компрессора с никелевой турбиной -> сборный (v2 п. 4)")
    if V2_DECODE["ni_wheel"] and cmat == "Ni" and join == "сборный":
        cmat = "Ti64"
        rep.append("никелевое колесо компрессора на сборном роторе -> Ti64 (Ni - только заодно или сваркой с турбиной; v2 п. 8)")
    if v["make"] == TC_PRACTICE:
        if join != "сборный":
            join = "сборный"
            rep.append("ТК-практика: колесо турбины на стяжке (сборный ротор; сварка трением ТК в перебор не входит - каталог)")
        if cmat == "Ni":
            cmat = "Ti64"
            rep.append("ТК-практика: колесо компрессора кованое Al 2618 или Ti64 -> Ti64")
    mat_last = None
    if V21_MAT["cwlast"] and v["cwlast"] != "как cmat":
        if mk["comp_make"] != "поковка" or cmat == "Ni" or join != "сборный":
            rep.append(f"колесо последней ступени {v['cwlast']}: только кованое колесо на сборном роторе -> как cmat")
        else:
            mat_last = v["cwlast"]
    n_cool = 0
    if MK.rotor_cooled(cool, t_make):
        n_cool = int(v["ncool"]) if (cool == "K" and V2_DECODE["ncool"]) else 1
    # ---- корпус
    case = v["case"]
    if case == "оболочка" and mk["case_make"] != "печать":
        case = "картридж"
        rep.append("оболочка без печатного корпуса -> картридж")
    # ---- v2 (03.12.2026): гены рычагов упрощения. Выбор, не имеющий смысла по построению, - вариант «как сейчас»: без масла нет
    # литых масляных каналов, без свободной СТ - числа ступеней СТ, без магнитных - замены их лепестковыми (молча: концепция та же);
    # моноблок и литой коллектор при выносной камере - с записью в repairs (другая конструкция)
    bear = v["bear"]
    if bear == "магнит" and v["foil"] == "лепестковые":
        bear = "лепестковые"
    oil = v["oil"] if bear == "масло" else "трубы"
    hotcase = v["hotcase"]
    if hotcase == "моноблок" and v["chamber"] != "кольцевая":
        hotcase = "раздельно"
        rep.append("моноблок корпуса камеры и турбины при выносной камере -> раздельно (моноблок - только кольцевая камера)")
    fuelman = v["fuelman"]
    if fuelman == "литой коллектор" and (v["chamber"] != "кольцевая" or mk["comb_make"] == "печать"):
        fuelman = "трубы"
        rep.append("литой топливный коллектор: только кольцевая камера без печати (у печатной коллектор и так заодно, у выносной "
                   "одна форсунка) -> трубы")
    conn = v["conn"]
    if conn == "быстроразъём" and case == "разъём":
        conn = "болты"
        rep.append("хомутовые быстроразъёмы на корпусе с горизонтальным разъёмом -> болты (хомут - только на круговом фланце)")
    npt = "auto"
    if v["npt"] == 1 and v["drive"] == "свободная СТ":
        if FS.V2_RULES.get("m2"):
            npt = 1
        else:
            rep.append("одна ступень СТ без правила M2 <= 1,2 -> auto (одноступенчатая СТ - только при проверке числа Маха)")
    # ---- теплообменники и топливо
    recup = round(_lin(v["eps"], *RANGES["eps"]), 4) if v["recup"] else 0.0
    rh = bool(v["rh"])
    trh_lo = max(FS.T41_MIN, t41 - RANGES["trh_below"])
    trh = round(_lin(v["trh"], trh_lo, max(tl, trh_lo)), 1) if rh else None
    xrh = round(_lin(v["xrh"], *RANGES["xrh"]), 4)
    prep = v["fuel"]
    sc = round(_lin(v["reform"], *RANGES["sc"]), 4)
    R_egr = round(_log(v["reform"], *RANGES["R_egr"]), 4)
    lt = round(_lin(v["lt"], *(RANGES["lt_ax"] if ttype == "О" else RANGES["lt_rad"])), 4)
    C = dict(
        kv=kv,
        fuel=dict(prep=prep, sc=sc if prep == "паровой риформинг" else 2.0, R_egr=R_egr if prep == "сухой риформинг" else 1.0),
        compressor=dict(arch=arch, n_ax=n_ax, inlet=v["inlet"], mat=cmat, make=mk["comp_make"], pi=pi, split=split, mu=mus,
                        kcm=round(_lin(v["kcm"], *RANGES["kcm"]), 4), intercool=ic, ic_after=ic_after,
                        **(dict(mat_last=mat_last) if mat_last else {})),
        combustor=dict(scheme=v["scheme"], chamber=v["chamber"]),
        turbine=dict(type=ttype, nt=nt, cool=cool, n_cool=n_cool, mat=tmat, make=t_make, hot_make=h_make, hot_mat=hmat, t41=t41, lt=lt,
                     phit=round(_lin(v["phit"], *RANGES["phit"]), 4), kUpt=round(_lin(v["kUpt"], *RANGES["kUpt"]), 4),
                     phipt=round(_lin(v["phipt"], *RANGES["phipt"]), 4), npt=npt),
        hx=dict(recup=recup, recup_make=v["rmake"], reheat=rh, x_rh=xrh, t_rh=trh, ibc=bool(v["ibc"])),
        shaft=dict(drive=v["drive"]),
        build=dict(rotor_join=join, bear=bear, case=case, comb_make=mk["comb_make"], case_make=mk["case_make"],
                   kD_case=round(_lin(v["kD"], *RANGES["kD"]), 4), exh=v["exh"], conn=conn, oil=oil, support=v["support"],
                   mount=v["mount"], hotcase=hotcase, fuelman=fuelman),
    )
    if st1:
        C["turbine"]["mat_st1"] = st1
    if ROT.V22["rjoint"] and join == "сборный":
        C["build"]["rjoint"] = v["rjoint"]      # v2.2: стык сборного ротора (при «сварке» и «заодно» ротор и так одна деталь)
    C["_make"] = v["make"]
    C["_mass_process"] = mk["mass_process"]
    C["_repairs"] = rep
    C["_t41_limit"] = tl
    if PROFILE:
        C["_profile"] = PROFILE
    return C


def _cat_x(gid, val, profile=None):
    """значение гена, при котором decode выбирает вариант val. v2 (п. 9): ген, суженный профилем (по умолчанию - текущий
    PROFILE), декодируется по разрешённому списку профиля (_pick) - значение берётся по нему; вариант вне профиля - первый
    разрешённый (decode с этим профилем выбрать его не может). Раньше - всегда по полному списку: в профиле simple cool = K
    кодировался в 0,55 и декодировался в N, «традиционная» - в «литьё КНР»"""
    g = GENES[GI[gid]]
    opts = g["opts"]
    allowed = PROFILES.get(PROFILE if profile is None else profile, {}).get(gid)
    if allowed is not None and g["kind"] == "cat":
        allowed = list(allowed)
        return (allowed.index(val) + 0.5) / len(allowed) if val in allowed else 0.5 / len(allowed)
    k = opts.index(val)
    w = g.get("w")
    if not w:
        return (k + 0.5) / len(opts)
    cw = np.concatenate([[0.0], np.cumsum(w) / float(sum(w))])
    return float(0.5 * (cw[k] + cw[k + 1]))


def _inv_lin(v, lo, hi):
    return 0.5 if hi <= lo else min(max((float(v) - lo) / (hi - lo), 0.0), 1.0 - 1e-9)


def _inv_log(v, lo, hi):
    return _inv_lin(math.log(v), math.log(lo), math.log(hi))


def make_family(C):
    """семья изготовления по способам концепции блоков (для encode опорных концепций): печатное колесо турбины или корпус -
    «печать»; печатная горячая часть - «гибрид»; кованые колёса компрессора - «традиционная»; иначе - «литьё КНР»"""
    t, b, c = C["turbine"], C["build"], C["compressor"]
    if t.get("make") == "печать" or b.get("case_make") == "печать":
        return "печать"
    if t.get("hot_make") == "печать":
        return "гибрид"
    if c.get("make") == "поковка" and b.get("comb_make") == "литьё":
        return FORGED_INVEST
    if C.get("_mass_process") == "tc_practice":
        return TC_PRACTICE
    if c.get("make") == "поковка":
        return "традиционная"
    return "литьё КНР"


def encode(C, make=None, profile=None):
    """приближённая обратная к decode: концепция блоков (полная, после blocks.concept.normalize) -> геном. Нужна, чтобы начать
    острова с известных допустимых концепций (родители: опорные примеры блоков, выбор владельца, архив прошлого этапа).
    decode(encode(C)) воспроизводит дискретные выборы и непрерывные величины внутри окон (вне окна - ближайшая граница).
    v2 (п. 9): кодирование - при профиле profile (по умолчанию текущий PROFILE), как decode: суженные профилем гены и сплавы -
    по спискам профиля; выбор вне профиля - первый разрешённый вариант (decode с этим профилем дал бы его же)."""
    FS = T.FS()
    prof_name = PROFILE if profile is None else profile
    prof = PROFILES.get(prof_name, {})
    c, t, hx, f, b = C["compressor"], C["turbine"], C["hx"], C["fuel"], C["build"]
    fam = make or C.get("_make") or make_family(C)

    def _cx(gid, val):              # кодирование дискретного гена при профиле encode
        return _cat_x(gid, val, prof_name)
    x = np.full(D, 0.5)
    x[GI["recup"]] = _cx("recup", 1 if hx.get("recup") else 0)
    x[GI["ic"]] = _cx("ic", c.get("intercool", "нет"))
    x[GI["rh"]] = _cx("rh", 1 if hx.get("reheat") else 0)
    x[GI["ibc"]] = _cx("ibc", 1 if hx.get("ibc") else 0)
    x[GI["fuel"]] = _cx("fuel", f.get("prep", "нет"))
    x[GI["scheme"]] = _cx("scheme", C["combustor"]["scheme"])
    x[GI["chamber"]] = _cx("chamber", C["combustor"].get("chamber", "кольцевая"))
    x[GI["comp"]] = _cx("comp", c["arch"])
    x[GI["n_ax"]] = _cx("n_ax", max(1, int(c.get("n_ax") or 1)))
    x[GI["inlet"]] = _cx("inlet", c.get("inlet", "одно"))
    x[GI["turb"]] = _cx("turb", t["type"])
    nt = t.get("nt", "auto")
    x[GI["nt"]] = _cx("nt", nt if nt == "auto" else int(nt))
    x[GI["cool"]] = _cx("cool", t["cool"])
    x[GI["drive"]] = _cx("drive", C["shaft"]["drive"])
    x[GI["make"]] = _cx("make", "литьё КНР" if fam == FORGED_INVEST else ("традиционная" if fam == TC_PRACTICE else fam))
    x[GI["forge"]] = _cx("forge", "кованые колёса" if fam == FORGED_INVEST else "нет")
    x[GI["tc"]] = _cx("tc", TC_PRACTICE if fam == TC_PRACTICE else "нет")
    x[GI["cwlast"]] = _cx("cwlast", c.get("mat_last") or "как cmat")
    x[GI["cmat"]] = _cx("cmat", c.get("mat", "Ti64"))
    x[GI["join"]] = _cx("join", b.get("rotor_join", "сборный"))
    x[GI["rjoint"]] = _cx("rjoint", b.get("rjoint") or ROT.RJ_TIE)
    bear = b.get("bear", "масло")
    x[GI["bear"]] = _cx("bear", "магнит" if bear == "лепестковые" else bear)
    x[GI["foil"]] = _cx("foil", "лепестковые" if bear == "лепестковые" else "нет")
    for gid, key, dflt in (("conn", "conn", "болты"), ("oil", "oil", "трубы"), ("support", "support", "межопорная"),
                           ("mount", "mount", "рама"), ("hotcase", "hotcase", "раздельно"), ("fuelman", "fuelman", "трубы")):
        val = b.get(key, dflt)
        x[GI[gid]] = _cx(gid, val if val in GENES[GI[gid]]["opts"] else dflt)
    x[GI["npt"]] = _cx("npt", 1 if t.get("npt") == 1 else "auto")
    x[GI["case"]] = _cx("case", b.get("case", "картридж"))
    x[GI["rmake"]] = _cx("rmake", hx.get("recup_make", "фольга"))
    x[GI["exh"]] = _cx("exh", b.get("exh", "свой"))
    x[GI["ncool"]] = _cx("ncool", 2 if (t["cool"] == "K" and int(t.get("n_cool") or 1) >= 2) else 1)
    fam_gene = "литьё КНР" if fam == FORGED_INVEST else ("традиционная" if fam == TC_PRACTICE else fam)
    if fam_gene not in prof.get("make", MAKE_GENE):
        fam = prof["make"][0]
    elif fam == FORGED_INVEST and "кованые колёса" not in prof.get("forge", ["кованые колёса"]):
        fam = "литьё КНР"
    elif fam == TC_PRACTICE and (TC_PRACTICE not in prof.get("tc", [TC_PRACTICE]) or not V21_MAT["tc_practice"]):
        fam = "традиционная"
    mk = MAKE[fam]
    t_make = "керамика" if t["cool"] == "C" else mk["turb_make"]
    h_make = "керамика" if t["cool"] == "C" else mk["hot_make"]
    tmats = [m for m in FS.MAT_TW[t_make] if not (m == "SC" and t["type"] == "Р")]
    tmats = [m for m in tmats if m in prof.get("tmat", tmats)] or tmats             # как decode
    x[GI["tmat"]] = (tmats.index(t["mat"]) + 0.5) / len(tmats) if t["mat"] in tmats else 0.5
    hm = [m for m in FS.MAT_HOT[h_make] if m in prof.get("hmat", FS.MAT_HOT[h_make])] or FS.MAT_HOT[h_make]
    x[GI["hmat"]] = (hm.index(t["hot_mat"]) + 0.5) / len(hm) if t.get("hot_mat") in hm else 0.5
    nm_opts = list(prof.get("nmat") or GENES[GI["nmat"]]["opts"])
    x[GI["nmat"]] = _cx("nmat", t["hot_mat"] if t.get("hot_mat") in nm_opts else nm_opts[0])
    tmat = _pick(tmats, x[GI["tmat"]])
    if fam == TC_PRACTICE:
        tmat = "K418"
    hmat = _pick(nm_opts, x[GI["nmat"]]) if (V21_MAT["nmat"] and h_make == "литьё") else _pick(hm, x[GI["hmat"]])
    st1 = None                               # v2.3: монокристаллическая 1-я ступень профиля - тот же предел, что в decode
    if prof.get("st1") and TURB.V23["sc_st1"] and t["type"] == "О" and t["cool"] == "K":
        st1 = prof["st1"][0]
    tl = TURB.t41_limit_t(dict(type=t["type"], cool=t["cool"], mat=tmat, make=t_make, hot_mat=hmat, mat_st1=st1))[0]
    t41_lo = max(FS.T41_MIN, tl - RANGES["t41_below"])
    x[GI["t41"]] = _inv_lin(t["t41"], t41_lo, max(tl, t41_lo))
    arch, n_ax = c["arch"], (int(c.get("n_ax") or 1) if c["arch"] == "ОЦ" else 0)
    lo, hi = FS.PI_RANGE[(arch, n_ax)] if arch == "ОЦ" else FS.PI_RANGE[arch]
    x[GI["pi"]] = _inv_log(c["pi"], lo, hi)
    if arch in FS.SPLIT_RANGE and c.get("split") is not None:
        x[GI["split"]] = _inv_lin(c["split"], *FS.SPLIT_RANGE[arch])
    stypes = {"1Ц": ["Ц"], "Д": ["Д"], "2Ц": ["Ц", "Ц"], "ОЦ": ["О"] * max(n_ax, 1) + ["Ц"]}[arch]
    mus = c.get("mu") or []
    if mus:
        x[GI["mu1"]] = _inv_lin(mus[0], *FS.MU_RANGE[stypes[0]])
        x[GI["mu2"]] = _inv_lin(mus[-1], *FS.MU_RANGE[stypes[-1]])
    if c.get("ic_after") is not None and len(stypes) > 1:
        x[GI["icpos"]] = (int(c["ic_after"]) + 0.5) / (len(stypes) - 1)
    if c.get("kcm") is not None:
        x[GI["kcm"]] = _inv_lin(c["kcm"], *RANGES["kcm"])
    if hx.get("recup"):
        x[GI["eps"]] = _inv_lin(hx["recup"], *RANGES["eps"])
    if hx.get("reheat"):
        x[GI["xrh"]] = _inv_lin(hx.get("x_rh", 0.5), *RANGES["xrh"])
        t41d = _lin(x[GI["t41"]], t41_lo, max(tl, t41_lo))
        trh_lo = max(FS.T41_MIN, t41d - RANGES["trh_below"])
        x[GI["trh"]] = _inv_lin(hx.get("t_rh") or t41d, trh_lo, max(tl, trh_lo))
    if f.get("prep") == "паровой риформинг":
        x[GI["reform"]] = _inv_lin(f.get("sc", 2.0), *RANGES["sc"])
    elif f.get("prep") == "сухой риформинг":
        x[GI["reform"]] = _inv_log(f.get("R_egr", 1.0), *RANGES["R_egr"])
    if t.get("lt") is not None:
        x[GI["lt"]] = _inv_lin(t["lt"], *(RANGES["lt_ax"] if t["type"] == "О" else RANGES["lt_rad"]))
    for gid, key in (("phit", "phit"), ("kUpt", "kUpt"), ("phipt", "phipt")):
        if t.get(key) is not None:
            x[GI[gid]] = _inv_lin(t[key], *RANGES[gid])
    if b.get("kD_case") is not None:
        x[GI["kD"]] = _inv_lin(b["kD_case"], *RANGES["kD"])
    return np.clip(x, 0.0, 1.0 - 1e-12)


SEEDS_FILE = os.path.join(HERE, "process_seeds.json")
FUNNEL_V3_SELECT = {"KV-3": ("l0_v3_probe/funnel_l0_select_KV-3_n300.json", 300), "KV-1": ("l0_v3_probe/funnel_l0_select_KV-1_n300.json", 300),
                    "KV-6": ("l0_v3_probe/funnel_l0_select_KV-6_n1000.json", 1000)}


def funnel_to_blocks(fc):
    """концепция воронки (funnel_space.concept, выборка v3) -> концепция блоков (обратное к blocks.concept.to_funnel)"""
    st = {"1Ц": ["Ц"], "Д": ["Д"], "2Ц": ["Ц", "Ц"], "ОЦ": ["О"] * max(int(fc.get("n_ax") or 1), 1) + ["Ц"]}[fc["comp"]]
    mus = [float(fc["mu1"])] * (len(st) - 1) + [float(fc["mu2"])] if len(st) > 1 else [float(fc["mu1"])]
    comb = fc["comb"]
    scheme, chamber = ({"RDC": ("RDC", "кольцевая"), "ВР": ("ВР", "кольцевая")}.get(comb) or ("LPP", comb))
    case = fc.get("case_arch") or ("картридж" if fc.get("cartridge") else "разъём")
    return dict(
        kv=fc["kv"], fuel=dict(prep="нет"),
        compressor=dict(arch=fc["comp"], n_ax=int(fc.get("n_ax") or 0), inlet=fc["inlet"], mat=fc["mat_cw"], make=fc["m_cw"], pi=float(fc["pi"]),
                        split=float(fc["split"]) if fc["comp"] in ("2Ц", "ОЦ") else None, mu=mus, kcm=float(fc["kcm"]), zc=int(fc["zc"])),
        combustor=dict(scheme=scheme, chamber=chamber),
        turbine=dict(type=fc["turb"], nt=int(fc["nt"]), cool=fc["cool"], mat=fc["mat_tw"], make=fc["m_tw"], hot_make=fc["m_hot"],
                     hot_mat=fc["mat_hot"], t41=float(fc["t41"]), lt=float(fc["lt"]), phit=float(fc["phit"]) or 0.5,
                     npt=int(fc["npt"]) if fc["rotors"] == 2 else "auto", kUpt=float(fc["kUpt"]) or 1.0, phipt=float(fc["phipt"]) or 0.5),
        hx=dict(recup=float(fc["eps_rec"]) if fc["recup"] == "печатный" else 0.0, recup_make="печать", recup_integral=int(fc["recup_integral"])),
        shaft=dict(drive="свободная СТ" if fc["rotors"] == 2 else "прямой"),
        build=dict(rotor_join=fc["rotor_join"], bear=fc["bear"], case=case, conn=fc["conn"], cores=int(fc["cores"]), comb_make=fc["m_comb"],
                   case_make=fc["m_case"], kD_case=float(fc["kD_case"])))


def make_seeds(kvs=("KV-3", "KV-1", "KV-6"), n_max=40, path=SEEDS_FILE):
    """замороженный файл опорных родителей из воронки: допустимые концепции отбора уровня 0 v3 (пробы l0_v3_probe; разные
    ниши воронки сначала, затем по оценке), переведённые в концепцию блоков и в геном. Кластер ядер - пропускается (нет в
    пространстве). Файл не меняется при правке воронки - отпечаток конфигурации прогона стабилен."""
    from blocks.concept import normalize
    FS = T.FS()
    out = {}
    for kv in kvs:
        rel, n = FUNNEL_V3_SELECT[kv]
        d = T.load_json(os.path.join(T.FUNNEL, rel))
        fe = [e for e in d["selected"] if e["feasible"]]
        fe.sort(key=lambda e: (-e["score"], e["idx"], e.get("case_arch") or ""))
        pick, niches = [], set()
        for e in fe:
            if e["niche"] not in niches:
                niches.add(e["niche"])
                pick.append(e)
        pick += [e for e in fe if e not in pick]
        rows = []
        for e in pick:
            if len(rows) >= n_max:
                break
            fc = FS.concept(int(e["idx"]), n, kv, int(d["seed"]))
            if e.get("case_arch"):
                fc = FS.apply_case(fc, e["case_arch"])
            if int(fc["cores"]) > 1:
                continue
            Cb = normalize(funnel_to_blocks(fc))
            x = encode(Cb)
            rows.append(dict(name=f"воронка v3 {kv} #{e['idx']} {e.get('case_arch') or ''}".strip(), niche=e["niche"], score=e["score"],
                             eta_el_funnel=e["eta_el"], genome=[round(float(v), 6) for v in x]))
        out[kv] = rows
    doc = dict(title="Опорные родители островов из воронки уровня 0 v3 (замороженный файл)", date="2026-11-15",
               source={kv: f"routes/gtu/funnel/{FUNNEL_V3_SELECT[kv][0]}" for kv in kvs}, n_max=n_max,
               rule="допустимые концепции отбора; разные ниши воронки, затем по оценке; кластер ядер - нет; перевод funnel_to_blocks -> encode "
                    "(семья изготовления - по способу колеса турбины, корпуса, горячей части): декодированная концепция близка к исходной, "
                    "но не обязана совпадать с ней (окна process_space), её допустимость проверяет прогон",
               space_hash=space_hash(), seeds=out)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, indent=1)
    return doc


def file_seeds(kv, path=SEEDS_FILE):
    """родители из замороженного файла. Геномы файла закодированы во всём пространстве; v2 (п. 9): при непустом профиле геном
    переводится в профиль - decode во всём пространстве -> encode при профиле (раньше тот же геном декодировался профилем по
    другим спискам: затравка становилась другой концепцией)"""
    try:
        d = json.load(open(path, encoding="utf-8"))
    except (OSError, ValueError):
        return []
    rows = [(r["name"], pad_genome(r["genome"], profile="")) for r in d.get("seeds", {}).get(kv, [])]
    if PROFILE and V2_SEEDS_PROFILE:
        rows = [(nm, to_profile(x, kv, PROFILE)) for nm, x in rows]
    return rows


V2_SEEDS_PROFILE = True       # v2 (п. 9): затравки файла переводятся в профиль; False - как прежде (тот же геном)


def to_profile(x, kv, profile, from_profile=""):
    """геном пространства профиля from_profile -> геном профиля profile с той же концепцией, насколько профиль позволяет
    (decode при from_profile -> encode при profile; выбор вне профиля - первый разрешённый вариант)"""
    global PROFILE
    old = PROFILE
    try:
        PROFILE = from_profile
        C = decode(x, kv)
    finally:
        PROFILE = old
    y = encode(C, profile=profile)
    for i, g in enumerate(GENES):          # непрерывные гены без окна, зависящего от выбора (окна eps, kcm и т. п. не зависят)
        if g["kind"] == "cont" and g["id"] in ("icpos", "xrh", "trh", "reform", "split") and not _uses(C, g["id"]):
            y[i] = float(x[i])
    return y


def _uses(C, gid):
    """ген участвует в концепции (иначе encode оставляет середину окна - тогда переносится исходное значение гена)"""
    if gid == "icpos":
        return C["compressor"].get("intercool", "нет") != "нет"
    if gid in ("xrh", "trh"):
        return bool(C["hx"].get("reheat"))
    if gid == "reform":
        return C["fuel"].get("prep") in ("паровой риформинг", "сухой риформинг")
    if gid == "split":
        return C["compressor"].get("split") is not None
    return True


def pad_genome(g, profile=None):
    """геном прежнего пространства (короче D: гены, добавленные в конец списка GENES) -> геном текущего: новые дискретные гены -
    первый вариант («как сейчас»; при профиле - первый вариант списка профиля, v2 п. 9), непрерывные - середина окна"""
    g = [float(v) for v in g]
    if len(g) > D:
        raise ValueError(f"геном длиннее пространства: {len(g)} > {D}")
    pn = PROFILE if profile is None else profile
    for gene in GENES[len(g):]:
        first = (PROFILES.get(pn, {}).get(gene["id"]) or gene["opts"])[0]
        g.append(_cat_x(gene["id"], first, pn) if gene["kind"] == "cat" else 0.5)
    return np.asarray(g, float)


def reference_seeds(kv):
    """геномы опорных концепций блоков (reference.EXAMPLES и точка frame3) для этой точки - начальные родители островов;
    допустимость не предполагается: их оценивает прогон (бюджет оценок включает их)"""
    from blocks import reference as REF
    from blocks.concept import normalize
    out = []
    for name in REF.EXAMPLES:
        c = REF.example(name)
        if c.get("kv", "KV-3") != kv and not (kv != "KV-3" and c.get("kv") is None):
            continue
        if c.get("build", {}).get("cores", 1) > 1:
            continue
        Cn = normalize(dict(c, kv=kv))
        out.append((name, encode(Cn)))
    return out


def blocks_concept(C):
    """концепция без служебных полей (для blocks.evaluate)"""
    return {k: v for k, v in C.items() if not k.startswith("_")}


def summary(C):
    """короткая строка концепции для таблиц"""
    c, t, hx, f = C["compressor"], C["turbine"], C["hx"], C["fuel"]
    s = [f"{c['arch']}{c['n_ax'] if c['arch'] == 'ОЦ' else ''} π{c['pi']:.3g}" + (f" s{c['split']:.2f}" if c.get("split") else ""),
         f"{'осевая' if t['type'] == 'О' else 'радиальная'}×{t['nt']} {'K2' if int(t.get('n_cool') or 0) >= 2 else t['cool']} {t['mat']}"
         + (f" (1-я ступень {t['mat_st1']})" if t.get("mat_st1") else ""),
         f"T41 {t['t41']:.0f}",
         f"{C['combustor']['scheme']} {C['combustor']['chamber']}", C["shaft"]["drive"], C["_make"]]
    if c["intercool"] != "нет":
        s.append("ПО")
    if hx["recup"]:
        s.append(f"Р {hx['recup']:.2f} {hx['recup_make']}")
    if hx["reheat"]:
        s.append(f"ПП x{hx['x_rh']:.2f} {hx['t_rh']:.0f}")
    if hx["ibc"]:
        s.append("IBC")
    if f["prep"] != "нет":
        s.append(f["prep"] + (f" S/C {f['sc']:.2f}" if f["prep"] == "паровой риформинг" else
                             (f" R {f['R_egr']:.2f}" if f["prep"] == "сухой риформинг" else "")))
    if C["build"]["bear"] == "магнит":
        s.append("магнит")
    if C["build"]["case"] == "оболочка":
        s.append("оболочка")
    if C["build"].get("exh") == "пакетный":
        s.append("пакетный диффузор")
    b = C["build"]
    for key, val, tag in (("bear", "лепестковые", "лепестковые"), ("conn", "быстроразъём", "хомуты"), ("oil", "литые каналы", "литые каналы"),
                          ("support", "консольная", "консоль"), ("mount", "лапы", "лапы"), ("hotcase", "моноблок", "моноблок"),
                          ("fuelman", "литой коллектор", "литой коллектор")):
        if b.get(key) == val:
            s.append(tag)
    if C["turbine"].get("npt") == 1:
        s.append("СТ×1")
    if b.get("rjoint") not in (None, ROT.RJ_TIE):
        s.append(f"ротор: {b['rjoint']}")
    return ", ".join(s)


# =========================================================================== генератор по индексу
def _sobol(kv, seed):
    from scipy.stats import qmc
    return qmc.Sobol(d=D, scramble=True, seed=int(seed) * 100 + KV_INDEX.get(kv, SC_INDEX.get(kv, 0)))


def genomes(start, n, kv="KV-3", seed=SEED):
    """геномы концепций [start, start+n) точки kv: строки последовательности Соболя (fast_forward)"""
    if n <= 0:
        return np.zeros((0, D))
    s = _sobol(kv, seed)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if start:
            s.fast_forward(int(start))
        X = s.random(int(n))
    return np.clip(X, 0.0, 1.0 - 1e-12)


def genome_at(i, kv="KV-3", seed=SEED):
    return genomes(i, 1, kv, seed)[0]


def part_range(n, n_parts, part):
    """индексы части: [part·n//n_parts, (part+1)·n//n_parts) - разбиение ровно одно"""
    if not (1 <= n_parts <= max(n, 1)):
        raise ValueError(f"частей {n_parts} при n {n}")
    if not 0 <= part < n_parts:
        raise ValueError(f"часть {part} вне [0, {n_parts})")
    return part * n // n_parts, (part + 1) * n // n_parts


_FLAG_RE = re.compile(r"^V\d+[A-Z0-9_]*$")


def _module_flags(mod):
    """переключатели модуля: атрибуты V2_*, V21*, V22, V23 и т. п. - bool или словарь bool (значения как есть)"""
    out = {}
    for k in sorted(vars(mod)):
        v = getattr(mod, k)
        if not _FLAG_RE.match(k):
            continue
        if isinstance(v, bool):
            out[k] = v
        elif isinstance(v, dict) and v and all(isinstance(x, bool) for x in v.values()):
            out[k] = {kk: v[kk] for kk in sorted(v)}
    return out


def switch_state():
    """v2.3 (04.12.2026, перед заданиями AWS): состояние переключателей модели и постоянных - в отпечаток пространства (раньше
    mass_model.V21_FIXES, V2_FIXES и переключатели правил v2 в отпечаток не входили - make_jobs_process.code_state_v21: задание,
    собранное при одних значениях, сверялось с кодом при других). Входят: (1) реестры process_eval.v2_rule_switches, v21_switches,
    v22_switches, v23_switches; (2) все переключатели-атрибуты V2_*, V21*, V22, V23 (bool или словарь bool) модулей, через которые
    идёт оценка: process_eval, process_space, heat_recovery, mass_model, blocks (turbine, evaluator, compressor, combustor, concept,
    rotor, chain, hx, shaft, fuel), funnel_space, make_model - в том числе V2_GEOM_FROM_BLOCKS, V2_SEEDS_PROFILE, V2_ORC_CARNOT,
    V2_WATER, V2_IBC_SOURCE; (3) постоянные, названные ревью 04.12.2026 и v2.3: blocks/turbine X_MIX_FRAC, K2_AIR, LIFE_MIN,
    LIFE_FACTOR_MIN, SC_T41_DT, SC_AN2_LIFE_H, SC_ST1_TAPER, blocks/evaluator EXH_PKG_LOSS_F, strength_l1.DT_COOL и сдвиг кривой
    монокристалла strength_l1.creep_material('SC') (+75 K, оценка); (4)
    точки KV-* / KVS-* (поля точки пакета; точки нет в раскладке линейки - None, саму раскладку вносит правка линейки). Прочие постоянные кода в отпечаток не входят:
    их правка после сборки заданий проверкой отпечатка не ловится. funnel_l1 (CREEP_PER_STAGE) оценкой процесса не загружается"""
    import process_eval as PE
    import heat_recovery as HR
    from blocks import (chain as b_chain, combustor as b_comb, compressor as b_comp, concept as b_conc, evaluator as b_eval,
                        fuel as b_fuel, hx as b_hx, rotor as b_rot, shaft as b_shaft)
    FS, MK, ST = T.FS(), T.MK(), T.ST()

    def val(obj, key):
        return bool(obj[key] if isinstance(obj, dict) else getattr(obj, key))
    sw = {}
    for name, reg in (("v2_rules", PE.v2_rule_switches()), ("v21", PE.v21_switches()), ("v22", PE.v22_switches()),
                      ("v23", PE.v23_switches())):
        sw[name] = {k: val(d, key) for k, (d, key) in sorted(reg.items())}
    mods = dict(process_eval=PE, process_space=sys.modules[__name__], heat_recovery=HR, mass_model=PE.MM, turbine=TURB,
                evaluator=b_eval, compressor=b_comp, combustor=b_comb, concept=b_conc, rotor=b_rot,
                chain=b_chain, hx=b_hx, shaft=b_shaft, fuel=b_fuel, funnel_space=FS, make_model=MK)
    sw["flags"] = {name: _module_flags(m) for name, m in sorted(mods.items())}
    sw["const"] = dict(x_mix_frac=TURB.X_MIX_FRAC, k2_air=TURB.K2_AIR, exh_pkg_loss_f=b_eval.EXH_PKG_LOSS_F, dt_cool=ST.DT_COOL,
                       life_min=TURB.LIFE_MIN, life_factor_min=TURB.LIFE_FACTOR_MIN, sc_t41_dt=TURB.SC_T41_DT,
                       sc_an2_life_h=TURB.SC_AN2_LIFE_H, sc_st1_taper=TURB.SC_ST1_TAPER,
                       sc_creep_dT=float(ST.creep_material("SC")[0]))      # сдвиг кривой монокристалла +75 K (оценка) - финальная проверка
    pts = {}
    absent = (KeyError, StopIteration) + tuple(e for e in (getattr(FS, "LineupError", None),) if e)
    for kv in sorted(set(KV_INDEX) | set(SC_INDEX)):
        try:
            t = T.package_target(kv)
        except absent:                         # точки нет в действующей раскладке линейки
            t = None
        pts[kv] = None if t is None else {k: t[k] for k in sorted(t) if not k.endswith("_note")}
    sw["points"] = pts
    return sw


def space_hash():
    """отпечаток пространства (гены, окна, семьи, сетка) - входит в отпечаток конфигурации прогона"""
    d = dict(genes=GENES, ranges=RANGES, make=MAKE, desc=DESC_LABELS, seed=SEED)
    d.update(switches=switch_state())      # v2.3: все переключатели модели - одинаковые геномы при других переключателях считаются иначе
    # v2.1: таблицы материалов и пределов (make_model.model_hash: MAT, MAT_V21, TRL, CAST, FORGE, NGV_T41, переключатели V21_MAT),
    # списки сплавов воронки и переключатели декодирования - расширение списка сплава меняет декодирование тех же геномов
    FS, MK = T.FS(), T.MK()
    d.update(materials=dict(model=MK.model_hash(), mat_tw=FS.MAT_TW, mat_hot=FS.MAT_HOT, v21=V21_MAT))
    d.update(rotor=ROT.space_key())        # v2.2: стык ротора и продувка (переключатели V22 и постоянные blocks/rotor.py)
    if getattr(FS, "LINEUP", "1411") != "1411":   # решение 04.12.2026: точки линейки 0412 - другой отпечаток; 1411 - без раскладки
        d.update(lineup=FS.LINEUP)
    # КПД на стыке по исполнению точки - всегда (финальная проверка 04.12.2026): при 1411 он действует на точку ветки KVS-4
    # (SGT-400 15 МВт, паспортная пара); при 0412 отпечаток тот же, что раньше (ключ был в условии выше)
    d.update(eta_el_by_point=bool(FS.ETA_EL_BY_POINT))
    if PROFILE:        # пустой профиль не меняет отпечаток - прошлые прогоны всего пространства остаются сливаемыми
        d.update(profile=PROFILE, profile_rules=PROFILES[PROFILE])
    if OBJECTIVE:      # лейн КПД (06.12.2026): цель по умолчанию и TRL 0 отпечаток не меняют
        d.update(objective=OBJECTIVE)
    if MIN_TRL:
        d.update(min_trl=int(MIN_TRL))
    s = json.dumps(d, sort_keys=True, ensure_ascii=False)
    return hashlib.sha256(s.encode("utf-8")).hexdigest()[:16]


def describe():
    FS = T.FS()
    return dict(
        genes=GENES, D=D, ranges=RANGES, make=MAKE, pi_range={str(k): v for k, v in FS.PI_RANGE.items()},
        split_range=FS.SPLIT_RANGE, mu_range=FS.MU_RANGE, t41_min=FS.T41_MIN, mat_tw=FS.MAT_TW, mat_hot=FS.MAT_HOT,
        grid=dict(names=DESC_NAMES, bins=DESC_BINS, n_cells=N_CELLS, labels=DESC_LABELS, note=DESC_NOTE),
        generator=dict(kind="Sobol scramble (scipy.stats.qmc), сид SEED·100 + номер точки", seed=SEED,
                       part_rule="часть k из P: индексы [k·N//P, (k+1)·N//P)", scipy_pinned="1.18.1"),
        space_hash=space_hash(),
        kv_available=list(FS.KV),
    )


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--describe", action="store_true")
    ap.add_argument("--sample", type=int, default=0)
    ap.add_argument("--kv", default="KV-3")
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--make-seeds", action="store_true", help="заморозить опорных родителей из воронки v3 -> process_seeds.json")
    a = ap.parse_args(argv)
    if a.make_seeds:
        d = make_seeds()
        print({kv: len(v) for kv, v in d["seeds"].items()}, "->", os.path.relpath(SEEDS_FILE, T.REPO))
    if a.describe:
        print(json.dumps(describe(), ensure_ascii=False, indent=1, default=str))
    for k, x in enumerate(genomes(a.start, a.sample, a.kv)):
        C = decode(x, a.kv)
        print(a.start + k, cell_label(descriptors(C)), "::", summary(C), C["_repairs"] or "")
    return 0


if __name__ == "__main__":
    sys.exit(main())
