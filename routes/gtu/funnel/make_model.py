"""Воронка двигателя-заменителя, уровень 0: изготовимость концепции -> балл 0-10.

Модель отвечает на вопросы: влезает ли деталь в камеру принтера или в предел отливки и поковки, печатается ли
сплав при своей температуре, нужен ли ГИП, сколько недель до первого комплекта и какова готовность технологии (TRL).
Здесь же лежат таблицы фактов, общие для воронки (принтеры, пределы литья и поковки, сплавы, TRL): у каждого факта
есть основание и статус - «открыт» (документ прочитан), «по выдержке поиска» (число из выдержки поисковой системы,
документ не открывался), «принято в треке» (README трека, LIM в gtu_explore.py) или «оценка» (своя, не проверена).

Балл (README узла, раздел «make_model»):
    S = 10 * (0,30*s_fit + 0,25*s_proc + 0,30*s_trl + 0,15*s_time)
    s_fit  - доля деталей, которые изготавливаются выбранным способом без деления на части;
    s_proc - худшее из качеств способа по деталям (печатаемость или литейность сплава, 0,2...1,0);
    s_trl  - (TRL_min - 1) / 8, TRL_min - наименьшая готовность среди технологий концепции;
    s_time = 26 / (26 + недели до первого комплекта).
Стоимость - в условных единицах, только для ранжирования, в балл не входит (цен в модели нет).
"""
import math

DATE = "2026-11-14"

# --------------------------------------------------------------------------- принтеры (камера, мм)
# скорость построения: у BLT-S1500 и FS1521M - из выдержки поиска; у остальных - оценка пропорционально
# числу лазеров по BLT-S1500 (900 см3/ч на 26 лазеров = 34,6 см3/ч на лазер).
_PER_LASER = 900.0 / 26.0
PRINTERS = [
    dict(name="EOS M 400", proc="LPBF", country="DE", box=(400, 400, 400), lasers=1, rate=_PER_LASER * 1,
         rate_basis="оценка: 34,6 см3/ч на лазер по BLT-S1500",
         src="https://www.eos.info/en-us/metal-solutions/metal-printers/eos-m-400", status="по выдержке поиска"),
    dict(name="Nikon SLM NXG 600E", proc="LPBF", country="DE", box=(600, 600, 1500), lasers=12, rate=_PER_LASER * 12,
         rate_basis="оценка: 34,6 см3/ч на лазер по BLT-S1500",
         src="https://nikon.com/company/technology/rd/pdf/nrr_vol6_2024_01_e.pdf", status="по выдержке поиска"),
    dict(name="BLT-S1500", proc="LPBF", country="CN", box=(1500, 1500, 1200), lasers=26, rate=900.0,
         rate_basis="по выдержке поиска (презентация BLT)",
         src="https://3dprintingindustry.com/news/blt-exhibits-new-metal-am-solutions-on-formnext-2023-show-floor-226468/",
         status="по выдержке поиска",
         note="TCT Magazine даёт 1500x1500x1500 мм; взята меньшая высота 1200 мм из материалов изготовителя"),
    dict(name="Farsoon FS1521M-U", proc="LPBF", country="CN", round_d=1530, z=1650, lasers=16, rate=400.0,
         rate_basis="по выдержке поиска (до 400 см3/ч у FS1521M)",
         src="https://www.tctmagazine.com/farsoon-launches-16-laser-fs1521m-metal-3d-printer-at-tct-asia-2023/",
         status="по выдержке поиска", note="круглая камера Ø1530 мм; Z 850 мм у FS1521M, 1650 мм у FS1521M-U"),
    dict(name="Eplus3D EP-M2050", proc="LPBF", country="CN", box=(2050, 2050, 1100), lasers=36, rate=_PER_LASER * 36,
         rate_basis="оценка: 34,6 см3/ч на лазер по BLT-S1500",
         src="https://www.metal-am.com/eplus3ds-new-ep-m2050-offers-64-laser-option-for-high-speed-additive-manufacturing/",
         status="по выдержке поиска"),
    dict(name="ExOne / Desktop Metal X1 160Pro", proc="BJ", country="US", box=(800, 500, 400), lasers=0, rate=10000.0,
         rate_basis="по выдержке поиска («более 10 000 см3/ч в зависимости от материала»)",
         src="https://www.exone.com/Admin/ExOne/media/Metal-Systems/211112_X1_Datasheet_X1_160Pro_EN_2021-11.pdf",
         status="по выдержке поиска", note="после спекания деталь меньше заготовки: принят линейный запас 0,85 (оценка)"),
]
BJ_SHRINK = 0.85          # оценка: заготовка binder jetting больше детали на усадку спекания
BJ_ROTATING = False       # оценка: детали binder jetting с остаточной пористостью для ротора не принимаются
DED = dict(proc="DED", max_m=3.0, rate=300.0, status="оценка",
           note="наплавка роботом без камеры: размер ограничен манипулятором (принято 3 м), только статорные детали "
                "с последующей обработкой; скорость 300 см3/ч - оценка")

# --------------------------------------------------------------------------- пределы литья и поковки, м
CAST = {
    "rotor_mono": dict(ok=0.45, max=0.60, basis="LIM D_mono_ok / D_mono_max (gtu_explore.py), принято в треке"),
    "rotor_section": dict(ok=0.50, max=0.70, basis="как литое радиальное колесо: LIM D_rad_ok / D_rad_max, принято в треке"),
    "turb_radial": dict(ok=0.50, max=0.70, basis="LIM D_rad_ok / D_rad_max, принято в треке; один завод КНР заявляет Ø500 мм и 50 кг "
                                                 "(навык casting-spec, по выдержке поиска)"),
    "turb_axial_blisk": dict(ok=0.50, max=0.50, basis="LIM D_axcast: цельнолитое осевое колесо до 0,50 м, больше - диск + лопатки"),
    "wheel_ti": dict(ok=0.60, max=0.60, basis="литые тела вращения Ti-6Al-4V до Ø600 мм (JMST 2016, навык casting-spec, по выдержке поиска)"),
    "wheel_al": dict(ok=0.60, max=0.60, basis="оценка: принято как у титана, данных по колёсам ZL114A нет (навык casting-spec)"),
    "static": dict(ok=1.20, max=1.50, basis="заявления производств КНР о конструкционных отливках 1,5-2 м (навык casting-spec, по выдержке поиска)"),
}
FORGE = {
    "wheel_ti": dict(max=0.90, basis="LIM D_ti_max и D2_MAX gtu_family.py: наибольшая поковка титанового колеса, принято в треке"),
    "wheel_al": dict(max=0.90, basis="оценка: принято как у титана"),
    "shaft": dict(max=3.0, basis="оценка: вал из поковки, ограничений на этом уровне нет"),
    "disc": dict(max=1.2, basis="оценка: диск осевой турбины из поковки"),
    "static": dict(max=3.0, basis="оценка: обработка из поковки, проката или листа"),
}
CERAMIC = {
    "turb_radial": dict(max=0.35, basis="оценка, не проверено: керамические колёса освоены в машинах класса 300 кВт (CGT302, "
                                        "по выдержке поиска); крупнее - нет данных"),
    "static_hot": dict(max=1.5, basis="оценка: как крупная статорная отливка"),
}

# --------------------------------------------------------------------------- сплавы
# U_*: предел окружной скорости колеса компрессора, м/с; dT_cap: сдвиг температурного предела неохлаждаемого
# колеса турбины относительно литого K418 (LIM T_rad_max 950 C), K; print: печатаемость 1,0 / 0,6 / 0,2.
MAT = {
    "Ti64": dict(name="Ti-6Al-4V (литьё - ZTC4 + ГИП)", rho=4430.0, T_max=427.0, print=1.0, cast=0.7,
                 basis="плотность и Tmax данных - platform/fea/materials.json и gtu_explore.finalize; литьё ZTC4 + ГИП - навык "
                       "casting-spec (тонкие сечения трудны, по выдержке поиска); печатаемость - оценка (массовый сплав LPBF)"),
    "Al": dict(name="алюминиевый сплав (литьё ZL114A, печать AlSi10Mg)", rho=2800.0, T_max=200.0, print=1.0, cast=0.8,
               basis="плотность - gtu_explore.finalize; T за колесом <= 200 C - LIM T_al; печатаемость - оценка"),
    "Ni": dict(name="никелевый сплав колеса компрессора заодно с турбиной", rho=8000.0, T_max=None, print=None, cast=None,
               basis="свойства берутся по сплаву турбины (mat_tw); плотность 8000 - gtu_explore.finalize"),
    "K418": dict(name="K418 (≈ IN713C), литьё равноосное", rho=8000.0, dT_cap=0.0, print=0.2, cast=0.8,
                 basis="предел 950 C - LIM T_rad_max; горячие трещины крупных колёс - навык casting-spec (по выдержке поиска); "
                       "печать - оценка по аналогии с CM247LC (высокая сумма Al+Ti)"),
    "CM247LC": dict(name="CM247LC / MAR-M247", rho=8500.0, dT_cap=25.0, print=0.2, cast=0.8,
                    basis="печать LPBF: сильное растрескивание, ГИП помогает частично (Birmingham 2019, Chalmers 2026 - по выдержке "
                          "поиска: research.birmingham.ac.uk/files/60415383; research.chalmers.se/publication/553916); "
                          "мелкозернистое литьё колёс MAR-M247 - навык casting-spec; сдвиг +25 K - оценка"),
    "Haynes282": dict(name="Haynes 282, печать", rho=8270.0, dT_cap=-100.0, print=0.6, cast=None,
                      basis="оценка, не проверено: печатаемость средняя, температурный предел ниже литого K418 на 100 K"),
    "IN718": dict(name="IN718, печать + ГИП", rho=8190.0, dT_cap=-225.0, print=1.0, cast=None,
                  basis="оценка, не проверено: хорошо печатается; рабочая температура металла около 650 C, для неохлаждаемой "
                        "турбины - газ до 725 C"),
    # v3.6 (10.12.2026): диск сборного ротора - поковка IN718, а не печатный IN718 (сдвиг -225 K был для печати + ГИП)
    "IN718_forged": dict(name="IN718, поковка (диск сборного ротора)", rho=8190.0, dT_cap=-161.4, T_rim_max=650.0, print=None,
                         cast=None, forge=1.0,
                         basis="materials_catalog.json, позиция disc-in718-forged: допускаемые 350 / 300 / 200 МПа при 600 / 620 / 650 "
                               "°C (оценка каталога). Сдвиг кривой IN-713C по Ларсону - Миллеру под допускаемые: 600 °C -132,8 K, "
                               "620 °C -135,3 K, 650 °C -161,4 K, МНК по трём точкам -143,9 K (fit_in718_forged.json, оценка). Принято "
                               "-161,4 K - по точке 650 °C: предел обода 650 °C допускает обод 620-650 °C, а сдвиг по 620 °C (-135 K) "
                               "давал там допускаемое выше каталога (+21,5 % при 650 °C); при 600 и 620 °C -161,4 K ниже каталога "
                               "(в запас). Обод не горячее 650 °C - граница γ''-упрочнения "
                               "(каталог: osti 1337871, Haynes - по выдержке поиска); прочность при 120 % - таблица IN-713C (σв IN718 "
                               "в данных нет, оценка)"),
    "SC": dict(name="монокристаллические лопатки (литьё)", rho=8700.0, dT_cap=None, print=None, cast=0.6,
               basis="T41 1050 C - LIM T_ax_max; поставщики, сплавы и контроль в КНР не изучены (навык casting-spec)"),
    "Si3N4": dict(name="нитрид кремния, спекание + обработка", rho=3200.0, dT_cap=None, print=None, cast=None, ceramic=0.5,
                  basis="CGT302 (Kawasaki, Kyocera, 300 кВт): КПД 37,0 % при 1282 C (1997), цель 42 % при 1350 C; рецессия Si3N4 "
                        "в продуктах сгорания (по выдержке поиска: cir.nii.ac.jp/crid/1870302167595063808, "
                        "mrs-j.org/pub/tmrsj/vol07/vol07_068.pdf); плотность и качество 0,5 - оценка"),
    "K438": dict(name="K438 (≈ IN738LC), литьё", rho=8200.0, print=0.2, cast=0.8,
                 basis="лопатки около 900 C, стоек к горячей коррозии - навык casting-spec (по выдержке поиска); печать IN738LC - "
                       "трещины, ГИП не залечивает шире 6 мкм (по выдержке поиска)"),
    "HastX": dict(name="Hastelloy X, печать", rho=8220.0, print=1.0, cast=None,
                  basis="оценка, не проверено: свариваемый жаростойкий сплав камер сгорания, хорошо печатается"),
    "IN625": dict(name="IN625, печать", rho=8440.0, print=1.0, cast=None,
                  basis="печатные теплообменники IN625 (Argonne binder jetting; Thar Energy, рекуператор sCO2) - по выдержке поиска; "
                        "стандартная термообработка не подходит для LPBF-металла (по выдержке поиска)"),
    "CMC": dict(name="керамический композит", rho=2700.0, print=None, cast=None, ceramic=0.6,
                basis="оценка, не проверено"),
    "steel": dict(name="литая или кованая сталь", rho=7850.0, print=None, cast=1.0, basis="оценка"),
}

# --------------------------------------------------------------------------- готовность технологий
TRL = {
    "традиция": dict(trl=9, basis="серийные ГТУ линейки (паспорта fleet/), литьё и поковка колёс, лопатки в замках", status="принято в треке"),
    "лопатки_SC": dict(trl=9, basis="серийные лопатки; для поставки в КНР - не изучено (casting-spec)", status="оценка"),
    "печать_статика": dict(trl=7, basis="печатные статорные детали горячего тракта", status="оценка"),
    "печать_колесо_компрессора": dict(trl=5, basis="печатное колесо компрессора", status="оценка"),
    "печать_колесо_турбины": dict(trl=4, basis="печатное колесо турбины из никелевого сплава", status="оценка"),
    "печать_ротор_монолит": dict(trl=4, basis="ротор (колёса и вал) одной печатной деталью; прецедентов в ГТУ не найдено", status="оценка"),
    "печать_горячая_часть_целиком": dict(trl=5, basis="сопловой аппарат, камера и корпус турбины одной деталью", status="оценка"),
    "печать_оболочка": dict(trl=4, basis="цельная печатная оболочка двигателя (вход, корпуса компрессора и диффузоры, корпуса подшипников, "
                                         "каналы масла и топлива в стенке) с ротором, собранным внутри: печатные статорные детали - TRL 7, "
                                         "цельная горячая часть - 5; оболочка 0,6-1,5 м крупнее и требует ГИП в камерах, которых в мире "
                                         "две (Ø1,6 и Ø2,05 м), и КТ ускорителем 9 МэВ; прецедентов в ГТУ в треке не найдено - как "
                                         "печать_ротор_монолит (organic/print_review: shell_assembly, hip_ct)", status="оценка"),
    "печатное_охлаждение": dict(trl=5, basis="охлаждающие каналы, напечатанные в сопловом аппарате или колесе", status="оценка"),
    "печать_рекуператор": dict(trl=4, basis="печатные рекуператоры IN625 испытаны на стендах sCO2 (Thar Energy, 2022), для ГТУ "
                                            "эксплуатации не найдено; sco2symposium.com/proceedings2022/175-paper.pdf",
                               status="по выдержке поиска"),
    "литьё_ротор_монолит": dict(trl=6, basis="цельнолитые колёса малых двигателей IN713LC (casting-spec); ротор заодно "
                                             "0,45-0,60 м - «на пределе» (LIM)", status="оценка"),
    "сварка_трением_отливок": dict(trl=6, basis="колесо турбины с валом сваркой трением - турбокомпрессоры; две крупные "
                                                "отливки - не проверено", status="оценка"),
    "керамика_ротор": dict(trl=5, basis="CGT302 300 кВт: 37-42 % (1997-1999), рецессия Si3N4", status="по выдержке поиска"),
    "керамика_статика": dict(trl=6, basis="статорные детали из CMC", status="оценка"),
    "магнитные_подшипники": dict(trl=6, basis="SKF: ГТУ 9 МВт на магнитных подшипниках (описание изделия); Siemens: паровая турбина "
                                              "до 10 МВт на электромагнитных подшипниках, опытная эксплуатация; turbomachinerymag.com/view/"
                                              "10mw-steam-turbine-with-magnetic-bearings-delivered-to-utility", status="по выдержке поиска"),
    "кластер_ядер": dict(trl=5, basis="несколько газогенераторов на общую силовую турбину (семейство C gtu_explore.py); "
                                      "прецеденты не искались", status="оценка"),
    "одно_колесо_до_7": dict(trl=8, basis="одно центробежное колесо до π 7: прецедент OPRA OP16 (gtu_simple.py)", status="принято в треке"),
    "одно_колесо_выше_7": dict(trl=5, basis="одно трансзвуковое колесо выше π 7", status="оценка"),
    "rdc": dict(trl=3, basis="вращающаяся детонация: «still experimental»; ракетные RDE - TRL 4 из 9; NETL 2025 - проекты "
                             "интеграции в ГТУ (netl.doe.gov, FY25 Advanced Turbines Peer Review)", status="по выдержке поиска"),
    "волновой_ротор": dict(trl=3, basis="стендовые испытания четырёхпортового волнового ротора NASA Glenn; испытание на двигателе - "
                                        "«необходимый шаг» (ntrs.nasa.gov/citations/19960038355)", status="по выдержке поиска"),
}

# =========================================================================== v2.1 (04.12.2026): каталог материалов
# routes/gtu/materials/materials_catalog.json - позиции уровней A (TRL >= 8 в классе ГТУ) и B (TRL >= 8 в сопоставимом классе: ТК,
# авиация, газовые компрессоры - с условием или штрафом TRL). Статусы чисел каталога: «открыт» (первоисточник открыт), «по выдержке
# поиска», «не проверено», «оценка» (обычно Ларсон - Миллер C = 20 по точкам из выдержек). Статус источника не повышался; ни один
# паспорт сплава в сессиях не открыт. Каждая правка - своим ключом V21_MAT (по умолчанию включены): все выключены - числа v2.
V21_MAT = dict(
    rho=True,             # плотности по каталогу: Al 2618 2760 (было 2800), MAR-M247 8530 (8500), K438 8160 (8200); новые сплавы
    t_cw=True,            # металл колеса / лопаток компрессора по сплаву: Ti64 колесо T2 <= 300 (300-400 - флаг creep_check, > 400 -
                          # запрет), лопатки осевого 350; Ti6242 450; PH 315; литой Al 150 (было: Ti - без предела, Al 200 при любом способе)
    u_comp=True,          # окружная скорость колеса компрессора: Ti64 поковка 620 -> 560, литьё/печать 558 -> 504; литой Al 468 -> 420
    u_ti_t2=True,         # Ti64: предел окружной скорости снижается с T2: 560 до 250 °C, 535 при 300, 518 при 400 (оценка каталога)
    t41_radial=True,      # неохлаждаемое радиальное колесо: T41 950 -> 900 + dT_cap на 25 000 ч (950 - только при fea_inlet_ok)
    ax_blade=True,        # неохлаждаемая вставная осевая лопатка MAR-M247 (CM247LC): 975 -> 945
    ngv_alloy=True,       # неохлаждаемый СА: класс U «1000 °C» опровергнут -> предел сплава СА T_ngv (без pattern factor камеры)
    d_radial=True,        # литое радиальное колесо турбины: ok 0,50 -> 0,40 м, max 0,70 -> 0,50 м; 0,40-0,50 м - TRL 6
    d_axcast=True,        # цельнолитое осевое колесо: ok 0,50 -> 0,30 м; TRL 6 до 0,30 м, 5 - 0,30-0,50 м (Model 250: 1775 ч)
    forge_disc=True,      # диск турбины из поковки: max 1,2 -> 0,9 м (proc-closed-die-forging)
    trl=True,             # TRL каталога: литьё_ротор_монолит 6 -> 4; литые колёса компрессора Ti 4/6, Al 6/9; мелкое зерно; сплав СА
    trl_tier_b=True,      # позиция B без TRL класса KV: TRL сопоставимого класса - 1 (соглашение модели): кованый Al 2618, Ti6242, PH
    trl_ngv_ring=True,    # цельное литое кольцо СА - TRL 8 (сегменты - 9)
    trl_cast_liner=True,  # литая жаровая труба (m_comb = литьё) - TRL 6: серийной литой жаровой трубы ГТУ не найдено (каталог, исключено)
    liner_hastx=True,     # жаровая труба «обработка» - лист Hastelloy X (было steel)
    # ---- ревью 04.12.2026
    ngv_basis=True,       # предел металла неохлаждаемого СА - один базис для всех сплавов гена nmat (NGV_BASIS: LMP C = 20, 25 000 ч,
                          # разрушение 135 МПа = 1,5 x 90 МПа) по точкам длительной прочности NGV_RUPTURE; выключено - T_role[ngv] v2.1
                          # (у сплавов разные запасы, ресурс и напряжение - сравнение сплавов было несопоставимым)
    ax_blade_k418=True,   # неохлаждаемая вставная осевая лопатка не из MAR-M247 / SC: 907 + dT_cap (K418: металл 805 °C при 50 000 ч,
                          # 150 МПа, запас 1,25 + 102 K газ - металл 1-й ступени frame3); было - радиальный предел 950 + dT_cap
    al_split=True,        # Al: кованое колесо - Al 2618-T61 (U 520 м/с из каталога, только при σ0,2 >= 350 МПа; 2A70 - 465), литое -
                          # плотность литого Al (AlCast 2710) в модели массы; было - U 520 без условия и плотность кованого для литья
)
ST_OPEN, ST_EXC, ST_NV, ST_EST = "открыт", "по выдержке поиска", "не проверено", "оценка"
CATALOG = "routes/gtu/materials/materials_catalog.json"

# сплавы каталога: плотность и пределы по ролям. T_role[роль] = dict(T, kind, life_h, status, src); роли: comp_wheel (T2 за колесом =
# металл), comp_axial (металл лопаток осевого), turb_radial (металл обода; gas - T41 неохлаждаемого колеса), blade (вставная лопатка),
# ngv (металл неохлаждаемого СА ~ газ T41 без pattern factor), disc (обод), tiebolt, liner (жаровая труба), case (корпус).
# Ключи, уже бывшие в MAT, получают здесь новые числа только при V21_MAT; новые ключи действуют там, где их вызывают правила v2.1.
MAT_V21 = {
    "Ti64": dict(name="Ti-6Al-4V (поковка + фрезерование; литьё ZTC4 + ГИП)", rho=4430.0, rho_status=ST_EXC,
                 rho_src="TIMET TIMETAL 6-4: 0,160 lb/in³", tier="B", forge=1.0, cast=0.7, print=1.0, cast_D_ok=0.15,
                 T_role=dict(comp_wheel=dict(T=300.0, T_flag_max=400.0, kind="T2 за колесом = металл", life_h=None, status=ST_EXC,
                                             src="US4898624 (зона прецедента); 300-400 °C - только после расчёта ползучести (оценка скептика); "
                                                 "выше 400 °C - запрет"),
                             comp_axial=dict(T=350.0, kind="металл лопаток и блиска осевого", life_h=25000, status=ST_EXC,
                                             src="Springer doi:10.1007/978-981-10-2134-3_6 (frame3_fea.py TI_LIMITS)")),
                 U={"поковка": (560.0, ST_EXC, "US8696316: «often 560 m/sec»"),
                    "литьё": (504.0, ST_EST, "0,9 × 560; литьё ZTC4 + ГИП - только D <= 0,15 м (крупнее - TRL 4)"),
                    "печать": (504.0, ST_EST, "0,9 × 560 (печать + ГИП)")},
                 U_T=((250.0, 560.0), (300.0, 535.0), (400.0, 518.0)),
                 U_T_basis="U(T2) = 560·√(σ0,2(T2)/σ0,2(250 °C)): 535 м/с при 300 °C, 518 при 400 (оценка каталога)"),
    "Ti6242": dict(name="Ti-6Al-2Sn-4Zr-2Mo, поковка", rho=4540.0, rho_status=ST_EXC, rho_src="frame3_fea.py 4,54 г/см³", tier="B",
                   forge=0.8, cast=None, print=None, trl_class=9, trl_scope="авиационные компрессоры; в классе ГТУ/ТК не подтверждено",
                   T_role=dict(comp_wheel=dict(T=450.0, kind="T2 за колесом = металл", life_h=None, status=ST_EST, src="скептик ti6242")),
                   U={"поковка": (560.0, ST_NV, "не выше Ti-6Al-4V до расчёта")}),
    "Al": dict(name="Al 2618-T61 / 2A70, поковка (литьё - ключ AlCast)", rho=2760.0, rho_status=ST_EXC,
               rho_src="паспорт 2618: 0,0999 lb/in³ = 2765; для 2A70 держать 2800 (не проверено)", tier="B", forge=1.0, trl_class=9,
               trl_scope="крупные ТК (ABB TPL, MAN); в ГТУ не подтверждено",
               T_role=dict(comp_wheel=dict(T=200.0, kind="T2 за колесом, ISO", life_h=None, status=ST_EXC,
                                           src="ABB TPL: до π 4,5 - алюминий; жаркий день 238-250 °C при том же π - оценка")),
               U={"поковка": (520.0, ST_EST, "только при σ0,2 >= 350 МПа; 2A70 - 465 м/с")}),
    "AlCast": dict(name="литой Al (ZL114A / C355 / A356)", rho=2710.0, rho_status=ST_NV, rho_src="по памяти", tier="C",
                   cast=0.8, cast_D_ok=0.15,
                   T_role=dict(comp_wheel=dict(T=150.0, kind="T2 за колесом", life_h=None, status=ST_EST, src="каталог, литой Al")),
                   U={"литьё": (420.0, ST_EST, "литые Al колёса - только малые ТК <= 0,15 м (каталог: исключено для KV)")}),
    "PH": dict(name="17-4PH / 15-5PH, поковка", rho=7830.0, rho_status=ST_NV, rho_src="7750 (сост. A) ... 7861 (по памяти)", tier="B",
               forge=1.0, trl_class=9, trl_scope="колёса газовых компрессоров Solar (открыт); в роли колеса компрессора ГТУ не подтверждено",
               T_role=dict(comp_wheel=dict(T=315.0, kind="металл", life_h=None, status=ST_EXC,
                                           src="NIST, AK Steel: 600 °F (ресурс не указан); α′-охрупчивание 290-480 °C - не проверено")),
               U={"поковка": (436.0, ST_EST, "H1150 по σ0,2; H1025 - 513 м/с (не проверено)")}),
    "SS403": dict(name="AISI 403/410 (12Cr13), лопатки осевого компрессора", rho=7750.0, rho_status=ST_NV,
                  rho_src="ATI 403: 0,280 lb/in³ (паспорт не открыт)", tier="A", forge=1.0,
                  T_role=dict(comp_axial=dict(T=350.0, kind="металл", life_h=25000, status=ST_EST, src="скептики compax-403-410"))),
    "K418": dict(name="K418 / K418B (≈ IN713C / IN713LC), литьё равноосное", rho=8000.0, rho_status=ST_NV,
                 rho_src="K418 и IN713LC - 8000 (IN713C - 7916, ключ IN713C)", tier="B", cast=0.8, D_rad_ok=0.40,
                 T_role=dict(turb_radial=dict(T=798.0, T_hi=821.0, kind="металл обода", life_h=25000, status=ST_EST,
                                              src="LMP C=20, 200 МПа (данные по выдержке)", gas=900.0, gas_fea=950.0,
                                              gas_src="T41 неохлаждаемого колеса на 25 000 ч; 950 - только если CalculiX покажет σ на "
                                                      "входе <= 60-110 МПа (оценка)"),
                             blade=dict(T=844.0, T_margin=778.0, kind="металл вставной лопатки", life_h=25000, status=ST_EST,
                                        src="LMP C=20, 150 МПа; с запасом 1,5 - 778-786 °C"),
                             ngv=dict(T=870.0, T_hi=885.0, kind="металл СА", life_h=25000, status=ST_EST, src="LMP C=20 (870-885 °C)",
                                      trl=8, trl_status=ST_EXC, trl_src="СА малых ГТУ")),
                 trl_radial=dict(trl=9, status=ST_EXC, src="PBS: серийное колесо 0,40 м, 44 кг", scope="D <= 0,40 м; 0,40-0,50 - TRL 6")),
    "IN713C": dict(name="IN-713C, литьё", rho=7916.0, rho_status=ST_EXC, rho_src="NI 337: 0,286 lb/in³ = 7916,5 ± 14", tier="B", cast=0.8),
    "IN713LC": dict(name="IN-713LC / K418B, литьё", rho=8000.0, rho_status=ST_NV, rho_src="NI 393, Donachie (по памяти) 7999", tier="B",
                    cast=0.8, dT_cap=0.0,
                    T_role=dict(turb_radial=dict(T=806.0, kind="металл обода", life_h=25000, status=ST_EST, src="LMP C=20"))),
    "CM247LC": dict(name="MAR-M247 / CM247LC, литьё (мелкое зерно, ГИП)", rho=8530.0, rho_status=ST_EXC, rho_src="Donachie Table 4: 8,53",
                    tier="B", cast=0.8, dT_cap=25.0, D_rad_ok=0.40,
                    T_role=dict(turb_radial=dict(T=851.0, kind="металл обода", life_h=25000, status=ST_EST, src="LMP C=20"),
                                blade=dict(T=None, gas=945.0, kind="газ T41 неохлаждаемой вставной лопатки", life_h=50000, status=ST_EST,
                                           src="150 МПа в корне, 50 000 ч (было 975 - оптимистично на 20-35 K)"))),
    "IN100": dict(name="IN-100 / K417G, литьё", rho=7750.0, rho_status=ST_EXC, rho_src="tcaic 7,75; hb-specialalloy 7,8 (выдержки)",
                  tier="B", cast=0.8, dT_cap=10.0,
                  T_role=dict(turb_radial=dict(T=833.0, kind="металл обода", life_h=25000, status=ST_EST, src="LMP C=20 (833-834 °C)"))),
    "ZhS6K": dict(name="ЖС6К, литьё", rho=8100.0, rho_status=ST_EST, rho_src="правило смесей по 11 сплавам 8075 ± 41", tier="B",
                  cast=0.75, dT_cap=20.0, trl_class=8,
                  T_role=dict(turb_radial=dict(T=819.0, kind="металл обода", life_h=25000, status=ST_EST, src="LMP C=20 (819-823 °C)"))),
    "K438": dict(name="K438 (≈ IN738LC), литьё", rho=8160.0, rho_status=ST_EST, rho_src="8110 (IN-738) ... 8190; по составу 8128",
                 tier="A", cast=0.8,
                 T_role=dict(ngv=dict(T=850.0, T_no_margin=908.0, kind="металл СА расчётный (с запасом)", life_h=25000, status=ST_EST,
                                      src="LMP; без запаса 908 °C; металл 1000 °C - 435-475 ч (класс U 1000 °C опровергнут)", trl=9,
                                      trl_status=ST_EXC, trl_src="СА промышленных ГТУ"),
                             blade=dict(T=841.0, T_margin=793.0, kind="металл вставной лопатки", life_h=25000, status=ST_EST,
                                        src="LMP C=20; с запасом 1,5 - 793 °C"))),
    "IN939": dict(name="IN-939, литьё", rho=8160.0, rho_status=ST_NV, rho_src="правило смесей 7942-8309, не подтверждено", tier="A",
                  cast=0.8, T_role=dict(ngv=dict(T=860.0, kind="металл СА", life_h=25000, status=ST_EST, src="консервативный предел",
                                                 trl=9, trl_status=ST_EXC, trl_src="US6520401 (Tornado ~6,75 МВт), OSTI 6567756"))),
    "FSX414": dict(name="FSX-414 (кобальтовый), литьё", rho=8600.0, rho_status=ST_EST, rho_src="правило смесей 8500-8600", tier="A",
                   cast=0.8, T_role=dict(ngv=dict(T=816.0, T_no_margin=850.0, kind="металл СА расчётный (запас 1,5)", life_h=50000,
                                                  status=ST_EST, src="LMP C=20, 50 МПа", trl=9, trl_status=ST_EXC, trl_src="СА промышленных ГТУ (GE)"))),
    "X40": dict(name="X-40 / K640 (кобальтовый), литьё", rho=8610.0, rho_status=ST_NV, rho_src="ASM/Donachie по памяти 8,60", tier="A",
                cast=0.8, T_role=dict(ngv=dict(T=841.0, T_hi=857.0, kind="металл СА", life_h=25000, status=ST_EST, src="LMP C=20 (841-857 °C)",
                                               trl=9, trl_status=ST_EXC, trl_src="СА ГТУ"))),
    "MARM509": dict(name="MAR-M509 (кобальтовый), литьё", rho=8850.0, rho_status=ST_EXC, rho_src="Total Materia 8,85", tier="B", cast=0.8,
                    trl_class=9, T_role=dict(ngv=dict(T=777.0, T_hi=810.0, T_no_margin=894.0, kind="металл СА расчётный (запас 1,5)",
                                                      life_h=50000, status=ST_EST, src="LMP C=20, 90 МПа (AZoM, по выдержке)", trl=9,
                                                      trl_status=ST_EXC, trl_src="СА ГТУ; для <= 20 МВт - по одной выдержке"))),
    "K417G": dict(name="K417G, литьё (покрытие и ГИП обязательны)", rho=7830.0, rho_status=ST_EST, rho_src="правило смеси по IN-100",
                  tier="B", cast=0.8, T_role=dict(ngv=dict(T=880.0, kind="металл СА", life_h=25000, status=ST_EST, src="каталог", trl=6,
                                                           trl_status=ST_EXC, trl_src="промышленный 6-7 (взято 6); авиация КНР - 9"))),
    "ZhS6U": dict(name="ЖС6У, литьё", rho=8400.0, rho_status=ST_EXC, rho_src="studme 8400; правило смесей 8330", tier="B", cast=0.8,
                  trl_class=9, T_role=dict(ngv=dict(T=880.0, kind="металл СА (минимальные свойства)", life_h=25000, status=ST_EST,
                                                    src="880 оценка; 900 с алюминидом - не проверено", trl=9, trl_status=ST_EXC,
                                                    trl_src="ГТД РФ"))),
    "HK40case": dict(name="1.4848 / HK40 (GX40CrNiSi25-20), литьё", rho=7800.0, rho_status=ST_NV, rho_src="≈7750 HK40 по памяти",
                     tier="B", cast=1.0,
                     T_role=dict(ngv=dict(T=800.0, kind="металл СА силовой турбины, σ <= 25 МПа", life_h=50000, status=ST_EST, src="каталог"),
                                 case=dict(T=900.0, kind="металл улитки / сборника, σ <= 8-10 МПа, Δp <= 2-3 бар", life_h=None,
                                           status=ST_EST, src="скептик hotcase-1.4848"))),
    "Nimonic80A": dict(name="Nimonic 80A / GH4080A, деформируемый", rho=8190.0, rho_status=ST_EXC, rho_src="Special Metals, бюллетень",
                       tier="A", forge=1.0, T_role=dict(blade=dict(T=650.0, gas=700.0, kind="металл лопатки СТ, σ <= 150 МПа (газ T45 <= 700)",
                                                                   life_h=25000, status=ST_EST, src="каталог"))),
    "IN718_forged": dict(name="IN718 деформированный (диски, стяжки)", rho=8190.0, rho_status=ST_EXC,
                         rho_src="NASA Materials Data Handbook (ntrs 19720022810): 8,19", tier="A", forge=1.0,
                         T_role=dict(disc=dict(T=600.0, T_hi=620.0, kind="металл обода (в расчёте 600)", life_h=25000, status=ST_EST,
                                               src="LMP C=20; длительная прочность 25 000 ч: 525-557 / 447-474 / 290-370 МПа при 600 / 620 / 650 °C"),
                                     tiebolt=dict(T=650.0, kind="металл стяжки", life_h=None, status=ST_EST, src="каталог"))),
    "A286": dict(name="A-286 / GH2132, поковка", rho=7940.0, rho_status=ST_EXC, rho_src="Upmet 0,286 lb/in³ = 7920; состаренный 7944",
                 tier="A", forge=1.0,
                 T_role=dict(disc=dict(T=600.0, kind="металл обода при σ 200-230 МПа", life_h=25000, status=ST_EST,
                                       src="длительная прочность 25 000 ч: 300-346 МПа при 600 °C, 180-256 при 650 (оценка)"),
                             tiebolt=dict(T=550.0, kind="металл стяжки", life_h=None, status=ST_EST, src="каталог"))),
    "HastX": dict(name="Hastelloy X / GH3536 (лист; печать)", rho=8220.0, rho_status=ST_NV,
                  rho_src="0,297 lb/in³ = 8221 (паспорт не открыт); EOS NickelAlloy HX (LPBF) «min. 8.2 g/cm3» - открыт", tier="A",
                  print=1.0, sheet=1.0,
                  T_role=dict(liner=dict(T=900.0, kind="металл листовой жаровой трубы", life_h=30000, status=ST_EST, src="LMP"),
                              ngv=dict(T=850.0, kind="металл печатного HX (СА)", life_h=25000, status=ST_EST,
                                       src="печатный HX: LMP 25 000 ч - 49 / 33 МПа"))),
    "H230": dict(name="Haynes 230, лист", rho=8970.0, rho_status=ST_NV, rho_src="0,324 lb/in³ по памяти", tier="B", sheet=1.0,
                 T_role=dict(liner=dict(T=925.0, kind="металл жаровой трубы", life_h=None, status=ST_EST,
                                        src="900 + 25 K - основание круговое; до сверки с паспортом Haynes в «лучшие» не выводить"))),
    "IN625": dict(name="IN625, печать", rho=8440.0, rho_status=ST_NV, rho_src="make_model.MAT (без изменений)", tier="C", print=1.0,
                  T_role=dict(ngv=dict(T=850.0, kind="металл печатного СА", life_h=None, status=ST_NV,
                                       src="данных каталога нет: перенос с печатного HX (класс U 1000 °C опровергнут для всех сплавов СА)"))),
    "Haynes282": dict(name="Haynes 282, печать", rho=8270.0, rho_status=ST_NV, rho_src="make_model.MAT (без изменений)", tier="C",
                      print=0.6, T_role=dict(ngv=dict(T=850.0, kind="металл печатного СА", life_h=None, status=ST_NV,
                                                      src="данных каталога нет: перенос с печатного HX"))),
    "NodIron": dict(name="ВЧШГ ферритный (EN-GJS-400-18 / QT400-18), литьё в песок", rho=7100.0, rho_status=ST_NV,
                    rho_src="EN 1563 прил. 7,1 г/см³ (не открыт)", tier="A", cast=1.0,
                    T_role=dict(case=dict(T=343.0, kind="металл корпуса под давлением", life_h=None, status=ST_EST, src="каталог"),
                                diffuser=dict(T=510.0, kind="газ в выхлопном диффузоре (без давления)", life_h=None, status=ST_NV,
                                              src="серийный выхлопной диффузор из ВЧШГ (источник не цитируется: пометка конфиденциальности "
                                                  "не проверена)"))),
    "GJL250": dict(name="серый чугун EN-GJL-250 / HT250", rho=7200.0, rho_status=ST_NV, rho_src="EN 1561 по памяти", tier="B", cast=1.0,
                   T_role=dict(case=dict(T=230.0, kind="металл, только без давления газа", life_h=None, status=ST_EST, src="каталог"))),
    "WCB": dict(name="WCB, литая углеродистая сталь", rho=7850.0, rho_status=ST_NV, rho_src="справочное", tier="A", cast=1.0,
                T_role=dict(case=dict(T=425.0, kind="металл корпуса", life_h=None, status=ST_EST, src="каталог"))),
    "WC6": dict(name="WC6 1,25Cr-0,5Mo, литая теплоустойчивая", rho=7850.0, rho_status=ST_NV, rho_src="справочное", tier="A", cast=1.0,
                T_role=dict(case=dict(T=550.0, kind="металл корпуса", life_h=None, status=ST_EST, src="каталог"))),
    "SS410": dict(name="410 деформируемая, корпус камеры (литой CA15 - уровень C каталога: прецедента нет; модель массы - mass_model "
                       "V21_FIXES['comb_cast_wc6'])", rho=7740.0, rho_status=ST_NV, rho_src="mass_model RHO['SS410'] (7,74-7,80 по памяти)",
                  tier="B", tier_note="уровень по непроверенному прецеденту",
                  T_role=dict(case=dict(T=460.0, T_hi=500.0, kind="металл; охрупчивание 475 °C; 500 - верх прецедента (не проверено)",
                                        life_h=None, status=ST_EST, src="каталог (основание уровня не цитируется)"))),
    "SiMo": dict(name="SiMo ВЧШГ (EN-GJS-SiMo / QTRSi4Mo)", rho=7000.0, rho_status=ST_NV, rho_src="6900-7100 по памяти", tier="B", cast=1.0,
                 T_role=dict(case=dict(T=550.0, kind="металл под нагрузкой (без нагрузки 650 / 700-750 - не проверено)", life_h=None,
                                       status=ST_EST, src="каталог"))),
    "NiResistD5S": dict(name="Ni-resist D-5S", rho=7450.0, rho_status=ST_NV, rho_src="по памяти", tier="B", cast=1.0,
                        T_role=dict(case=dict(T=700.0, kind="металл", life_h=None, status=ST_EST, src="каталог"))),
    "S355": dict(name="S355 / Q355, сварной лист", rho=7850.0, rho_status=ST_NV, rho_src="EN 1993-1-1", tier="A", sheet=1.0,
                 T_role=dict(case=dict(T=350.0, kind="металл (рама, газоходы)", life_h=None, status=ST_EST, src="каталог"))),
    "SS347": dict(name="321 / 347, лист", rho=7960.0, rho_status=ST_NV, rho_src="mass_model RHO['SS347']", tier="A", sheet=1.0,
                  T_role=dict(case=dict(T=650.0, kind="металл газоходов, экранов", life_h=None, status=ST_EST, src="каталог"))),
}
# ревью 04.12.2026 (V21_MAT['ngv_basis']): общий базис предела металла неохлаждаемого СА - у T_role[ngv] каталога у сплавов разные
# ресурс (25 / 50 тыс. ч), напряжение (50, 90, 150 МПа) и запас (с запасом 1,5 и без) - сплавы сравнивались несопоставимо.
# Базис: LMP = T_K·(C + lg t), C = 20; ресурс 25 000 ч; разрушение 135 МПа = 1,5 x 90 МПа расчётного напряжения лопатки СА (оценка);
# lg σ интерполируется по LMP между точками, за крайними - по двум крайним (экстраполяция - пометка note). Точки (T °C, σ МПа) при
# ресурсе life_h - выдержки поиска сессии каталога (первоисточники не открыты); итог - оценка (ngv_basis_T)
NGV_BASIS = dict(C=20.0, life_h=25000.0, sigma_MPa=135.0, status=ST_EST,
                 basis="LMP C = 20; 25 000 ч; разрушение 135 МПа = 1,5 x 90 МПа (оценка); интерполяция lg σ по LMP")
NGV_RUPTURE = {
    "K418": dict(pts=[(815.6, 303.4), (982.2, 89.6)], life_h=1000.0, status=ST_EXC,
                 src="IN-713C: 1500 °F / 44 ksi и 1800 °F / 13 ksi за 1000 ч", note="точки IN-713C - западного аналога K418"),
    "K438": dict(pts=[(870.0, 235.0), (980.0, 90.0)], life_h=1000.0, status=ST_EXC, src="IN-738: 1000 ч",
                 note="чтение таблицы - толкование"),
    "IN939": dict(pts=[(870.0, 195.0), (980.0, 60.0)], life_h=1000.0, status=ST_EXC, src="IN-939: 1000 ч"),
    "FSX414": dict(pts=[(933.0, 50.0), (980.0, 34.0)], life_h=1000.0, status=ST_EXC, src="FSX-414: 1000 ч",
                   note="135 МПа - экстраполяция за точки (ниже 933 °C)"),
    "X40": dict(pts=[(815.0, 138.0), (870.0, 103.0), (980.0, 55.0)], life_h=1000.0, status=ST_EXC, src="X-40: 1000 ч"),
    "MARM509": dict(pts=[(815.0, 228.0), (870.0, 138.0), (980.0, 90.0)], life_h=1000.0, status=ST_EXC, src="MAR-M509: 1000 ч"),
    "K417G": dict(pts=[(848.0, 150.0), (884.0, 100.0), (893.0, 90.0)], life_h=50000.0, status=ST_EXC,
                  src="по аналогу IN-100: 50 000 ч", note="аналог по составу, данных K417G нет"),
    "ZhS6U": dict(pts=[(871.0, 150.0), (891.0, 125.0), (837.5, 200.0)], life_h=50000.0, status=ST_EXC,
                  src="по классу MAR-M247: 50 000 ч", note="класс сплава, данных ЖС6У нет"),
}
# сплавы соплового аппарата по способу (ген nmat process_space; MAT_HOT воронки - прежний список, при V21_MAT['ngv_alloy'] = False)
MAT_NGV_V21 = {"литьё": ["K438", "K418", "IN939", "FSX414", "X40", "MARM509", "K417G", "ZhS6U"]}

# TRL v2.1: новые ключи (действуют, только когда их добавляет правило v2.1) и изменённые (TRL_V21_OVERRIDE - при V21_MAT['trl'])
TRL.update({
    "литьё_колесо_компрессора_Ti": dict(trl=4, basis="литое колесо компрессора Ti-6Al-4V (ZTC4 + ГИП) класса KV: серийных колёс KV-размера "
                                                     "нет (AMS 4985 есть); TRL 6 только при D <= 0,15 м и T2 <= 230 °C", status=ST_EXC),
    "литьё_колесо_компрессора_Ti_малое": dict(trl=6, basis="литое колесо Ti-6Al-4V D <= 0,15 м при T2 <= 230 °C", status=ST_EXC),
    "литьё_колесо_компрессора_Al": dict(trl=6, basis="литое Al колесо (гипсовые формы) D > 0,15 м: серийны только колёса ТК <= 0,15 м",
                                        status=ST_EXC),
    "литое_колесо_турбины_D>0,40": dict(trl=6, basis="литое радиальное колесо D 0,40-0,50 м: серийное - до 0,40 м, 44 кг (PBS)", status=ST_EXC),
    "мелкое_зерно_колесо_турбины": dict(trl=6, basis="мелкозернистое литое колесо (MAR-M247, K418B) D > 0,3 м: TRL 9 только при D <= 0,3 м "
                                                     "вместе с ГИП", status=ST_EXC),
    "литой_блиск_осевой": dict(trl=6, basis="цельнолитое осевое колесо D <= 0,30 м (Model 250: ресурс 1775 ч)", status=ST_EXC),
    "литой_блиск_осевой_D>0,30": dict(trl=5, basis="цельнолитое осевое колесо D 0,30-0,50 м", status=ST_EXC),
    "сопловой_аппарат_кольцо": dict(trl=8, basis="цельное литое кольцо СА малых ГТУ; литые сегменты - 9", status=ST_EXC),
    "литая_жаровая_труба": dict(trl=6, basis="серийной литой жаровой трубы ГТУ в открытых источниках не найдено; тонкая стенка большой "
                                             "площади плохо проливается; IN738LC практически не ремонтируется сваркой - TRL <= 6 (каталог: исключено, оценка исследователя без "
                                             "скептика)", status=ST_NV),
    "B_Al2618_колесо_компрессора": dict(trl=8, basis="кованое колесо Al 2618: TRL 9 в крупных ТК (ABB TPL, MAN), в ГТУ не подтверждено - "
                                                     "позиция B: TRL класса - 1 (соглашение модели)", status=ST_EST),
    "B_Ti6242_колесо_компрессора": dict(trl=8, basis="кованое колесо Ti6242: TRL 9 только в авиации - позиция B: TRL класса - 1", status=ST_EST),
    "B_PH_колесо_компрессора": dict(trl=8, basis="кованое колесо 17-4PH: TRL 9 у газовых компрессоров Solar (открыт), в ГТУ не подтверждено - "
                                               "позиция B: TRL класса - 1", status=ST_EST),
    "СА_K418": dict(trl=8, basis="литой СА K418 (≈ IN713C): СА малых ГТУ", status=ST_EXC),
    "СА_K417G": dict(trl=6, basis="литой СА K417G: промышленный 6-7 (взято 6), авиация КНР - 9", status=ST_EXC),
    "B_СА_MARM509": dict(trl=8, basis="литой СА MAR-M509: для <= 20 МВт - по одной выдержке - позиция B: TRL класса - 1", status=ST_EST),
    "B_СА_ZhS6U": dict(trl=8, basis="литой СА ЖС6У: ГТД РФ - позиция B: TRL класса - 1", status=ST_EST),
})
TRL_V21_OVERRIDE = {
    "литьё_ротор_монолит": dict(trl=4, basis="литой монолитный ротор компрессор + турбина (IN713 / MAR-M247) не испытан (каталог, скептик "
                                             "compimp-ni-cast-monorotor)", status=ST_EST),
}
NGV_TRL_KEY = {"K418": "СА_K418", "K417G": "СА_K417G", "MARM509": "B_СА_MARM509", "ZhS6U": "B_СА_ZhS6U"}


def v21(key):
    """включена ли правка v2.1 (V21_MAT)"""
    return bool(V21_MAT.get(key))


def v21_key():
    """включённые правки v2.1 - в ключах кэшей воронки (замыкание, «нет замыкающей»): итог при другом наборе переключателей
    не берётся из кэша. Все выключены - пустой кортеж"""
    return tuple(sorted(k for k, v in V21_MAT.items() if v))


def rho(mat, default=None):
    """плотность сплава, кг/м³ - одна точка правды трека: MAT (v2) или каталог MAT_V21 (V21_MAT['rho'] - и для ключей MAT)"""
    if mat in MAT and not (V21_MAT["rho"] and mat in MAT_V21):
        return MAT[mat]["rho"]
    if mat in MAT_V21:
        return MAT_V21[mat]["rho"]
    return default


def t_role(mat, role):
    """предел сплава в роли (dict каталога) или None"""
    return (MAT_V21.get(mat, {}).get("T_role") or {}).get(role)


def trl_rec(key):
    """запись TRL с учётом правок v2.1 (V21_MAT['trl'])"""
    if V21_MAT["trl"] and key in TRL_V21_OVERRIDE:
        return TRL_V21_OVERRIDE[key]
    return TRL[key]


def ngv_basis_T(mat, life_factor=1.0):
    """металл неохлаждаемого СА сплава mat на общем базисе NGV_BASIS, °C (оценка; LMP по точкам NGV_RUPTURE) или None.
    life_factor - срок NGV_BASIS['life_h'] × множитель (перебор процесса v2.3: кривая «минимальная ×2» - 2; по умолчанию 1 - как было)"""
    d = NGV_RUPTURE.get(mat)
    if not d:
        return None
    C, tb, S = NGV_BASIS["C"], NGV_BASIS["life_h"] * life_factor, NGV_BASIS["sigma_MPa"]
    L = sorted((((T + 273.15) * (C + math.log10(d["life_h"]))), math.log(sg)) for T, sg in d["pts"])
    L.sort(key=lambda x: x[1])
    y = math.log(S)
    pair = next(((a, b) for a, b in zip(L, L[1:]) if a[1] <= y <= b[1]), None) or ((L[0], L[1]) if y < L[0][1] else (L[-2], L[-1]))
    (l1, y1), (l2, y2) = pair
    lmp = l1 + (l2 - l1) * (y - y1) / (y2 - y1)
    return round(lmp / (C + math.log10(tb)) - 273.15, 1)


def ngv_limit(mat_hot, life_factor=1.0):
    """газ перед неохлаждаемым сопловым аппаратом, °C, и основание: v2 - класс U (1000 °C); v2.1 - металл СА сплава mat_hot на 25 000 ч
    (без неравномерности поля на выходе камеры - pattern factor камеры не учитывается); ревью 04.12.2026 (ngv_basis) - один базис
    для всех сплавов (NGV_BASIS). life_factor - множитель срока базиса (перебор процесса v2.3, кривая «минимальная ×2»: 25 000 ч по
    минимальной = 50 000 ч по типовой; по умолчанию 1 - как было; базис v2.1 T_role без ngv_basis им не пересчитывается)"""
    if V21_MAT["ngv_alloy"] and V21_MAT["ngv_basis"] and mat_hot in NGV_RUPTURE:
        T, d = ngv_basis_T(mat_hot, life_factor), NGV_RUPTURE[mat_hot]
        lf = "" if life_factor == 1.0 else f" = {NGV_BASIS['life_h']:.0f} ч по минимальной кривой (типовая, срок ×{life_factor:g})"
        return T, (f"неохлаждаемый СА {mat_hot}: металл {T:.0f} °C (оценка: LMP C = 20, {NGV_BASIS['life_h'] * life_factor:.0f} ч{lf}, разрушение "
                   f"{NGV_BASIS['sigma_MPa']:.0f} МПа; точки - {d['status']}: {d['src']}{'; ' + d['note'] if d.get('note') else ''}); "
                   "без pattern factor камеры")
    if V21_MAT["ngv_alloy"]:
        r = t_role(mat_hot, "ngv")
        if r:
            return r["T"], (f"неохлаждаемый СА {mat_hot}: металл {r['T']:.0f} °C ({r['kind']}, {r['status']}: {r['src']}); "
                            "без pattern factor камеры")
    return NGV_T41["U"][0], NGV_T41["U"][1]


def cast_lim(kind):
    """предел литья для вида детали с учётом правок v2.1 (d_radial, d_axcast)"""
    lim = CAST.get(kind) or CAST["static"]
    if kind == "turb_radial" and V21_MAT["d_radial"]:
        return CAST_V21["turb_radial"]
    if kind == "turb_axial_blisk" and V21_MAT["d_axcast"]:
        return CAST_V21["turb_axial_blisk"]
    return lim


def forge_lim(kind):
    lim = FORGE.get(kind) or FORGE["static"]
    if kind == "disc" and V21_MAT["forge_disc"]:
        return FORGE_V21["disc"]
    return lim


def u_limit_comp_T(mat, method, T2_C):
    """предел окружной скорости колеса компрессора при температуре T2, м/с (v2.1: Ti64 - снижение с T2, V21_MAT['u_ti_t2'])"""
    U, b = u_limit_comp(mat, method)
    if V21_MAT["u_ti_t2"] and mat == "Ti64" and T2_C is not None:
        pts = MAT_V21["Ti64"]["U_T"]
        k = U / pts[0][1]                         # способ: доля предела поковки при 250 °C
        Ut = k * float(_interp(T2_C, [p[0] for p in pts], [p[1] for p in pts]))
        if Ut < U - 1e-9:
            return Ut, f"{b}; при T2 {T2_C:.0f} °C - {MAT_V21['Ti64']['U_T_basis']}"
    return U, b


def _interp(x, xs, ys):
    if x <= xs[0]:
        return ys[0]
    for (x0, y0), (x1, y1) in zip(zip(xs, ys), zip(xs[1:], ys[1:])):
        if x <= x1:
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    return ys[-1]


def comp_mat_rules(mat, method, T2_C, stage_type):
    """температура металла колеса или лопаток компрессора (v2.1, V21_MAT['t_cw']): список (код, жёсткое, ok, T, предел, текст).
    Ti64: колесо T2 <= 300 °C - прецедент; 300-400 - флаг creep_check (нужен расчёт ползучести); > 400 - запрет; лопатки осевого 350.
    Ti6242 450, PH 315; Al - литой 150 (поковка и печать - прежнее правило T_al 200)"""
    if not V21_MAT["t_cw"]:
        return []
    out = []
    if mat == "Ti64":
        if stage_type == "О":
            r = t_role("Ti64", "comp_axial")
            out.append(("T_cw", True, T2_C <= r["T"], r["T"], f"Ti64, лопатки осевой ступени: металл <= {r['T']:.0f} °C "
                                                              f"({r['status']}: {r['src']})"))
        else:
            r = t_role("Ti64", "comp_wheel")
            out.append(("T_cw", True, T2_C <= r["T_flag_max"], r["T_flag_max"],
                        f"Ti64, колесо: выше {r['T_flag_max']:.0f} °C - запрет (каталог; прецедент - до {r['T']:.0f} °C, {r['status']})"))
            out.append(("creep_cw", False, T2_C <= r["T"], r["T"],
                        f"Ti64, колесо: T2 {r['T']:.0f}-{r['T_flag_max']:.0f} °C - нужен расчёт ползучести (creep_check; данных "
                        "длительной прочности Ti-6Al-4V при 300-400 °C на 25 000 ч нет)"))
    elif mat in ("Ti6242", "PH"):
        r = t_role(mat, "comp_wheel")
        out.append(("T_cw", True, T2_C <= r["T"], r["T"], f"{mat}, колесо: металл <= {r['T']:.0f} °C ({r['status']}: {r['src']})"))
    elif mat == "Al" and method == "литьё":
        r = t_role("AlCast", "comp_wheel")
        out.append(("T_cw", True, T2_C <= r["T"], r["T"], f"литой Al (ZL114A / C355): T2 <= {r['T']:.0f} °C ({r['status']})"))
    return out


CAST_V21 = {
    "turb_radial": dict(ok=0.40, max=0.50, basis="литое радиальное колесо: серийное - до 0,40 м, 44 кг (PBS, по выдержке поиска); 0,40-0,50 м - "
                                                 "TRL 6 (ключ литое_колесо_турбины_D>0,40); D_rad_ok > 0,40 м как серийный - опровергнут (каталог)"),
    "turb_axial_blisk": dict(ok=0.30, max=0.50, basis="цельнолитое осевое колесо: до 0,30 м - TRL 6, 0,30-0,50 м - TRL 5 (Model 250: ресурс "
                                                      "1775 ч, по выдержке поиска; каталог)"),
}
FORGE_V21 = {"disc": dict(max=0.9, basis="диск из поковки Ni / Ti до 0,9 м (оценка, proc-closed-die-forging)")}
LINER_MAT_V21 = "HastX"     # жаровая труба «обработка» (вальцовка и сварка листа) - Hastelloy X (лист)


def techs_v21(c, g):
    """ключи TRL v2.1 по концепции воронки и геометрии derive (размеры колёс): литые колёса компрессора, литое радиальное колесо
    > 0,40 м, мелкое зерно, литые осевые блиски, кольцо СА, литая жаровая труба, позиции B (TRL класса - 1), сплав СА"""
    T = set()
    st, tg = g.get("stages") or [], g.get("tg") or {}
    jt = c["rotor_join"]
    if V21_MAT["trl"] and jt == "сборный" and c["m_cw"] == "литьё":
        for s in st:
            if s["mat"] == "Ti64":
                T.add("литьё_колесо_компрессора_Ti_малое" if (s["D"] <= MAT_V21["Ti64"]["cast_D_ok"] and s.get("T2", 999.0) <= 230.0)
                      else "литьё_колесо_компрессора_Ti")
            elif s["mat"] == "Al" and s["D"] > MAT_V21["AlCast"]["cast_D_ok"]:
                T.add("литьё_колесо_компрессора_Al")
    if V21_MAT["trl_tier_b"] and jt in ("сборный", "сварка") and c["m_cw"] == "поковка":
        for s in st:
            key = {"Al": "B_Al2618_колесо_компрессора", "Ti6242": "B_Ti6242_колесо_компрессора", "PH": "B_PH_колесо_компрессора"}.get(s["mat"])
            if key:
                T.add(key)
    if c["m_tw"] == "литьё" and tg:
        D = tg.get("Dtip", 0.0)
        if c["turb"] == "Р" and jt == "сборный":
            if V21_MAT["d_radial"] and D > CAST_V21["turb_radial"]["ok"]:
                T.add("литое_колесо_турбины_D>0,40")
            if V21_MAT["trl"] and c["mat_tw"] == "CM247LC" and D > 0.30:
                T.add("мелкое_зерно_колесо_турбины")
        elif c["turb"] == "О":
            bl = g.get("blisk") or []
            if any(bl):
                if V21_MAT["d_axcast"]:
                    T.add("литой_блиск_осевой" if D <= CAST_V21["turb_axial_blisk"]["ok"] else "литой_блиск_осевой_D>0,30")
                if V21_MAT["trl"] and c["mat_tw"] == "CM247LC" and D > 0.30:
                    T.add("мелкое_зерно_колесо_турбины")
    if V21_MAT["d_axcast"] and g.get("pt") and any(g.get("pt_blisk") or []) and c["m_tw"] in ("литьё", "керамика"):
        T.add("литой_блиск_осевой" if g["pt"]["Dtip"] <= CAST_V21["turb_axial_blisk"]["ok"] else "литой_блиск_осевой_D>0,30")
    if V21_MAT["trl_ngv_ring"] and c["m_hot"] == "литьё" and any(g.get("ngv_ring") or []):
        T.add("сопловой_аппарат_кольцо")
    if V21_MAT["trl_cast_liner"] and c["m_comb"] == "литьё" and c["comb"] not in ("RDC",):
        T.add("литая_жаровая_труба")
    if V21_MAT["ngv_alloy"] and c["m_hot"] == "литьё" and c["mat_hot"] in NGV_TRL_KEY:
        T.add(NGV_TRL_KEY[c["mat_hot"]])
    return sorted(T)


def model_hash():
    """отпечаток таблиц материалов и пределов (MAT, MAT_V21, TRL, CAST, FORGE, NGV_T41 и переключатели V21_MAT): входит в отпечаток
    пространства перебора процесса - расширение списков сплавов или пределов не должно сливаться со старыми архивами молча"""
    import hashlib
    import json as _json
    d = dict(mat=MAT, mat_v21=MAT_V21, trl=TRL, trl_v21=TRL_V21_OVERRIDE, cast=CAST, cast_v21=CAST_V21, forge=FORGE, forge_v21=FORGE_V21,
             ngv=NGV_T41, ngv_v21=MAT_NGV_V21, sw=V21_MAT)
    if V21_MAT.get("ngv_basis") or V21_MAT.get("ax_blade_k418"):   # таблицы правок ревью - в отпечатке, только когда правка включена
        d.update(ngv_basis=NGV_BASIS, ngv_rupture=NGV_RUPTURE, ax_k418=AX_BLADE_K418_GAS)
    return hashlib.sha256(_json.dumps(d, sort_keys=True, ensure_ascii=False, default=str).encode("utf-8")).hexdigest()[:16]

# --------------------------------------------------------------------------- сроки и стоимость (оценка)
WEEKS = dict(setup_print=1.0, hip=1.0, machining_rot=1.0, cast_tooling=10.0, cast_pour_ndt=4.0, cast_machining=2.0,
             forging=12.0, forge_machining=3.0, fabrication=6.0, ceramic=20.0, hip_unique=6.0, ct_linac=2.0)
COST_U = dict(print_h=1.0, hip=50.0, cast_tooling=300.0, cast_kg=0.5, forge_kg=1.5, forge_fix=100.0, fab_kg=0.3, fab_fix=50.0,
              ceramic_fix=500.0, ceramic_kg=5.0, hip_unique=200.0, ct_linac=100.0)

# --------------------------------------------------------------------------- печатная оболочка: ГИП и контроль (v3, решение владельца
# 15.11.2026, п. 3; разбор живой геометрии - routes/gtu/organic/print_review/print_review_results.json -> hip_ct)
HIP_VESSELS = [0.88, 1.60, 2.05]   # м, диаметр рабочей камеры ГИП: серийная QIH 200 URC; MTC Powder Solutions (Швеция); Metal Technology
#                                    (Япония) - по выдержке поиска (organic/print_review.py: RULES["hip_largest"]); длина камер 2,15-4,2 м
#                                    больше любой оболочки воронки
HIP_MARGIN = 0.05                  # м, зазор детали в камере ГИП (как в print_review.hip_ct)
HIP_SERIAL_D = 0.88                # камеры не больше этой - серийные; крупнее - две в мире (очередь и перевозка: WEEKS["hip_unique"], оценка)
SHELL_RULES = dict(
    hip="оболочка - корпус под давлением и опоры подшипников из печатного металла: ГИП обязателен (усталость LPBF Ti-6Al-4V: после ГИП "
        "+10-20 %, по выдержке поиска - print_review RULES fatigue_ti64_lpbf); камера ГИП - не меньше D + 0,05 м",
    hip_unique="D + 0,05 м больше 0,88 м: только камеры Ø1,6 и Ø2,05 м (две в мире, по выдержке поиска) - +6 недель очереди и перевозки "
               "(оценка), качество способа не выше 0,6 (оценка); больше 2,05 м - ГИП невозможен, качество 0,2 (оценка)",
    ct="КТ стенки по касательной - сотни миллиметров металла (KV-3: 0,46 м, print_review hip_ct): трубкой 450 кВ не просвечивается, "
       "нужен ускоритель 9 МэВ с грубым вокселем; каналы - проливкой, свидетели-купоны в той же печати (print_review, оценка): +2 недели, "
       "качество способа не выше 0,6 (оценка)")


# =========================================================================== пределы, общие для воронки
def u_limit_comp(mat, method):
    """предел окружной скорости колеса компрессора, м/с, и основание (v2.1, V21_MAT['u_comp'] - пределы каталога)"""
    if mat in ("Ti6242", "PH"):                   # новые сплавы v2.1 (ген cwlast process_space) - только каталог
        U, st, b = MAT_V21[mat]["U"]["поковка"]
        return U, f"{st}: {b} (каталог, {mat})"
    if V21_MAT["u_comp"] and mat in ("Ti64", "Al"):
        if mat == "Al" and method == "поковка" and V21_MAT["al_split"]:     # ревью 04.12.2026: Al 2618-T61, условие каталога
            U, st, b = MAT_V21["Al"]["U"]["поковка"]
            return U, f"{st}: Al 2618-T61 - {b} (каталог)"
        if mat == "Al" and method != "литьё":
            return (520.0, "LIM U_al") if method == "поковка" else (468.0, "оценка: 0,9 x 520")
        U, st, b = (MAT_V21["AlCast"] if mat == "Al" else MAT_V21["Ti64"])["U"][method]
        return U, f"{st}: {b} (каталог)"
    if mat == "Ti64":
        return (620.0, "LIM U_ti: фрезерованное титановое колесо") if method == "поковка" else \
               (558.0, "оценка: 0,9 x 620 (литьё + ГИП или печать + ГИП; прочность ниже деформированного - casting-spec)")
    if mat == "Al":
        return (520.0, "LIM U_al") if method == "поковка" else (468.0, "оценка: 0,9 x 520")
    if mat == "Ni":
        return (480.0, "LIM U_mono: колесо компрессора заодно с турбиной из жаропрочного сплава (для печати принято так же - оценка)")
    raise ValueError(mat)


def dT_cap(mat_tw):
    v = (MAT.get(mat_tw) or MAT_V21.get(mat_tw) or {}).get("dT_cap")
    return 0.0 if v is None else v


def u_limit_turb(turb, mat_tw, T41_C, pt=False):
    """предел окружной скорости турбины (радиальная - периферия, осевая - средний диаметр), м/с"""
    if pt:
        return 380.0, "силовая турбина: не выше 380 м/с (gtu_explore.evaluate, gtu_family)"
    if turb == "О":
        return 420.0, "LIM U_ax (средний диаметр)"
    if mat_tw == "Si3N4":
        return 500.0, "оценка: как литое колесо при 900 C, без снижения с температурой (не проверено)"
    U = 500.0 - 0.7 * max(0.0, T41_C - dT_cap(mat_tw) - 900.0)
    return U, "LIM U_rad900 - 0,7 м/с на градус выше 900 C, со сдвигом dT_cap сплава"


NGV_T41 = {"U": (1000.0, "неохлаждаемый сопловой аппарат: класс U gtu_family (T41 <= 1000 C)"),
           "N": (1200.0, "охлаждаемый сопловой аппарат: класс K gtu_family (1200 C)"),
           "K": (1200.0, "класс K gtu_family"),
           "P": (1250.0, "оценка: печатные каналы охлаждения (не проверено)"),
           "C": (1350.0, "оценка: цель CGT302 - 1350 C (по выдержке поиска)")}
COOL_AIR = {"U": (0.0, 0.0), "N": (0.03, 0.0), "K": (0.055, 0.055), "P": (0.025, 0.03), "C": (0.0, 0.0)}
COOL_AIR_BASIS = "U, N, K - gtu_family.COOL; P - оценка (печатные каналы: 2,5 % на сопловой аппарат, 3 % на колесо, если оно " \
                 "напечатано); C - без охлаждения"


def rotor_cooled(cool, m_tw):
    return cool == "K" or (cool == "P" and m_tw == "печать")


AX_BLADE_K418_GAS = 907.0      # ревью 04.12.2026 (ax_blade_k418): газ T41 неохлаждаемой вставной осевой лопатки K418, °C (оценка)


def life_shift_T(T_C, life_factor, life_h=25000.0, C=20.0):
    """температура, при которой срок life_h × life_factor даёт тот же параметр Ларсона - Миллера (C), что срок life_h при T_C, °C
    (перебор процесса v2.3: предел «на 25 000 ч» по минимальной кривой = 50 000 ч по типовой; оценка - одна LMP для сплава)"""
    return round((T_C + 273.15) * (C + math.log10(life_h)) / (C + math.log10(life_h * life_factor)) - 273.15, 1)


def t41_limit(turb, cool, mat_tw, m_tw, mat_hot=None, fea_inlet_ok=False, ngv_life_factor=1.0, wheel_life_factor=1.0):
    """наибольшая температура газа перед рабочим колесом T41, C: меньшее из пределов соплового аппарата и колеса.
    v2.1: mat_hot - сплав неохлаждаемого СА (класс U: предел сплава, V21_MAT['ngv_alloy']); fea_inlet_ok - расчёт CalculiX показал
    σ на входе радиального колеса <= 60-110 МПа (тогда 950 + dT_cap, иначе 900 + dT_cap на 25 000 ч, V21_MAT['t41_radial']);
    ngv_life_factor - множитель срока предела металла неохлаждаемого СА (ngv_limit; перебор процесса v2.3), wheel_life_factor -
    множитель срока предела 900 °C неохлаждаемого радиального литого колеса (life_shift_T, LMP C = 20); по умолчанию 1 - как было"""
    ngv, nb = NGV_T41[cool]
    if cool == "U" and mat_hot is not None and V21_MAT["ngv_alloy"]:
        ngv, nb = ngv_limit(mat_hot, ngv_life_factor)
    if mat_tw == "Si3N4":
        rot, rb = 1350.0, "оценка: керамическое колесо, цель CGT302 1350 C (по выдержке поиска)"
    elif rotor_cooled(cool, m_tw):
        if cool == "K":
            rot, rb = ((1200.0, "класс K gtu_family: охлаждаемая монокристаллическая лопатка") if mat_tw == "SC" else
                       (1100.0 if turb == "О" else 1050.0, "оценка: охлаждаемое равноосное литое колесо"))
        else:
            rot, rb = (1150.0 if turb == "О" else 1100.0), "оценка: печатное колесо с каналами охлаждения"
            rot += min(0.0, dT_cap(mat_tw))
    else:
        if turb == "О" and mat_tw == "SC":
            rot, rb = 1050.0, "LIM T_ax_max: неохлаждаемая монокристаллическая лопатка"
        elif turb == "О" and mat_tw == "CM247LC" and V21_MAT["ax_blade"]:
            r = t_role("CM247LC", "blade")
            rot, rb = r["gas"], f"неохлаждаемая вставная лопатка MAR-M247: {r['gas']:.0f} °C ({r['status']}: {r['src']})"
        elif turb == "О" and mat_tw != "CM247LC" and V21_MAT["ax_blade_k418"]:
            rot, rb = AX_BLADE_K418_GAS + dT_cap(mat_tw), (
                f"неохлаждаемая вставная осевая лопатка {mat_tw}: T41 {AX_BLADE_K418_GAS:.0f} °C для K418 (металл 805 °C при 50 000 ч, "
                "150 МПа в корне, запас 1,25 - оценка LMP C = 20; + 102 K газ - металл 1-й ступени frame3) со сдвигом dT_cap сплава")
        elif turb == "Р" and V21_MAT["t41_radial"] and not fea_inlet_ok:
            rot, rb = 900.0 + dT_cap(mat_tw), ("неохлаждаемое радиальное литое колесо: T41 900 °C для K418 на 25 000 ч со сдвигом dT_cap "
                                               "сплава (оценка каталога); 950 - только при расчёте CalculiX σ на входе <= 60-110 МПа")
            if wheel_life_factor != 1.0:
                t0 = life_shift_T(900.0, wheel_life_factor, NGV_BASIS["life_h"], NGV_BASIS["C"])
                rot = t0 + dT_cap(mat_tw)
                rb += (f"; 25 000 ч по минимальной кривой (типовая, срок ×{wheel_life_factor:g}): 900 -> {t0:.1f} °C по LMP C = "
                       f"{NGV_BASIS['C']:.0f} (оценка)")
        else:
            rot, rb = 950.0 + dT_cap(mat_tw), "LIM T_rad_max 950 C для литого K418 со сдвигом dT_cap сплава"
    return (ngv, nb) if ngv <= rot else (rot, rb)


# =========================================================================== посадка детали в способ изготовления
def _fits_box(D, L, box_mm, k=1.0):
    x, y = sorted(box_mm[:2]); z = box_mm[2]
    x, y, z = x * k / 1000.0, y * k / 1000.0, z * k / 1000.0
    return (D <= x and L <= z) or (L <= y and D <= x and D <= z)


def _fits_round(D, L, d_mm, z_mm):
    d, z = d_mm / 1000.0, z_mm / 1000.0
    return (D <= d and L <= z) or (math.hypot(D, L) <= d and D <= z)


def printers_for(D, L, rotating):
    """принтеры, в камеру которых деталь (тело вращения D x L, м) входит целиком; по возрастанию объёма камеры"""
    out = []
    for p in PRINTERS:
        if p["proc"] == "BJ" and rotating and not BJ_ROTATING:
            continue
        if "round_d" in p:
            ok = _fits_round(D, L, p["round_d"], p["z"]); vol = math.pi / 4 * p["round_d"] ** 2 * p["z"]
        else:
            ok = _fits_box(D, L, p["box"], BJ_SHRINK if p["proc"] == "BJ" else 1.0); vol = p["box"][0] * p["box"][1] * p["box"][2]
        if ok:
            out.append((vol, p))
    return [p for _, p in sorted(out, key=lambda t: t[0])]


def largest_print_dim():
    return max(max(p.get("box", (0, 0, 0))[:2] + (p.get("round_d", 0),)) for p in PRINTERS if p["proc"] == "LPBF") / 1000.0


def assess_part(part):
    """part: dict(name, kind, method, material, D, L, mass_kg, rotating, n).
    Возврат: fit (входит без деления), pieces (на сколько частей делится, если не входит), route, limit, basis,
    proc_q (качество способа 0..1), weeks, cost_u."""
    m, kind, mat = part["method"], part["kind"], part["material"]
    D, L, rot = part["D"], part["L"], part.get("rotating", False)
    mass = max(part.get("mass_kg", 0.0), 0.0)
    rho_ = rho(mat, MAT["steel"]["rho"])
    vol_cm3 = mass / rho_ * 1e6
    res = dict(name=part["name"], method=m, material=mat, D=round(D, 3), L=round(L, 3), fit=True, pieces=1, route=None,
               limit=None, basis=None, proc_q=1.0, weeks=0.0, cost_u=0.0, hip=False)
    if m == "печать":
        ps = printers_for(D, L, rot)
        q = MAT.get(mat, {}).get("print")
        res["proc_q"] = 0.6 if q is None else q
        if ps:
            p = ps[0]; res.update(route=p["name"], basis=f"камера {p.get('box') or ('Ø%d x %d' % (p['round_d'], p['z']))} мм ({p['status']})")
            rate = p["rate"]
        elif not rot and max(D, L) <= DED["max_m"]:
            res.update(route="DED", basis=DED["note"]); rate = DED["rate"]; res["proc_q"] = min(res["proc_q"], 0.6)
        else:
            big = largest_print_dim()
            res.update(fit=False, pieces=max(2, math.ceil(max(D, L) / big)), route="не входит ни в одну камеру",
                       limit=big, basis="наибольшая камера LPBF (таблица PRINTERS)")
            rate = 900.0
        hours = vol_cm3 / rate + 24.0
        res["hip"] = rot or mat in ("IN718", "Haynes282", "CM247LC", "K418", "Ni")
        res["weeks"] = WEEKS["setup_print"] + hours / 168.0 + (WEEKS["hip"] if res["hip"] else 0.0) + (WEEKS["machining_rot"] if rot else 0.0)
        res["cost_u"] = hours * COST_U["print_h"] + (COST_U["hip"] if res["hip"] else 0.0)
        if res["hip"] and res["fit"] and not part.get("shell"):
            # камера ГИП для любой печатной детали с ГИП (вращающиеся, никелевые - в т. ч. цельная горячая часть Haynes 282 у оболочки):
            # прежде камера проверялась только у холодной оболочки (поправка скептика оценки 15.11.2026; правило - SHELL_RULES["hip_unique"])
            hr = hip_route(D)
            res["hip_vessel"] = hr["vessel"]
            res["proc_q"] = min(res["proc_q"], hr["proc_q"])
            res["weeks"] += hr["weeks"]; res["cost_u"] += hr["cost_u"]
            if hr["vessel"] is None:
                res["hip"] = False
                res["control"] = f"ГИП нужен, но камеры нет: D + {HIP_MARGIN:g} м больше {max(HIP_VESSELS):g} м"
            elif hr["vessel"] > HIP_SERIAL_D:
                res["control"] = f"ГИП в камере Ø{hr['vessel']:g} м (две в мире)"
        if part.get("shell"):                     # печатная оболочка: ГИП обязателен, контроль - ускоритель и купоны (SHELL_RULES)
            sh = shell_process(D)
            if sh["hip"] and not res["hip"]:
                res["weeks"] += WEEKS["hip"]; res["cost_u"] += COST_U["hip"]
            res.update(hip=sh["hip"], hip_vessel=sh["vessel"], control=sh["control"])
            res["proc_q"] = min(res["proc_q"], sh["proc_q"])
            res["weeks"] += sh["weeks"]
            res["cost_u"] += sh["cost_u"]
    elif m == "литьё":
        lim = cast_lim(kind)
        res.update(limit=lim["max"], basis=lim["basis"], route="литьё по выплавляемым моделям")
        q = (MAT.get(mat) or MAT_V21.get(mat) or {}).get("cast")
        res["proc_q"] = 0.8 if q is None else q
        if D > lim["max"]:
            res.update(fit=False, pieces=max(2, math.ceil(D / lim["max"])))
        elif D > lim["ok"]:
            res["proc_q"] = min(res["proc_q"], 0.6)
        res["hip"] = mat in ("Ti64",) or (rot and mat in ("K418", "CM247LC", "Ni"))
        res["weeks"] = WEEKS["cast_tooling"] + WEEKS["cast_pour_ndt"] + (WEEKS["hip"] if res["hip"] else 0.0) + WEEKS["cast_machining"]
        res["cost_u"] = COST_U["cast_tooling"] + mass * COST_U["cast_kg"] + (COST_U["hip"] if res["hip"] else 0.0)
    elif m in ("поковка", "обработка"):
        lim = forge_lim(kind)
        res.update(limit=lim["max"], basis=lim["basis"], route="поковка или прокат с обработкой")
        if D > lim["max"]:
            res.update(fit=False, pieces=max(2, math.ceil(D / lim["max"])))
        if m == "поковка":
            res["weeks"] = WEEKS["forging"] + WEEKS["forge_machining"]
            res["cost_u"] = COST_U["forge_fix"] + mass * COST_U["forge_kg"]
        else:
            res["weeks"] = WEEKS["fabrication"]
            res["cost_u"] = COST_U["fab_fix"] + mass * COST_U["fab_kg"]
    elif m == "керамика":
        lim = CERAMIC.get(kind) or CERAMIC["static_hot"]
        res.update(limit=lim["max"], basis=lim["basis"], route="керамика: спекание и обработка")
        res["proc_q"] = MAT.get(mat, {}).get("ceramic", 0.5)
        if D > lim["max"]:
            res.update(fit=False, pieces=max(2, math.ceil(D / lim["max"])))
        res["weeks"] = WEEKS["ceramic"]
        res["cost_u"] = COST_U["ceramic_fix"] + mass * COST_U["ceramic_kg"]
    else:
        raise ValueError(m)
    res["weeks"] = round(res["weeks"], 2); res["cost_u"] = round(res["cost_u"], 1)
    return res


def hip_route(D):
    """камера ГИП для печатной детали диаметром D, м (ось детали - вдоль камеры: длины камер 2,15-4,2 м больше любой детали воронки).
    Возврат: vessel (диаметр камеры или None - ГИП невозможен), weeks и cost_u сверх обычного ГИП (очередь и перевозка к одной из двух
    крупных камер), proc_q - верхняя граница качества способа: 1,0 серийная камера, 0,6 - Ø1,6 / Ø2,05 м, 0,2 - камеры нет
    (SHELL_RULES["hip_unique"], оценка)"""
    need = D + HIP_MARGIN
    fit = [v for v in HIP_VESSELS if v >= need]
    if not fit:
        return dict(vessel=None, weeks=0.0, cost_u=0.0, proc_q=0.2)
    v = min(fit)
    if v > HIP_SERIAL_D:
        return dict(vessel=v, weeks=WEEKS["hip_unique"], cost_u=COST_U["hip_unique"], proc_q=0.6)
    return dict(vessel=v, weeks=0.0, cost_u=0.0, proc_q=1.0)


def shell_process(D):
    """печатная оболочка диаметром D, м: ГИП (камера по HIP_VESSELS) и контроль (КТ ускорителем, проливка, купоны) - SHELL_RULES.
    Возврат: hip (возможен), vessel (диаметр камеры или None), proc_q (верхняя граница качества способа), weeks и cost_u сверх печати"""
    hr = hip_route(D)
    weeks, cost, q = WEEKS["ct_linac"] + hr["weeks"], COST_U["ct_linac"] + hr["cost_u"], min(0.6, hr["proc_q"])
    v = hr["vessel"]
    if v is None:
        return dict(hip=False, vessel=None, proc_q=q, weeks=weeks, cost_u=cost,
                    control="ГИП невозможен (нет камеры) + КТ ускорителем 9 МэВ, проливка каналов, купоны")
    return dict(hip=True, vessel=v, proc_q=q, weeks=weeks, cost_u=cost,
                control=f"ГИП в камере Ø{v:g} м" + (" (две в мире)" if v > HIP_SERIAL_D else "") +
                        " + КТ ускорителем 9 МэВ, проливка каналов, купоны")


# =========================================================================== балл
W = dict(fit=0.30, proc=0.25, trl=0.30, time=0.15)


def score(mk):
    """mk: dict(parts=[part, ...], techs=[ключи TRL]). Возврат: dict(score, s_fit, s_proc, s_trl, s_time, trl_min,
    trl_by, weeks, cost_u, parts=[оценка по деталям])"""
    rows = [dict(assess_part(p), n=p.get("n", 1)) for p in mk["parts"]]
    n_all = sum(r["n"] for r in rows) or 1
    s_fit = sum(r["n"] for r in rows if r["fit"]) / n_all
    s_proc = min((r["proc_q"] for r in rows), default=1.0)
    techs = sorted(set(mk.get("techs") or ["традиция"]))
    trl_by = {t: trl_rec(t)["trl"] for t in techs}
    trl_min = min(trl_by.values())
    s_trl = (trl_min - 1) / 8.0
    weeks = max((r["weeks"] for r in rows), default=0.0)
    s_time = 26.0 / (26.0 + weeks)
    S = 10.0 * (W["fit"] * s_fit + W["proc"] * s_proc + W["trl"] * s_trl + W["time"] * s_time)
    return dict(score=round(S, 3), s_fit=round(s_fit, 3), s_proc=round(s_proc, 3), s_trl=round(s_trl, 3), s_time=round(s_time, 3),
                trl_min=trl_min, trl_by=trl_by, weeks=round(weeks, 1), cost_u=round(sum(r["cost_u"] * r["n"] for r in rows), 1),
                parts=rows)


def facts():
    """таблицы фактов для results-JSON"""
    return dict(printers=PRINTERS, bj_shrink=BJ_SHRINK, ded=DED, cast=CAST, forge=FORGE, ceramic=CERAMIC,
                materials=MAT, trl=TRL, ngv_t41=NGV_T41,
                v21=dict(switches=V21_MAT, materials=MAT_V21, trl_override=TRL_V21_OVERRIDE, cast=CAST_V21, forge=FORGE_V21,
                         ngv=MAT_NGV_V21, catalog=CATALOG, model_hash=model_hash()), cool_air=COOL_AIR, cool_air_basis=COOL_AIR_BASIS,
                weeks=WEEKS, cost_u=COST_U, weights=W,
                shell=dict(hip_vessels_m=HIP_VESSELS, hip_margin_m=HIP_MARGIN, hip_serial_d_m=HIP_SERIAL_D, rules=SHELL_RULES))
