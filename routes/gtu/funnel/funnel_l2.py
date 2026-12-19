"""Уровень 2 воронки двигателя-заменителя: геометрия колёс, грубый CFD ступеней (SU2), осесимметричная прочность всех колёс и
дисков (CalculiX) для 50 разных уровня 1. Отбор на уровень 3 - 5-10 лучших прошедших.

  python3 funnel_l2.py probe          # короткая локальная проба -> l2_cases_probe_KV-3.json, funnel_l2_probe_results.json
  python3 funnel_l2.py probe --input aws/l1_v3/funnel_l1_top50_KV-3_m3900.json --ranks 1,48 --mesh \
      --cases-out l2_cases_probe_v3_KV-3.json --out funnel_l2_probe_v3_results.json      # проба по другому отбору уровня 1
  python3 funnel_l2.py prepare --input funnel_l1_top50.json [--top 50] [--ranks 1,7] [--date 2026-12-03] --out l2_cases.json
  python3 funnel_l2.py prepare --input <отбор L1> --passed <funnel_l2_results.json> --out l2_cases_su2.json   # SU2 - по прошедшим
  python3 funnel_l2.py run --cases l2_cases.json --what geom,fea --shards 10 --shard 0,5 --workers "$NPROC" --out "$GTU_OUT"
  python3 funnel_l2.py run --cases l2_cases.json --what su2 --level coarse --shards 17 --shard 3 --job-max-min 420 --out "$GTU_OUT"
  python3 funnel_l2.py merge --cases l2_cases.json --in <папка задачи> [<папка задачи> ...] --what geom,fea[,su2] --shards 10 --out-dir <папка>
  python3 funnel_l2.py merge --cases <новые задания> --in <папки задач fea> --geom-in <папки задач geom прежнего прогона> \
      --geom-cases <задания прежнего прогона> [<их версия в клоне при запуске>] --what geom,fea --shards 10 --out-dir <папка>
      # прочность пересчитана отдельно; колёса - части прежнего прогона, если колёса и аргументы impeller.py совпали (_stage_fp)
  python3 funnel_l2.py merge <ключи слияния итога> --rerun-in <папки задач повторного счёта> --rerun-cases <подмножество заданий> \
      [--rerun-shards 10]
      # повторный счёт geom+fea подмножества вариантов (make_jobs_l23.py --only-keys): колёса этих вариантов - из повторного счёта,
      # прочность - из основного прогона, повтор прочности - сверка (RERUN_FEA_REL_TOL); варианты подмножества = варианты --cases

Узлы платформы (не дублируются): геометрия и сетка канала центробежного колеса - ../platform/geom/impeller.py (--case custom);
линия частоты в SU2 - ../platform/su2/char_points.py run (база - стратегия разгона sweep_ramp.py или план smoke075, точки - рестарт
от базы); осесимметричный диск - ../platform/fea/disk.py через strength_l1.run_disk_fea (у дисков из сплава уровня 1 - run_disk:
ресурс по кривой уровня 1 во всех узлах решения ccx, creep_l1_nodes). Деление на части - одно, по номеру
варианта в порядке отбора уровня 1 (div_rank): вариант r идёт в часть (r - 1) % S (у выборки --select, --passed - по месту slot в
списке: slot % S), все его колёса и диски - в ту же часть.
run --what geom,fea: колёса и диски всех частей задачи - один пул из --workers потоков (зависшее колесо занимает один поток, а не
срок следующих частей); колёса, у которых одномерная увязка impeller.py предсказывает предупреждения (M1s,отн > 1,3; D1s/D2 > 0,75),
ставятся первыми; у вызова impeller.py тайм-аут --wheel-timeout (WHEEL_TIMEOUT_S, rc "timeout"); часть пишется, как только готовы
все её колёса и диски. merge: папки задач (--in, несколько) без _lost/ (неполные попытки раннера после прерывания спота); часть,
посчитанная дважды, - последняя завершённая (полная по файлу заданий; время finished_utc, у прежних частей - время файла).
Диск осевой ступени: вердикт - профиль уровня 1 как есть: сплошной равнопрочный диск (R_BORE_VERDICT = 0, решение 04.12.2026),
обод на T_DISC_RIM_DROP = 132 K холоднее лопатки (решение «a» 03.12.2026; 150 K до решения (b) 10.12.2026, применено 19.12.2026), ступица на T_HUB_DROP холоднее обода (оценка frame3).
Он повторяет проект уровня 1: запас по разрушению при 120 % не меньше 1,0 по построению, ресурс в точке проекта - 25 000 ч уровня 1
(DISC_RULE). Чувствительности - отдельные диски, колонки итога, не отказ: обод при температуре лопатки (*_upper, upper_bound),
отверстие R_BORE под сквозной вал или стяжку (*_bore, bore_sens), изотермический диск при T обода - поле уровня 1 (*_iso,
isothermal). Материал дисков турбин - сплав уровня 1 (концепция: mat_tw; диск под вставные лопатки - IN718) через alloy_material,
ресурс - кривая уровня 1 (strength_l1.rupture_hours при T - dT_cap сплава). Сборный ротор - стяжка заканчивается в цапфе диска
турбины (решение 04.12.2026); стяжка сквозь диск - bore_sens, пометка tie_bolt.
Чего нет и что помечено как ожидающее (pending): CFD турбин и осевых/диагональных ступеней компрессора (нет генератора геометрии
решётки), одномерная камера сгорания (стык с воронкой камеры ../combustor/, поля funnel_interface). Всё - оценка.
AWS не вызывается; локально (4 ядра) - только prepare, короткая проба geom (--no-mesh или несколько колёс с сеткой), fea и --dry
для su2.
"""
import argparse, datetime, glob, hashlib, json, math, os, resource, shlex, subprocess, sys, tempfile, time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
REL = "routes/gtu"
IMPELLER = os.path.join(GTU, "platform", "geom", "impeller.py")
BL_INFLATE = os.path.join(GTU, "platform", "geom", "bl_inflate.py")
DISK_PY = os.path.join(GTU, "platform", "fea", "disk.py")
CHAR = os.path.join(GTU, "platform", "su2", "char_points.py")
sys.path.insert(0, HERE)
import strength_l1 as ST          # noqa: E402

# код, от которого зависят числа уровня 2 (sha256 - в частях, итоге слияния и файле задач: задача AWS сверяет его до счёта)
CODE_FILES = (os.path.abspath(__file__), os.path.join(HERE, "strength_l1.py"), IMPELLER, DISK_PY)
# тайм-аут одного вызова impeller.py (STEP + сетка coarse в один поток): проба L1 v3 (funnel_l2_probe_v3_results.json, timing) - процессорное
# время колеса 56,5-75,1 с, настенное на общем контейнере 315-342 с при загрузке 22-44 на 4 ядрах; на AWS у колеса своё ядро (колёс
# машины меньше 64 потоков пула) и настенное близко к процессорному. 600 с - около 8 × наибольшего процессорного (75,1 с) и 1,75 ×
# худшего настенного (342,1 с) в пробе: живое колесо успевает, зависшее (Gmsh/OCC без выхода) снимается, rc "timeout" - отказ колеса
# в итоге, не части.
# Повтор без STEP после сигнала - свой тайм-аут: худшее колесо - до 2 × 600 с. Сторож задачи учитывает это только в make_jobs_l23.py
# --only-keys (level2_rerun); прежние файлы задач (--v3, --l2-only) закладывали 600 с + расчётное время колеса - колесо, убитое сигналом
# под конец тайм-аута и зависшее в повторе, там не успевает (часть теряется, merge - код 2)
WHEEL_TIMEOUT_S = 600
WARN_M1S_REL, WARN_D1S_D2 = 1.3, 0.75  # пороги предупреждений impeller.py (Impeller._size_1d): такие колёса - первыми в пуле
T0_ISO, P0_ISO, GAMMA = 288.15, 101325.0, 1.4
MESH_L2 = dict(nr=80, nz=12)          # уровень 1 - 40×6 (strength_l1.disk_case); уровень 2 - вдвое мельче по каждой оси
T_HUB_DROP = 200.0                    # диск осевой турбины: ступица холоднее обода на 200 K по квадрату радиуса (как frame3_fea, оценка)
T_DISC_RIM_DROP = 132.0               # обод диска осевой ступени холоднее лопатки: уровень 1 проектирует диск при Tb - T_DISC_RIM_DROP
#                                       (funnel_l1.strength: strength_l1.disc_axial(..., Tb - funnel_l1.disc_drop())); решение «a» 03.12.2026 -
#                                       вердикт по нему. Равен funnel_space.T41_DISC_DROP (тест; funnel_space здесь не импортируется):
#                                       132 K с 19.12.2026 - решение владельца (b) 10.12.2026 (было 150 K; задания L2 v3 / v3.1 собраны
#                                       при 150 K, их случаи хранят своё поле температур)
DISC_BOUNDS = {"a": T_DISC_RIM_DROP, "upper": 0.0}   # снижение T обода от T лопатки: «a» - вердикт, «upper» - верхняя граница (чувствительность)
FEA_MATERIALS = os.path.join(GTU, "platform", "fea", "materials.json")
R_BORE = 0.20                         # отверстие под сквозной вал или стяжку / радиус обода (оценка) - диск *_bore, чувствительность
R_BORE_VERDICT = 0.0                  # диск вердикта - сплошной, как уровень 1 (strength_l1.disc_axial: равнопрочный без отверстия,
#                                       σθ = σr = σ_d); решение 04.12.2026 (рекомендуемое, владелец недоступен): отверстие 0,2 R поднимает
#                                       σθ,ср в 1,30-1,37 раза у всех 97 осевых дисков заданий v3.1 (design.hoop_over_sigma_d) - отказ по
#                                       построению, а не по физике варианта (README, «Уровень 2 v3.1»)
PFRACS = {"coarse": [0.6, 0.75, 0.9, 1.05], "medium": [0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2]}
POINT_ITER = {"coarse": 3000, "medium": 6000}
# критерии прохода уровня 2 (README, «Уровни 2-3»; оценки)
PASS = dict(burst_120_min=1.0, life_h_min=25000.0, d_eta_su2_max=0.02, d_pi_su2_rel_max=0.05, mesh_ok=True)
# допуск запаса только в колонке isothermal (не в вердикте и не в upper_bound/bore_sens): изотермический диск, спроектированный
# уровнем 1 по разрушению, даёт запас ровно 1,0 по построению (проба v3.1: 0,99999); ворота равновесия disk.py - невязка ∫σθ dA
# до 1e-3, запас ∝ (∫σθ dA)^-1/2 - шум решения не должен читаться как отказ колонки. В upper_bound и bore_sens запас - физическое
# значение (у *_upper 0,9994-0,9995 - сумма двух эффектов, не шум), допуска нет. Вердикт - по PASS без допуска
SENS_BURST_TOL = 1e-3
# повторный счёт подмножества (merge --rerun-in): прочность повтора сверяется с основным прогоном - тот же код disk.py и те же
# задания дают те же числа (проба v3.1 на 4 ядрах общего контейнера и AWS 20261204T010630Z-67e2: запас и ресурс 4 вариантов совпали
# до последнего знака); допуск - только на шум сборки ccx, расхождение сверх него - неполнота итога (код 2) и разбор
RERUN_FEA_REL_TOL = 1e-6
AX_ETA_P = 0.88                      # политропный КПД осевых ступеней перед центробежной (ОЦ), если уровень 1 не дал T входа (оценка)
# сетка SU2 уровня 2 - тетраэдры impeller.py без пристенного призматического слоя: su2_commands не зовёт ../platform/geom/bl_inflate.py.
# Ворота mesh_bl make_jobs_l23.py выводятся из самих команд (su2_mesh_bl), а не из флага
REPO = os.path.dirname(os.path.dirname(GTU))


def _sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def _today():
    return datetime.date.today().isoformat()


def code_sha():
    """sha256 файлов кода уровня 2 (CODE_FILES) по путям от корня репозитория"""
    return {_rel(p): _sha(p) for p in CODE_FILES if os.path.exists(p)}


def _rel(p):
    """путь от корня репозитория (если файл в нём), иначе имя файла"""
    a = os.path.abspath(p)
    return os.path.relpath(a, REPO) if a.startswith(REPO + os.sep) else os.path.basename(p)


def _where(p, keep=3):
    """путь для итога слияния: от корня репозитория, вне его - последние keep частей (прогон/задача/файл), без локальных папок"""
    a = os.path.abspath(p)
    return os.path.relpath(a, REPO) if a.startswith(REPO + os.sep) else os.path.join(*a.split(os.sep)[-keep:])


# =========================================================================== prepare
def _stage_inlets(ml, T_start=T0_ISO, p_start=P0_ISO):
    """полные T и p на входе каждой ступени компрессора по степеням и политропным КПД одномерной модели (без потерь между
    ступенями - оценка); T_start, p_start - вход первой неосевой ступени (у ОЦ - за осевыми ступенями)"""
    T, p, out = T_start, p_start, []
    for st in ml:
        out.append((T, p))
        pr, ep = float(st["PRs"]), float(st.get("eta_p") or 0.85)
        T = T * pr ** ((GAMMA - 1) / (GAMMA * ep))
        p = p * pr
    return out


def alloy_material(alloy):
    """сплав концепции -> материал disk.py так же, как уровень 1 считает колесо радиальной турбины и диск осевой ступени
    (strength_l1.wheel, disc_axial, creep_material): свойства IN-713C (единственный никелевый сплав в materials.json; σв - без сдвига,
    как у уровня 1), плотность сплава (make_model.MAT - как rho_t уровня 1; нет данных - 8000, как уровень 1). Длительная прочность -
    кривая уровня 1 как есть (creep_l1: strength_l1.rupture_hours при T - dT_cap сплава), во всех узлах решения ccx (run_disk,
    creep_l1_nodes). Блока lmp нет, и disk.py ресурс такого материала не считает: его LMP подгоняет lg σ полиномом по
    P = T·(C + lg t) к точкам данных, а сдвиг температуры кривой точками не выражается. Сдвинутые на dT_cap точки IN-713C давали у
    IN718 (dT_cap = -225 K) ресурс в разы больше уровня 1 (test_shifted_lmp_points_are_not_level1), подгонка к точкам кривой уровня 1
    в диапазоне температур диска - тоже мимо у обода. Ключи materials.json (in713c, ti64) - как есть. Оценка, как на уровне 1"""
    if alloy in ("in713c", "ti64"):
        return alloy
    base = json.load(open(FEA_MATERIALS, encoding="utf-8"))["in713c"]
    rho = float(ST.MK.MAT.get(alloy, {}).get("rho") or 8000.0)
    dT, basis = ST.creep_material(alloy)
    return dict(key=f"in713c_as_{alloy}", alloy=alloy,
                name=f"{alloy} как на уровне 1: свойства IN-713C, плотность {rho:g}, ползучесть - кривая уровня 1 со сдвигом {dT:+g} K (оценка)",
                density=rho, nu=base["nu"], E_GPa=base["E_GPa"], alpha_mean_1e6=base["alpha_mean_1e6"], uts_MPa=base["uts_MPa"],
                ys_MPa=base["ys_MPa"],
                creep_l1=dict(dT_cap=dT, curve="strength_l1.rupture_hours: кривая IN-713C (materials.json, МНК по P) при T - dT_cap",
                              basis=basis),
                basis=f"funnel_l2.alloy_material: materials.json in713c; плотность - make_model.MAT; {basis}")


def _disk_module():
    fea = os.path.dirname(DISK_PY)
    if fea not in sys.path:
        sys.path.insert(0, fea)
    import disk as DK                                   # noqa: E402
    return DK


def creep_l1_nodes(case, workdir, dT):
    """ресурс по длительной прочности кривой уровня 1 (strength_l1.rupture_hours при T - dT) во всех узлах решения ccx: напряжения и
    температура узла - disk.frd, координаты - disk.inp (узлы те же, что у disk.py). local - по Мизесу в узле при его температуре (как
    disk.py creep.local_min_h), local_s1 - по наибольшему главному, только растяжение (как local_s1_min_h); бесконечный ресурс - None"""
    DK = _disk_module()
    xy, on = {}, False
    with open(os.path.join(workdir, "disk.inp"), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("*"):
                on = line.strip().upper() == "*NODE"
                continue
            if on and line.strip():
                s = line.split(",")
                xy[int(s[0])] = (float(s[1]), float(s[2]))
    frd = DK.parse_frd(os.path.join(workdir, "disk.frd"))
    S, TN = frd["STRESS"], frd.get("NDTEMP", {})
    best = {}
    for k, (r, z) in xy.items():
        sr, sz, st, trz = S[k][:4]
        T = TN[k][0] if k in TN else DK.temperature_field(case, r)
        c, d = 0.5 * (sr + sz), math.hypot(0.5 * (sr - sz), trz)
        for kind, s in (("vm", float(DK.von_mises(sr, sz, st, trz)) / 1e6), ("s1", max(st, c + d) / 1e6)):
            t, ex = ST.rupture_hours(s, T, dT)
            t = 0.0 if t is None else t                  # σ выше вершины кривой - разрушение сразу
            if kind not in best or t < best[kind][0]:
                best[kind] = (t, ex, dict(r_mm=r * 1e3, z_mm=z * 1e3, T_C=T, **{f"{kind}_MPa": s}))
    fin = lambda x: x if math.isfinite(x) else None      # noqa: E731
    (tv, ev, av), (t1, e1, a1) = best["vm"], best["s1"]
    return dict(method=f"strength_l1.rupture_hours (кривая уровня 1) при T - {dT:+g} K во всех {len(xy)} узлах решения ccx",
                dT_cap=dT, nodes=len(xy), local_min_h=fin(tv), local_extrapolated=bool(ev), local_at=av,
                local_s1_min_h=fin(t1), local_s1_extrapolated=bool(e1), local_s1_at=a1)


def run_disk(case, workdir):
    """disk.py для одного диска: у материала со сплавом уровня 1 (alloy_material, поле creep_l1) ресурс - по кривой уровня 1 во всех
    узлах (creep_l1_nodes; поля те же, что у strength_l1.run_disk_fea, плюс creep); у ключей materials.json - run_disk_fea как есть"""
    m = case.get("material")
    l1 = m.get("creep_l1") if isinstance(m, dict) else None
    if not l1:
        return ST.run_disk_fea(case, workdir)
    DK = _disk_module()
    t0 = time.time()
    try:
        r = DK.run_case(case, workdir=workdir, keep=True)
        cr = creep_l1_nodes(case, workdir, float(l1["dT_cap"]))
    finally:
        import shutil
        shutil.rmtree(workdir, ignore_errors=True)
    b = r["burst"]["margin"]
    return dict(vm_max_MPa=r["vm_max_node_MPa"], hoop_mean_MPa=r["section"]["hoop_mean_ip_MPa"], burst_margin=b,
                burst_margin_120=(b / ST.OVERSPEED if b is not None else None), yield_ratio=r.get("yield_ratio_max"),
                life_local_h=cr["local_min_h"], life_s1_h=cr["local_s1_min_h"], equilibrium_ok=r["quality"]["passed"],
                seconds=round(time.time() - t0, 2), flags=r.get("flags"), creep=cr)


def _mat_density(mat):
    return float(mat["density"]) if isinstance(mat, dict) else float(ST._data()["mats"][mat]["density"])


def _hoop_mean_eq(R, r_in, t_rim, rho, om, s_d, n=2000):
    """средние окружные напряжения равнопрочного профиля с отверстием r_in из равновесия полудиска:
    σθ,ср = (ρω²∫r²t dr + σ_d·t_об·R) / ∫t dr (критерий разрушения disk.py - по ним; без отверстия σθ,ср = σ_d)"""
    h = (R - r_in) / n
    rs = [r_in + h * k for k in range(n + 1)]
    ts = [t_rim * math.exp(rho * om ** 2 * (R ** 2 - r ** 2) / (2 * s_d)) for r in rs]
    w = [0.5 if k in (0, n) else 1.0 for k in range(n + 1)]
    i1 = sum(wk * rho * om ** 2 * r * r * t for wk, r, t in zip(w, rs, ts)) * h
    i0 = sum(wk * t for wk, t in zip(w, ts)) * h
    return (i1 + s_d * t_rim * R) / i0


def _axial_disc_case(name, disc, rpm, T_blade_C, bound="a", r_bore=R_BORE_VERDICT, hub_drop=T_HUB_DROP):
    """диск осевой ступени - равнопрочный (Стодола) по strength_l1.disc_axial: t(r) = t_об·exp(ρω²(R² − r²)/(2σ_d)), на ободе -
    растягивающая нагрузка лопаток p = σ_d (так выбрана толщина обода). Материал - сплав диска уровня 1 (disc.material: сплав блиска
    или IN718 под вставные лопатки; нет - IN-713C) через alloy_material, плотность профиля - его же (как уровень 1).
    Обод: bound «a» - T лопатки - T_DISC_RIM_DROP (как уровень 1, вердикт), «upper» - T лопатки (верхняя граница, чувствительность);
    ступица - на hub_drop холоднее обода (T_HUB_DROP - вердикт, оценка frame3; 0 - изотермический диск при T обода, поле уровня 1:
    strength_l1.disc_axial проверяет весь диск при T обода). r_bore - радиус отверстия / R: 0 - сплошной диск, как уровень 1
    (вердикт); R_BORE - диск под сквозной вал (чувствительность). design.hoop_over_sigma_d - σθ,ср / σ_d по равновесию полудиска: без
    отверстия 1, с отверстием больше 1 (тот же профиль без бобышки - запас disk.py ниже 1,0 при любой температуре обода)"""
    if bound not in DISC_BOUNDS:
        raise ValueError(f"граница температуры обода {bound!r}: {sorted(DISC_BOUNDS)}")
    rb = float(r_bore)
    if not 0.0 <= rb < 0.9:
        raise ValueError(f"отверстие диска {rb} R: от 0 до 0,9 R")
    hd = float(hub_drop)
    if not 0.0 <= hd <= 400.0:
        raise ValueError(f"перепад температуры ступицы {hd} K: от 0 до 400")
    R, s_d = float(disc["R"]), float(disc["sigma_d_MPa"]) * 1e6
    mat = alloy_material(disc.get("material") or "in713c")
    rho = _mat_density(mat)
    om = 2 * math.pi * float(rpm) / 60
    rs = [R * (rb + (1 - rb) * k / 10) for k in range(11)]
    t = [float(disc["t_rim"]) * math.exp(rho * om ** 2 * (R ** 2 - r ** 2) / (2 * s_d)) for r in rs]
    r_in = rs[0]
    T_rim_C = float(T_blade_C) - DISC_BOUNDS[bound]
    T = [T_rim_C - hd * (1 - ((r - r_in) / (R - r_in)) ** 2) for r in rs]
    hoop = _hoop_mean_eq(R, r_in, float(disc["t_rim"]), rho, om, s_d)
    what = ("обод на {:.0f} K холоднее лопатки - как уровень 1".format(T_DISC_RIM_DROP) if bound == "a" else
            "обод при температуре лопатки - верхняя граница температуры обода (чувствительность, не отказ)")
    hole = ("сплошной, как уровень 1" if rb == 0 else f"отверстие {rb:g} R под сквозной вал, профиль уровня 1 без бобышки (чувствительность, не отказ)")
    hub = (f"ступица -{hd:.0f} K (оценка frame3)" if hd else "изотермический при T обода - поле уровня 1 (чувствительность, не отказ)")
    return dict(name=name, material=mat, rpm=float(rpm), profile=dict(r=rs, t=t, hb=[0.0] * len(rs)), profile_interp="pchip",
                blade_fill=0.0, T_C=dict(r=rs, T=T), burst_k=1.0, rim=dict(p_MPa=s_d / 1e6), mesh=dict(MESH_L2), bound=bound,
                T_blade_C=round(float(T_blade_C), 3),
                design=dict(sigma_d_MPa=round(s_d / 1e6, 3), hoop_mean_eq_MPa=round(hoop / 1e6, 2), hoop_over_sigma_d=round(hoop / s_d, 4),
                            r_bore_over_R=rb, hub_drop_K=hd, T_rim_C=round(T_rim_C, 3), alloy_l1=disc.get("material"),
                            governed_by_l1=disc.get("governed_by")),
                note=f"уровень 2: равнопрочный диск по strength_l1.disc_axial, {hole}, {what}, {hub}")


# чувствительности диска осевой ступени (в вердикт не входят): sens -> суффиксы id и имени, граница температуры обода, отверстие
# (False - как у вердикта, R_BORE_VERDICT; True - R_BORE в момент сборки заданий), перепад ступицы (True - T_HUB_DROP, False - 0)
DISC_SENS = {"T_rim_upper": dict(sid="_upper", sname="_up", bound="upper", bore=False, hub=True),
             "bore": dict(sid="_bore", sname="_bore", bound="a", bore=True, hub=True),
             "iso": dict(sid="_iso", sname="_iso", bound="a", bore=False, hub=False)}


DISC_RULE = (
    f"диск осевой ступени: вердикт - профиль уровня 1 как есть: сплошной (решение 04.12.2026), обод на {T_DISC_RIM_DROP:.0f} K холоднее "
    f"лопатки (решение «a» 03.12.2026), ступица на {T_HUB_DROP:.0f} K холоднее обода (оценка frame3, только уровня 2). Такой диск "
    "повторяет проект уровня 1: запас по разрушению при 120 % не меньше 1,0 по построению (изотермический диск при T обода даёт запас "
    "уровня 1, прибавку - только перепад ступицы); у дисков, спроектированных уровнем 1 по длительной прочности (governed_by_l1), "
    "ресурс в точке проекта (σ_d, T обода) - ровно 25 000 ч. Отсеять вариант по диску осевой ступени уровень 2 может только через пики "
    "напряжений решения ccx и термические напряжения перепада ступицы; сведения о запасе - в колонках чувствительности (sens, не отказ): "
    f"*_upper - обод при температуре лопатки (перепад ступицы сохранён), *_bore - отверстие {R_BORE:g} R под сквозной вал или стяжку, "
    "*_iso - изотермический диск при T обода «a» (поле уровня 1). Материал дисков турбин - сплав уровня 1 (alloy_material: свойства "
    "IN-713C, плотность сплава), ресурс - кривая уровня 1 (strength_l1.rupture_hours при T - dT_cap) во всех узлах решения ccx "
    "(creep_l1_nodes). Сборный ротор (rotor_join «сборный»): вердикт по сплошному диску верен, если стяжка заканчивается в цапфе диска "
    "турбины, а не проходит сквозь него (решение 04.12.2026, рекомендуемое); стяжка сквозь диск - колонка bore_sens")


def _axial_disc_set(key, tag, short, disc, rpm, T_blade_C):
    """диск осевой ступени: вердикт - «a», сплошной (как уровень 1), ступица на T_HUB_DROP холоднее обода; чувствительности (sens, в
    вердикт не входят): верхняя граница температуры обода (*_upper), отверстие R_BORE под сквозной вал (*_bore, обод «a») и
    изотермический диск при T обода «a» (*_iso - поле температур уровня 1, без перепада ступицы)"""
    out = [dict(id=f"{key}:{tag}", case=_axial_disc_case(f"l2_{key}_{short}", disc, rpm, T_blade_C, "a", R_BORE_VERDICT, T_HUB_DROP))]
    for sens, s in DISC_SENS.items():
        out.append(dict(id=f"{key}:{tag}{s['sid']}", case=_axial_disc_case(
            f"l2_{key}_{short}{s['sname']}", disc, rpm, T_blade_C, s["bound"], R_BORE if s["bore"] else R_BORE_VERDICT,
            T_HUB_DROP if s["hub"] else 0.0), sens=sens, of=f"{key}:{tag}"))
    return out


def variant_case(v):
    """один вариант отбора уровня 1 -> задания уровня 2"""
    key = f"r{int(v['div_rank']):02d}_j{v['j']}"
    ml, geo, strg, c = v["meanline"]["compressor"], v["geometry"]["compressor"], v["strength"], v["concept"]
    cores = int(c.get("cores") or 1)
    G_core = float(v["G"]) / cores
    # одномерная модель уровня 1 пишет только неосевые ступени (центробежные, диагональные); геометрия - все ступени по порядку
    # (у ОЦ сначала осевые). Ступень ml[k] - k-я неосевая ступень геометрии; номер ступени - по геометрии (как strength.comp)
    nonax = [i for i, g in enumerate(geo) if g.get("type") != "осевая"]
    if len(nonax) != len(ml):
        raise ValueError(f"{key}: неосевых ступеней в геометрии {len(nonax)}, в одномерной модели {len(ml)}")
    ml_by = {i: st for i, st in zip(nonax, ml)}
    T_start, p_start, inlet_basis = T0_ISO, P0_ISO, "стандартные условия на входе двигателя"
    if nonax and nonax[0] > 0:                     # осевые ступени перед первой неосевой: π осевой части = π / Π PRs неосевых
        pi_ax = float(v["pi"]) / math.prod(float(st["PRs"]) for st in ml)
        if pi_ax < 1.0:
            raise ValueError(f"{key}: π осевой части {pi_ax:.3f} < 1 (π {v['pi']}, ступени {[st['PRs'] for st in ml]})")
        w0 = next((w for w in strg.get("comp", []) if int(w.get("stage") or 0) == nonax[0] + 1 and w.get("T_in_C") is not None), None)
        T_start = (float(w0["T_in_C"]) + 273.15) if w0 else T0_ISO * pi_ax ** ((GAMMA - 1) / (GAMMA * AX_ETA_P))
        p_start = P0_ISO * pi_ax
        inlet_basis = (f"за {nonax[0]} осевыми ступенями: π осевой части = π / Π PRs = {pi_ax:.4f}; T01 - "
                       + ("strength.comp уровня 1 (T_in_C)" if w0 else f"политропа с η_p {AX_ETA_P} (оценка)") + "; без потерь между ступенями")
    inl = dict(zip(nonax, _stage_inlets(ml, T_start, p_start)))
    stages, pending, disks = [], [], []
    solid = c["rotor_join"] in ("заодно", "сварка")
    for i, g in enumerate(geo):
        sid = f"{key}_c{i + 1}"
        if g.get("type") != "центробежная":
            pending.append(dict(id=sid, what=f"CFD ступени «{g.get('type')}»", why="нет генератора геометрии этой ступени (impeller.py - "
                                                                                   "только центробежное колесо)"))
            continue
        st = ml_by[i]
        T01, p01 = inl[i]
        args = dict(m=round(G_core, 4), pr=round(float(st["PRs"]), 5), rpm=round(float(v["n_rpm"]), 1), d2=round(float(st["D2"]), 5),
                    z=int(round(float(st.get("Zfull") or g.get("blades")))), b2=round(float(st["b2"]), 5), beta2b=round(float(st["beta2b_deg"]), 3),
                    d1s=round(float(st["D1t"]), 5), nu=round(float(st["D1h"]) / float(st["D1t"]), 4), gap=float(st.get("cl") or 3e-4),
                    t01=round(T01, 2), p01=round(p01, 1))
        if not g.get("splitters"):
            args["no_splitters"] = True
        if st.get("dbl"):
            args["double_sided"] = True
        stages.append(dict(id=sid, stage=i + 1, stage_n=len(stages) + 1, args=args, meanline=dict(PRs=st["PRs"], eta_p=st.get("eta_p"), M1t=st.get("M1t"),
                                                                          U2=st.get("U2"), phi=st.get("phi")),
                           inlet_basis=inlet_basis if i == nonax[0] else "за предыдущей неосевой ступенью (PRs, η_p уровня 1)"))
    for w in strg.get("comp", []):
        st = ml_by.get(int(w["stage"]) - 1)          # колесо - по номеру ступени геометрии, а не по порядку списка
        if st is None:
            raise ValueError(f"{key}: strength.comp ступень {w['stage']} - не неосевая ступень геометрии")
        if w.get("material_data") in ("ti64", "in713c"):
            T_in = float(w.get("T_in_C") if w.get("T_in_C") is not None else 15.0)
            case = ST.disk_case(f"l2_{key}_c{w['stage']}", "comp", w["material_data"], v["n_rpm"], st["D2"], T_in, w["T_out_C"], solid)
            case["mesh"] = dict(MESH_L2)
            disks.append(dict(id=f"{key}:comp{w['stage']}", case=case))
        else:
            pending.append(dict(id=f"{key}:comp{w['stage']}", what="прочность колеса компрессора",
                                why=f"материал {w.get('material_data') or w.get('mat')} без данных в materials.json"))
    t = strg.get("turb") or {}
    if c["turb"] == "Р" and c.get("mat_tw") != "Si3N4" and t:
        D4 = v["meanline"]["turbine"].get("D4")
        if D4:
            # материал колеса - сплав концепции, как уровень 1 (funnel_l1.strength: strength_l1.wheel("rturb", mat_tw, rho_t, ...) и
            # creep_material(mat_tw)), а не IN-713C: свойства IN-713C, плотность и сдвиг ползучести сплава (alloy_material)
            mat = alloy_material(c.get("mat_tw") or "in713c")
            case = ST.disk_case(f"l2_{key}_t", "rturb", "in713c", v["n_rpm"], D4, t["T_rim_C"] - 240.0, t["T_rim_C"], True)
            case.update(material=mat, mesh=dict(MESH_L2), note=case["note"] + f"; материал - {c.get('mat_tw')} концепции (как уровень 1)")
            disks.append(dict(id=f"{key}:turb", case=case))
    elif c["turb"] == "О" and t.get("disc"):
        disks += _axial_disc_set(key, "turb_disc", "td", t["disc"], v["n_rpm"], float(t["T_blade_C"]))
    if c.get("mat_tw") == "Si3N4":
        pending.append(dict(id=f"{key}:turb", what="прочность керамического колеса", why="disk.py без хрупкого критерия; Вейбулл - уровень 1, 3D - уровень 3"))
    pt = strg.get("pt") or {}
    if pt.get("disc") and v["geometry"].get("power_turbine"):
        disks += _axial_disc_set(key, "pt_disc", "ptd", pt["disc"], v["geometry"]["power_turbine"]["n_rpm"], float(pt["T_blade_C"]))
    nt = (v["meanline"]["turbine"].get("stages") or [None])
    pending.append(dict(id=f"{key}:turbine_cfd", what=f"CFD турбины ({c['turb']}, {len(nt)} ст.) и силовой турбины",
                        why="нет генератора геометрии турбинной решётки и сетки канала (узел geom - только центробежное колесо)"))
    cb = v["geometry"].get("combustor") or {}
    comb = dict(type=cb.get("type"), D=cb.get("D"), L=cb.get("L"), injectors=cb.get("injectors"), pi=v.get("pi"), t41_C=v.get("t41_C"),
                G=v.get("G"), cores=cores, note="одномерная камера - стык с воронкой камеры (../combustor, merge_l1 -> feed_to_engine_funnel, "
                                                "targets.json funnel_interface): потери, NOx/CO, RTDF, температура стенки по типу камеры и p3/T3/T41")
    pending.append(dict(id=f"{key}:comb1d", what="одномерная камера сгорания", why="стык с воронкой камеры не написан (данные - её merge_l1)"))
    return dict(key=key, div_rank=v["div_rank"], j=v["j"], idx=v["idx"], arch=v["arch"], niche=v["niche"], scheme=v.get("scheme"),
                score_l1=v["score"], eta_th_shaft_pct=v.get("eta_th_shaft_pct"), n_rpm=v["n_rpm"], rotor_join=c.get("rotor_join"),
                stages=stages, disks=disks, comb=comb, pending=pending)


def prepare(input_path, top, out, select=None, ranks=None, passed=None, date=None):
    """select - funnel_l2_results.json: только варианты l3_select (уровень 3), в его порядке; номер части = место в списке (slot).
    passed - funnel_l2_results.json: все прошедшие уровень 2 (pass), по div_rank; slot - место в этом списке (SU2 по прошедшим
    прочность: части плотные, без пустых). ranks - только варианты с этими div_rank (проба); часть - по div_rank, как у полного списка.
    date - дата в файле (по умолчанию сегодня; для побайтного повтора - та же дата)"""
    if select and passed:
        raise ValueError("select и passed вместе не задаются")
    d = json.load(open(input_path, encoding="utf-8"))
    sel = sorted(d["selected"], key=lambda v: v["div_rank"])
    if ranks:
        want = sorted({int(r) for r in ranks})
        have = {int(v["div_rank"]) for v in sel}
        miss = [r for r in want if r not in have]
        if miss:
            raise ValueError(f"в {os.path.basename(input_path)} нет вариантов с div_rank {miss}")
        sel = [v for v in sel if int(v["div_rank"]) in want]
    by = {f"r{int(v['div_rank']):02d}_j{v['j']}": v for v in sel}
    sel_info, rule = None, "вариант с номером r в порядке div_rank -> часть (r - 1) % S (одно деление)"
    if select:
        keys = json.load(open(select, encoding="utf-8"))["l3_select"]
        vs = [dict(variant_case(by[k]), slot=i) for i, k in enumerate(keys) if k in by][:top]
        sel_info, rule = dict(file=os.path.basename(select), sha256=_sha(select), mode="l3_select"), "вариант на месте slot списка l3_select -> часть slot % S"
    elif passed:
        res = json.load(open(passed, encoding="utf-8"))
        if not (res.get("completeness") or {}).get("ok"):
            raise ValueError(f"{os.path.basename(passed)}: итог уровня 2 неполон - выборка прошедших не собирается")
        keys = [r["key"] for r in res["rows"] if r.get("pass")]
        miss = [k for k in keys if k not in by]
        if miss:
            raise ValueError(f"прошедшие {miss} не найдены в {os.path.basename(input_path)}")
        keys.sort(key=lambda k: int(by[k]["div_rank"]))
        vs = [dict(variant_case(by[k]), slot=i) for i, k in enumerate(keys)][:top]
        src = (res.get("inputs") or [{}])[0]
        pa = os.path.abspath(passed)          # путь от корня репозитория, вне его - полный (ворота strength make_jobs_l23.py его читают)
        sel_info = dict(file=os.path.basename(passed), path=(_rel(pa) if pa.startswith(REPO + os.sep) else pa), sha256=_sha(passed),
                        mode="passed", n_pass=len(keys),
                        results_cases_sha256=src.get("sha256"), whats=res.get("whats"))
        rule = "вариант на месте slot списка прошедших уровня 2 (по div_rank) -> часть slot % S (одно деление)"
    else:
        vs = [variant_case(v) for v in sel[:top]]
    doc = dict(title="уровень 2: задания по вариантам отбора уровня 1", date=date or _today(), kv=d.get("kv"), status="оценка",
               method="колёса - impeller.py --case custom по размерам одномерной модели уровня 1; диски - disk.py (сетка "
                      f"{MESH_L2['nr']}×{MESH_L2['nz']}); вход ступени - по степеням и политропным КПД (оценка)",
               disc_rule=DISC_RULE,
               input=dict(file=os.path.basename(input_path), path=_rel(input_path), sha256=_sha(input_path), code_sha_l1=d.get("code_sha"),
                          M=d.get("M"), ranks=(sorted({int(r) for r in ranks}) if ranks else None)),
               shard_rule=rule, select=sel_info,
               n_variants=len(vs), n_stages=sum(len(x["stages"]) for x in vs), n_disks=sum(len(x["disks"]) for x in vs),
               n_pending=Counter(p["what"].split(" (")[0] for x in vs for p in x["pending"]), variants=vs)
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    return doc


# =========================================================================== run
def _impeller_cmd(st, level, out_dir, threads, no_mesh=False, no_step=False):
    a = st["args"]
    cmd = [sys.executable, IMPELLER, "--case", "custom", "--level", level, "--out", out_dir, "--threads", str(threads)]
    for k in ("m", "pr", "rpm", "d2", "z", "b2", "beta2b", "d1s", "nu", "gap", "t01", "p01"):
        cmd += [f"--{k}", str(a[k])]
    if a.get("no_splitters"):
        cmd.append("--no-splitters")
    if a.get("double_sided"):
        cmd.append("--double-sided")
    if no_mesh:
        cmd.append("--no-mesh")
    if no_step:
        cmd.append("--no-step")
    return cmd


def _impeller_summary(out_dir):
    js = sorted(glob.glob(os.path.join(out_dir, "impeller_custom*.json")))
    if not js:
        return None
    r = json.load(open(js[-1], encoding="utf-8"))
    d1, ar, mesh = r.get("d1") or {}, r.get("area") or {}, r.get("mesh") or {}
    return dict(U2=d1.get("U2"), b2=d1.get("b2"), M1s_rel=d1.get("M1s_rel"), beta2b=d1.get("beta2b"), slip=d1.get("slip_wiesner"),
                A_min_over_A1=ar.get("min_over_A1"), warnings=r.get("warnings"), mesh_nodes=(mesh.get("quality") or {}).get("n_nodes"),
                mesh_quality=({k: v for k, v in (mesh.get("quality") or {}).items() if k != "cell_types"} or None), t_total_s=r.get("t_total_s"))


def _killed(rc):
    """процесс убит сигналом (SIGSEGV и т. п.): subprocess даёт -N, оболочка - 128 + N; "timeout" - не сигнал"""
    return isinstance(rc, int) and (rc < 0 or rc in (134, 136, 139))


def _txt(x):
    return x.decode("utf-8", "replace") if isinstance(x, bytes) else (x or "")


def _impeller_run(cmd, timeout_s):
    """один вызов impeller.py: один поток BLAS/OpenMP (колёса идут параллельно, раннер ставит OMP_NUM_THREADS = NPROC); сверх
    timeout_s процесс снимается, rc = "timeout". Процесс снимается с учёта os.wait4: у результата cpu_s (user + sys самого процесса -
    не зависит от загрузки машины чужими процессами, в отличие от настенного времени) и maxrss_MB (пик памяти процесса)"""
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    with tempfile.TemporaryFile() as fo, tempfile.TemporaryFile() as fe:
        p = subprocess.Popen(cmd, stdout=fo, stderr=fe, env=env)
        t_end = time.time() + timeout_s
        while True:
            pid, status, ru = os.wait4(p.pid, os.WNOHANG)
            if pid:
                rc = os.waitstatus_to_exitcode(status)
                break
            if time.time() > t_end:
                p.kill()
                _, status, ru = os.wait4(p.pid, 0)
                rc = "timeout"
                break
            time.sleep(0.25)
        p.returncode = rc if isinstance(rc, int) else -9      # процесс уже снят с учёта: Popen его больше не ждёт
        fo.seek(0)
        fe.seek(0)
        out, err = _txt(fo.read()), _txt(fe.read())
    if rc == "timeout":
        err += f"\n[funnel_l2] снят по тайм-ауту {timeout_s} с"
    cp = subprocess.CompletedProcess(cmd, rc, out, err)
    cp.cpu_s, cp.maxrss_MB = round(ru.ru_utime + ru.ru_stime, 1), round(ru.ru_maxrss / 1024, 1)
    return cp


def _geom_one(st, work, level="coarse", no_mesh=False, timeout_s=WHEEL_TIMEOUT_S):
    od = os.path.join(work, st["id"])
    os.makedirs(od, exist_ok=True)
    t = time.time()
    p = _impeller_run(_impeller_cmd(st, level, od, 1, no_mesh), timeout_s)
    runs = [p]
    extra = dict(step_ok=(p.returncode == 0) or None)
    if _killed(p.returncode):
        # сбой ядра OCC при записи STEP (проба L1 v3, r48_j2860_c4: SIGSEGV при экспорте, без STEP колесо строится) - повтор без
        # STEP; колесо и сетка - в счёт, STEP нет (нужен трёхмерной прочности уровня 3) - пометка step_ok = False
        first = p
        p = _impeller_run(_impeller_cmd(st, level, od, 1, no_mesh, no_step=True), timeout_s)
        runs.append(p)
        extra = dict(step_ok=False, first_rc=first.returncode, first_stderr_tail=first.stderr[-300:],
                     note="первый запуск убит сигналом; повтор без STEP")
    cpu = [getattr(x, "cpu_s", None) for x in runs]
    rss = [getattr(x, "maxrss_MB", None) for x in runs]
    return st["id"], dict(rc=p.returncode, seconds=round(time.time() - t, 1),
                          cpu_s=(round(sum(cpu), 1) if None not in cpu else None),
                          maxrss_MB=(max(rss) if None not in rss else None), level=level, no_mesh=no_mesh, timeout_s=timeout_s,
                          summary=_impeller_summary(od), stderr_tail=(p.stderr[-600:] if p.returncode else ""), **extra)


def wheel_flags(stages):
    """предсказание предупреждений impeller.py по одномерной увязке (impeller.Impeller без Gmsh, ~0,02 с на колесо; те же аргументы,
    что у вызова --case custom): M1s,отн > WARN_M1S_REL или D1s/D2 > WARN_D1S_D2 - first (такие колёса - первыми в пуле: трансзвуковой
    или очень большой вход - кандидаты на долгую сетку и тайм-аут; поставленные первыми, они не удлиняют хвост части). Колесо, которое
    не увязывается (исключение), - тоже first (отказ быстрый). Возврат: ({id: флаги}, причина, если impeller.py не импортируется)"""
    try:
        gdir = os.path.dirname(IMPELLER)
        if gdir not in sys.path:
            sys.path.append(gdir)                   # в конец: модули папки geom не заслоняют уже найденные
        import impeller as IMP                      # noqa: E402 - numpy, scipy, cantera (gtu_explore); Gmsh не нужен
    except Exception as e:                          # noqa: BLE001 - без предсказания порядок прежний
        return {}, f"impeller.py не импортируется: {type(e).__name__}: {e}"
    out = {}
    for st in stages:
        a = st["args"]
        over = dict(Z=a["z"], D1s=a["d1s"], nu=a["nu"], b2=a["b2"], beta2b=a["beta2b"], gap=a["gap"])
        if a.get("no_splitters"):
            over["splitters"] = False
        if a.get("double_sided"):
            over["double_sided"] = True
        try:
            d1 = IMP.Impeller(a["m"], a["pr"], a["rpm"], a["d2"], T01=a["t01"], p01=a["p01"], **over).d1
            m1, dd = float(d1["M1s_rel"]), float(d1["D1s_D2"])
            why = [x for x, bad in ((f"M1s,отн {m1:.3f} > {WARN_M1S_REL}", m1 > WARN_M1S_REL),
                                    (f"D1s/D2 {dd:.3f} > {WARN_D1S_D2}", dd > WARN_D1S_D2)) if bad]
            out[st["id"]] = dict(M1s_rel=round(m1, 4), D1s_D2=round(dd, 4), first=bool(why), why=why)
        except Exception as e:                      # noqa: BLE001
            out[st["id"]] = dict(first=True, why=[f"одномерная увязка не прошла: {type(e).__name__}: {str(e)[:200]}"])
    return out, None


def run_geom(stages, work, workers, level="coarse", no_mesh=False, timeout_s=WHEEL_TIMEOUT_S):
    with ThreadPoolExecutor(max(1, workers)) as ex:
        return dict(ex.map(lambda st: _geom_one(st, work, level, no_mesh, timeout_s), stages))


def fea_preflight(disks):
    """что помешает disk.py ещё до счёта: нет ccx; нет scipy при профиле pchip (так на AWS пропали все 416 случаев CalculiX уровня 1 v3,
    прогон 20261203T204203Z-0c9f: ModuleNotFoundError scipy в контейнере). Возврат - список причин (пустой - можно считать)"""
    import importlib.util
    import shutil
    bad = []
    if disks and shutil.which("ccx") is None:
        bad.append("нет ccx (apt-get install -y calculix-ccx)")
    if any(d["case"].get("profile_interp") == "pchip" for d in disks) and importlib.util.find_spec("scipy") is None:
        bad.append("нет scipy, а профили дисков - pchip (disk.py: scipy.interpolate.PchipInterpolator)")
    return bad


def _fea_one(it, work):
    try:
        return it["id"], run_disk(it["case"], os.path.join(work, it["case"]["name"]))
    except Exception as e:                               # noqa: BLE001 - отказ ccx записывается, часть не рушится
        return it["id"], dict(error=f"{type(e).__name__}: {e}")


def run_fea(disks, work, workers):
    with ThreadPoolExecutor(max(1, workers)) as ex:
        return dict(ex.map(lambda it: _fea_one(it, work), disks))


def su2_mesh_bl():
    """ворота mesh_bl (make_jobs_l23.py): есть ли в командах SU2 шаг пристенного призматического слоя bl_inflate.py - по самим
    командам su2_commands для придуманной ступени, а не по флагу"""
    st = dict(id="gate_probe", args=dict(m=1.0, pr=2.0, rpm=1e4, d2=0.3, z=9, b2=0.02, beta2b=40.0, d1s=0.2, nu=0.4, gap=3e-4,
                                         t01=T0_ISO, p01=P0_ISO))
    name = os.path.basename(BL_INFLATE)
    return any(name in os.path.basename(str(x)) for c in su2_commands(st, "coarse", "/w", "/o", 64, 60.0) for x in c)


def su2_commands(st, level, work, out, nproc, job_max_min, base_strategy=None, n_stage_left=1, pfracs=None):
    """команды одной ступени: сетка impeller.py (все ядра) -> char_points.py run (база + точки линии частоты на сетке level)"""
    geo = os.path.join(work, st["id"] + "_" + level)
    pf = pfracs or PFRACS[level]
    npp = max(1, int(nproc) // len(pf))
    budget = max(20, int(job_max_min / max(1, n_stage_left)))
    c1 = _impeller_cmd(st, level, geo, nproc)
    c2 = [sys.executable, CHAR, "run", "--case", "custom", "--level", level, "--geom-out", geo, "--label", st["id"],
          "--pfracs", ",".join(map(str, pf)), "--base-pfrac", "0.75", "--np-per-point", str(npp), "--point-iter", str(POINT_ITER[level]),
          "--point-pramp", "300", "--time-limit", str(budget * 60), "--work", os.path.join(work, "runs_" + st["id"]),
          "--out", os.path.join(out, st["id"])]
    c2 += (["--base-strategy", base_strategy] if base_strategy else ["--base-plan", "smoke075"])
    return [c1, c2]


def run_su2(stages, work, out, nproc, job_max_min, level, base_strategy, dry, pfracs=None):
    res, t_start = {}, time.time()
    for k, st in enumerate(stages):
        left = max(1.0, job_max_min - (time.time() - t_start) / 60 - 10)
        cmds = su2_commands(st, level, work, out, nproc, left, base_strategy, len(stages) - k, pfracs)
        if dry:
            res[st["id"]] = dict(dry=True, commands=[" ".join(shlex.quote(x) for x in c) for c in cmds])
            continue
        rc, t = [], time.time()
        for c in cmds:
            p = subprocess.run(c, capture_output=True, text=True)
            rc.append(p.returncode)
            if p.returncode:
                break
        summ = sorted(glob.glob(os.path.join(out, st["id"], "**", "char_summary.json"), recursive=True))
        res[st["id"]] = dict(rc=rc, seconds=round(time.time() - t, 1), level=level, char_summary=(os.path.relpath(summ[-1], out) if summ else None))
    return res


def mine(doc, shards, shard_list):
    return [v for v in doc["variants"] if v.get("slot", v["div_rank"] - 1) % shards in shard_list]


def parse_shards(spec, shards):
    if spec in ("all", "*"):
        return list(range(shards))
    out = set()
    for part in str(spec).split(","):
        if "-" in part:
            a, b = part.split("-"); out.update(range(int(a), int(b) + 1))
        elif part.strip():
            out.add(int(part))
    bad = [k for k in out if not 0 <= k < shards]
    if bad:
        raise ValueError(f"части {bad} вне 0..{shards - 1}")
    return sorted(out)


def _max_child_rss_mb():
    """наибольший пик памяти завершённого дочернего процесса (impeller.py, ccx) за время этого процесса, МБ (Linux: ru_maxrss в КБ)"""
    return round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024, 1)


def _write_part(a, whats, k, vs, results, seconds, extra=None):
    part = dict(level=2, cases=os.path.basename(a.cases), cases_sha256=_sha(a.cases), shard=k, shards=a.shards,
                variants=[v["key"] for v in vs], date=_today(),
                finished_utc=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%fZ"),
                nproc=a.workers, code_sha256=code_sha(), results=results)
    part.update(extra or {})
    part["seconds"] = round(seconds, 1)
    part["max_child_rss_MB"] = _max_child_rss_mb()
    tag = (f"_st{a.stage}" if a.stage else "") + (f"_{a.tag}" if a.tag else "")
    name = f"funnel_l2_{'-'.join(whats)}_{a.level}{tag}_s{k:02d}of{a.shards}.json"
    with open(os.path.join(a.out, name), "w", encoding="utf-8") as fh:
        json.dump(part, fh, ensure_ascii=False, indent=1)
    print(os.path.join(a.out, name), part["seconds"], "с")


def _run_pooled(a, doc, whats, shards, work):
    """geom и fea всех частей задачи - один пул из a.workers потоков: колёса (дольше) ставятся первыми - среди них сначала колёса с
    предсказанными предупреждениями impeller.py (wheel_flags), затем диски; часть пишется, как только готовы все её колёса и диски
    (порядок ключей в части - как в файле заданий)"""
    t0 = time.time()
    tmo = getattr(a, "wheel_timeout", None) or WHEEL_TIMEOUT_S
    per, tasks = {}, []
    flags, flags_err = ({}, None)
    if "geom" in whats:
        flags, flags_err = wheel_flags([s for k in shards for v in mine(doc, a.shards, [k]) for s in v["stages"]])
    for k in shards:
        vs = mine(doc, a.shards, [k])
        order = dict(geom=[s["id"] for v in vs for s in v["stages"]], fea=[d["id"] for v in vs for d in v["disks"]])
        per[k] = dict(vs=vs, order=order, got={w: {} for w in whats}, left=0)
        if "geom" in whats:
            tasks += [(k, "geom", s) for v in vs for s in v["stages"]]
        if "fea" in whats:
            tasks += [(k, "fea", d) for v in vs for d in v["disks"]]
    # устойчиво: колёса с предупреждениями, прочие колёса, диски; внутри - порядок частей и файла заданий
    tasks.sort(key=lambda x: (0 if x[1] == "geom" else 1, 0 if x[1] == "geom" and (flags.get(x[2]["id"]) or {}).get("first") else 1))
    for k, _, _ in tasks:
        per[k]["left"] += 1

    def done(k):
        p = per[k]
        res = {w: {x: p["got"][w][x] for x in p["order"][w]} for w in whats}
        extra = dict(pooled=True)
        if "geom" in whats:
            extra["wheel_priority"] = dict(rule=f"первыми - колёса с предсказанными предупреждениями impeller.py (M1s,отн > {WARN_M1S_REL}, "
                                                f"D1s/D2 > {WARN_D1S_D2}; funnel_l2.wheel_flags)", error=flags_err,
                                           first=[x for x in p["order"]["geom"] if (flags.get(x) or {}).get("first")],
                                           flags={x: flags[x] for x in p["order"]["geom"] if x in flags})
        _write_part(a, whats, k, p["vs"], res, time.time() - t0, extra)

    for k in shards:
        if per[k]["left"] == 0:
            done(k)
    with ThreadPoolExecutor(max(1, a.workers)) as ex:
        futs = {(ex.submit(_geom_one, it, work, a.level, a.no_mesh, tmo) if w == "geom" else ex.submit(_fea_one, it, work)):
                (k, w, it["id"]) for k, w, it in tasks}
        for f in as_completed(futs):
            k, w, key = futs[f]
            try:
                _, res = f.result()
            except Exception as e:                # noqa: BLE001 - сбой обвязки одного колеса или диска не рушит части машины
                res = dict(error=f"{type(e).__name__}: {e}")
                if w == "geom":
                    res["rc"] = "error"
            per[k]["got"][w][key] = res
            per[k]["left"] -= 1
            if per[k]["left"] == 0:
                done(k)


def run(a):
    doc = json.load(open(a.cases, encoding="utf-8"))
    whats = a.what.split(",")
    shards = parse_shards(a.shard, a.shards)
    if "su2" in whats and a.base_strategy and not a.dry and not os.path.exists(a.base_strategy):
        # заглушка plan_sweep_WINNER.json до вердикта перебора разгона (ворота jobs_l2.json): отказ сразу, а не после сетки и базы
        raise SystemExit(f"нет стратегии разгона {a.base_strategy}: подставить план-победитель перебора (make_jobs_l23.py --sweep-plan)")
    if "fea" in whats:
        bad = fea_preflight([d for k in shards for v in mine(doc, a.shards, [k]) for d in v["disks"]])
        if bad:                                   # отказ до счёта: иначе все диски части уйдут в error и машина отработает впустую
            raise SystemExit("CalculiX не готов: " + "; ".join(bad))
    work = a.work or tempfile.mkdtemp(prefix="l2_")
    os.makedirs(a.out, exist_ok=True)
    if "su2" not in whats:
        _run_pooled(a, doc, whats, shards, work)
        return 0
    for k in shards:                              # su2: ступень занимает все ядра - части по очереди
        vs = mine(doc, a.shards, [k])
        res, t = {}, time.time()
        if "geom" in whats:
            res["geom"] = run_geom([s for v in vs for s in v["stages"]], work, a.workers, a.level, a.no_mesh,
                                   getattr(a, "wheel_timeout", None) or WHEEL_TIMEOUT_S)
        if "fea" in whats:
            res["fea"] = run_fea([d for v in vs for d in v["disks"]], work, a.workers)
        sts = [s for v in vs for s in v["stages"] if a.stage is None or s["stage_n"] == a.stage]
        pf = [float(x) for x in a.pfracs.split(",")] if a.pfracs else None
        res["su2"] = run_su2(sts, work, a.out, a.workers, a.job_max_min, a.level, a.base_strategy, a.dry, pf)
        _write_part(a, whats, k, vs, res, time.time() - t, dict(stage=a.stage, pfracs=pf, tag=a.tag))
    return 0


# =========================================================================== merge
def _stderr_last(y, n=300):
    """причина отказа колеса - последняя непустая строка stderr_tail части (impeller.py пишет её последней: «ОТКАЗ <code> [<kind>]:
    ...»; тайм-аут - пометка funnel_l2 «снят по тайм-ауту»; сбой обвязки пула - поле error), не длиннее n символов; нет - пустая"""
    lines = [s.strip() for s in str(y.get("stderr_tail") or y.get("error") or "").splitlines() if s.strip()]
    if not lines:
        return ""
    s = lines[-1]
    return s if len(s) <= n else s[:n - 1] + "…"


def _geom_row(y):
    """сводка колеса для итога: код, время, STEP, окружная скорость, число Маха на входе, узлы сетки, предупреждения impeller.py; у
    отказа - причина (stderr_last: последняя строка stderr impeller.py)"""
    s = y.get("summary") or {}
    out = dict(rc=y.get("rc"), seconds=y.get("seconds"), step_ok=y.get("step_ok"))
    for k in ("U2", "M1s_rel", "mesh_nodes", "warnings"):
        out[k] = round(s[k], 4) if isinstance(s.get(k), float) else s.get(k)
    if y.get("rc") != 0 and _stderr_last(y):
        out["stderr_last"] = _stderr_last(y)
    return out


def _variant_fp(v):
    """отпечаток варианта файла заданий для повторного счёта (merge --rerun-cases): колёса (id, аргументы impeller.py) и диски (id,
    задание disk.py, чувствительность) - без slot (место в списке подмножества)"""
    return json.dumps(dict(stages=[[s["id"], s["args"]] for s in v["stages"]],
                           disks=[[d["id"], d["case"], d.get("sens"), d.get("of")] for d in v["disks"]]), sort_keys=True)


def _rel_diff(a, b):
    """относительная разница двух чисел итога (None = бесконечный ресурс: совпадает только с None)"""
    if a is None or b is None:
        return 0.0 if a is None and b is None else math.inf
    return abs(float(a) - float(b)) / max(abs(float(a)), abs(float(b)), 1e-12)


def _as_list(x):
    return [] if x is None else ([x] if isinstance(x, str) else list(x))


def _expected_ids(doc, shards, k, w, stage=None):
    """что должно быть в части k вида w по файлу заданий (деление mine - одно)"""
    vs = mine(doc, shards, [k])
    if w == "fea":
        return [d["id"] for v in vs for d in v["disks"]]
    return [s["id"] for v in vs for s in v["stages"] if w != "su2" or stage is None or s["stage_n"] == stage]


def _stage_fp(doc):
    """отпечаток колёс файла заданий: {вариант: [(id колеса, аргументы impeller.py)]} - колёса прежнего прогона годятся, только если
    он совпал"""
    return {v["key"]: [(s["id"], json.dumps(s["args"], sort_keys=True)) for s in v["stages"]] for v in doc["variants"]}


def _gather(dirs, doc, cases_sha, shards, whats, lost, unreadable, superseded, src):
    """части уровня 2 из папок задач: без _lost/ (неполные попытки после прерывания спота); часть, найденная несколько раз, - последняя
    завершённая (полная по файлу заданий; порядок - finished_utc части, у частей без него - время файла); две завершённые с одним
    временем и разным содержанием - отказ. cases_sha - sha256 файла заданий или набор допустимых (у колёс прежнего прогона - версии
    файла заданий с теми же колёсами, _stage_fp сверен в merge)"""
    cases_sha = {cases_sha} if isinstance(cases_sha, str) else set(cases_sha)
    cand = {}
    for base in dirs:
        for p in sorted(glob.glob(os.path.join(base, "**", "funnel_l2_*.json"), recursive=True)):
            rel = os.path.relpath(p, base)
            if "_lost" in rel.split(os.sep)[:-1] or os.path.basename(os.path.normpath(base)) == "_lost":
                # runs/<run_id>/_lost/a<N>/<задача>/ - что успела выгрузить потерянная попытка; нужна именно она - --in прямо в её папку
                # (runs/<run_id>/_lost/a<N>/<задача>); и сам runs/<run_id> и runs/<run_id>/_lost в --in её не подмешивают
                lost.append(os.path.join(os.path.basename(os.path.normpath(base)), rel))
                continue
            try:
                d = json.load(open(p, encoding="utf-8"))
            except (OSError, ValueError) as e:      # обрезанная выгрузка - не часть
                unreadable.append(f"{_where(p)}: {type(e).__name__}")
                continue
            if not isinstance(d, dict) or d.get("level") != 2 or d.get("shards") != shards:
                continue
            for w in whats:
                if w not in (d.get("results") or {}):
                    continue
                if d.get("cases_sha256") not in cases_sha:
                    raise SystemExit(f"часть {p} посчитана по другому файлу заданий (sha256 {str(d.get('cases_sha256'))[:12]})" +
                                     (" (колёса прежнего прогона - --geom-cases; повторный счёт подмножества - --rerun-in, --rerun-cases)"
                                      if src == "main" and w == "geom" else
                                      " (--geom-cases: версия файла заданий, по которой шёл прогон, - например git show <коммит>:<путь>)"
                                      if src == "geom" else
                                      " (--rerun-cases: подмножество заданий, по которому шёл повторный счёт)" if src == "rerun" else ""))
                stage = d.get("stage") if w == "su2" else None
                pk = (w, d["shard"], stage, d.get("tag", "") if w == "su2" else "")
                full = set(_expected_ids(doc, shards, d["shard"], w, stage)) <= set(d["results"][w])
                cand.setdefault(pk, []).append(dict(order=(full, d.get("finished_utc") or "", os.path.getmtime(p)), path=p, d=d, full=full))
    parts = {}
    for pk, lst in cand.items():
        lst.sort(key=lambda x: x["order"])
        best = lst[-1]
        same = [x for x in lst[:-1] if x["order"] == best["order"] and x["d"]["results"][pk[0]] != best["d"]["results"][pk[0]]]
        if same:
            raise SystemExit(f"часть {pk[1]} ({pk[0]}) найдена дважды с разным содержанием и одним временем: {same[0]['path']}, {best['path']}")
        if len(lst) > 1:
            superseded.append(dict(part=f"{pk[0]}:s{pk[1]}" + (f":st{pk[2]}" if pk[2] else "") + (f":{pk[3]}" if pk[3] else ""), source=src,
                                   kept=_where(best["path"]), kept_complete=best["full"], dropped=[_where(x["path"]) for x in lst[:-1]]))
        parts[pk] = best["d"]
    return parts


SENS_COLUMNS = {
    "T_rim_upper": dict(key="upper_bound",
                        rule=("чувствительность: диски осевых ступеней с ободом при температуре лопатки (*_upper) вместо «a» - прочность "
                              "варианта (запас при 120 %, ресурс) при верхней границе температуры обода; перепад ступицы "
                              f"{T_HUB_DROP:.0f} K сохранён, так что это граница температуры обода, а не самое тяжёлое поле диска "
                              "(изотермический диск при T лопатки тяжелее); replaced - только заменённые диски; в вердикт и отбор не входит"),
                        note=("при верхней границе температуры обода дисков осевых ступеней (обод = T лопатки, ступица -"
                              f"{T_HUB_DROP:.0f} K) прочность не проходит: {{replaced}} - чувствительность, не отказ")),
    "bore": dict(key="bore_sens",
                 rule=(f"чувствительность: диски осевых ступеней с отверстием {R_BORE:g} R под сквозной вал или стяжку (*_bore, профиль "
                       "уровня 1 без бобышки, обод «a») вместо сплошного - прочность варианта, если сквозь диск идёт вал или стяжка; "
                       "replaced - только заменённые диски; в вердикт и отбор не входит"),
                 note=(f"с отверстием {R_BORE:g} R под сквозной вал или стяжку (профиль уровня 1 без бобышки) прочность не проходит: "
                       "{replaced}; σθ,ср / σ_d: {hoop} - такому ротору нужна бобышка отверстия (прибавка массы) или сплошной диск с "
                       "цапфами на фланцах; чувствительность, не отказ")),
    "iso": dict(key="isothermal", burst_tol=SENS_BURST_TOL,
                rule=("чувствительность: диски осевых ступеней изотермические при T обода «a» (*_iso) - поле температур уровня 1 "
                      "(strength_l1.disc_axial проверяет весь диск при T обода), без перепада ступицы уровня 2 (оценка frame3). Запас при "
                      "120 % у такого диска - запас уровня 1 (у спроектированных по разрушению - 1,0 по построению; допуск этой колонки "
                      f"SENS_BURST_TOL {SENS_BURST_TOL:g} - шум решения), сведения - ресурс. "
                      "Термическое сжатие горячего обода, которое в вердикте снимает часть напряжений у обода, здесь нет; под ползучестью "
                      "оно релаксирует (disk.py, creep.note). replaced - только заменённые диски; в вердикт и отбор не входит"),
                note=("изотермический диск при T обода (поле уровня 1, без перепада ступицы) прочность не проходит: {replaced} - вердикт "
                      f"держится на перепаде ступицы {T_HUB_DROP:.0f} K (оценка frame3; под ползучестью термические напряжения "
                      "релаксируют); чувствительность, не отказ")),
}


def _sens_column(res, main, sens, kind, burst_tol=0.0):
    """колонка чувствительности kind: диски вердикта, у которых есть диск-чувствительность kind, заменены им, прочие - как в вердикте;
    прочность варианта по тем же правилам (PASS). replaced - запас и ресурс только заменённых дисков (меньшее по варианту может
    давать диск, которого чувствительность не касается). burst_tol - допуск запаса (только isothermal). Нет дисков kind - None"""
    sub = {d["of"]: x for x, d in sens.items() if d["sens"] == kind}
    if not sub:
        return None
    fu = [res[sub.get(x, x)] for x in main]
    bu = [y.get("burst_margin_120") for y in fu if y.get("burst_margin_120") is not None]
    lu = [y.get("life_local_h") for y in fu if y.get("life_local_h") is not None]
    ok = not (any("error" in y for y in fu) or len(bu) < len(fu))
    rep = {x.split(":", 1)[1]: res[x] for x in sorted(sub.values())}
    rb = {k: y["burst_margin_120"] for k, y in rep.items() if y.get("burst_margin_120") is not None}
    rl = {k: y["life_local_h"] for k, y in rep.items() if y.get("life_local_h") is not None}
    b_min = PASS["burst_120_min"] - burst_tol
    return dict(burst_120_min=min(bu) if bu else None, life_h_min=min(lu) if lu else None,
                pass_strength=bool(ok and (not bu or min(bu) >= b_min) and (not lu or min(lu) >= PASS["life_h_min"])),
                replaced=dict(discs=list(rep), burst_120=rb, life_h=rl, burst_120_min=min(rb.values()) if rb else None,
                              life_h_min=min(rl.values()) if rl else None,
                              pass_strength=bool(not any("error" in y for y in rep.values()) and len(rb) == len(rep)
                                                 and all(b >= b_min for b in rb.values())
                                                 and all(t >= PASS["life_h_min"] for t in rl.values()))))


def _num(x, n):
    return "-" if x is None else (f"{x:.{n}f}" if isinstance(x, float) else str(x))


def _fmt_replaced(c):
    """текст пометки колонки: запас и ресурс заменённых дисков, рядом - меньшее по варианту"""
    rp = c["replaced"]
    disc = ", ".join(f"{k} запас {_num(rp['burst_120'].get(k), 3)}, ресурс {_num(rp['life_h'].get(k), 0)} ч" for k in rp["discs"])
    return f"{disc} (меньшее по варианту: запас {_num(c['burst_120_min'], 3)}, ресурс {_num(c['life_h_min'], 0)} ч)"


def merge(a):
    doc = json.load(open(a.cases, encoding="utf-8"))
    whats = a.what.split(",")
    lost, unreadable, superseded, problems = [], [], [], []
    # --geom-cases - один файл заданий прежнего прогона или несколько версий одного файла (например, текущая и та, что была в клоне
    # ветки при запуске: git show <коммит>:<путь>); у каждой колёса и аргументы impeller.py должны совпасть с --cases
    geom_cases = _as_list(getattr(a, "geom_cases", None))
    geom_in = _as_list(getattr(a, "geom_in", None))
    if bool(geom_cases) != bool(geom_in):
        raise SystemExit("--geom-in и --geom-cases задаются вместе")
    geom_doc, geom_shards = None, getattr(a, "geom_shards", None) or a.shards
    if geom_cases:
        if "geom" not in whats:
            raise SystemExit("--geom-in без geom в --what")
        fa = _stage_fp(doc)
        for gc in geom_cases:
            gd = json.load(open(gc, encoding="utf-8"))
            fb = _stage_fp(gd)
            diff = sorted(k for k in set(fa) | set(fb) if fa.get(k) != fb.get(k))
            if diff:                              # колёса прежнего прогона - только при тех же колёсах и аргументах impeller.py
                raise SystemExit(f"колёса в {os.path.basename(gc)} и {os.path.basename(a.cases)} разные: {diff[:5]}")
            geom_doc = geom_doc or gd
    # повторный счёт подмножества вариантов (--rerun-in, --rerun-cases; make_jobs_l23.py --only-keys): варианты подмножества должны
    # совпасть с --cases (колёса, аргументы impeller.py, задания дисков); колёса этих вариантов - из повторного счёта, прочность - из
    # основного прогона, повтор прочности - сверка
    rerun_cases = getattr(a, "rerun_cases", None)
    rerun_in = _as_list(getattr(a, "rerun_in", None))
    if bool(rerun_cases) != bool(rerun_in):
        raise SystemExit("--rerun-in и --rerun-cases задаются вместе")
    rerun_doc, rerun_parts, rerun_keys = None, {}, []
    rerun_shards = getattr(a, "rerun_shards", None) or a.shards
    if rerun_cases:
        if "geom" not in whats:
            raise SystemExit("--rerun-in без geom в --what: повторный счёт заменяет колёса")
        rerun_doc = json.load(open(rerun_cases, encoding="utf-8"))
        by_key = {v["key"]: v for v in doc["variants"]}
        rerun_keys = [v["key"] for v in rerun_doc["variants"]]
        if not rerun_keys or len(set(rerun_keys)) != len(rerun_keys):
            raise SystemExit(f"{os.path.basename(rerun_cases)}: вариантов нет или они задвоены")
        bad = [k for k, v in zip(rerun_keys, rerun_doc["variants"]) if k not in by_key or _variant_fp(v) != _variant_fp(by_key[k])]
        if bad:
            raise SystemExit(f"варианты {bad[:5]} в {os.path.basename(rerun_cases)} и {os.path.basename(a.cases)} разные или их нет в "
                             "--cases: повторный счёт годится, только если колёса и диски те же")
        r_whats = [w for w in ("geom", "fea") if w in whats]
        rerun_parts = _gather(rerun_in, rerun_doc, _sha(rerun_cases), rerun_shards, r_whats, lost, unreadable, superseded, "rerun")
        for w in r_whats:
            have = {pk[1] for pk in rerun_parts if pk[0] == w}
            miss = [k for k in range(rerun_shards) if k not in have]
            if miss and (w == "geom" or have):        # повтор прочности не обязателен (нет ни одной части - сверки нет), неполный - отказ
                problems.append(f"повторный счёт {w}: нет частей {miss}")
    # ключ части: (что, номер части, ступень, метка половины точек) - у su2 уровня 3 на часть несколько задач
    main_whats = [w for w in whats if not (geom_doc and w == "geom")]
    parts = _gather(_as_list(a.inp), doc, _sha(a.cases), a.shards, main_whats, lost, unreadable, superseded, "main")
    if geom_doc:
        gparts = _gather(geom_in, geom_doc, {_sha(x) for x in geom_cases}, geom_shards, ["geom"], lost, unreadable, superseded, "geom")
        parts.update(gparts)
    for w in whats:
        S = geom_shards if (geom_doc and w == "geom") else a.shards
        have = {pk[1] for pk in parts if pk[0] == w}
        miss = [k for k in range(S) if k not in have]
        if miss:
            problems.append(f"{w}: нет частей {miss}")
    # один отпечаток кода: на каждый вид; колёса прежнего прогона (--geom-in) и повторный счёт (--rerun-in) - свой код, проверяемый
    # совпадением колёс (у повтора - и сверкой прочности)
    code_by = {}
    for pk, d in parts.items():
        code_by.setdefault("geom" if (geom_doc and pk[0] == "geom") else "main", set()).add(json.dumps(d.get("code_sha256"), sort_keys=True))
    for d in rerun_parts.values():
        code_by.setdefault("rerun", set()).add(json.dumps(d.get("code_sha256"), sort_keys=True))
    for grp, cs in code_by.items():
        if len(cs) > 1:
            problems.append(f"части посчитаны разным кодом ({len(cs)} отпечатка code_sha256" +
                            {"geom": ", колёса прежнего прогона", "rerun": ", повторный счёт"}.get(grp, "") + ")")
    unchecked_what = ("прочность колеса компрессора", "прочность керамического колеса")
    got = {w: {} for w in whats}
    for pk, d in parts.items():
        w = pk[0]
        for key, r in d["results"][w].items():
            if w == "su2":                    # половины точек одной ступени (метки a, b) складываются
                got[w].setdefault(key, []).append(dict(r, tag=pk[3]))
                continue
            if key in got[w]:
                problems.append(f"{w}: {key} задвоен")
            got[w][key] = r
    rgot = {w: {} for w in ("geom", "fea")}
    for pk, d in rerun_parts.items():
        for key, r in d["results"][pk[0]].items():
            if key in rgot[pk[0]]:
                problems.append(f"повторный счёт {pk[0]}: {key} задвоен")
            rgot[pk[0]][key] = r
    rerun_set = set(rerun_keys)
    fea_cmp, fea_bad, geom_replaced = [], [], []
    rows = []
    for v in doc["variants"]:
        exp = dict(geom=[s["id"] for s in v["stages"]], su2=[s["id"] for s in v["stages"]], fea=[d["id"] for d in v["disks"]])
        sens = {d["id"]: d for d in v["disks"] if d.get("sens")}
        r = dict(key=v["key"], arch=v["arch"], niche=v["niche"], score_l1=v["score_l1"], eta_th_shaft_pct=v["eta_th_shaft_pct"], fails=[],
                 notes=[])
        if v.get("rotor_join"):
            r["rotor_join"] = v["rotor_join"]
        for w in whats:
            gone = [x for x in exp[w] if x not in got[w]]
            if gone:
                problems.append(f"{w}: потеряны {gone}")
        if "geom" in whats:
            src_geom = got["geom"]
            if v["key"] in rerun_set:            # колёса варианта - из повторного счёта
                src_geom = rgot["geom"]
                gone_r = [x for x in exp["geom"] if x not in rgot["geom"]]
                if gone_r:
                    problems.append(f"повторный счёт geom: потеряны {gone_r}")
                geom_replaced += [x for x in exp["geom"] if x in rgot["geom"]]
                r["rerun"] = dict(geom="повторный счёт (--rerun-in)", was={x: _geom_row(got["geom"].get(x) or {}) for x in exp["geom"]})
            g = [src_geom.get(x) or {} for x in exp["geom"]]
            r["geom_ok"] = all(x.get("rc") == 0 for x in g)
            if not r["geom_ok"]:
                # причина - последняя строка stderr impeller.py («ОТКАЗ <code> [<kind>]: ...») рядом с кодом
                r["fails"].append("геометрия колеса не построена: " + ", ".join(
                    f"{x} (код {y.get('rc')}" + (f": {_stderr_last(y)}" if _stderr_last(y) else "") + ")"
                    for x, y in zip(exp["geom"], g) if y.get("rc") != 0))
            # сводка колеса - числа impeller.py (окружная скорость, число Маха на входе, узлы сетки) рядом с итогом
            r["geom"] = {x: _geom_row(y) for x, y in zip(exp["geom"], g)}
            no_step = [x for x, y in zip(exp["geom"], g) if y.get("step_ok") is False]
            if no_step:                       # не отказ уровня 2: колесо построено, STEP нет - для уровня 3 его надо получить
                r["notes"].append(f"STEP не записан (сбой при экспорте, повтор без STEP): {', '.join(no_step)}")
        unchecked = [p["id"] for p in v.get("pending", []) if p["what"] in unchecked_what]
        if unchecked:                         # не отказ: disk.py их не считает (нет свойств материала, нет хрупкого критерия)
            r["strength_unchecked"] = unchecked
            r["notes"].append(f"прочность не проверена (нет свойств материала или критерия): {', '.join(unchecked)}")
        if "fea" in whats:
            res = {x: got["fea"].get(x) or {} for x in exp["fea"]}
            if v["key"] in rerun_set and rgot["fea"]:
                # прочность - основного прогона; повтор того же кода disk.py по тем же заданиям - сверка (RERUN_FEA_REL_TOL)
                gone_f = [x for x in exp["fea"] if x not in rgot["fea"]]
                if gone_f:                            # потеря части повтора - неполнота (не расхождение чисел)
                    problems.append(f"повторный счёт fea: потеряны {gone_f}")
                for x in exp["fea"]:
                    y0, y1 = res[x], rgot["fea"].get(x)
                    if y1 is None:
                        continue
                    if ("error" in y0) != ("error" in y1):
                        fea_bad.append(dict(disc=x, what="error", main=y0.get("error"), rerun=y1.get("error")))
                        continue
                    for k in ("burst_margin_120", "life_local_h"):
                        dd = _rel_diff(y0.get(k), y1.get(k))
                        fea_cmp.append(dd)
                        if dd > RERUN_FEA_REL_TOL:
                            fea_bad.append(dict(disc=x, what=k, main=y0.get(k), rerun=y1.get(k), rel=(dd if math.isfinite(dd) else None)))
                r["rerun"]["fea_same"] = (None if gone_f else not any(b["disc"] in exp["fea"] for b in fea_bad))
            main = [x for x in exp["fea"] if x not in sens]
            f = [res[x] for x in main]
            bm = [x.get("burst_margin_120") for x in f if x.get("burst_margin_120") is not None]
            life = [x.get("life_local_h") for x in f if x.get("life_local_h") is not None]
            r["fea"] = {x.split(":", 1)[1]: {k: (round(y[k], 3) if isinstance(y.get(k), float) and y[k] < 1e9 else y.get(k))
                                              for k in ("burst_margin_120", "life_local_h", "vm_max_MPa", "error") if k in y}
                        for x, y in res.items()}
            r["burst_120_min"] = min(bm) if bm else None
            r["life_h_min"] = min(life) if life else None
            if any("error" in x for x in f) or len(bm) < len(f):
                r["fails"].append("CalculiX не посчитал часть дисков")
            if bm and min(bm) < PASS["burst_120_min"]:
                r["fails"].append(f"запас по разрушению при 120 % {min(bm):.2f} < {PASS['burst_120_min']}")
            if life and min(life) < PASS["life_h_min"]:
                r["fails"].append(f"ресурс по ползучести {min(life):.0f} ч < {PASS['life_h_min']:.0f}")
            hoop = {d["id"]: d["case"]["design"]["hoop_over_sigma_d"] for d in v["disks"]
                    if (d["case"].get("design") or {}).get("hoop_over_sigma_d")}
            strength_failed = any(x.startswith(("запас", "ресурс", "CalculiX")) for x in r["fails"])
            for kind, col in SENS_COLUMNS.items():
                c = _sens_column(res, main, sens, kind, col.get("burst_tol", 0.0))
                if c is None:
                    continue
                if kind == "bore":
                    c["hoop_over_sigma_d"] = {x.split(":", 1)[1]: hoop[x] for x in sens if sens[x]["sens"] == kind and x in hoop}
                r[col["key"]] = c
                if not c["pass_strength"] and not strength_failed:
                    r["notes"].append(col["note"].format(replaced=_fmt_replaced(c),
                                                         hoop=", ".join(f"{k} {h}" for k, h in (c.get("hoop_over_sigma_d") or {}).items())))
            # сборный ротор (стяжка): вердикт по сплошному диску турбины газогенератора верен, только если стяжка заканчивается в цапфе
            # диска (решение 04.12.2026, рекомендуемое); стяжка сквозь диск - диск *_bore, его итог рядом (ограничение уровню 3)
            tb = next((x for x in sens if sens[x]["sens"] == "bore" and sens[x]["of"].endswith(":turb_disc")), None)
            if v.get("rotor_join") == "сборный" and tb:
                y = res[tb]
                ok_b = (y.get("burst_margin_120") or 0) >= PASS["burst_120_min"] and (y.get("life_local_h") is None or
                                                                                    y["life_local_h"] >= PASS["life_h_min"])
                r["tie_bolt"] = dict(stub_end_required=not ok_b, turb_disc_bore=dict(burst_120=y.get("burst_margin_120"),
                                                                                     life_h=y.get("life_local_h")))
                if not ok_b and not strength_failed:
                    r["notes"].append("сборный ротор: вердикт по сплошному диску турбины верен, только если стяжка заканчивается в цапфе "
                                      "диска и не проходит сквозь него; стяжка сквозь диск (turb_disc_bore) - запас "
                                      f"{_num(y.get('burst_margin_120'), 3)}, ресурс {_num(y.get('life_local_h'), 0)} ч, не проходит - ограничение уровню 3")
            # задания прежнего вида (диск вердикта с отверстием): почему запас ниже 1,0 при σ_d уровня 1 - рядом с числом
            low = [x for x in main if (res[x].get("burst_margin_120") or 9) < PASS["burst_120_min"] and hoop.get(x, 1.0) > 1.001]
            if low:
                r["notes"].append("диск осевой ступени с отверстием: σθ,ср / σ_d уровня 1 по равновесию полудиска - " +
                                  ", ".join(f"{x.split(':', 1)[1]} {hoop[x]}" for x in low) +
                                  " (уровень 1 проектирует диск без отверстия: σθ = σ_d)")
        if "su2" in whats:
            s = [got["su2"].get(x) or [] for x in exp["su2"]]
            r["su2_done"] = sum(1 for x in s if any(y.get("char_summary") for y in x))
            if r["su2_done"] < len(s):
                r["fails"].append("SU2: линия частоты не получена у части ступеней (сравнение с одномерной моделью - вручную по char_summary)")
        r["pass"] = not r["fails"]
        if not r["notes"]:
            del r["notes"]
        rows.append(r)
    ok = sorted([r for r in rows if r["pass"]], key=lambda r: -r["score_l1"])
    l3, per_arch = [], Counter()
    for r in ok:
        if per_arch[r["arch"]] < 2 and len(l3) < 10:
            l3.append(r["key"]); per_arch[r["arch"]] += 1
    os.makedirs(a.out_dir, exist_ok=True)
    geom_parts = [d for pk, d in list(parts.items()) + list(rerun_parts.items()) if pk[0] == "geom"]
    no_mesh = any(r.get("no_mesh") for d in geom_parts for r in d["results"]["geom"].values())
    eff_geom = dict(got.get("geom") or {}, **{x: rgot["geom"][x] for x in geom_replaced})   # колёса итога: с заменой повторным счётом
    timeouts = sorted(x for x, y in eff_geom.items() if y.get("rc") == "timeout")
    rerun_block = None
    if rerun_doc:
        if fea_bad:
            problems.append(f"повторный счёт: прочность не совпала с основным прогоном у {len(fea_bad)} значений (допуск "
                            f"{RERUN_FEA_REL_TOL:g} относительно) - разбор: {fea_bad[0]}")
        rerun_block = dict(
            rule=("повторный счёт geom+fea подмножества вариантов (make_jobs_l23.py --only-keys): колёса этих вариантов - из повторного "
                  "счёта, прочность - из основного прогона; повтор прочности тем же кодом disk.py по тем же заданиям - сверка (допуск "
                  f"RERUN_FEA_REL_TOL {RERUN_FEA_REL_TOL:g} относительно; расхождение - неполнота итога). Колёса прочих вариантов - как "
                  "были; код колёс повтора - свой отпечаток (inputs, role «повторный счёт»)"),
            cases=os.path.basename(rerun_cases), sha256=_sha(rerun_cases), select=rerun_doc.get("select"), keys=rerun_keys,
            shards=rerun_shards, geom_replaced=geom_replaced,
            fea_check=(dict(ok=not fea_bad, n_values=len(fea_cmp), max_rel=(max(fea_cmp) if fea_cmp and math.isfinite(max(fea_cmp)) else
                                                                          (None if fea_cmp else 0.0)),
                            tol_rel=RERUN_FEA_REL_TOL, mismatches=fea_bad[:20]) if rgot["fea"] else
                       dict(ok=None, note="прочность в повторном счёте не считалась - сверки нет")))
    out = dict(title="уровень 2: итог", date=_today(), status="оценка" if not problems else "неполно",
               method=("колёса - impeller.py --case custom (STEP" + (", без сетки - локальная проба" if no_mesh else " и сетка канала") +
                       "); диски - disk.py (CalculiX, осесимметричная модель, сетка " + f"{MESH_L2['nr']}×{MESH_L2['nz']}" +
                       "); " + DISC_RULE + "; колонки чувствительности: upper_bound (*_upper), bore_sens (*_bore), isothermal (*_iso); "
                       "SU2 - char_points.py (если задано). Всё - оценка"),
               software=f"python {sys.version.split()[0]}; impeller.py, disk.py (ccx), char_points.py узлов платформы",
               code_sha256=next((d.get("code_sha256") for pk, d in parts.items() if d.get("code_sha256") and not (geom_doc and pk[0] == "geom")),
                                None),
               inputs=[dict(file=os.path.basename(a.cases), sha256=_sha(a.cases), source=doc.get("input"), dirs=[_where(x, 2) for x in _as_list(a.inp)])]
               + ([dict(file=[os.path.basename(x) for x in geom_cases], sha256=[_sha(x) for x in geom_cases], role="колёса прежнего прогона (--geom-in)",
                        dirs=[_where(x, 2) for x in geom_in], shards=geom_shards, stages_same=True,
                        parts_cases_sha256=sorted({d.get("cases_sha256") for pk, d in parts.items() if pk[0] == "geom"}),
                        code_sha256=next((d.get("code_sha256") for pk, d in parts.items() if pk[0] == "geom"), None))] if geom_doc else [])
               + ([dict(file=os.path.basename(rerun_cases), sha256=_sha(rerun_cases), role="повторный счёт (--rerun-in): колёса вариантов keys",
                        keys=rerun_keys, dirs=[_where(x, 2) for x in rerun_in], shards=rerun_shards, variants_same=True,
                        parts_cases_sha256=sorted({d.get("cases_sha256") for d in rerun_parts.values()}),
                        code_sha256=next((d.get("code_sha256") for d in rerun_parts.values() if d.get("code_sha256")), None))] if rerun_doc else [])
               + [dict(part=f"{pk[0]}:s{pk[1]}" + (f":st{pk[2]}" if pk[2] else "") + (f":{pk[3]}" if pk[3] else ""), seconds=d.get("seconds"),
                       nproc=d.get("nproc"), max_child_rss_MB=d.get("max_child_rss_MB"), finished_utc=d.get("finished_utc"))
                  for pk, d in sorted(parts.items(), key=lambda x: str(x[0]))]
               + [dict(part=f"rerun:{pk[0]}:s{pk[1]}", seconds=d.get("seconds"), nproc=d.get("nproc"), max_child_rss_MB=d.get("max_child_rss_MB"),
                       finished_utc=d.get("finished_utc")) for pk, d in sorted(rerun_parts.items(), key=lambda x: str(x[0]))],
               skipped_lost=lost, superseded=superseded, unreadable=unreadable, geom_timeouts=timeouts, whats=whats, shards=a.shards,
               **({"rerun": rerun_block} if rerun_block else {}),
               completeness=dict(ok=not problems, problems=problems), pass_rule=PASS, n=len(rows), n_pass=len(ok),
               **{col["key"]: (dict(rule=col["rule"], n=len(cr), n_pass_strength=sum(1 for r in cr if r[col["key"]]["pass_strength"]))
                               if cr else None)
                  for col in SENS_COLUMNS.values() for cr in [[r for r in rows if col["key"] in r]]},
               tie_bolt=dict(rule=("сборный ротор: вердикт по сплошному диску турбины газогенератора - при стяжке, которая заканчивается в "
                                   "цапфе диска (решение 04.12.2026, рекомендуемое); stub_end_required - стяжка сквозь диск (turb_disc_bore) "
                                   "прочность не проходит: ограничение конструкции уровню 3"),
                             n=sum(1 for r in rows if "tie_bolt" in r),
                             stub_end_required=[r["key"] for r in rows if (r.get("tie_bolt") or {}).get("stub_end_required")]),
               l3_select=l3, l3_rule="прошедшие по убыванию оценки уровня 1, не больше 2 на архетип, до 10 (не меньше 5 - иначе точка остановки)",
               l3_select_strength_unchecked=[r["key"] for r in rows if r["key"] in l3 and r.get("strength_unchecked")],
               strength_unchecked_rule=("колёса из материала без свойств в materials.json (Al) и керамические disk.py не считает: вариант не "
                                        "отсеивается, пометка rows[].strength_unchecked и notes; до уровня 3 - свойства или решение"),
               rows=rows)
    path = os.path.join(a.out_dir, "funnel_l2_results.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print(path, "полнота:", "да" if not problems else problems[:5], "прошли:", len(ok), "на уровень 3:", len(l3))
    return 0 if not problems else 2


def probe(workers=4, input_path=None, top=10, ranks=None, cases_out=None, results_out=None, tmp_root=None, jobs_note=None, mesh=False,
          wheel_timeout=WHEEL_TIMEOUT_S, what="geom,fea"):
    """короткая локальная проба (решение владельца: локально - только пробы): варианты отбора уровня 1 -> задания -> геометрия колёс
    и disk.py, 2 части -> слияние -> итог пробы. По умолчанию - как раньше: отобранные пробой уровня 1 (funnel_l1_top50.json, до 10)
    -> l2_cases_probe_KV-3.json, funnel_l2_probe_results.json, колёса - только STEP (--no-mesh). input_path, ranks (div_rank),
    cases_out, results_out - проба по другому отбору (например, L1 v3) без порчи файлов прежней пробы; mesh - колёса со STEP и сеткой
    coarse, как в задаче AWS (время колеса - для сметы make_jobs_l23.py); tmp_root - где STEP, сетки и рабочие папки (удаляются);
    what="fea" - только диски (disk.py), без колёс: проба прочности по новым заданиям (минуты на 4 ядрах)"""
    if what not in ("geom,fea", "fea"):
        raise ValueError(f"проба: what {what!r} - geom,fea или fea")
    input_path = input_path or os.path.join(HERE, "funnel_l1_top50.json")
    cases = cases_out or os.path.join(HERE, "l2_cases_probe_KV-3.json")
    results_out = results_out or os.path.join(HERE, "funnel_l2_probe_results.json")
    if os.path.abspath(cases) == os.path.abspath(results_out):
        raise ValueError("файл заданий и итог пробы - один путь")
    doc = prepare(input_path, top, cases, ranks=ranks)
    if tmp_root:
        os.makedirs(tmp_root, exist_ok=True)
    tmp = tempfile.mkdtemp(prefix="l2_probe_", dir=tmp_root)
    try:
        t0, load0 = time.time(), [round(x, 1) for x in os.getloadavg()]
        run(argparse.Namespace(cases=cases, what=what, shards=2, shard="all", workers=workers, level="coarse", no_mesh=not mesh,
                               wheel_timeout=wheel_timeout, base_strategy=None, job_max_min=60.0, dry=False, stage=None, pfracs=None,
                               tag="", work=os.path.join(tmp, "w"), out=os.path.join(tmp, "parts")))
        rc = merge(argparse.Namespace(cases=cases, inp=os.path.join(tmp, "parts"), what=what, shards=2, out_dir=tmp))
        r = json.load(open(os.path.join(tmp, "funnel_l2_results.json"), encoding="utf-8"))
        # время по колёсам и дискам - для сметы задач geom+fea (make_jobs_l23.py)
        tm = dict(geom_s={}, geom_cpu={}, geom_rss=[], fea_s=[], rss=[])
        for p in sorted(glob.glob(os.path.join(tmp, "parts", "funnel_l2_*.json"))):
            d = json.load(open(p, encoding="utf-8"))
            pr = d["results"]
            tm["geom_s"].update({k: x.get("seconds") for k, x in pr.get("geom", {}).items() if x.get("seconds") is not None})
            tm["geom_cpu"].update({k: x.get("cpu_s") for k, x in pr.get("geom", {}).items() if x.get("cpu_s") is not None})
            tm["geom_rss"] += [x.get("maxrss_MB") for x in pr.get("geom", {}).values() if x.get("maxrss_MB") is not None]
            tm["fea_s"] += [x.get("seconds") for x in pr.get("fea", {}).values() if x.get("seconds") is not None]
            tm["rss"].append(d.get("max_child_rss_MB"))
        what_geom = ("без колёс" if what == "fea" else "STEP и сетка coarse" if mesh else "STEP без сетки")
        r["timing"] = dict(wall_s=round(time.time() - t0, 1), workers=workers, geom_mesh=bool(mesh) and what != "fea", geom_s=sorted(tm["geom_s"].values()),
                           geom_s_by_wheel=tm["geom_s"], geom_cpu_s_by_wheel=tm["geom_cpu"],
                           geom_maxrss_MB=(max(tm["geom_rss"]) if tm["geom_rss"] else None), fea_disk_s=sorted(tm["fea_s"]),
                           max_child_rss_MB=max((x for x in tm["rss"] if x is not None), default=None), cpu_count=os.cpu_count(),
                           loadavg_1_5_15=dict(start=load0, end=[round(x, 1) for x in os.getloadavg()]),
                           note=(f"настенное время на общем контейнере {workers} потока; колёса - {what_geom}, по одному потоку impeller.py на "
                                 "колесо (время колеса со сбоем STEP - вместе с повтором без STEP); колёса и диски - один пул; "
                                 "geom_cpu_s_by_wheel - процессорное время impeller.py (user + sys, os.wait4): от загрузки машины не "
                                 "зависит, на выделенном ядре близко к настенному; "
                                 "max_child_rss_MB - наибольший пик памяти дочернего процесса (impeller.py, ccx); loadavg - загрузка "
                                 "общего контейнера чужими процессами: при загрузке больше числа ядер время завышено (смета - с запасом)"))
        default = input_path == os.path.join(HERE, "funnel_l1_top50.json")
        r["title"] = (f"уровень 2: короткая локальная проба (отобранные пробой уровня 1; геометрия - {what_geom}, disk.py)" if default else
                      f"уровень 2: короткая локальная проба по {os.path.basename(input_path)} ({doc['n_variants']} вар.; геометрия - "
                      f"{what_geom}, disk.py)")
        r["probe_note"] = (f"локальная проба на {workers} ядрах: колёса - {what_geom}" + ("" if mesh or what == "fea" else " (--no-mesh)") +
                           ", SU2 не считался; полный уровень 2 - задачи AWS " + (jobs_note or "jobs_l2.json по 50 разным слитого уровня 1"))
        r["probe_input"] = dict(file=_rel(input_path), sha256=_sha(input_path), ranks=(sorted({int(x) for x in ranks}) if ranks else None),
                                top=top, cases=_rel(cases), cases_sha256=_sha(cases), mesh=bool(mesh), what=what)
        with open(results_out, "w", encoding="utf-8") as fh:
            json.dump(r, fh, ensure_ascii=False, indent=1)
        return rc
    finally:
        import shutil
        shutil.rmtree(tmp, ignore_errors=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    pb = sp.add_parser("probe")
    pb.add_argument("--input", default=None, help="отбор уровня 1 (по умолчанию funnel_l1_top50.json - проба уровня 1)")
    pb.add_argument("--top", type=int, default=10)
    pb.add_argument("--ranks", default=None, help="div_rank вариантов через запятую (например 1,48)")
    pb.add_argument("--cases-out", default=None, help="файл заданий пробы (по умолчанию l2_cases_probe_KV-3.json)")
    pb.add_argument("--out", default=None, help="итог пробы (по умолчанию funnel_l2_probe_results.json)")
    pb.add_argument("--workers", type=int, default=4)
    pb.add_argument("--tmp", default=None, help="папка для STEP и рабочих файлов (удаляются)")
    pb.add_argument("--jobs-note", default=None, help="какой файл задач AWS - полный уровень 2 (в probe_note)")
    pb.add_argument("--mesh", action="store_true", help="колёса со STEP и сеткой coarse, как в задаче AWS (время колеса - для сметы)")
    pb.add_argument("--wheel-timeout", type=float, default=WHEEL_TIMEOUT_S)
    pb.add_argument("--what", default="geom,fea", choices=["geom,fea", "fea"], help="fea - только диски (без колёс)")
    p = sp.add_parser("prepare")
    p.add_argument("--input", required=True)
    p.add_argument("--top", type=int, default=50)
    p.add_argument("--ranks", default=None, help="только варианты с этими div_rank через запятую")
    p.add_argument("--out", required=True)
    p.add_argument("--select", default=None, help="funnel_l2_results.json: задания уровня 3 - только l3_select")
    p.add_argument("--passed", default=None, help="funnel_l2_results.json: все прошедшие уровень 2 (SU2 по прошедшим прочность)")
    p.add_argument("--date", default=None, help="дата в файле заданий (по умолчанию сегодня; для побайтного повтора - та же)")
    r = sp.add_parser("run")
    r.add_argument("--cases", required=True)
    r.add_argument("--what", default="geom,fea")
    r.add_argument("--shards", type=int, required=True)
    r.add_argument("--shard", default="all")
    r.add_argument("--workers", type=int, default=int(os.environ.get("NPROC") or os.cpu_count() or 1))
    r.add_argument("--level", default="coarse", choices=list(PFRACS))
    r.add_argument("--no-mesh", action="store_true", help="geom: только STEP (локальная проба)")
    r.add_argument("--wheel-timeout", type=float, default=WHEEL_TIMEOUT_S, help="geom: тайм-аут одного вызова impeller.py, с")
    r.add_argument("--base-strategy", default=None, help="su2: стратегия разгона plan_sweep_*.json (после вердикта перебора)")
    r.add_argument("--job-max-min", type=float, default=600.0)
    r.add_argument("--dry", action="store_true", help="su2: только команды")
    r.add_argument("--stage", type=int, default=None, help="su2: только центробежная ступень с этим номером (1, 2) у каждого варианта")
    r.add_argument("--pfracs", default=None, help="su2: доли давления на выходе через запятую (иначе PFRACS уровня сетки)")
    r.add_argument("--tag", default="", help="метка в имени файла части (половины точек одной ступени: a, b)")
    r.add_argument("--work", default=None)
    r.add_argument("--out", default=os.environ.get("GTU_OUT", "."))
    m = sp.add_parser("merge")
    m.add_argument("--cases", required=True)
    m.add_argument("--in", dest="inp", required=True, nargs="+", action="extend",
                   help="папки задач runs/<run_id>/<задача> (несколько; _lost/ внутри пропускается)")
    m.add_argument("--what", default="geom,fea")
    m.add_argument("--shards", type=int, required=True)
    m.add_argument("--out-dir", required=True)
    m.add_argument("--geom-in", nargs="+", action="extend", default=None,
                   help="колёса (geom) из частей прежнего прогона - папки его задач; с --geom-cases")
    m.add_argument("--geom-cases", nargs="+", action="extend", default=None,
                   help="файл заданий прежнего прогона или несколько его версий (например, git show <коммит запуска>:<путь>): колёса "
                        "каждой должны совпасть с --cases; часть колёс принимается по sha256 любой из них")
    m.add_argument("--geom-shards", type=int, default=None, help="частей прежнего прогона (по умолчанию --shards)")
    m.add_argument("--rerun-in", nargs="+", action="extend", default=None,
                   help="повторный счёт подмножества вариантов (make_jobs_l23.py --only-keys) - папки его задач; с --rerun-cases")
    m.add_argument("--rerun-cases", default=None, help="подмножество заданий повторного счёта (варианты должны совпасть с --cases)")
    m.add_argument("--rerun-shards", type=int, default=None, help="частей повторного счёта (по умолчанию --shards)")
    a = ap.parse_args(argv)
    ranks = [int(x) for x in a.ranks.split(",") if x.strip()] if getattr(a, "ranks", None) else None
    if a.cmd == "prepare":
        d = prepare(a.input, a.top, a.out, a.select, ranks, a.passed, a.date)
        print(a.out, d["n_variants"], "вариантов,", d["n_stages"], "колёс,", d["n_disks"], "дисков; ожидают:", dict(d["n_pending"]))
        return 0
    if a.cmd == "run":
        return run(a)
    if a.cmd == "probe":
        return probe(a.workers, a.input, a.top, ranks, a.cases_out, a.out, a.tmp, a.jobs_note, a.mesh, a.wheel_timeout, a.what)
    return merge(a)


if __name__ == "__main__":
    sys.exit(main())
