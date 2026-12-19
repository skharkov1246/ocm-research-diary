"""Задачи AWS уровней 2 и 3 воронки, сводная смета уровней 0-3 против общего потолка 2000 долл. и индекс прогонов aws/RUNS.json.

  python3 make_jobs_l23.py [--l3-slots 5] [--plan-out DIR]
  python3 make_jobs_l23.py --v3 [--shards 10] [--machines 2] [--su2-shards 17] [--plan-out DIR]     # только jobs_l2_v3.json
  python3 make_jobs_l23.py --l2-only --top50 <отбор L1> --cases <задания L2> --out-l2 jobs_l2_<метка>.json --tag <метка>
  python3 make_jobs_l23.py --l2-fea-only [--shards 10] [--machines 2] [--plan-out DIR]   # только прочность по итогам geomfea L2 v3 (4c2c)
  python3 make_jobs_l23.py --only-keys auto|r12_j3133,... [--shards 10] [--machines 1]  # повторный счёт geom+fea подмножества L2 v3.1
  python3 make_jobs_l23.py --l3-choke-cases                # задания уровня 3 с правилом запаса по запиранию -> aws/l3_v3/l3_cases_KV-3_m3900_choke.json
  python3 make_jobs_l23.py --l3-v34-select --l3-workers 4  # отбор v3.4 choke: правило запаса по 50 вариантам L2 -> aws/l3_v3/l3_select_v34_choke.json
  python3 make_jobs_l23.py --l3-choke-cases --l3-select v34 --l3-workers 4    # задания отбора v3.4 -> aws/l3_v3/l3_cases_KV-3_m3900_v34_choke.json
  python3 make_jobs_l23.py --l3-v3-probe [--l3-select v33|v32|v34] [--no-plan]  # уровень 3 SU2 v3: проба на 3 колёсах -> jobs_l3_v3_probe.json
  python3 make_jobs_l23.py --l3-v3 --decision-threshold <ссылка> --decision-mesh-medium <ссылка> [--probe-results <итог пробы>]
                                                                                 # полный уровень 3 SU2 v3 (все колёса отбора)

Режимы --l3-v3-probe и --l3-v3: постановка - блок l3_setup вердикта SU2 v3 (routes/gtu/platform/su2/su2_v3_verdict.json), вход -
отбор уровня 3 итога L2 (L3V3_SELECT: по умолчанию v3.3 - aws/l2_v31/funnel_l2_v33_thermal_results.json, summary.l3.v33; v3.2 -
--l3-select v32) и задания уровня 3 с правилом запаса по запиранию горла входа (--l3-choke-cases: задания L2 v3.1 + угол атаки
args.incidence, ворота l3ch_check); задача - одно колесо, 8 точек линии частоты (routes/gtu/platform/su2/l3_line.py pack). Полный L3 -
только при итоге пробы, прошедшем ворота l3v3_probe_gate (passed is True на текущих вердикте и заданиях - или на другом файле
заданий ветки с теми же записями колёс пробы, l3v3_same_probe_wheels; те же колёса), и со
ссылками на решения владельца по порогу дисбаланса v3.2 (эталон x 1,1 = 1,66 %; решение 04.12 вечер, заменяет 1,5 %) и сетке
medium. Критерии точек и ворот эталона - v3.2 (criteria_v3.CRIT_V32; l3_setup.criteria_thresholds вердикта). jobs_l2.json,
jobs_l3.json, funnel_budget.json и aws/RUNS.json не трогаются. Отбор v3.4 choke (--l3-select v34, L3V34): правило отбора v3.3 по
итогу L2 v3.3 среди вариантов, у которых все колёса компрессора проходят правило запаса по запиранию (перепись по 50 вариантам -
--l3-v34-select); его задания уровня 3 - свой файл (--l3-choke-cases --l3-select v34), файл заданий v3.3/v3.2 не меняется. Файл
задач, собранный по другому отбору, без --out-l3 не перезаписывается.

Режим --only-keys: повторный счёт geom+fea уровня 2 только для вариантов списка (auto - варианты итога aws/l2_v31/funnel_l2_results.json,
у которых колесо не построено или не записан STEP). Пишет подмножество заданий aws/l2_v31/l2_cases_KV-3_m3900_v31_rerun.json (варианты
исходного файла заданий как есть, slot - по div_rank) и jobs_l2_v31_rerun.json: задачи l2-v31r-geomfea-*, слияние в итог v3.1
(funnel_l2.py merge ... --rerun-in --rerun-cases: колёса подмножества - повтора, прочность - основного прогона, повтор прочности -
сверка) и пересчёт v3.2 (funnel_l2_thermal.py); блок expect - ожидаемый итог, если все колёса построятся.

Режим --l2-fea-only: повторный счёт только прочности (disk.py) уровня 2 по новым заданиям (aws/l2_v31/l2_cases_KV-3_m3900_v31.json,
funnel_l2.py prepare текущим кодом: диск осевой ступени - профиль уровня 1, сплошной, обод Tb - funnel_space.T41_DISC_DROP (решения
«a» и «сплошной»; задания v3.1 собраны при 150 K - до решения (b), применённого 19.12.2026),
чувствительности - диски *_upper (обод = Tb) и *_bore (отверстие 0,2 R), материал дисков турбин - сплав уровня 1); колёса не пересчитываются - берутся из частей geomfea прогона L2 v3 (merge --geom-in, --geom-cases),
если колёса и аргументы impeller.py в обоих файлах заданий совпали (проверка здесь и в merge). Пишет jobs_l2_v31_fea.json; уже
запущенные файлы задач (блок launched) не перезаписываются.

Режим --l2-only (--v3 - он же с входом L1 v3, aws/l1_v3/funnel_l1_top50_KV-3_m3900.json): один файл задач уровня 2 по готовому
файлу заданий funnel_l2.py prepare; jobs_l2.json, jobs_l3.json, funnel_budget.json и aws/RUNS.json не трогаются. В jobs - только
геометрия и прочность (l2-<метка>-geomfea-*); SU2 coarse - отдельным блоком su2_gated (раннер его не видит) до ворот: вердикт
перебора разгона и пристенный призматический слой в сетках SU2 (funnel_l2.SU2_MESH_BL); выпуск этого блока отдельным файлом -
--su2-out, с отказом, пока ворота закрыты.

Пишет (AWS не вызывается; runner.py plan - без AWS):
- jobs_l2.json - уровень 2 для 50 разных слитого уровня 1: геометрия колёс и осесимметричная прочность всех колёс и дисков
  (l2-geomfea-*, контейнер ubuntu:24.04 + CalculiX + gmsh), грубый CFD центробежных ступеней в SU2 (l2-su2-*, контейнер со сборкой
  SU2 v8.6.0, как пакеты узла su2); в pending_jobs - то, для чего нет кода (CFD турбин, осевых и диагональных ступеней, камера 1D);
- jobs_l3.json - уровень 3 для 5 (--l3-slots) лучших уровня 2: полная линия частоты центробежных ступеней на сетке medium
  (l3-su2-*); в pending_jobs - сопряжённый теплообмен горячей части (OpenFOAM chtMultiRegionFoam), трёхмерная прочность, частоты и
  ползучесть (CalculiX), CFD турбин; камера сгорания (OpenFOAM) - пакет воронки камеры ../combustor/jobs_l3.json;
- funnel_budget.json - сводная смета уровней 0-3 (машино-часы × тариф спота c7a.16xlarge us-east-1 + диск + IPv4 + хранение +
  передача), фактический расход по ledger.jsonl, другие пакеты трека под тем же потолком, порядок запуска, точки остановки
  (предохранитель раннера 2000 долл., отчёт после каждых 500 - решение владельца 14.11.2026), критерии прохода уровней, что
  можно сделать локально;
- aws/RUNS.json - прогоны AWS воронки: что сделано (run_id, расход, где результаты), что ждёт и куда класть результаты.
Числа сметы - оценка; основа - в блоках estimate и в README узла.
"""
import argparse, glob, hashlib, json, math, os, re, subprocess, sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
GTU = os.path.dirname(HERE)
REL = "routes/gtu/funnel"
sys.path.insert(0, HERE)
import make_jobs_l0 as J0          # noqa: E402

DATE = "2026-11-14"
BRANCH = "claude/lucid-allen-yvps5d"
PRICE, VCPU = J0.PRICE, J0.VCPU
EBS_H = J0.EBS_GB * J0.EBS_USD_GB_MONTH / 730
CEILING, REPORT_STEP, BUDGET_L01 = 2000.0, 500.0, 1500.0
GRACE_MIN = 10                                  # раннер: срок машины = max_min + grace_min
SU2_JOBS = os.path.join(GTU, "platform", "su2", "jobs_aws_su2_kv3.json")
_SU2 = json.load(open(SU2_JOBS, encoding="utf-8"))
TM = _SU2["estimate"]["time_model"]
C_US = dict(expected=TM["C_expected_us"], sizing=TM["C_sizing_us"])        # мкс на узел·итерацию на процесс (узел su2, замеры)
EFF = TM["EFF"]
NODES = dict(coarse=dict(expected=110240, sizing=TM["nodes"]["kv3_stage1/coarse"],
                         basis="ожидаемо - сетка coarse колеса 1-й ступени варианта idx 1164 пробы уровня 1 (impeller.py --case custom, "
                               "15.11.2026, 110 240 узлов, 37 с на 4 потоках); для запаса - KV-3 ступень 1 coarse (двусторонний вход) 258 565"),
             medium=dict(expected=TM["nodes"]["core130/medium"], sizing=TM["nodes"]["kv3_stage1/medium"],
                         basis="core130 medium 584 357 (mesh_stats.json) и KV-3 ступень 1 medium 1 137 992 (frame3_geom) - узел su2"))
MESH_MIN = dict(coarse=dict(expected=1.0, sizing=3.0), medium=dict(expected=TM["mesh_min"]["core130/medium"], sizing=TM["mesh_min"]["kv3_stage1/medium"]))
BASE_ITERS = 2000            # база - стратегия перебора разгона (plan_sweep_*): обязательных итераций до 2000 на колесо (jobs_aws_su2_kv3_sweep.json)
POINT_ITER = dict(coarse=3000, medium=6000)
POINTS_PER_JOB = 4           # точки идут одновременно по 16 процессов
BOOT_MIN, SETUP_SU2_MIN, RESERVE_MIN = TM["boot_min"], TM["setup_min"], TM["reserve_min"]
SETUP_GEOM_MIN = 8.0         # оценка: apt (ccx, библиотеки gmsh) + venv по docker/requirements.txt, без сборки SU2
N_L2 = 50
SHARDS_GEOMFEA, MACH_GEOMFEA = 10, 2
SHARDS_SU2_L2 = 17           # >= 10 частей; ~3 варианта (до 6 колёс) на часть; машины идут очередью под квоту 6
L2_CASES = f"{REL}/aws/l2/l2_cases_KV-3.json"
L3_CASES = f"{REL}/aws/l3/l3_cases_KV-3.json"
L1_TOP50 = f"{REL}/aws/l1_full/funnel_l1_top50_KV-3_m3983.json"
SWEEP_PLAN = "routes/gtu/platform/su2/plan_sweep_WINNER.json"   # заглушка: файла нет - задача упадёт сразу, пока не подставлен победитель
SU2_ENV = ("set -e\nexport PATH=\"/opt/venv/bin:/opt/su2/bin:$PATH\" SU2_RUN=/opt/su2/bin PYTHONDONTWRITEBYTECODE=1\n"
           "export OMPI_MCA_btl_vader_single_copy_mechanism=none OMPI_MCA_osc=^ucx\nW=/tmp/gtu_work; mkdir -p \"$W\"\n"
           "{ cat /opt/su2/VERSION; python -V; mpirun --version | head -n 1; echo \"nproc $(nproc) NPROC $NPROC\"; } > \"$GTU_OUT/env.txt\" 2>&1 || true\n")
GEOM_SETUP = ["apt-get update -q",
              "apt-get install -y -q --no-install-recommends python3 python3-venv calculix-ccx libgl1 libglu1-mesa libxrender1 libxcursor1 "
              "libxfixes3 libxft2 libfontconfig1 libxinerama1 libgomp1 ca-certificates",
              "python3 -m venv /opt/venv",
              "/opt/venv/bin/pip install -q --no-cache-dir -r routes/gtu/platform/docker/requirements.txt",
              "/opt/venv/bin/python -c 'import numpy, scipy, gmsh; print(\"py ok\", gmsh.__version__)'",
              "ccx -v || true"]


def _usd(mh, gb=0.0):
    u = dict(spot_expected=round(mh * PRICE["expected"], 2), spot_alt=round(mh * PRICE["alt"], 2), disk_ipv4=round(mh * (EBS_H + J0.IPV4_USD_H), 3),
             s3_3months=round(gb * J0.S3_USD_GB_MONTH * 3, 3), transfer=round(gb * J0.EGRESS_USD_GB, 3))
    u["total_expected"] = round(u["spot_alt"] + u["disk_ipv4"] + u["s3_3months"] + u["transfer"], 2)
    return u


def _bound(jobs, defaults):
    return round(sum((PRICE["upper"] + j.get("disk_gb", defaults.get("disk_gb", J0.EBS_GB)) * J0.EBS_USD_GB_MONTH / 730 + J0.IPV4_USD_H)
                     * (j.get("max_min", defaults.get("max_min", 30)) + GRACE_MIN) / 60 for j in jobs), 2)


def stage_minutes(level, which, procs_base=64, procs_point=16):
    """минуты одной ступени: сетка + база (BASE_ITERS на 64 процессах) + 4 точки одновременно (POINT_ITER на 16)"""
    t_it = lambda procs: C_US[which] * 1e-6 * NODES[level][which] / procs / EFF
    return MESH_MIN[level][which] + (BASE_ITERS * t_it(procs_base) + POINT_ITER[level] * t_it(procs_point)) / 60


def mean_centrifugal():
    """среднее число центробежных колёс на вариант - по допустимым записям отбора уровня 0 (вход полного уровня 1)"""
    d = json.load(open(os.path.join(HERE, "l0_aws_full", "funnel_l0_select_KV-3_n200000.json"), encoding="utf-8"))
    E = [e for e in d["selected"] if e["feasible"]]
    nc = {"1Ц": 1, "2Ц": 2, "Д": 0, "ОЦ": 1}
    comp = Counter(e["niche"].split("|")[2] for e in E)
    return dict(mean=round(sum(nc[k] * v for k, v in comp.items()) / len(E), 3), max=2, by_comp=dict(comp),
                non_centrifugal_share=round((comp["Д"] + comp["ОЦ"]) / len(E), 3), n=len(E),
                basis="допустимые записи отбора уровня 0 KV-3 N = 200 000 (l0_aws_full/funnel_l0_select_KV-3_n200000.json): 1Ц - 1 колесо, "
                      "2Ц - 2, ОЦ - 1 центробежное + осевые, Д - диагональное (impeller.py его не строит)")


# =========================================================================== уровень 2
def level2():
    mc = mean_centrifugal()
    # геометрия + прочность
    gf_jobs = []
    for m in range(MACH_GEOMFEA):
        mine = [k for k in range(SHARDS_GEOMFEA) if k % MACH_GEOMFEA == m]
        gf_jobs.append(dict(name=f"l2-geomfea-m{m}", container="ubuntu:24.04", container_setup=GEOM_SETUP, max_min=45,
                            command=(f"/opt/venv/bin/python {REL}/funnel_l2.py run --cases {L2_CASES} --what geom,fea --level coarse "
                                     f"--shards {SHARDS_GEOMFEA} --shard {','.join(map(str, mine))} --workers \"$NPROC\" --out \"$GTU_OUT\"\n"
                                     # раннер: bash cmd.sh без -e - код задачи = код последней строки; код расчёта - после списка частей
                                     "rc=$?\nls -l \"$GTU_OUT\" > \"$GTU_OUT/_parts_list.txt\"\nexit $rc")))
    gf_mh = MACH_GEOMFEA * (BOOT_MIN + SETUP_GEOM_MIN + 10.0) / 60          # оценка: сетки coarse параллельно (37 с на 4 потоках на колесо), диски по 4,5 с
    # SU2 coarse
    per_shard_var = math.ceil(N_L2 / SHARDS_SU2_L2)
    st_exp, st_siz = stage_minutes("coarse", "expected"), stage_minutes("coarse", "sizing")
    mm = int(min(720, math.ceil(BOOT_MIN + SETUP_SU2_MIN + per_shard_var * mc["max"] * st_siz + RESERVE_MIN)))
    su2_jobs = [dict(name=f"l2-su2-s{k:02d}", max_min=mm, disk_gb=50,
                     command=(SU2_ENV + f"python {REL}/funnel_l2.py run --cases {L2_CASES} --what su2 --level coarse --shards {SHARDS_SU2_L2} "
                                        f"--shard {k} --workers \"$NPROC\" --job-max-min {mm} --base-strategy {SWEEP_PLAN} --work \"$W\" --out \"$GTU_OUT\""))
                for k in range(SHARDS_SU2_L2)]
    n_st = N_L2 * mc["mean"]
    su2_mh = (n_st * st_exp + SHARDS_SU2_L2 * (BOOT_MIN + SETUP_SU2_MIN)) / 60
    su2_mh_siz = (n_st * st_siz + SHARDS_SU2_L2 * (BOOT_MIN + SETUP_SU2_MIN)) / 60
    defaults = dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=J0.EBS_GB)
    su2_def = {k: v for k, v in _SU2["defaults"].items()}
    # в одном файле - один defaults: у задач SU2 контейнер и container_setup свои (как в пакетах узла su2)
    for j in su2_jobs:
        j["container"] = su2_def["container"]
        j["container_setup"] = su2_def["container_setup"]
    jobs = gf_jobs + su2_jobs
    pend_turb_mh = N_L2 * 3.0 * st_exp / 60          # оценка: 3 ступени турбин на вариант (газогенератор + силовая), как колесо
    pend_ax_mh = N_L2 * mc["non_centrifugal_share"] * 1.5 * st_exp / 60
    pending = [dict(name="l2-turb-cfd", what="грубый CFD ступеней турбины газогенератора и силовой турбины (SU2, mixing-plane)",
                    ready="НЕ готово: нет генератора геометрии турбинной решётки и сетки канала (узел geom - только центробежное колесо); "
                          "постановка - навык su2-turbo (Giles, mixing-plane)",
                    machine_hours=dict(expected=round(pend_turb_mh, 1), sizing=round(pend_turb_mh * st_siz / st_exp, 1)),
                    basis="50 вариантов × 3 ступени × время ступени coarse как у колеса компрессора (оценка)"),
               dict(name="l2-axdiag-cfd", what="CFD осевых ступеней (ОЦ) и диагональных колёс",
                    ready="НЕ готово: impeller.py строит только центробежное колесо",
                    machine_hours=dict(expected=round(pend_ax_mh, 1), sizing=round(pend_ax_mh * st_siz / st_exp, 1)),
                    basis=f"доля вариантов с ОЦ или Д {mc['non_centrifugal_share']} × 1,5 ступени (оценка)"),
               dict(name="l2-comb1d", what="одномерная камера сгорания",
                    ready="НЕ готово: стык с воронкой камеры (../combustor: merge_l1 -> feed_to_engine_funnel, поля targets.json "
                          "funnel_interface) не написан; счёт камеры - в её пакетах (смета там)",
                    machine_hours=dict(expected=0.0, sizing=0.0), basis="AWS не нужен: подбор по готовым итогам воронки камеры")]
    for p in pending:
        p["usd"] = dict(expected=round(p["machine_hours"]["expected"] * PRICE["alt"], 2), planning=round(p["machine_hours"]["sizing"] * PRICE["alt"], 2))
    gb = n_st * 0.25 + 0.05                               # оценка: сводки, history, поверхности, рестарты coarse ~0,25 ГБ на колесо
    est = dict(level="L2", variants=N_L2, centrifugal_stages=dict(mean_per_variant=mc["mean"], total_expected=round(n_st, 1), basis=mc["basis"]),
               su2_time_model=dict(formula="t_итерации = C · узлы / процессы / EFF (узел su2); ступень = сетка + база BASE_ITERS на 64 + "
                                           "POINT_ITER на 16 (4 точки одновременно)", C_us=C_US, EFF=EFF, nodes=NODES["coarse"],
                                   base_iters=BASE_ITERS, point_iter=POINT_ITER["coarse"],
                                   stage_min=dict(expected=round(st_exp, 1), sizing=round(st_siz, 1)), setup_min=SETUP_SU2_MIN, boot_min=BOOT_MIN),
               machine_hours=dict(geomfea=round(gf_mh, 2), su2_expected=round(su2_mh, 1), su2_sizing=round(su2_mh_siz, 1)),
               outputs_gb=round(gb, 1))
    est["usd"] = _usd(gf_mh + su2_mh, gb)
    est["usd_planning"] = _usd(gf_mh + su2_mh_siz, gb)["total_expected"]
    est["upper_bound_usd"] = dict(geomfea=_bound(gf_jobs, defaults), su2=_bound(su2_jobs, defaults))
    est["upper_bound_usd"]["total"] = round(sum(est["upper_bound_usd"].values()), 2)
    est["pending_usd"] = dict(expected=round(sum(p["usd"]["expected"] for p in pending), 2), planning=round(sum(p["usd"]["planning"] for p in pending), 2))
    doc = dict(_comment=("Уровень 2 воронки (README узла funnel, «Уровни 2-3»). Раннер берёт только defaults и jobs; блоки input, gates, merge, "
                         "pending_jobs, estimate, plan_check - для сессии с ключами. Код - ветка " + BRANCH + " (PR #62). Сгенерировано "
                         "make_jobs_l23.py; правки - в нём. Задачи l2-su2-* запускать только после ворот gates.su2."),
               defaults=defaults, jobs=jobs,
               input=dict(top50=L1_TOP50, cases=L2_CASES,
                          make_cases=f"python3 {REL}/funnel_l2.py prepare --input {L1_TOP50} --top {N_L2} --out {L2_CASES}",
                          note="файлы входа появятся после слияния полного уровня 1 (RUNBOOK_L0_L1.md, шаг 7); l2_cases - в ветку до run"),
               gates=dict(geomfea="слит полный уровень 1, l2_cases_KV-3.json в ветке", su2=(
                   "перебор стратегий разгона SU2 (platform/su2/jobs_aws_su2_kv3_sweep.json) дал вердикт success на KV-3 coarse; имя "
                   "плана-победителя подставить вместо " + SWEEP_PLAN + " и пересобрать (make_jobs_l23.py --sweep-plan); "
                   "до этого база SU2 на сетках geom расходится (README узла su2) - деньги на 17 машин без вердикта не тратить"),
                   order="сначала l2-geomfea-* (дёшево, отсев по прочности), затем l2-su2-* только для прошедших прочность (prepare по ним)"),
               merge=dict(commands=[f"python3 {REL}/funnel_l2.py merge --cases {L2_CASES} --in {task_dirs(gf_jobs)} "
                                    f"--what geom,fea --shards {SHARDS_GEOMFEA} --out-dir {REL}/aws/l2",
                                    f"python3 {REL}/funnel_l2.py merge --cases {L2_CASES} --in {task_dirs(su2_jobs)} "
                                    f"--what su2 --shards {SHARDS_SU2_L2} --out-dir {REL}/aws/l2/su2"],
                          where="сессия с ключами после run; в ветку - funnel_l2_results.json и части (без сеток и рестартов)"),
               pending_jobs=pending, estimate=est)
    return doc


# =========================================================================== уровень 2 по готовому файлу заданий (--l2-only, --v3)
V3 = dict(top50=f"{REL}/aws/l1_v3/funnel_l1_top50_KV-3_m3900.json", cases=f"{REL}/aws/l2_v3/l2_cases_KV-3_m3900.json",
          out="jobs_l2_v3.json", tag="v3", l1_fea=f"{REL}/aws/l1_v3_fea/funnel_l1_fea_results.json",
          probe=f"{REL}/funnel_l2_probe_v3_results.json", results_dir=f"{REL}/aws/l2_v3",
          l1_runs="L1 v3: AWS 20261203T170853Z-503a (уровень 1, M = 3900) + 20261203T204203Z-0c9f (CalculiX лучших 300)")
# время колеса и диска - из итога пробы (funnel_l2.py probe --mesh: STEP и сетка coarse в один поток, как в задаче); без него - оценка
T_WHEEL_S_DEFAULT = dict(expected=60.0, sizing=180.0)            # оценка без замера (итога пробы с сеткой нет)
T_WHEEL_SIZING_K = 3.0                                             # запас по времени колеса к наибольшему в пробе
T_DISK_S_DEFAULT = 10.0                                            # если нет итога пробы (оценка)
MIN_SHARDS = 10                                                    # дробление прогона: не меньше 10 частей
RUNNER_UPLOAD_RESERVE_MIN = 8                                      # runner.py: срок команды = max_min - upload_reserve_min (8)
MARGIN_MIN = 2.0                                                   # запас срока машины сверх худшего колеса
SU2_SWEEP_WHEEL = "kv3_stage1"                                     # колесо перебора разгона, по которому вердикт success открывает ворота
# поле температур диска осевой турбины на уровне 2: None - не принято, ворота gates.geomfea.owner_axial_disc_T закрыты; "a" - обод при
# T лопатки - funnel_space.T41_DISC_DROP, как уровень 1 (funnel_l1.disc_drop, funnel_l2.T_DISC_RIM_DROP; 150 K - до решения (b),
# применённого 19.12.2026; тексты ниже берут перепад из константы - disc_drop_K), верхняя граница (обод = T лопатки) - диски *_upper, колонка
# чувствительности итога (upper_bound), не отказ. Принято управляющей сессией 03.12.2026 как рекомендуемое, пока владелец недоступен;
# подтверждение владельца - окном (CLAUDE.md, правило 8)
AXIAL_DISC_DECISION = "a"
# отверстие диска осевой ступени в вердикте: "solid" - сплошной, как уровень 1 (funnel_l2.R_BORE_VERDICT = 0), отверстие 0,2 R под
# сквозной вал - диски *_bore, колонка bore_sens, не отказ. Принято 04.12.2026 как рекомендуемое (тот же довод, что у «a»: отказ по
# построению, а не по физике варианта); подтверждение владельца - окном
AXIAL_DISC_BORE_DECISION = "solid"


def disc_drop_K():
    """перепад «металл лопатки 1-й ступени − обод диска», K, - один источник funnel_space.T41_DISC_DROP (уровень 1 - funnel_l1.
    disc_drop, уровень 2 - funnel_l2.T_DISC_RIM_DROP); тексты файлов задач берут его отсюда, а не числом"""
    import funnel_space as FS
    return float(FS.T41_DISC_DROP)


def axial_disc_decision_note():
    """пояснение решения «a» для ворот файлов задач уровня 2: перепад - из funnel_space.T41_DISC_DROP; замер пробы - при 150 K"""
    return (
        f"«a»: обод диска осевой ступени на {disc_drop_K():.0f} K холоднее лопатки, как уровень 1 (strength_l1.disc_axial(..., Tb - "
        f"funnel_l1.disc_drop()); funnel_space.T41_DISC_DROP; при решении 03.12.2026 - 150 K) - вердикт; обод при "
        "температуре лопатки - диски *_upper, колонка upper_bound итога (чувствительность, не отказ). Принято управляющей сессией "
        "03.12.2026 как рекомендуемое (владелец недоступен); подтверждение владельца - окном. Отверстие (решение 04.12.2026, рекомендуемое): "
        "вердикт - сплошной диск, как уровень 1; отверстие 0,2 R под сквозной вал или стяжку - диски *_bore, колонка bore_sens (не отказ). "
        "Сборный ротор (решение 04.12.2026, рекомендуемое): вердикт по сплошному диску верен при стяжке, которая заканчивается в цапфе "
        "диска турбины, - пометка tie_bolt. По построению: сплошной диск при «a» повторяет проект уровня 1 - изотермический (*_iso, колонка "
        "isothermal) даёт запас уровня 1, у дисков, спроектированных по разрушению, ровно 1,0; прибавку в вердикте даёт только перепад "
        "ступицы 200 K (оценка frame3). Ресурс - кривая уровня 1 (strength_l1.rupture_hours при T - dT_cap) во всех узлах решения ccx. "
        "Замер при перепаде 150 K - проба funnel_l2_probe_v31_fea_results.json (CalculiX, div_rank 1, 2, 19, 40): вердикт проходят 4 "
        "из 4 - запас дисков осевой турбины 1,021, ресурс дисков силовой турбины (IN718) 46 588-112 585 ч; изотермические: запас турбины "
        "1,000, ресурс силовой 6 298-18 045 ч - isothermal не проходит ни один (вердикт по ресурсу держится на перепаде ступицы); обод "
        "= T лопатки: "
        "запас 0,9994-0,9995, ресурс силовой 35-54 ч - upper_bound 0 из 4; отверстие 0,2 R: запас турбины 0,884-0,885 - bore_sens 1 из 4, "
        "стяжка в цапфе обязательна у 3 из 3 сборных с осевой турбиной газогенератора")


RUNS_DIR = "routes/gtu/platform/aws/runs"
V31 = dict(top50=f"{REL}/aws/l1_v3/funnel_l1_top50_KV-3_m3900.json", geom_cases=f"{REL}/aws/l2_v3/l2_cases_KV-3_m3900.json",
           cases=f"{REL}/aws/l2_v31/l2_cases_KV-3_m3900_v31.json", out="jobs_l2_v31_fea.json", tag="v31", geom_jobs_file="jobs_l2_v3.json",
           geom_run="20261203T231951Z-4c2c", probe=f"{REL}/funnel_l2_probe_v31_fea_results.json", results_dir=f"{REL}/aws/l2_v31",
           date="2026-12-04")
# повторный счёт geom+fea подмножества вариантов L2 v3.1 (--only-keys): колёса, которые не построились или не записали STEP до правки
# impeller.py d9a0b48; итог - слияние в итог v3.1 (merge --rerun-in) и пересчёт v3.2 (funnel_l2_thermal.py)
V31R = dict(top50=V31["top50"], cases=V31["cases"], base_results=f"{REL}/aws/l2_v31/funnel_l2_results.json", base_jobs="jobs_l2_v31_fea.json",
            sub_cases=f"{REL}/aws/l2_v31/l2_cases_KV-3_m3900_v31_rerun.json", out="jobs_l2_v31_rerun.json", tag="v31r",
            probe_geom=V3["probe"], probe_fea=V31["probe"], results_dir=V31["results_dir"], thermal=f"{REL}/funnel_l2_thermal.py",
            thermal_out=f"{REL}/aws/l2_v31/funnel_l2_v32_thermal_results.json",
            thermal_results="routes/gtu/platform/fea/disc_thermal_l2v31_results.json", machines=1, fix_commit="d9a0b48",
            # решения 04.12.2026 (routes/gtu/README.md), которых входы слияния ещё не несут: шаг v3.2 - по прежнему тепловому итогу
            preliminary=("итог слияния (v3.1 и v3.2) - предварительно, до пересчёта дисков силовой турбины с отбором за 1-й ступенью и "
                         "новой кривой ресурса: v3.2 считается по disc_thermal_l2v31_results.json (disc_thermal v1.1, решение d2 - "
                         "воздух дисков СТ за компрессором), ресурс - по кривой уровня 1 (IN-713C, materials.json). Решения 04.12.2026 "
                         "«отбор за 1-й ступенью, пересчитать все 50 дисков СТ» (задание jobs_disc_thermal_pt_bleed1.json -> "
                         "disc_thermal_pt_bleed1_results.json, только диски СТ; funnel_l2_thermal.py берёт один тепловой итог - сведение "
                         "не сделано) и «кривая 25 000 ч ×2 по AMS 5391» здесь не учтены; выполнением этих решений слияние не считать"))
# повторный счёт (--only-keys): прочность повтора - сверка с основным прогоном, а её числа зависят ещё от данных материала
# (platform/fea/materials.json: свойства disk.py и кривая Ларсона - Миллера strength_l1._data -> rupture_hours) и от make_model.py
# (его импортирует strength_l1). Оба закреплены в сверке задачи: изменились до запуска (поток материалов готовит кривую 25 000 ч ×2,
# make_model.py правит поток процесса) - отказ до apt, а не «неполно» после счёта с потерей исправленных колёс
RERUN_PINS = ("routes/gtu/platform/fea/materials.json", f"{REL}/make_model.py")
MESH_BL_NEED = (
    "сетка SU2 с пристенным призматическим слоем: funnel_l2.su2_commands строит тетраэдры impeller.py и сразу зовёт char_points.py. "
    "Нужен шаг между ними: python routes/gtu/platform/geom/bl_inflate.py --su2 <geo>/passage_custom_<level>.su2 --json "
    "<geo>/impeller_custom_<level>.json --walls blade,hub --level <level> --out <geo>/passage_custom_<level>_bl.su2 --report "
    "<geo>/bl_custom_<level>.json (--out обязателен), затем mv <geo>/passage_custom_<level>_bl.su2 <geo>/passage_custom_<level>.su2: "
    "char_points.py (--geom-out <geo>) берёт сетку по имени passage_custom_<level>.su2 (su2/run_case.mesh_paths); bl_inflate.py "
    "принимает только тетраэдры, второй раз по той же сетке откажет. bl_build.py для custom не годится (--case обязателен: core130 | "
    "kv3_stage1). Затем тест на шаг в командах (funnel_l2.su2_mesh_bl) и пересчёт сметы: с призмами узлов больше")


def _p(path):
    return path if os.path.isabs(path) else os.path.join(REPO, path)


def task_dirs(jobs, run_id="<run_id>"):
    """папки задач прогона для merge --in: runs/<run_id>/<задача> по именам задач файла (не весь прогон: _lost/ и чужие задачи - мимо)"""
    return " ".join(f"{RUNS_DIR}/{run_id}/{j['name']}" for j in jobs)


def _cases_counts(doc, shards):
    """по файлу заданий: колёс и дисков в каждой части (деление funnel_l2.mine - одно)"""
    import funnel_l2 as L2
    per = []
    for k in range(shards):
        vs = L2.mine(doc, shards, [k])
        per.append(dict(shard=k, variants=len(vs), wheels=sum(len(v["stages"]) for v in vs), disks=sum(len(v["disks"]) for v in vs)))
    return per


def _l1_fea_status(path, keys_j):
    """итог CalculiX уровня 1 (strength_l1.run_cases): сколько случаев посчитано, сколько с ошибкой и какой, сколько у отобранных"""
    if not path or not os.path.exists(_p(path)):
        return None
    d = json.load(open(_p(path), encoding="utf-8"))
    rs = d.get("results", [])
    err = Counter((it.get("error") or "").split(":")[0] for it in rs if it.get("error"))
    ok = [it for it in rs if it.get("result")]
    mine_ = [it for it in rs if it["key"].split(":")[0] in keys_j]
    bad = sorted(it["key"] for it in mine_ if (it.get("result") or {}).get("burst_margin_120") is not None
                 and it["result"]["burst_margin_120"] < 1.0)
    return dict(file=path, n=len(rs), computed=len(ok), errors=sum(err.values()), error_kinds=dict(err),
                top50_cases=len(mine_), top50_computed=sum(1 for it in mine_ if it.get("result")), top50_burst120_below_1=bad,
                note=("ни один случай не посчитан - отсева по CalculiX до отбора 50 не было (merge_l1.apply_fea_results пропускает ошибки); "
                      "уровень 2 - первая проверка дисков этих вариантов в CalculiX" if not ok else "посчитано частично или полностью"))


def _disc_bounds_in(doc):
    """собраны ли задания кодом с решениями «a» и «сплошной»: у каждого диска осевой ступени вердикта граница «a» и обод на
    T_DISC_RIM_DROP холоднее лопатки, отверстия нет (design.r_bore_over_R = 0), ступица на T_HUB_DROP холоднее обода; у каждого есть
    все чувствительности funnel_l2.DISC_SENS (*_upper, *_bore, *_iso)"""
    import funnel_l2 as L2
    ax = [d for v in doc["variants"] for d in v["disks"] if d["id"].endswith((":turb_disc", ":pt_disc"))]
    of = {k: {d.get("of") for v in doc["variants"] for d in v["disks"] if d.get("sens") == k} for k in L2.DISC_SENS}

    def verdict(c):
        ds = c.get("design") or {}
        return (c.get("bound") == "a" and ds.get("r_bore_over_R") == 0 and ds.get("hub_drop_K") == L2.T_HUB_DROP
                and abs(float(c["T_C"]["T"][-1]) - (float(c["T_blade_C"]) - L2.T_DISC_RIM_DROP)) < 0.01)
    return bool(ax) and all(verdict(d["case"]) and all(d["id"] in x for x in of.values()) for d in ax)


def _creep_l1_in(doc):
    """ресурс дисков из сплава уровня 1 - по кривой уровня 1: у материала-словаря есть creep_l1 и нет блока lmp (точки IN-713C со
    сдвигом температуры давали в disk.py ресурс в разы больше уровня 1 - funnel_l2.alloy_material)"""
    ms = [d["case"]["material"] for v in doc["variants"] for d in v["disks"] if isinstance(d["case"].get("material"), dict)]
    return all(m.get("creep_l1") and "lmp" not in m for m in ms)


def _bore_summary(doc):
    """σθ,ср / σ_d уровня 1 у дисков осевых ступеней заданий (равновесие полудиска, funnel_l2._axial_disc_case: design): у дисков
    вердикта (сплошных) - 1, у дисков *_bore (отверстие R_BORE) - больше 1; в старых заданиях поля нет - None"""
    by = {}
    for v in doc["variants"]:
        for d in v["disks"]:
            ds = d["case"].get("design") or {}
            if ds.get("hoop_over_sigma_d") and d.get("sens") in (None, "bore"):
                grp = ("bore" if d.get("sens") else "verdict") + ":" + d["id"].split(":", 1)[1].replace("_bore", "")
                by.setdefault(grp, []).append((ds["hoop_over_sigma_d"], ds.get("r_bore_over_R")))
    if not by:
        return None
    return dict(hoop_over_sigma_d={k: dict(n=len(x), min=min(h for h, _ in x), max=max(h for h, _ in x),
                                           r_bore_over_R=sorted({rb for _, rb in x})) for k, x in sorted(by.items())},
                note=("уровень 1 (strength_l1.disc_axial) проектирует равнопрочный диск без отверстия: σθ = σr = σ_d, запас при 120 % по "
                      "σв на ободе - 1,0; диск вердикта уровня 2 - тот же сплошной профиль (σθ,ср / σ_d = 1); диск *_bore - тот же профиль "
                      "с отверстием R_BORE·R без бобышки: средние окружные выше σ_d в hoop_over_sigma_d раз, запас disk.py ниже 1,0 "
                      "примерно в √(hoop_over_sigma_d) раз при любой температуре обода - колонка bore_sens, не отказ"))


def code_files(cases):
    """файлы, которые задача geom+fea сверяет до счёта (sha256): код уровня 2 (funnel_l2.CODE_FILES) и файл заданий"""
    import funnel_l2 as L2
    files = dict(L2.code_sha())
    files[cases] = L2._sha(_p(cases))
    return files


def rerun_code_files(cases):
    """файлы сверки задачи повторного счёта (--only-keys): код уровня 2, данные и код, от которых зависит прочность-сверка (RERUN_PINS),
    и подмножество заданий (последним)"""
    import funnel_l2 as L2
    files = code_files(cases)
    sub = files.pop(cases)
    for rel in RERUN_PINS:
        files[rel] = L2._sha(_p(rel))
    files[cases] = sub
    return files


def code_check_cmd(files):
    """первая строка container_setup: sha256 файлов клона ветки против записанных при сборке файла задач - иначе отказ до apt"""
    pairs = " ".join(f"{sha} {path}" for path, sha in files.items())
    return ("printf '%s  %s\\n' " + pairs + " | sha256sum --check --strict --quiet - || { echo 'отказ: код или задания в клоне ветки "
            "не те, что при сборке файла задач (input.code_sha256) - закоммитить, запушить, пересобрать make_jobs_l23.py'; exit 1; }")


def _pool_wall_s(n_wheels, n_disks, t_wheel, t_disk, workers):
    """настенное время пула funnel_l2._run_pooled: колёса первыми, затем диски, задача - на первый освободившийся поток"""
    import heapq
    free = [0.0] * max(1, int(workers))
    for t in [t_wheel] * n_wheels + [t_disk] * n_disks:
        heapq.heapreplace(free, free[0] + t)
    return max(free)


def _probe_timing(probe):
    """время колеса с сеткой и диска из итога пробы funnel_l2.py probe (--mesh); без него - оценка"""
    tw = dict(T_WHEEL_S_DEFAULT, basis="оценка без замера: итога пробы с сеткой (funnel_l2.py probe --mesh) нет")
    td, td_basis = T_DISK_S_DEFAULT, "оценка (итога пробы нет)"
    if probe and os.path.exists(_p(probe)):
        tm = json.load(open(_p(probe), encoding="utf-8")).get("timing") or {}
        fs, gs = tm.get("fea_disk_s") or [], tm.get("geom_s") or []
        if fs:
            td, td_basis = float(max(fs)), (f"наибольшее время disk.py в пробе {probe} ({len(fs)} дисков, {tm.get('workers')} потока; "
                                            "настенное на общем контейнере - с запасом при его загрузке)")
        cpu = tm.get("geom_cpu_s_by_wheel") or {}
        if gs and tm.get("geom_mesh"):
            # процессорное время impeller.py (os.wait4) от загрузки общего контейнера не зависит; на AWS у колеса своё ядро
            # (колёс машины меньше 64 потоков пула), настенное время близко к процессорному. Нет его - настенное (с запасом)
            by, kind = (cpu, "процессорное время (user + sys, timing.geom_cpu_s_by_wheel)") if cpu else \
                (tm.get("geom_s_by_wheel") or {}, "настенное время (timing.geom_s_by_wheel)")
            mx = float(max(by.values())) if by else float(max(gs))
            tw = dict(expected=mx, sizing=round(T_WHEEL_SIZING_K * mx, 1), basis=(
                f"проба {probe}: {kind} колеса со STEP и сеткой coarse, impeller.py в один поток: " +
                ", ".join(f"{k} {v} с" for k, v in by.items()) +
                f"; ожидаемо - наибольшее, для запаса ×{T_WHEEL_SIZING_K:g}; узлы сеток - rows[].geom итога пробы" +
                (f"; настенное в пробе - {', '.join(f'{k} {v} с' for k, v in (tm.get('geom_s_by_wheel') or {}).items())} при загрузке "
                 f"контейнера чужими процессами (loadavg за 1 мин) {la['start'][0]} -> {la['end'][0]} на {tm.get('cpu_count')} ядрах"
                 if (la := tm.get("loadavg_1_5_15")) and cpu else "")))
    return tw, td, td_basis


def _sweep_gate(results):
    """ворота sweep: вердикт перебора разгона (сводка sweep_ramp.py merge), а не наличие файла плана"""
    import funnel_l2 as L2
    need = ("перебор стратегий разгона SU2 (platform/su2/jobs_aws_su2_kv3_sweep.json, факторный - jobs_aws_su2_kv3_factorial.json): "
            f"сводка sweep_ramp.py merge (--sweep-results) с вердиктом success на колесе {SU2_SWEEP_WHEEL} у стратегии плана "
            f"{SWEEP_PLAN} (--sweep-plan)")
    g = dict(ok=False, plan=SWEEP_PLAN, results=results, need=need)
    if not os.path.exists(_p(SWEEP_PLAN)):
        return dict(g, why="нет файла плана-победителя")
    g["strategy"] = json.load(open(_p(SWEEP_PLAN), encoding="utf-8")).get("id")
    if not results or not os.path.exists(_p(results)):
        return dict(g, why="нет сводки перебора (--sweep-results)")
    r = json.load(open(_p(results), encoding="utf-8"))
    st = (r.get("strategies") or {}).get(g["strategy"]) or {}
    g.update(results_sha256=L2._sha(_p(results)), run_id=r.get("run_id"),
             verdict=((st.get("wheels") or {}).get(SU2_SWEEP_WHEEL) or {}).get("verdict"))
    g["ok"] = SU2_SWEEP_WHEEL in (st.get("success_wheels") or [])
    if not g["ok"]:
        g["why"] = f"у стратегии {g['strategy']} на {SU2_SWEEP_WHEEL} вердикт {g['verdict']}, не success"
    return g


def _strength_gate(doc, cases, su2_cases):
    """ворота strength: файл заданий SU2 собран prepare --passed по итогу уровня 2, посчитанному по этому файлу заданий"""
    import funnel_l2 as L2
    need = (f"SU2 - только для прошедших прочность уровня 2: после задач geom+fea и слияния - python3 {REL}/funnel_l2.py prepare --input "
            f"<отбор L1> --passed <итог>/funnel_l2_results.json --out <задания SU2>, затем make_jobs_l23.py ... --su2-cases <задания SU2> "
            "--su2-out <файл>")
    if not su2_cases:
        return dict(ok=False, cases=None, why="файл заданий SU2 по прошедшим не задан (--su2-cases)", need=need)
    d = json.load(open(_p(su2_cases), encoding="utf-8"))
    sel, why = d.get("select") or {}, []
    if sel.get("mode") != "passed":
        why.append("файл заданий собран не prepare --passed")
    if (d.get("input") or {}).get("sha256") != (doc.get("input") or {}).get("sha256"):
        why.append("другой отбор уровня 1")
    if sel.get("results_cases_sha256") != L2._sha(_p(cases)):
        why.append("итог уровня 2 посчитан не по этому файлу заданий")
    rp = sel.get("path")
    if not rp or not os.path.exists(_p(rp)) or L2._sha(_p(rp)) != sel.get("sha256"):
        why.append("итога уровня 2 нет или он изменился после prepare --passed")
    elif "fea" not in (json.load(open(_p(rp), encoding="utf-8")).get("whats") or []):
        why.append("в итоге уровня 2 нет прочности (fea)")
    if not d.get("variants"):
        why.append("прошедших нет - SU2 не нужен (точка остановки)")
    return dict(ok=not why, cases=su2_cases, cases_sha256=L2._sha(_p(su2_cases)), variants=len(d.get("variants") or []),
                results=rp, why=why or None, need=need)


def level2_from_cases(top50, cases, tag, shards, machines, su2_shards, l1_fea=None, probe=None, results_dir=None, l1_runs=None,
                      su2_cases=None, sweep_results=None):
    """jobs_l2_<tag>.json: задачи geom+fea по файлу заданий cases (funnel_l2.py prepare по top50); SU2 coarse - блок su2_gated
    (по su2_cases - заданиям прошедших прочность; без них - предпросмотр по всем вариантам cases)"""
    import funnel_l2 as L2
    if shards < MIN_SHARDS or su2_shards < MIN_SHARDS:
        raise SystemExit(f"частей геометрии+прочности {shards}, SU2 {su2_shards}: нужно не меньше {MIN_SHARDS}")
    if not 1 <= machines <= shards:
        raise SystemExit(f"машин {machines} при {shards} частях")
    cp, tp = _p(cases), _p(top50)
    if not os.path.exists(cp):
        raise SystemExit(f"нет файла заданий {cases}: python3 {REL}/funnel_l2.py prepare --input {top50} --top {N_L2} --out {cases}")
    doc = json.load(open(cp, encoding="utf-8"))
    inp = doc.get("input") or {}
    if os.path.exists(tp) and inp.get("sha256") != L2._sha(tp):
        raise SystemExit(f"{cases} собран не по {top50} (sha256 входа не совпадает): пересобрать prepare")
    n_var = len(doc["variants"])
    per_gf = _cases_counts(doc, shards)
    n_wh = sum(p["wheels"] for p in per_gf)
    n_dk = sum(p["disks"] for p in per_gf)
    t_wheel, t_disk, t_disk_basis = _probe_timing(probe)
    files = code_files(cases)
    setup = [code_check_cmd(files)] + GEOM_SETUP
    worst_wheel_s = L2.WHEEL_TIMEOUT_S + t_wheel["sizing"]          # сбой STEP после sizing и повтор до тайм-аута
    gf_jobs, gf_min, gf_worst = [], dict(expected=[], sizing=[]), []
    for m in range(machines):
        mine = [k for k in range(shards) if k % machines == m]
        nw, nd = sum(per_gf[k]["wheels"] for k in mine), sum(per_gf[k]["disks"] for k in mine)
        for w in ("expected", "sizing"):
            wall = _pool_wall_s(nw, nd, t_wheel[w], t_disk * (1.0 if w == "expected" else 2.0), VCPU)
            gf_min[w].append(BOOT_MIN + SETUP_GEOM_MIN + wall / 60)
        gf_worst.append(RUNNER_UPLOAD_RESERVE_MIN + SETUP_GEOM_MIN + max(worst_wheel_s, wall) / 60 + MARGIN_MIN)
        mm = int(min(120, max(30, math.ceil(1.5 * gf_min["sizing"][-1]), math.ceil(gf_worst[-1]))))
        gf_jobs.append(dict(name=f"l2-{tag}-geomfea-m{m}", container="ubuntu:24.04", container_setup=setup, max_min=mm,
                            command=(f"/opt/venv/bin/python {REL}/funnel_l2.py run --cases {cases} --what geom,fea --level coarse "
                                     f"--shards {shards} --shard {','.join(map(str, mine))} --workers \"$NPROC\" "
                                     f"--wheel-timeout {L2.WHEEL_TIMEOUT_S:g} --out \"$GTU_OUT\"\n"
                                     "rc=$?\nls -l \"$GTU_OUT\" > \"$GTU_OUT/_parts_list.txt\"\nexit $rc")))
    gf_mh = dict(expected=sum(gf_min["expected"]) / 60, sizing=sum(gf_min["sizing"]) / 60)
    defaults = dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=J0.EBS_GB)
    gb_gf = 0.01                                                  # части JSON (сетки и STEP остаются на машине)
    est = dict(level="L2", what="геометрия колёс (impeller.py, STEP и сетка coarse) + осесимметричная прочность (disk.py, сетка "
                                f"{L2.MESH_L2['nr']}×{L2.MESH_L2['nz']})", variants=n_var, wheels=n_wh, disks=n_dk,
               per_shard=per_gf, t_wheel_s=t_wheel, t_disk_s=dict(value=t_disk, sizing=2 * t_disk, basis=t_disk_basis),
               wheel_timeout_s=L2.WHEEL_TIMEOUT_S,
               formula=("машина = загрузка + установка (apt, venv) + пул funnel_l2 из 64 потоков по всем её частям (колёса первыми, затем "
                        "диски; задача - на первый свободный поток); запас по времени диска ×2. Сторож = max(30, 1,5 × по плану, резерв "
                        f"выгрузки раннера {RUNNER_UPLOAD_RESERVE_MIN} + установка + худшее колесо (по плану + тайм-аут "
                        f"{L2.WHEEL_TIMEOUT_S:g} с) + {MARGIN_MIN:g}) мин"),
               machine_min=dict(expected=[round(x, 1) for x in gf_min["expected"]], sizing=[round(x, 1) for x in gf_min["sizing"]],
                                worst_wheel_hang=[round(x, 1) for x in gf_worst]),
               machine_hours=dict(expected=round(gf_mh["expected"], 3), sizing=round(gf_mh["sizing"], 3)), outputs_gb=gb_gf)
    est["usd"] = _usd(gf_mh["expected"], gb_gf)
    est["usd_planning"] = _usd(gf_mh["sizing"], gb_gf)["total_expected"]
    est["upper_bound_usd"] = dict(total=_bound(gf_jobs, defaults))
    # SU2 coarse - за воротами: по заданиям прошедших прочность (--su2-cases), без них - предпросмотр по всем вариантам
    strength = _strength_gate(doc, cases, su2_cases)
    s_cases = su2_cases or cases
    s_doc = json.load(open(_p(su2_cases), encoding="utf-8")) if su2_cases else doc
    per_su2 = _cases_counts(s_doc, su2_shards)
    n_wh_su2 = sum(p["wheels"] for p in per_su2)
    st_exp, st_siz = stage_minutes("coarse", "expected"), stage_minutes("coarse", "sizing")
    su2_def = _SU2["defaults"]
    su2_jobs = []
    for p in per_su2:
        if not p["wheels"]:                                       # пустая часть - задачи нет (иначе машина собирает SU2 впустую)
            continue
        mm = int(min(720, math.ceil(BOOT_MIN + SETUP_SU2_MIN + p["wheels"] * st_siz + RESERVE_MIN)))
        su2_jobs.append(dict(name=f"l2-{tag}-su2-s{p['shard']:02d}", max_min=mm, disk_gb=50, container=su2_def["container"],
                             container_setup=su2_def["container_setup"],
                             command=(SU2_ENV + f"python {REL}/funnel_l2.py run --cases {s_cases} --what su2 --level coarse --shards {su2_shards} "
                                                f"--shard {p['shard']} --workers \"$NPROC\" --job-max-min {mm} --base-strategy {SWEEP_PLAN} "
                                                "--work \"$W\" --out \"$GTU_OUT\"")))
    su2_mh = (n_wh_su2 * st_exp + len(su2_jobs) * (BOOT_MIN + SETUP_SU2_MIN)) / 60
    su2_mh_siz = (n_wh_su2 * st_siz + len(su2_jobs) * (BOOT_MIN + SETUP_SU2_MIN)) / 60
    gb_su2 = n_wh_su2 * 0.25 + 0.05
    su2_est = dict(cases=s_cases, wheels=n_wh_su2, per_shard=per_su2, empty_shards=[p["shard"] for p in per_su2 if not p["wheels"]],
                   stage_min=dict(expected=round(st_exp, 1), sizing=round(st_siz, 1)), nodes=NODES["coarse"],
                   base_iters=BASE_ITERS, point_iter=POINT_ITER["coarse"], machine_hours=dict(expected=round(su2_mh, 1), sizing=round(su2_mh_siz, 1)),
                   outputs_gb=round(gb_su2, 1), usd=_usd(su2_mh, gb_su2), usd_planning=_usd(su2_mh_siz, gb_su2)["total_expected"],
                   upper_bound_usd=_bound(su2_jobs, dict(defaults, disk_gb=50)),
                   note=("узлы сетки - тетраэдры без призм (как у пробы уровня 1); с призматическим слоем узлов больше - смету пересчитать"
                         + ("" if strength["ok"] else "; задания прошедших прочность ещё не собраны - смета по всем вариантам файла заданий "
                                                       "(верхняя оценка: все прошли прочность)")))
    gates_su2 = dict(sweep=_sweep_gate(sweep_results),
                     mesh_bl=dict(ok=L2.su2_mesh_bl(), check="funnel_l2.su2_mesh_bl(): в командах su2_commands есть bl_inflate.py",
                                  need=MESH_BL_NEED),
                     strength=strength)
    all_open = all(g["ok"] for g in gates_su2.values())
    su2_gated = dict(
        status=("ворота открыты: выпуск отдельным файлом - make_jobs_l23.py ... --su2-cases ... --su2-out" if all_open else
                "за воротами: блок не входит в jobs, раннер его не видит; выпуск отдельным файлом (--su2-out) - только когда все три ворот "
                "открыты (ok = true)" + ("" if strength["ok"] else "; jobs - предпросмотр по всем вариантам файла заданий, не для запуска")),
        cases=s_cases, gates=gates_su2, defaults=dict(defaults, disk_gb=50), jobs=su2_jobs, estimate=su2_est)
    n_turb = sum(len([p for p in v["pending"] if p["id"].endswith("turbine_cfd")]) for v in doc["variants"])
    n_ax = sum(1 for v in doc["variants"] for p in v["pending"] if p["what"].startswith("CFD ступени"))
    n_noprop = sum(1 for v in doc["variants"] for p in v["pending"] if p["what"] == "прочность колеса компрессора")
    pend_turb_mh, pend_ax_mh = n_turb * 3.0 * st_exp / 60, n_ax * st_exp / 60
    pending = [dict(name="l2-turb-cfd", what="грубый CFD ступеней турбины газогенератора и силовой турбины (SU2, mixing-plane)",
                    ready="НЕ готово: нет генератора геометрии турбинной решётки и сетки канала", variants=n_turb,
                    machine_hours=dict(expected=round(pend_turb_mh, 1), sizing=round(pend_turb_mh * st_siz / st_exp, 1)),
                    basis=f"{n_turb} вариантов × 3 ступени × время ступени coarse как у колеса компрессора (оценка)"),
               dict(name="l2-axdiag-cfd", what="CFD осевых и диагональных ступеней компрессора", ready="НЕ готово: impeller.py строит только "
                    "центробежное колесо", stages=n_ax, machine_hours=dict(expected=round(pend_ax_mh, 1), sizing=round(pend_ax_mh * st_siz / st_exp, 1)),
                    basis=f"{n_ax} ступеней (по файлу заданий) × время ступени coarse (оценка)"),
               dict(name="l2-comp-noprop", what="прочность колёс компрессора из материала без свойств в materials.json (Al и др.)",
                    ready="НЕ готово: нет свойств материала в ../platform/fea/materials.json - disk.py не считает; в итоге слияния - "
                          "rows[].strength_unchecked и пометка notes, вариант не отсеивается", wheels=n_noprop,
                    machine_hours=dict(expected=0.0, sizing=0.0), basis="AWS не нужен, нужны данные материала"),
               dict(name="l2-comb1d", what="одномерная камера сгорания", ready="НЕ готово: стык с воронкой камеры не написан",
                    machine_hours=dict(expected=0.0, sizing=0.0), basis="AWS не нужен: подбор по готовым итогам воронки камеры")]
    for p in pending:
        p["usd"] = dict(expected=round(p["machine_hours"]["expected"] * PRICE["alt"], 2), planning=round(p["machine_hours"]["sizing"] * PRICE["alt"], 2))
    est["pending_usd"] = dict(expected=round(sum(p["usd"]["expected"] for p in pending), 2), planning=round(sum(p["usd"]["planning"] for p in pending), 2))
    keys_j = {f"j{v['j']}" for v in doc["variants"]}
    rd = results_dir or f"{REL}/aws/l2_{tag}"
    # ворота geomfea: код в ветке (сверяет сама задача), решение владельца по диску осевой турбины, plan
    n_axd = sum(1 for v in doc["variants"] if any(d["id"].endswith(":turb_disc") for d in v["disks"]))
    radial = [v["div_rank"] for v in doc["variants"] if any(d["id"].endswith(":turb") for d in v["disks"])]
    ax_probe = []
    if probe and os.path.exists(_p(probe)):
        for r in json.load(open(_p(probe), encoding="utf-8")).get("rows", []):
            td = (r.get("fea") or {}).get("turb_disc") or {}
            if td.get("burst_margin_120") is not None:
                ax_probe.append(f"{r['key']} turb_disc {td['burst_margin_120']}")
    gates_gf = dict(
        rule="все пункты - до runner.py run --live",
        code=dict(check=("первая строка container_setup задач: sha256sum --check по input.code_sha256 (код и файл заданий) - при расхождении "
                         "отказ до apt (код задачи 20, причина в _container_setup.log)"),
                  need=(f"закоммитить и запушить в ветку {BRANCH} файлы input.code_sha256 в этом виде; проверка до run: git fetch origin && "
                        f"for f in {' '.join(files)}; do git show origin/{BRANCH}:$f | sha256sum; done - суммы как в input.code_sha256"),
                  includes=("funnel_l2.py: повтор impeller.py без STEP после сигнала (сбой записи STEP у r48_j2860_c4 в пробе), тайм-аут "
                            "колеса, общий пул частей, сопоставление ступеней ОЦ, проверка ccx и scipy до счёта")),
        owner_axial_disc_T=dict(ok=AXIAL_DISC_DECISION is not None and _disc_bounds_in(doc) and _creep_l1_in(doc),
                                decision=AXIAL_DISC_DECISION, bore_decision=AXIAL_DISC_BORE_DECISION,
                                decision_note=axial_disc_decision_note() if AXIAL_DISC_DECISION else None,
                                cases_follow_decision=_disc_bounds_in(doc), creep_curve_l1=_creep_l1_in(doc), bore=_bore_summary(doc), need=(
            f"поле температур диска осевой турбины на уровне 2. Уровень 1 проектирует диск равнопрочным при ободе на {disc_drop_K():.0f} K "
            "холоднее лопатки (funnel_l1.py: strength_l1.disc_axial(..., Tb - disc_drop())). Варианты: (a) поле температур как у уровня 1, "
            "верхняя граница - колонка чувствительности; (b) верхняя граница, профиль диска пересчитать до запаса 1,0 (прибавка массы); (c) обод при "
            f"температуре лопатки и принять отсев. Вариантов с осевой турбиной {n_axd} из {n_var}" +
            (f" (проба {probe}: " + "; ".join(ax_probe) + ")" if ax_probe else "") +
            f"; с радиальной турбиной - div_rank {', '.join(map(str, radial))}. Задания должны быть собраны кодом с решением "
            "(cases_follow_decision: диск вердикта - «a», сплошной, ступица -200 K; диски *_upper, *_bore, *_iso в заданиях) и с "
            "ресурсом по кривой уровня 1 (creep_curve_l1)")),
        plan="runner.py plan - код 0 (plan_check.exit_code)")
    out = dict(_comment=(f"Уровень 2 воронки по отбору {top50} ({l1_runs or 'уровень 1'}). Раннер берёт только defaults и jobs: здесь - "
                         f"геометрия колёс и прочность дисков ({machines} машины, {shards} частей). Перед запуском - ворота gates.geomfea "
                         "(код в ветке сверяет сама задача; решение владельца по диску осевой турбины). SU2 coarse - блок su2_gated (ворота: "
                         "вердикт перебора разгона, призматический слой в сетках SU2, прочность уровня 2); раннер его не видит. Блоки input, "
                         "gates, l1_fea, merge, pending_jobs, estimate, plan_check - для сессии с ключами. Код - ветка " + BRANCH +
                         f". Сгенерировано make_jobs_l23.py --l2-only (--tag {tag}); правки - в нём. jobs_l2.json (по отбору уровня 1 от "
                         "15.11) не тронут."),
               defaults=defaults, jobs=gf_jobs,
               input=dict(top50=top50, top50_sha256=inp.get("sha256"), cases=cases, cases_sha256=L2._sha(cp), code_sha256=files,
                          code_sha_l1=inp.get("code_sha_l1"), M=inp.get("M"), variants=n_var,
                          make_cases=f"python3 {REL}/funnel_l2.py prepare --input {top50} --top {N_L2} --date {doc.get('date')} --out {cases}",
                          shard_rule=doc.get("shard_rule"), shards=dict(geomfea=shards, su2=su2_shards, machines_geomfea=machines),
                          note="файл заданий и код (code_sha256) должны быть в ветке до run (раннер клонирует ветку; задача сверяет суммы)"),
               gates=dict(geomfea=gates_gf,
                          su2="все три ворот su2_gated.gates должны быть открыты (ok = true); выпуск - --su2-out, отказ, пока хоть одни закрыты",
                          order="сначала l2-*-geomfea-* (дёшево, отсев по прочности), затем SU2 только для прошедших (prepare --passed)"),
               l1_fea=_l1_fea_status(l1_fea, keys_j),
               merge=dict(commands=[f"python3 {REL}/funnel_l2.py merge --cases {cases} --in {task_dirs(gf_jobs)} --what geom,fea "
                                    f"--shards {shards} --out-dir {rd}"],
                          where=("сессия с ключами после run; --in - папки задач runs/<run_id>/<задача> (не весь прогон); в ветку - "
                                 "funnel_l2_results.json и части (без сеток и STEP); папки _lost/ (неполные попытки после прерывания спота) "
                                 "merge пропускает - skipped_lost; часть, найденная дважды, - последняя завершённая (superseded в итоге)"),
                          stop=("прошли меньше 5 - уровень 3 не запускается, разбор (README, «Уровни 2-3»); причины отказа - rows[].fails "
                                "итога слияния; непроверенная прочность (Al) - rows[].strength_unchecked")),
               criteria=CRITERIA["L2"], pending_jobs=pending, su2_gated=su2_gated, estimate=est)
    return out


def su2_release(doc, path):
    """отдельный файл задач SU2 уровня 2 из блока su2_gated - только при открытых воротах и по заданиям прошедших (иначе отказ)"""
    s = doc["su2_gated"]
    g = s["gates"]
    closed = [k for k in ("sweep", "mesh_bl", "strength") if not g[k]["ok"]]
    if closed:
        raise SystemExit("ворота SU2 закрыты: " + "; ".join(f"{k} - {g[k].get('why') or g[k]['need']}" for k in closed))
    if s["cases"] == doc["input"]["cases"]:
        raise SystemExit("SU2 по полному файлу заданий не выпускается - только по прошедшим прочность (--su2-cases)")
    if not s["jobs"]:
        raise SystemExit("задач SU2 нет (у прошедших нет центробежных колёс)")
    out = dict(_comment="Уровень 2, SU2 coarse - выпущено из su2_gated make_jobs_l23.py --su2-out", defaults=s["defaults"],
               jobs=s["jobs"], input=dict(doc["input"], su2_cases=s["cases"]), gates=g, estimate=s["estimate"])
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    return out


# =========================================================================== уровень 2: только прочность (--l2-fea-only)
def _launched(path):
    """блок launched файла задач (прогон уже идёт или прошёл) - такой файл не перезаписывается: он - запись запущенного"""
    if not os.path.exists(path):
        return None
    try:
        return json.load(open(path, encoding="utf-8")).get("launched")
    except (OSError, ValueError):
        return None


def _git_show(commit, path):
    """содержимое файла path (от корня репозитория) в коммите commit - байты; нет git, коммита или файла - None"""
    try:
        p = subprocess.run(["git", "-C", REPO, "show", f"{commit}:{path}"], capture_output=True, timeout=60)
    except (OSError, subprocess.SubprocessError):
        return None
    return p.stdout if p.returncode == 0 else None


def level2_fea_only(top50, geom_cases, cases, tag, shards, machines, geom_run, geom_jobs, probe=None, results_dir=None,
                    geom_shards=None):
    """jobs_l2_<tag>_fea.json: прочность (disk.py) всех дисков по новым заданиям cases; колёса - из частей geomfea прогона geom_run
    (задачи geom_jobs, задания geom_cases) - только если колёса и аргументы impeller.py в обоих файлах заданий совпали"""
    import funnel_l2 as L2
    if shards < MIN_SHARDS:
        raise SystemExit(f"частей прочности {shards}: нужно не меньше {MIN_SHARDS}")
    if not 1 <= machines <= shards:
        raise SystemExit(f"машин {machines} при {shards} частях")
    cp, gp, tp = _p(cases), _p(geom_cases), _p(top50)
    if not os.path.exists(cp):
        raise SystemExit(f"нет файла заданий {cases}: python3 {REL}/funnel_l2.py prepare --input {top50} --top {N_L2} --out {cases}")
    doc, gdoc = json.load(open(cp, encoding="utf-8")), json.load(open(gp, encoding="utf-8"))
    if os.path.exists(tp) and (doc.get("input") or {}).get("sha256") != L2._sha(tp):
        raise SystemExit(f"{cases} собран не по {top50} (sha256 входа не совпадает): пересобрать prepare")
    # задания колёс прежнего прогона могут быть собраны по более ранней версии отбора (например, до записи итогов CalculiX уровня 1
    # в отбор): годятся, если те же варианты и те же аргументы impeller.py у каждого колеса - это и сверяется ниже, а не sha входа
    fa, fb = L2._stage_fp(doc), L2._stage_fp(gdoc)
    diff = sorted(k for k in set(fa) | set(fb) if fa.get(k) != fb.get(k))
    if diff:
        raise SystemExit(f"колёса заданий {cases} и {geom_cases} разные ({diff[:5]}): колёса прежнего прогона не годятся - нужен geom+fea")
    g_top = (gdoc.get("input") or {}).get("sha256")
    stages_note = ("варианты и аргументы impeller.py всех колёс совпали; sha256 отбора: " +
                   ("тот же" if g_top == (doc.get("input") or {}).get("sha256") else
                    f"задания колёс - по прежней версии отбора ({str(g_top)[:12]}), новые - по текущей; отличие не в колёсах (сверено)"))
    if not _disc_bounds_in(doc) and any(d["id"].endswith((":turb_disc", ":pt_disc")) for v in doc["variants"] for d in v["disks"]):
        raise SystemExit(f"{cases} собран кодом без решений «a» и «сплошной» (диск вердикта не «a», с отверстием или без перепада "
                         "ступицы, нет дисков *_upper, *_bore, *_iso): пересобрать prepare текущим кодом")
    if not _creep_l1_in(doc):
        raise SystemExit(f"{cases}: у дисков из сплава уровня 1 ресурс не по кривой уровня 1 (нет creep_l1 или есть блок lmp со сдвинутыми "
                         "точками): пересобрать prepare текущим кодом")
    per = _cases_counts(doc, shards)
    n_dk = sum(p["disks"] for p in per)
    _, t_disk, t_disk_basis = _probe_timing(probe)
    files = code_files(cases)
    setup = [code_check_cmd(files)] + GEOM_SETUP
    jobs, mins, worst = [], dict(expected=[], sizing=[]), []
    for m in range(machines):
        mine = [k for k in range(shards) if k % machines == m]
        nd = sum(per[k]["disks"] for k in mine)
        for w in ("expected", "sizing"):
            wall = _pool_wall_s(0, nd, 0.0, t_disk * (1.0 if w == "expected" else 2.0), VCPU)
            mins[w].append(BOOT_MIN + SETUP_GEOM_MIN + wall / 60)
        worst.append(RUNNER_UPLOAD_RESERVE_MIN + SETUP_GEOM_MIN + wall / 60 + MARGIN_MIN)
        mm = int(min(120, max(30, math.ceil(1.5 * mins["sizing"][-1]), math.ceil(worst[-1]))))
        jobs.append(dict(name=f"l2-{tag}-fea-m{m}", container="ubuntu:24.04", container_setup=setup, max_min=mm,
                         command=(f"/opt/venv/bin/python {REL}/funnel_l2.py run --cases {cases} --what fea --level coarse "
                                  f"--shards {shards} --shard {','.join(map(str, mine))} --workers \"$NPROC\" --out \"$GTU_OUT\"\n"
                                  "rc=$?\nls -l \"$GTU_OUT\" > \"$GTU_OUT/_parts_list.txt\"\nexit $rc")))
    mh = dict(expected=sum(mins["expected"]) / 60, sizing=sum(mins["sizing"]) / 60)
    defaults = dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=J0.EBS_GB)
    gb = 0.005
    est = dict(level="L2", what=f"только прочность: disk.py, сетка {L2.MESH_L2['nr']}×{L2.MESH_L2['nz']} (колёса - из прогона {geom_run})",
               variants=len(doc["variants"]), disks=n_dk, disks_sens=sum(1 for v in doc["variants"] for d in v["disks"] if d.get("sens")),
               disks_sens_by=dict(Counter(d["sens"] for v in doc["variants"] for d in v["disks"] if d.get("sens"))),
               per_shard=per, t_disk_s=dict(value=t_disk, sizing=2 * t_disk, basis=t_disk_basis),
               formula=("машина = загрузка + установка (apt, venv) + пул funnel_l2 из 64 потоков по дискам её частей; запас по времени диска ×2. "
                        f"Сторож = max(30, 1,5 × по плану, резерв выгрузки раннера {RUNNER_UPLOAD_RESERVE_MIN} + установка + пул + {MARGIN_MIN:g}) мин"),
               machine_min=dict(expected=[round(x, 1) for x in mins["expected"]], sizing=[round(x, 1) for x in mins["sizing"]]),
               machine_hours=dict(expected=round(mh["expected"], 3), sizing=round(mh["sizing"], 3)), outputs_gb=gb)
    est["usd"] = _usd(mh["expected"], gb)
    est["usd_planning"] = _usd(mh["sizing"], gb)["total_expected"]
    est["upper_bound_usd"] = dict(total=_bound(jobs, defaults))
    gl = None
    gj = _p(os.path.join(REL, geom_jobs)) if geom_jobs else None
    if gj and os.path.exists(gj):
        g = json.load(open(gj, encoding="utf-8"))
        gl = dict(file=(geom_jobs if os.path.isabs(geom_jobs) else f"{REL}/{geom_jobs}"), jobs=[j["name"] for j in g["jobs"]], shards=(g.get("input") or {}).get("shards", {}).get("geomfea"),
                  cases_sha256=(g.get("input") or {}).get("cases_sha256"), launched=g.get("launched"))
    # прогон колёс уже запущен (блок launched с коммитом): задача клонировала ветку при запуске, и части несут sha256 файла заданий
    # из клона - версии в коммите запуска, а не текущей (у 4c2c - f058984: тот же файл, другое поле date). Сверка - по ней (git show),
    # и merge получает обе версии (--geom-cases); файл задач после запуска мог быть переписан, его input.cases_sha256 - не основание
    launched_geom = None
    lc = ((gl or {}).get("launched") or {}).get("commit")
    if lc:
        blob = _git_show(lc, geom_cases)
        if blob is None:
            raise SystemExit(f"нет {geom_cases} в коммите запуска {lc} (git show): колёса прогона {geom_run} не сверить")
        fl = L2._stage_fp(json.loads(blob.decode("utf-8")))
        d_l = sorted(k for k in set(fa) | set(fl) if fa.get(k) != fl.get(k))
        if d_l:
            raise SystemExit(f"колёса {geom_cases} в коммите запуска {lc} и заданий {cases} разные ({d_l[:5]}): нужен geom+fea")
        jb = _git_show(lc, gl["file"])
        jobs_sha = ((json.loads(jb.decode("utf-8")).get("input") or {}).get("cases_sha256")) if jb else None
        lsha = hashlib.sha256(blob).hexdigest()
        if jobs_sha and jobs_sha != lsha:
            raise SystemExit(f"{gl['file']} в коммите {lc}: input.cases_sha256 {jobs_sha[:12]} не равен sha256 {geom_cases} того же коммита")
        launched_geom = dict(commit=lc, path=geom_cases, sha256=lsha, jobs_cases_sha256_at_commit=jobs_sha, same_as_current=lsha == L2._sha(gp),
                             extract=f"/tmp/{os.path.splitext(os.path.basename(geom_cases))[0]}_at_{lc}.json")
    elif gl and gl["cases_sha256"] != L2._sha(gp):
        raise SystemExit(f"{geom_cases} изменился после {geom_jobs} (sha256): колёса прогона {geom_run} посчитаны по другому файлу")
    g_jobs = [dict(name=n) for n in (gl["jobs"] if gl else [])]
    g_shards = geom_shards or (gl or {}).get("shards") or shards
    gdirs = [_p(f"{RUNS_DIR}/{geom_run}/{j['name']}") for j in g_jobs]
    have = sorted(os.path.relpath(x, REPO) for d in gdirs for x in glob.glob(os.path.join(d, "**", "funnel_l2_*.json"), recursive=True)
                  if "_lost" not in os.path.relpath(x, d).split(os.sep)[:-1])
    rd = results_dir or f"{REL}/aws/l2_{tag}"
    extra = launched_geom and not launched_geom["same_as_current"]
    merge_cmds = ([f"git show {lc}:{geom_cases} > {launched_geom['extract']}"] if extra else []) + [
        f"python3 {REL}/funnel_l2.py merge --cases {cases} --in {task_dirs(jobs)} --geom-in {task_dirs(g_jobs, geom_run)} "
        f"--geom-cases {geom_cases}" + (f" {launched_geom['extract']}" if extra else "") +
        f" --geom-shards {g_shards} --what geom,fea --shards {shards} --out-dir {rd}"]
    gates = dict(
        rule="все пункты - до runner.py run --live",
        code=dict(check=("первая строка container_setup: sha256sum --check по input.code_sha256 (код и файл заданий) - при расхождении отказ "
                         "до apt"), need=f"закоммитить и запушить в ветку {BRANCH} файлы input.code_sha256 в этом виде"),
        decision=dict(ok=AXIAL_DISC_DECISION == "a" and AXIAL_DISC_BORE_DECISION == "solid" and _disc_bounds_in(doc), decision=AXIAL_DISC_DECISION,
                      bore_decision=AXIAL_DISC_BORE_DECISION, note=axial_disc_decision_note()),
        stages_same=dict(ok=True, check="funnel_l2._stage_fp: колёса и аргументы impeller.py обоих файлов заданий совпали (и merge сверяет)",
                         note=stages_note),
        geom_cases_launched=(dict(ok=True, **launched_geom, check=(
            "колёса версии файла заданий в коммите запуска (git show) совпали с новыми заданиями; части колёс несут её sha256 - merge "
            "получает обе версии (--geom-cases), первая команда merge.commands выгружает её из git")) if launched_geom else None),
        bore=_bore_summary(doc),
        geom_parts=dict(ok=len(have) >= g_shards, found=len(have), need=g_shards, dirs=[os.path.relpath(x, REPO) for x in gdirs],
                        note=("части geomfea прогона - только для слияния (merge --geom-in): счёт прочности от них не зависит и может идти "
                              "раньше; сбор - runner.py collect в эти папки")),
        plan="runner.py plan - код 0 (plan_check.exit_code)")
    out = dict(_comment=(f"Уровень 2, повторный счёт только прочности (disk.py) по новым заданиям {cases}: диски осевых ступеней - профиль "
                         f"уровня 1 (решения «a» и «сплошной»: обод Tb - {disc_drop_K():.0f} K, без отверстия, ступица -200 K), "
                         "чувствительности - обод при Tb (*_upper), отверстие 0,2 R (*_bore), изотермический диск при T обода (*_iso); материал дисков турбин - сплав "
                         "уровня 1, ресурс - кривая уровня 1 (strength_l1.rupture_hours) во всех узлах ccx. Колёса не "
                         f"пересчитываются - части geomfea прогона {geom_run} (merge --geom-in). Раннер берёт только defaults и jobs. "
                         f"Сгенерировано make_jobs_l23.py --l2-fea-only (--tag {tag}); правки - в нём. НЕ ЗАПУСКАЛОСЬ."),
               defaults=defaults, jobs=jobs,
               input=dict(top50=top50, top50_sha256=(doc.get("input") or {}).get("sha256"), cases=cases, cases_sha256=L2._sha(cp),
                          geom_cases=geom_cases, geom_cases_sha256=L2._sha(gp), geom_cases_top50_sha256=g_top, geom_cases_launched=launched_geom,
                          geom_run=geom_run, geom_jobs=gl, code_sha256=files,
                          make_cases=f"python3 {REL}/funnel_l2.py prepare --input {top50} --top {N_L2} --date {doc.get('date')} --out {cases}",
                          shard_rule=doc.get("shard_rule"), shards=dict(fea=shards, machines_fea=machines, geom=g_shards),
                          note="файл заданий и код (code_sha256) должны быть в ветке до run (раннер клонирует ветку; задача сверяет суммы)"),
               gates=gates,
               merge=dict(commands=merge_cmds,
                          where=("сессия с ключами после run обоих прогонов; --in - папки задач fea этого прогона, --geom-in - папки задач "
                                 f"geomfea прогона {geom_run}; колёса - его, прочность - этого; итог - funnel_l2_results.json (колонки "
                                 "upper_bound - обод при температуре лопатки, bore_sens - отверстие 0,2 R под сквозной вал или стяжку, "
                                 "isothermal - изотермический диск при T обода, поле уровня 1; не отказ; tie_bolt - сборный ротор)"),
                          stop=("прошли меньше 5 - уровень 3 не запускается, разбор. Вердикт по диску осевой ступени повторяет проект "
                                "уровня 1 (запас при 120 % не меньше 1,0 по построению): сведения о запасе - колонки. У прошедших с "
                                "bore_sens.pass_strength = false - уровню 3 сплошной диск с цапфами на фланцах или бобышка отверстия "
                                "(gates.bore); у сборных с tie_bolt.stub_end_required - стяжка, заканчивающаяся в цапфе диска турбины; "
                                "с isothermal.pass_strength = false - поле температур диска (охлаждение) уровню 3")),
               criteria=CRITERIA["L2"], estimate=est)
    return out


# =========================================================================== уровень 2: повторный счёт подмножества (--only-keys)
def rerun_keys(results):
    """варианты итога уровня 2, у которых колесо не построено (rc != 0) или STEP не записан (повтор без STEP, step_ok = false) -
    кандидаты повторного счёта после правки impeller.py: {ключ: [колёса с кодом, STEP, временем]} в порядке строк итога"""
    out = {}
    for r in results["rows"]:
        bad = [dict(wheel=x, rc=y.get("rc"), step_ok=y.get("step_ok"), seconds=y.get("seconds"))
               for x, y in (r.get("geom") or {}).items() if y.get("rc") != 0 or y.get("step_ok") is False]
        if bad:
            out[r["key"]] = bad
    return out


def subset_cases(cases, keys, out):
    """подмножество файла заданий funnel_l2.py prepare: варианты keys как есть (колёса, диски, pending - побайтно те же значения), место
    в списке slot - по div_rank (деление funnel_l2.mine: slot % S); дата и вход - исходного файла (повторная сборка - те же байты)"""
    import funnel_l2 as L2
    cp = _p(cases)
    d = json.load(open(cp, encoding="utf-8"))
    by = {v["key"]: v for v in d["variants"]}
    miss = [k for k in keys if k not in by]
    if miss or not keys:
        raise SystemExit(f"--only-keys: {'нет вариантов ' + str(miss) + ' в ' + cases if miss else 'пустой список'}")
    ks = sorted(set(keys), key=lambda k: int(by[k]["div_rank"]))
    vs = [dict(by[k], slot=i) for i, k in enumerate(ks)]
    doc = {k: d[k] for k in ("title", "date", "kv", "status", "method", "disc_rule", "input") if k in d}
    doc.update(title=f"{d.get('title', 'уровень 2: задания')} - подмножество для повторного счёта (--only-keys)",
               shard_rule="вариант на месте slot списка keys (по div_rank) -> часть slot % S (одно деление)",
               select=dict(mode="only_keys", file=os.path.basename(cases), path=cases, sha256=L2._sha(cp), keys=ks,
                           of_variants=len(d["variants"]), source_select=d.get("select")),
               n_variants=len(vs), n_stages=sum(len(v["stages"]) for v in vs), n_disks=sum(len(v["disks"]) for v in vs),
               n_pending=Counter(p["what"].split(" (")[0] for v in vs for p in v["pending"]), variants=vs)
    os.makedirs(os.path.dirname(_p(out)), exist_ok=True)
    with open(_p(out), "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    return doc


def _rerun_merge(base_jobs, base, results_dir, rerun_args):
    """команды слияния в итог: команды merge файла задач основного прогона (base_jobs) с run_id из inputs итога base (папки задач,
    по которым итог собран) и ключами повторного счёта; без них - шаблон с местом для ключей слияния итога"""
    gj = _p(os.path.join(REL, base_jobs)) if base_jobs else None
    if not (gj and os.path.exists(gj) and base):
        return [f"python3 {REL}/funnel_l2.py merge <ключи слияния итога> {rerun_args}"], "шаблон: файла задач основного прогона или итога нет"
    cmds = list(json.load(open(gj, encoding="utf-8"))["merge"]["commands"])
    dirs = (base.get("inputs") or [{}])[0].get("dirs") or []
    rids = sorted({x.split(f"{RUNS_DIR}/")[1].split("/")[0] for x in dirs if f"{RUNS_DIR}/" in x})
    mi = [i for i, c in enumerate(cmds) if " merge " in c]
    if len(rids) != 1 or len(mi) != 1 or not all(f"{RUNS_DIR}/<run_id>/{os.path.basename(x)}" in cmds[mi[0]] for x in dirs):
        raise SystemExit(f"итог основного прогона собран не по папкам задач {base_jobs} одного прогона ({rids}, {dirs}): команду слияния не "
                         "вывести - задать вручную")
    c = cmds[mi[0]].replace("<run_id>", rids[0])
    if f"--out-dir {results_dir}" not in c:
        raise SystemExit(f"команда слияния {base_jobs} пишет не в {results_dir}")
    cmds[mi[0]] = f"{c} {rerun_args}"
    return cmds, f"команды {base_jobs} (merge.commands), run_id основного прогона {rids[0]} - из inputs[0].dirs итога"


def _rerun_expect(base, keys, cases_p, thermal_p=None, top50_p=None):
    """ожидаемый итог после слияния, если повторный счёт построит все колёса подмножества (rc 0, STEP записан) и прочность совпадёт
    (сверка): строки итога base с колёсами подмножества без отказа геометрии и пометки STEP; отбор - правило funnel_l2.merge
    (funnel_l2_thermal.l3_select); v3.2 - funnel_l2_thermal.run по такому итогу (без записи, без сверки с gtu_cycle)"""
    import copy, tempfile
    import funnel_l2_thermal as L2T
    sim = copy.deepcopy(base)
    ks = set(keys)
    changed = []
    for r in sim["rows"]:
        if r["key"] not in ks:
            continue
        was = r["pass"]
        r["fails"] = [f for f in r.get("fails", []) if not f.startswith("геометрия колеса не построена")]
        r["notes"] = [n for n in r.get("notes", []) if not n.startswith("STEP не записан")]
        if not r["notes"]:
            r.pop("notes")
        r["geom_ok"] = True
        r["pass"] = not r["fails"]
        changed.append(dict(key=r["key"], arch=r["arch"], score_l1=r["score_l1"], pass_before=was, pass_after=r["pass"],
                            fails_after=r["fails"]))
    sim["l3_select"] = L2T.l3_select(sim["rows"])
    sim["n_pass"] = sum(1 for r in sim["rows"] if r["pass"])
    out = dict(assumption=("все колёса подмножества построены (rc 0, STEP записан), прочность повтора совпала с основным прогоном; "
                           "колёса прочих вариантов и прочность - как в итоге"),
               v31=dict(n_pass_before=base.get("n_pass"), n_pass_after=sim["n_pass"], l3_before=base.get("l3_select"), l3_after=sim["l3_select"],
                        l3_in=[k for k in sim["l3_select"] if k not in (base.get("l3_select") or [])],
                        l3_out=[k for k in (base.get("l3_select") or []) if k not in sim["l3_select"]], variants=changed))
    if thermal_p and os.path.exists(_p(thermal_p)):
        try:
            with tempfile.TemporaryDirectory() as td:
                sp = os.path.join(td, "funnel_l2_results_SIM.json")
                with open(sp, "w", encoding="utf-8") as fh:
                    json.dump(sim, fh, ensure_ascii=False)
                v = L2T.run(sp, _p(cases_p), _p(thermal_p), _p(top50_p) if top50_p else None, None, cycle=False)
            s = v["summary"]
            rows32 = {r["key"]: r for r in v["rows"]}
            out["v32"] = dict(complete=v["completeness"]["ok"], failed_gates=v["completeness"]["failed"], n_pass_v31=s["n_pass_v31"],
                              n_pass_v32=s["n_pass_v32"], changes=s["changes"], l3_v32=s["l3"]["v32"],
                              variants={k: dict(v31=rows32[k]["v31"]["pass"], v32=rows32[k]["v32"]["pass"], change=rows32[k]["change"],
                                                change_status=rows32[k]["change_status"], fails_v32=rows32[k]["v32"].get("fails"))
                                        for k in keys if k in rows32})
        except Exception as e:                  # noqa: BLE001 - ожидание - справка, не ворота
            out["v32"] = dict(error=f"{type(e).__name__}: {e}")
    return out


def level2_rerun(top50, cases, keys, sub_cases, tag, shards, machines, base_results=None, base_jobs=None, probe_geom=None, probe_fea=None,
                 results_dir=None, thermal=None, thermal_out=None, thermal_results=None, keys_mode="explicit", fix_commit=None,
                 preliminary=None):
    """jobs_l2_<tag>.json: повторный счёт geom+fea уровня 2 только для вариантов keys (подмножество sub_cases файла заданий cases);
    слияние - в итог основного прогона (merge --rerun-in: колёса - повтора, прочность - основного, повтор прочности - сверка), затем
    пересчёт v3.2 (funnel_l2_thermal.py)"""
    import funnel_l2 as L2
    if shards < MIN_SHARDS:
        raise SystemExit(f"частей {shards}: нужно не меньше {MIN_SHARDS}")
    if not 1 <= machines <= shards:
        raise SystemExit(f"машин {machines} при {shards} частях")
    cp, tp = _p(cases), _p(top50)
    if not os.path.exists(cp):
        raise SystemExit(f"нет файла заданий {cases}")
    doc = json.load(open(cp, encoding="utf-8"))
    if os.path.exists(tp) and (doc.get("input") or {}).get("sha256") != L2._sha(tp):
        raise SystemExit(f"{cases} собран не по {top50} (sha256 входа не совпадает)")
    base = json.load(open(_p(base_results), encoding="utf-8")) if base_results and os.path.exists(_p(base_results)) else None
    if base and (base.get("inputs") or [{}])[0].get("sha256") != L2._sha(cp):
        raise SystemExit(f"итог {base_results} собран не по {cases} (inputs[0].sha256): повторный счёт в него не сливается")
    if os.path.abspath(_p(sub_cases)) == os.path.abspath(cp):
        raise SystemExit("подмножество заданий и исходный файл заданий - один путь")
    sub = subset_cases(cases, keys, sub_cases)
    sp = _p(sub_cases)
    by = {v["key"]: v for v in doc["variants"]}
    # подмножество - как его прочтёт задача (sha256 закреплён) и merge --rerun-cases: перечитанное с диска, против исходного файла
    sub_disk = json.load(open(sp, encoding="utf-8"))
    same = ([v["key"] for v in sub_disk["variants"]] == sub["select"]["keys"] and
            all(v["key"] in by and L2._variant_fp(v) == L2._variant_fp(by[v["key"]]) for v in sub_disk["variants"]))
    per = _cases_counts(sub, shards)
    n_wh, n_dk = sum(p["wheels"] for p in per), sum(p["disks"] for p in per)
    t_wheel, _, _ = _probe_timing(probe_geom)
    _, t_disk, t_disk_basis = _probe_timing(probe_fea or probe_geom)
    files = rerun_code_files(sub_cases)
    setup = [code_check_cmd(files)] + GEOM_SETUP
    # худшее колесо: первый запуск убит сигналом под конец своего тайм-аута, повтор без STEP - до своего (funnel_l2._geom_one: у повтора
    # свой timeout_s) - 2 × WHEEL_TIMEOUT_S. Срок команды раннер отсчитывает от T0 user-data (DEADLINE = T0 + max_min - 8 мин), а dnf,
    # docker pull и клон идут после T0 - BOOT_MIN (вместе с загрузкой, с запасом)
    worst_wheel_s = 2 * L2.WHEEL_TIMEOUT_S
    jobs, mins, worst = [], dict(expected=[], sizing=[]), []
    for m in range(machines):
        mine = [k for k in range(shards) if k % machines == m]
        nw, nd = sum(per[k]["wheels"] for k in mine), sum(per[k]["disks"] for k in mine)
        for w in ("expected", "sizing"):
            wall = _pool_wall_s(nw, nd, t_wheel[w], t_disk * (1.0 if w == "expected" else 2.0), VCPU)
            mins[w].append(BOOT_MIN + SETUP_GEOM_MIN + wall / 60)
        worst.append(RUNNER_UPLOAD_RESERVE_MIN + BOOT_MIN + SETUP_GEOM_MIN + max(worst_wheel_s, wall) / 60 + MARGIN_MIN)
        mm = int(min(120, max(30, math.ceil(1.5 * mins["sizing"][-1]), math.ceil(worst[-1]))))
        jobs.append(dict(name=f"l2-{tag}-geomfea-m{m}", container="ubuntu:24.04", container_setup=setup, max_min=mm,
                         command=(f"/opt/venv/bin/python {REL}/funnel_l2.py run --cases {sub_cases} --what geom,fea --level coarse "
                                  f"--shards {shards} --shard {','.join(map(str, mine))} --workers \"$NPROC\" "
                                  f"--wheel-timeout {L2.WHEEL_TIMEOUT_S:g} --out \"$GTU_OUT\"\n"
                                  "rc=$?\nls -l \"$GTU_OUT\" > \"$GTU_OUT/_parts_list.txt\"\nexit $rc")))
    mh = dict(expected=sum(mins["expected"]) / 60, sizing=sum(mins["sizing"]) / 60)
    defaults = dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=J0.EBS_GB)
    gb = 0.002
    # время колёс подмножества и обычных колёс в основном прогоне (AWS) - для сведения: колёса со сбоем STEP - вместе с повтором без STEP
    aws_t = None
    if base:
        sub_w = {x: y.get("seconds") for r in base["rows"] if r["key"] in set(keys) for x, y in (r.get("geom") or {}).items()}
        norm = [y.get("seconds") for r in base["rows"] for y in (r.get("geom") or {}).values()
                if y.get("rc") == 0 and y.get("step_ok") is not False and y.get("seconds") is not None]
        aws_t = dict(subset_wheels_s=sub_w, normal_wheels_s=dict(n=len(norm), min=min(norm), max=max(norm)) if norm else None,
                     note="основной прогон колёс (части --geom-in итога): колёса со сбоем STEP - вместе с повтором без STEP; колёса с "
                          "кодом 1 - время до отказа проверки объёма (после правки impeller.py они строятся дальше)")
    est = dict(level="L2", what=("повторный счёт подмножества: геометрия колёс (impeller.py, STEP и сетка coarse) + прочность (disk.py, сетка "
                                 f"{L2.MESH_L2['nr']}×{L2.MESH_L2['nz']}) - сверка с основным прогоном"),
               variants=len(sub["variants"]), wheels=n_wh, disks=n_dk, per_shard=per, empty_shards=[p["shard"] for p in per if not p["variants"]],
               t_wheel_s=t_wheel, t_wheel_aws=aws_t, t_disk_s=dict(value=t_disk, sizing=2 * t_disk, basis=t_disk_basis),
               wheel_timeout_s=L2.WHEEL_TIMEOUT_S,
               formula=("машина = загрузка + установка (apt, venv) + пул funnel_l2 из 64 потоков по всем её частям (колёса первыми, затем "
                        "диски); запас по времени диска ×2. Сторож = max(30, 1,5 × по плану, резерв выгрузки раннера "
                        f"{RUNNER_UPLOAD_RESERVE_MIN} + подготовка машины после T0 user-data (dnf, docker pull, клон; загрузка {BOOT_MIN:g}) "
                        f"+ установка {SETUP_GEOM_MIN:g} + худшее колесо 2 × тайм-аут {L2.WHEEL_TIMEOUT_S:g} с (первый запуск убит сигналом "
                        f"под конец тайм-аута, повтор без STEP - до своего) + {MARGIN_MIN:g}) мин"),
               machine_min=dict(expected=[round(x, 1) for x in mins["expected"]], sizing=[round(x, 1) for x in mins["sizing"]],
                                worst_wheel_hang=[round(x, 1) for x in worst]),
               machine_hours=dict(expected=round(mh["expected"], 3), sizing=round(mh["sizing"], 3)), outputs_gb=gb)
    est["usd"] = _usd(mh["expected"], gb)
    est["usd_planning"] = _usd(mh["sizing"], gb)["total_expected"]
    est["upper_bound_usd"] = dict(total=_bound(jobs, defaults))
    # ворота
    imp = "routes/gtu/platform/geom/impeller.py"
    gl = None
    if base_jobs and os.path.exists(_p(os.path.join(REL, base_jobs))):
        gl = (json.load(open(_p(os.path.join(REL, base_jobs)), encoding="utf-8")).get("input") or {}).get("geom_jobs")
    g_commit = ((gl or {}).get("launched") or {}).get("commit")
    blob = _git_show(g_commit, imp) if g_commit else None
    imp_geom = hashlib.sha256(blob).hexdigest() if blob else None
    imp_base = (base or {}).get("code_sha256", {}).get(imp) if base else None
    imp_now = files.get(imp)
    found = rerun_keys(base) if base else {}
    rd = results_dir or os.path.dirname(base_results or cases)
    rerun_args = f"--rerun-in {task_dirs(jobs)} --rerun-cases {sub_cases} --rerun-shards {shards}"
    merge_cmds, merge_basis = _rerun_merge(base_jobs, base, rd, rerun_args)
    if thermal:
        merge_cmds.append(f"python3 {thermal} --l2 {rd}/funnel_l2_results.json --cases {cases} --top50 {top50}"
                          + (f" --thermal {thermal_results}" if thermal_results else "") + (f" --out {thermal_out}" if thermal_out else ""))
    expect = _rerun_expect(base, keys, cases, (thermal_results if thermal else None), top50) if base else None
    if expect and preliminary:
        expect["preliminary"] = preliminary
    gates = dict(
        rule="все пункты - до runner.py run --live",
        code=dict(check=("первая строка container_setup: sha256sum --check по input.code_sha256 (код уровня 2, данные материала и "
                         "make_model.py - RERUN_PINS, подмножество заданий) - при расхождении отказ до apt; проверяет сама задача"),
                  pins=list(RERUN_PINS),
                  need=(f"закоммитить и запушить в ветку {BRANCH} файлы input.code_sha256 в этом виде (подмножество заданий "
                        f"{sub_cases} - новый файл); {', '.join(RERUN_PINS)} - как при сборке (их правят другие потоки): изменились - "
                        "пересобрать в чистой копии HEAD")),
        keys=dict(ok=all(k in by for k in keys), mode=keys_mode, keys=sub["select"]["keys"],
                  found_in_results={k: found.get(k) for k in sub["select"]["keys"]},
                  not_in_results_problems=[k for k in sub["select"]["keys"] if k not in found],
                  results_problems_not_in_keys=[k for k in found if k not in set(keys)],
                  rule=("auto - варианты итога, у которых колесо не построено (rc != 0) или STEP не записан (step_ok = false); список - "
                        "как задан")),
        variants_same=dict(ok=same, check="funnel_l2._variant_fp: колёса, аргументы impeller.py и задания дисков подмножества = исходного "
                                          "файла заданий (так же сверяет merge --rerun-cases)"),
        impeller_changed=dict(ok=bool(imp_now and imp_now != imp_geom and imp_now != imp_base), now=imp_now, geom_run=imp_geom,
                              geom_run_commit=g_commit, base_results=imp_base, fix_commit=fix_commit,
                              note=("impeller.py изменился после прогона колёс основного итога (иначе повтор даст те же отказы): sha256 "
                                    "сейчас против версии в коммите запуска прогона колёс и против code_sha256 итога")),
        base_results=dict(ok=bool(base) and bool((base.get("completeness") or {}).get("ok")), file=base_results,
                          sha256=(L2._sha(_p(base_results)) if base else None), n=(base or {}).get("n"), n_pass=(base or {}).get("n_pass"),
                          check="итог основного прогона полон и собран по исходному файлу заданий (inputs[0].sha256)"),
        decision=dict(ok=_disc_bounds_in(sub) and _creep_l1_in(sub), note=("подмножество несёт задания дисков исходного файла (решения «a» "
                                                                            "и «сплошной», ресурс по кривой уровня 1)"),
                      not_covered=preliminary),
        plan="runner.py plan - код 0 (plan_check.exit_code)")
    out = dict(_comment=(f"Уровень 2, повторный счёт geom+fea только для вариантов {', '.join(sub['select']['keys'])} (подмножество "
                         f"{sub_cases} файла заданий {cases}). Колёса этих вариантов не построились или не записали STEP до правки "
                         f"impeller.py{' ' + fix_commit if fix_commit else ''}; прочность считается заново только для сверки с "
                         "основным прогоном. Слияние - в итог основного прогона (merge --rerun-in), затем пересчёт v3.2" +
                         (" (итог - предварительно: merge.preliminary)" if preliminary else "") + ". Раннер берёт "
                         f"только defaults и jobs. Сгенерировано make_jobs_l23.py --only-keys (--tag {tag}); правки - в нём. НЕ ЗАПУСКАЛОСЬ."),
               defaults=defaults, jobs=jobs,
               input=dict(top50=top50, top50_sha256=(doc.get("input") or {}).get("sha256"), cases=cases, cases_sha256=L2._sha(cp),
                          sub_cases=sub_cases, sub_cases_sha256=L2._sha(sp), keys=sub["select"]["keys"], keys_mode=keys_mode,
                          base_results=base_results, code_sha256=files, shard_rule=sub["shard_rule"],
                          shards=dict(geomfea=shards, machines_geomfea=machines),
                          make_sub_cases=(f"python3 {REL}/make_jobs_l23.py --only-keys {','.join(sub['select']['keys'])} (или auto)"),
                          note="подмножество заданий и код (code_sha256) должны быть в ветке до run (раннер клонирует ветку; задача сверяет суммы)"),
               gates=gates,
               merge=dict(commands=merge_cmds, basis=merge_basis,
                          where=(f"сессия с ключами после run и runner.py collect (папки задач runs/<run_id>/{jobs[0]['name']}…), из "
                                 "корня репозитория; части основного прогона (--in, --geom-in) - те же, что у итога; итог перезаписывается "
                                 "(колёса подмножества - повтора, блок rerun с fea_check), затем v3.2 по нему" +
                                 (f". {preliminary[0].upper()}{preliminary[1:]}" if preliminary else "")),
                          **({"preliminary": preliminary} if preliminary else {}),
                          stop=("задача отказала на первой строке container_setup (sha256sum) - код, данные материала или подмножество в "
                                "клоне ветки не те, что при сборке: пересобрать в чистой копии HEAD (make_jobs_l23.py --only-keys auto); "
                                "если после основного прогона изменились данные материала (materials.json), прочность повтора с ним "
                                "по построению не сойдётся - повтор только колёс (--what geom в команде задачи; merge без частей fea: "
                                "«сверки нет»). merge код 2 (rerun.fea_check.ok = false - прочность повтора не совпала с основным "
                                "прогоном; потеря частей) - итог не коммитить, разбор; колесо снова не построено - причина в rows[].fails "
                                "(последняя строка stderr impeller.py «ОТКАЗ <code> [<kind>]: ...»). v3.2: код 2 - ворота "
                                "funnel_l2_thermal (completeness.failed), код 1 - исключение (трассировка) - разбор; итог v3.2 не "
                                "коммитить")),
               expect=expect, criteria=CRITERIA["L2"], estimate=est)
    return out


# =========================================================================== уровень 3
def level3(slots):
    mc = mean_centrifugal()
    pf = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2]
    halves = dict(a=pf[0::2], b=pf[1::2])
    st_exp, st_siz = stage_minutes("medium", "expected"), stage_minutes("medium", "sizing")
    mm = int(min(720, math.ceil(BOOT_MIN + SETUP_SU2_MIN + st_siz + RESERVE_MIN)))
    jobs = []
    for s in range(slots):
        for stg in (1, 2):
            for h, fr in halves.items():
                jobs.append(dict(name=f"l3-su2-v{s}-st{stg}{h}", max_min=mm, disk_gb=60, container=_SU2["defaults"]["container"],
                                 container_setup=_SU2["defaults"]["container_setup"],
                                 command=(SU2_ENV + f"python {REL}/funnel_l2.py run --cases {L3_CASES} --what su2 --level medium --shards {slots} "
                                                    f"--shard {s} --stage {stg} --pfracs {','.join(map(str, fr))} --tag {h} --workers \"$NPROC\" "
                                                    f"--job-max-min {mm} --base-strategy {SWEEP_PLAN} --work \"$W\" --out \"$GTU_OUT\"")))
    n_full = slots * mc["mean"] * 2                       # задач с колесом (у варианта с одним колесом задачи st2 пусты)
    n_empty = len(jobs) - n_full
    mh = (n_full * (BOOT_MIN + SETUP_SU2_MIN + st_exp) + n_empty * (BOOT_MIN + SETUP_SU2_MIN)) / 60
    mh_siz = (n_full * (BOOT_MIN + SETUP_SU2_MIN + st_siz) + n_empty * (BOOT_MIN + SETUP_SU2_MIN)) / 60
    defaults = dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=60)
    turb_mh = slots * 3.0 * (BOOT_MIN + SETUP_SU2_MIN + st_exp) / 60      # турбина: одна задача (4 точки) на ступень - ветвь запирания короче
    ccx_mh, cht_mh = slots * 2.0, slots * 1.7
    pending = [dict(name="l3-turb-cfd", what="характеристики ступеней турбины на сетке medium (SU2)",
                    ready="НЕ готово: нет геометрии и сетки турбинной решётки (как l2-turb-cfd)",
                    machine_hours=dict(expected=round(turb_mh, 1), sizing=round(turb_mh * st_siz / st_exp, 1)),
                    basis="3 ступени × одна задача (4 точки по 16 процессов) × время задачи medium, как у колеса (оценка)"),
               dict(name="l3-ccx3d", what="трёхмерная прочность, частоты с преднагружением, диаграмма Кэмпбелла и ползучесть колёс и дисков "
                                          "(CalculiX, сектор из STEP impeller.py через Gmsh, циклическая симметрия; навык calculix-rotor)",
                    ready="НЕ готово: кода узла 3D-прочности нет (platform/fea - осесимметричный disk.py; platform/bench/speed_ccx.py - "
                          "только замер скорости ccx на C3D10); STEP колёс есть (impeller.py), турбинных лопаток - нет",
                    machine_hours=dict(expected=round(ccx_mh, 1), sizing=round(ccx_mh * 2, 1)),
                    basis="2 машино-часа на вариант: ~4 колеса × (статика 3 частоты + частоты 10 форм на 5 частотах + ползучесть), "
                          "сектор ~450 тыс. узлов C3D10 (оценка; замера ccx на AWS нет)"),
               dict(name="l3-cht", what="сопряжённый теплообмен печатной/литой горячей части (сопловой аппарат и корпус с каналами "
                                        "охлаждения; OpenFOAM chtMultiRegionFoam, навык openfoam-combustor)",
                    ready="НЕ готово: нет геометрии каналов охлаждения горячей части и словарей областей (у воронки камеры тот же "
                          "пробел - comb-l2-cht); свойства печатных сплавов k(T), cp(T) не собраны",
                    machine_hours=dict(expected=round(cht_mh, 1), sizing=round(cht_mh * 3, 1)),
                    basis="3 млн ячеек × 5000 итераций × 2e-5 ядро-с на ячейку·итерацию / (64 × 0,75) ≈ 1,7 ч на вариант (оценка, замера нет)"),
               dict(name="l3-comb", what="камера сгорания (OpenFOAM: RANS/LES элемента, NOx и CO, температура стенки)",
                    ready="пакет воронки камеры ../combustor/jobs_l3.json (comb_l23.py --level L3) по входу l3_inputs_KV-3.json; "
                          "связь с вариантами двигателя - по типу камеры и p3/T3/T41 (стык не написан); смета - в воронке камеры",
                    machine_hours=dict(expected=0.0, sizing=0.0), basis="считается в смете воронки камеры (comb_budget_results.json)")]
    for p in pending:
        p["usd"] = dict(expected=round(p["machine_hours"]["expected"] * PRICE["alt"], 2), planning=round(p["machine_hours"]["sizing"] * PRICE["alt"], 2))
    gb = n_full * 0.5 * 1.1                               # оценка: рестарты medium (104 Б/узел) и сводки на задачу ~0,5 ГБ
    est = dict(level="L3", slots=slots, su2=dict(level="medium", pfracs=pf, halves=halves, stage_min=dict(expected=round(st_exp, 1), sizing=round(st_siz, 1)),
                                                nodes=NODES["medium"], point_iter=POINT_ITER["medium"], base_iters=BASE_ITERS, jobs=len(jobs),
                                                jobs_with_wheel_expected=round(n_full, 1)),
               machine_hours=dict(expected=round(mh, 1), sizing=round(mh_siz, 1)), outputs_gb=round(gb, 1))
    est["usd"] = _usd(mh, gb)
    est["usd_planning"] = _usd(mh_siz, gb)["total_expected"]
    est["upper_bound_usd"] = dict(total=_bound(jobs, defaults))
    est["pending_usd"] = dict(expected=round(sum(p["usd"]["expected"] for p in pending), 2), planning=round(sum(p["usd"]["planning"] for p in pending), 2))
    est["extension_10"] = dict(note="расширение до 10 вариантов - make_jobs_l23.py --l3-slots 10 (задач вдвое больше, смета ~×2)",
                               usd_expected=round(est["usd"]["total_expected"] * 10 / slots, 2),
                               upper_bound_usd=round(est["upper_bound_usd"]["total"] * 10 / slots, 2))
    doc = dict(_comment=("Уровень 3 воронки (README узла funnel, «Уровни 2-3»). Раннер берёт только defaults и jobs. Задачи - по одной ступени и "
                         "половине точек (a/b) на машину: 4 точки по 16 процессов, сетка medium; вариант с одним колесом - задачи st2 "
                         "завершаются сразу. Сгенерировано make_jobs_l23.py."),
               defaults=defaults, jobs=jobs,
               input=dict(cases=L3_CASES, make_cases=(f"python3 {REL}/funnel_l2.py prepare --input {L1_TOP50} --select {REL}/aws/l2/funnel_l2_results.json "
                                                      f"--top {slots} --out {L3_CASES}"),
                          note="l3_select - прошедшие уровень 2 (не больше 2 на архетип, до 10); меньше 5 - точка остановки"),
               gates=dict(su2="уровень 2 SU2 прошёл (линия coarse получена у >= 3 из 4 точек и расхождение с одномерной моделью в пределах); "
                              "сверка постановки на открытом эталоне (Rotor 37 или CC3, узел su2) - до того числа medium - не характеристика"),
               merge=dict(command=f"python3 {REL}/funnel_l2.py merge --cases {L3_CASES} --in {task_dirs(jobs)} --what su2 "
                                  f"--shards {slots} --out-dir {REL}/aws/l3"),
               pending_jobs=pending, estimate=est)
    return doc


# =========================================================================== уровень 3 v3: SU2 по вердикту 7edd (проба, затем полный)
# Постановка — блок l3_setup вердикта SU2 v3 (routes/gtu/platform/su2/su2_v3_verdict.json: c06 — SST, первый порядок, slow_n2,
# релаксация 0,1, CFL ref, 10 сечений; сетка bl 10 мкм x 1,2 x 15 без зазора; потолок 15 000; критерии v3.2 — v3.1 с порогом
# дисбаланса от сошедшегося эталона, 1,66 %). Вердикт: для полного L3 постановка не годна как есть — сначала проба на 3 колёсах
# (--l3-v3-probe -> jobs_l3_v3_probe.json); полный L3 (все колёса отбора, --l3-v3 -> jobs_l3_v3.json) — только по итогу пробы
# (l3_line.py merge, passed на той же постановке) и решениям владельца по порогу дисбаланса v3.2 и сетке medium
# (fitness.gates_full_l3 вердикта). Вход — отбор уровня 3 итога L2 (L3V3_SELECT): по умолчанию v3.3 (решение 04.12, второе окно);
# v3.2 — флагом --l3-select v32 (здесь v3.2 — версия итога L2, не критериев SU2).
L3V3 = dict(cases=f"{REL}/aws/l3_v3/l3_cases_KV-3_m3900_choke.json",
            verdict="routes/gtu/platform/su2/su2_v3_verdict.json", out_probe="jobs_l3_v3_probe.json", out_full="jobs_l3_v3.json",
            probe_results=f"{REL}/aws/l3_v3/l3_v3_probe_results.json", full_results=f"{REL}/aws/l3_v3/l3_v3_results.json")
# Отбор v3.4 choke (L3V34): правило отбора v3.3 (funnel_l2_thermal.l3_select - прошедшие по убыванию оценки уровня 1, не больше
# 2 на архетип, до 10) по строкам итога L2 v3.3, проход - v33.pass и все колёса компрессора проходят правило запаса по запиранию
# (_l3ch_stage, тот же путь, что задания L3CH). Перепись правила по всем вариантам заданий L2 v3.1 и отбор - файл select
# (make_jobs_l23.py --l3-v34-select), задания уровня 3 отбора - свой файл cases (--l3-choke-cases --l3-select v34): файл
# заданий v3.3/v3.2 (L3CH out) не меняется - по нему идёт проба на AWS (sha256 в пинах jobs_l3_v3_probe.json).
L3V34 = dict(select=f"{REL}/aws/l3_v3/l3_select_v34_choke.json", cases=f"{REL}/aws/l3_v3/l3_cases_KV-3_m3900_v34_choke.json",
             base="v33", date="2026-12-06")
L3V3_SELECT = {   # ключ -> (итог уровня 2 или файл отбора, ключ отбора в summary.l3, что это)
    "v33": (f"{REL}/aws/l2_v31/funnel_l2_v33_thermal_results.json", "v33",
            "итог L2 v3.3: решение 04.12 (второе окно) — диск СТ сплошной, воздух за компрессором, ресурс по «минимальной x2»"),
    "v32": (f"{REL}/aws/l2_v31/funnel_l2_v32_thermal_results.json", "v32",
            "итог L2 v3.2: расчётное тепловое поле дисков (заменён решением 04.12 — только для сравнения)"),
    "v34": (L3V34["select"], "v34",
            "отбор v3.4 choke: правило отбора v3.3 по итогу L2 v3.3 среди вариантов, у которых все колёса компрессора проходят "
            "правило запаса по запиранию входа (choke_margin 1,04, раскрытие не дальше -8 град)")}
L3V3_SELECT_DEFAULT = "v33"
L3V3_SELECT_CASES = {"v34": L3V34["cases"]}   # отборы со своим файлом заданий уровня 3 (прочие - L3V3["cases"])
L3V3_PFRACS = (0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2)      # доли оценки давления выхода char_points.p_out_estimate (7edd: 0,75)
L3V3_NP = 7                                                # 8 x 7 = 56 процессов SU2 <= 61 (make_jobs_su2_v3.MAX_PROCS)
# код, который исполняет задача: l3_line.py и всё, что он импортирует или запускает (тест test_l3: каждый модуль цепочки — в
# пинах); gtu_explore.py — impeller.py custom берёт из него comp_stage (размеры входа колеса)
L3V3_CODE = tuple(f"routes/gtu/platform/{x}" for x in (
    "su2/l3_line.py", "su2/factorial_su2.py", "su2/criteria_v3.py", "su2/sweep_ramp.py", "su2/run_case.py", "su2/char_points.py",
    "su2/impeller_passage.cfg.tpl", "geom/impeller.py", "geom/bl_build.py", "geom/bl_inflate.py")) + ("routes/gtu/gtu_explore.py",)
# Узлы сетки bl колёс отбора: локальная сборка l3_line.py mesh (impeller.py custom, зазор 0, coarse -> bl_build.py --base, один поток)
# 06.12.2026 по заданиям уровня 3 с правилом запаса по запиранию (L3CH: угол атаки args.incidence; запирающее сечение - у
# кромки полулопатки), 3 сборки параллельно на 4 ядрах, 39–123 с на колесо. У 5 колёс с углом 0 и 3 колёс с отказом
# throat_choke (без угла) узлы - как в замере 04.12 по заданиям L2 v3.1; у 14 раскрытых - на 2,5 % меньше ... 0,06 % больше;
# r25_j1018_c1 и r03_j456_c1 собраны дважды - md5 совпал. Сетка на машине строится тем же кодом заново (mesh_info.json - md5 и
# NPOIN в итоге пакета). 6 колёс отбора v3.4 choke (r11_j3147, r45_j93, r50_j484) - та же сборка 06.12.2026 по заданиям L3V34
# cases, 3 параллельно на 4 ядрах, 22–34 с на колесо; r50_j484_c2 собрано дважды - md5 совпал; r26_j53_c1 по заданиям v3.4 -
# те же 143836 узлов, что по L3CH
L3V3_NODES = {"r01_j131_c1": 181814, "r01_j131_c2": 152423, "r03_j456_c1": 165717, "r03_j456_c2": 228873, "r04_j3_c1": 156017,
              "r04_j3_c2": 133717, "r08_j2187_c1": 189999, "r08_j2187_c2": 166462, "r10_j757_c1": 159552, "r10_j757_c2": 334961,
              "r14_j422_c1": 136920, "r14_j422_c2": 307197, "r15_j152_c1": 130709, "r15_j152_c2": 154729, "r25_j1018_c1": 164028,
              "r25_j1018_c2": 168781, "r26_j53_c1": 143836, "r26_j53_c2": 133121, "r21_j428_c1": 152450, "r21_j428_c2": 254371,
              "r46_j764_c1": 181157, "r46_j764_c2": 178003,
              "r11_j3147_c1": 176478, "r11_j3147_c2": 165132, "r45_j93_c1": 145515, "r45_j93_c2": 138957, "r50_j484_c1": 168442,
              "r50_j484_c2": 233845}
L3V3_MESH_S_MAX = 169.0        # наибольшее время сборки сетки (тетраэдры + слой) локально, с: 04.12 r14_j422_c2 169 с (3 сборки
                               # параллельно на 4 ядрах); 06.12 по заданиям L3CH - не больше 123 с (r14_j422_c2), оставлено 169 с
L3V3_MESH_K = 3.0              # запас ко времени сетки на машине (другой процессор, оценка)
L3V3_LEDGER = ("2026-12-03", "2026-12-04T12:00:00")       # окно журнала раннера для цен и потерь спота eu-north-1 (смета воспроизводима)
L3V3_PROBE_RULE = ("3 колеса разной трудности из отбора: (1) первая ступень лучшего по уровню 1 варианта; (2) наибольшее M1t "
                   "(трансзвуковой вход); (3) наименьшее b2/D2 (узкий выход); совпадение — следующее по тому же признаку")
L3V3_DECISIONS = (("threshold", "--decision-threshold", "порог дисбаланса v3.2 1,66 % (наибольший дисбаланс венца сошедшегося "
                                                        "эталона x 1,1; решение 04.12 вечер, заменяет 1,5 % v3.1) для полного L3"),
                  ("mesh_medium", "--decision-mesh-medium", "сетка medium (сеточная сходимость дисбаланса) — до или после полного L3"))
# Задания уровня 3 с правилом запаса по запиранию входа (README узла, «Уровень 3: запирание входа»). Проба 0199 на заданиях
# L2 v3.1 заперла все 3 колеса на 0,925–0,985 расчётного расхода: уровень 1 закладывает условное горло (M 0,8 на среднем
# радиусе, запас 1,038 по построению), а у колеса impeller.py запирает сечение у кромки полулопатки (SU2 / m_geo 0,804–0,807 на
# трёх колёсах пробы; гипотезы и выбор - choke_calibration.json). Правило: колёса отбора (объединение L3V3_SELECT) из заданий
# v3.1 как есть + угол атаки args.incidence <= 0, при котором запирание (наименьшее по сечениям входа) >= CHOKE_K m
# (impeller.Impeller(choke_margin=CHOKE_K)); l3_line.py передаёт его в impeller.py (--incidence). Колесо, которому не хватает
# CHOKE_INC_MIN, записывается с отказом throat_choke (без угла; вход мал - пересчёт уровня 1) и в задачи не идёт: ворота
# l3ch_check - в l3v3_doc, превью полного L3 в пробе - без таких колёс.
L3CH = dict(src=f"{REL}/aws/l2_v31/l2_cases_KV-3_m3900_v31.json", out=f"{REL}/aws/l3_v3/l3_cases_KV-3_m3900_choke.json",
            calibration="routes/gtu/platform/geom/choke_calibration.json", date="2026-12-06")
L3CH_VARIANT_KEYS = ("key", "div_rank", "j", "idx", "arch", "niche", "scheme", "score_l1", "eta_th_shaft_pct", "n_rpm", "rotor_join")
L3CH_STAGE_KEYS = ("id", "stage", "stage_n", "args", "meanline", "inlet_basis")
L3CH_RULE_KEYS = ("model", "B", "tol", "K", "inc_min_deg", "grid", "split_dm", "gas", "calibration", "calibration_sha256")
L3CH_REL_TOL = 1e-9      # ворота: запас, пересчитанный по записанному углу атаки, против записанного


def _su2_mods():
    su2 = os.path.join(GTU, "platform", "su2")
    if su2 not in sys.path:
        sys.path.insert(0, su2)
    import factorial_su2 as FS            # noqa: E402
    import make_jobs_su2_v3 as MJ3        # noqa: E402
    return FS, MJ3


def _sha_rel(path):
    return hashlib.sha256(open(_p(path), "rb").read()).hexdigest()


def _geom_mods():
    geom = os.path.join(GTU, "platform", "geom")
    if geom not in sys.path:
        sys.path.insert(0, geom)
    import impeller as I                  # noqa: E402
    import choke_calibration as CC        # noqa: E402
    return I, CC


def l3ch_rule():
    """блок правила запаса по запиранию заданий уровня 3: константы impeller.CHOKE_* и калибровка (путь, sha256)"""
    I, _ = _geom_mods()
    if not os.path.isfile(_p(L3CH["calibration"])):
        raise SystemExit(f"нет калибровки {L3CH['calibration']} - python3 routes/gtu/platform/geom/choke_calibration.py")
    return dict(model=I.CHOKE_MODEL, B=dict(I.CHOKE_B), tol=I.CHOKE_TOL, K=I.CHOKE_K, inc_min_deg=I.CHOKE_INC_MIN,
                grid=list(I.CHOKE_GRID), split_dm=I.CHOKE_SPLIT_DM, gas=dict(gamma=I.CHOKE_GAMMA, R=I.CHOKE_R),
                calibration=L3CH["calibration"], calibration_sha256=_sha_rel(L3CH["calibration"]),
                text=(f"запирание = наименьшее по сечениям входа (1 - B) x расход при M = 1 в геометрическом сечении "
                      f"(impeller.Impeller.throat, зазор 0, как l3_line.py): горло входа B {I.CHOKE_B['main']}, у кромки полулопатки "
                      f"B {I.CHOKE_B['split']} (гипотеза {I.CHOKE_MODEL}, choke_calibration.json); угол атаки (лопатка минус поток, обе "
                      f"кромки входа) - наименьшее раскрытие i <= 0, при котором запирание >= K x расход, вниз до 0,01 град; дальше "
                      f"{I.CHOKE_INC_MIN:g} град - отказ throat_choke (вход мал, пересчёт уровня 1); ошибка предсказания запирания до "
                      f"{I.CHOKE_TOL * 100:.1f} % (скользящий контроль, оценка)"))


def _choke_rec(ch, margin0):
    """блок choke ступени: запас, угол, сечения (m_geo, запирание, запас каждого)"""
    return dict(incidence_deg=ch["incidence_deg"], margin=ch["margin"], margin_at_zero_incidence=margin0, limit=ch["limit"],
                m_choke=ch["m_choke"], inc_to_l1_stall_deg=ch["inc_to_l1_stall_deg"],
                sections={k: {x: v[x] for x in ("m_geo", "m_choke", "margin", "A_side_m2", "o_mid_mm")}
                          for k, v in ch["sections"].items()})


def l3ch_refused(doc):
    """ступени заданий уровня 3 с отказом правила (choke.refused) -> {id: причина}"""
    return {s["id"]: s["choke"]["refused"] for v in doc.get("variants", []) for s in v.get("stages", [])
            if (s.get("choke") or {}).get("refused")}


def _l3ch_stage(st):
    """одна ступень по правилу запаса (l3_choke_cases и l3v34_scan - один путь): (запись ступени, ошибка сборки или None).
    Запись: id, args, meanline как есть, args.incidence по правилу (impeller.Impeller(choke_margin=K)) и блок choke; запас
    вторым способом - колесо с записанным углом, как его строит l3_line.py (--incidence). Ступень, которой не хватает раскрытия
    до CHOKE_INC_MIN, - без угла, choke.refused (код throat_choke, запас при 0 и при CHOKE_INC_MIN). Ошибка: иной отказ
    построения, способы расходятся"""
    I, CC = _geom_mods()
    m0 = CC.l3_impeller(st).choke()["margin"]
    s = {x: st[x] for x in L3CH_STAGE_KEYS if x in st}
    try:
        imp = CC.l3_impeller(st, choke_margin=I.CHOKE_K)
    except I.InputsRefused as e:
        if e.code != "throat_choke":
            return None, f"{st['id']}: {e}"
        ch8 = CC.l3_impeller(dict(st, args=dict(st["args"], incidence=I.CHOKE_INC_MIN))).choke()
        s["choke"] = dict(refused=dict(code=e.code, reason=str(e)), margin_at_zero_incidence=m0,
                          margin_at_inc_min=ch8["margin"], limit_at_inc_min=ch8["limit"])
        return s, None
    s["args"] = dict(st["args"], incidence=float(imp.p["incidence"]))
    rec = _choke_rec(imp.choke(), m0)
    m2 = CC.l3_impeller(s).choke()["margin"]
    s["choke"] = rec
    if m2 < I.CHOKE_K or not math.isclose(m2, rec["margin"], rel_tol=L3CH_REL_TOL):
        return s, f"{st['id']}: запас по записанному углу {m2:.6f} != {rec['margin']:.6f} или < {I.CHOKE_K}"
    return s, None


def _l3ch_map(stages, workers=1):
    """_l3ch_stage по ступеням в их порядке; workers > 1 - пул процессов (итог тот же: то же колесо, тот же код)"""
    if workers > 1 and len(stages) > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(min(workers, len(stages))) as ex:
            return list(ex.map(_l3ch_stage, stages))
    return [_l3ch_stage(st) for st in stages]


def l3v3_cases(select=None):
    """файл заданий уровня 3 отбора: свой у отборов L3V3_SELECT_CASES (v34), у прочих (v33, v32) - L3V3["cases"]"""
    return L3V3_SELECT_CASES.get(select or L3V3_SELECT_DEFAULT) or L3V3["cases"]


def l3ch_selects(select=None):
    """отборы, чьи варианты идут в один файл заданий уровня 3 с отбором select: у отбора со своим файлом (L3V3_SELECT_CASES) -
    он один; у прочих - объединение отборов без своего файла (v33, v32) в порядке L3V3_SELECT. Возврат: (отборы, файл)"""
    key = select or L3V3_SELECT_DEFAULT
    if key not in L3V3_SELECT:
        raise SystemExit(f"--l3-select {key!r}: есть {sorted(L3V3_SELECT)}")
    if key in L3V3_SELECT_CASES:
        return [key], L3V3_SELECT_CASES[key]
    return [k for k in L3V3_SELECT if k not in L3V3_SELECT_CASES], L3CH["out"]


def l3_choke_cases(select=None, workers=1):
    """задания уровня 3 (L3CH): варианты отборов l3ch_selects(select) (по умолчанию объединение v3.3 и v3.2 -> L3CH["out"]; v34 -
    свой файл) из заданий L2 v3.1 (ступени - id, args, meanline как есть; диски, камера и прочее - в исходном файле),
    args.incidence по правилу запаса (impeller.Impeller(choke_margin=K)) и блок choke (_l3ch_stage). Отказ сборки: у ступени уже
    есть incidence (до расчёта), иной отказ построения, способы расходятся"""
    keys_sel, _ = l3ch_selects(select)
    src = json.load(open(_p(L3CH["src"]), encoding="utf-8"))
    sels = {k: l3v3_selection(k) for k in keys_sel}
    keys = []
    for k in keys_sel:
        keys += [v for v in sels[k]["variants"] if v not in keys]
    by = {v["key"]: v for v in src["variants"]}
    miss = [k for k in keys if k not in by]
    if miss:
        raise SystemExit(f"{L3CH['src']}: нет вариантов отбора L3: {miss}")
    pre = [st["id"] for k in keys for st in by[k]["stages"] if st["args"].get("incidence") is not None]
    if pre:
        raise SystemExit(f"{L3CH['src']}: в исходных заданиях уже есть incidence: {pre} (правило подбирает угол само)")
    res = iter(_l3ch_map([st for k in keys for st in by[k]["stages"]], workers))
    variants, bad = [], []
    for k in keys:
        v, stages = by[k], []
        for _ in v["stages"]:
            s, err = next(res)
            if err:
                bad.append(err)
            if s is not None:
                stages.append(s)
        variants.append(dict({x: v[x] for x in L3CH_VARIANT_KEYS if x in v}, stages=stages))
    if bad:
        raise SystemExit("задания уровня 3 не собраны: " + "; ".join(bad))
    recs = [s["choke"] for v in variants for s in v["stages"] if not s["choke"].get("refused")]
    ref = [s["id"] for v in variants for s in v["stages"] if s["choke"].get("refused")]
    rrec = [s["choke"] for v in variants for s in v["stages"] if s["choke"].get("refused")]
    incs = [r["incidence_deg"] for r in recs]
    own = (select or L3V3_SELECT_DEFAULT) in L3V3_SELECT_CASES
    return dict(
        title="уровень 3: задания отбора с правилом запаса по запиранию входа" + (f" (отбор {keys_sel[0]})" if own else ""),
        date=L3V34["date"] if own else L3CH["date"], kv=src.get("kv"), status="оценка",
        method=("ступени - как в заданиях L2 v3.1 (impeller.py --case custom по размерам уровня 1); args.incidence - угол атаки "
                "входа по правилу choke_rule (impeller.Impeller(choke_margin=K)); ступень с отказом правила (choke.refused) - без "
                "угла и в задачи не идёт; сгенерировано make_jobs_l23.py --l3-choke-cases"
                + (f" --l3-select {keys_sel[0]}" if own else "")),
        source=dict(path=L3CH["src"], sha256=_sha_rel(L3CH["src"]), title=src.get("title"), date=src.get("date")),
        selection={k: dict(path=x["path"], sha256=x["sha256"], l3_key=x["l3_key"], variants=x["variants"]) for k, x in sels.items()},
        choke_rule=l3ch_rule(),
        n_variants=len(variants), n_stages=len(recs) + len(ref), refused=ref,
        summary=dict(incidence_deg=[min(incs), max(incs)], at_zero_incidence=sum(1 for x in incs if x == 0.0),
                     opened=sum(1 for x in incs if x < 0.0), refused=len(ref),
                     limit={k: sum(1 for r in recs if r["limit"] == k) for k in sorted({r["limit"] for r in recs})},
                     margin_at_zero_incidence=[round(min(r["margin_at_zero_incidence"] for r in recs + rrec), 4),
                                               round(max(r["margin_at_zero_incidence"] for r in recs + rrec), 4)],
                     margin=[round(min(r["margin"] for r in recs), 4), round(max(r["margin"] for r in recs), 4)],
                     inc_to_l1_stall_deg_min=min(r["inc_to_l1_stall_deg"] for r in recs)),
        variants=variants)


def _dup_stage_ids(doc):
    """id ступеней, встречающиеся в заданиях больше одного раза (по всем вариантам), по возрастанию"""
    ids = [s.get("id") for v in doc.get("variants", []) for s in v.get("stages", [])]
    return sorted({i for i in ids if ids.count(i) > 1}, key=str)


def l3ch_check(doc, stages):
    """ворота заданий уровня 3 (l3v3_doc): блок choke_rule есть и совпадает с impeller.CHOKE_* и калибровкой (sha256);
    исходные задания - те же (sha256); у ступени задачи нет отказа правила (throat_choke - пересчёт уровня 1), есть
    args.incidence, прочие args - как в исходных заданиях; запас, пересчитанный по записанному углу (колесо как у l3_line.py),
    >= K и совпадает с записанным. Возвращает список нарушений (пусто - ворота открыты)."""
    I, CC = _geom_mods()
    rule = doc.get("choke_rule")
    if not rule:
        return ["в заданиях нет блока choke_rule (правило запаса по запиранию) - make_jobs_l23.py --l3-choke-cases"]
    want, bad = l3ch_rule(), []
    for k in L3CH_RULE_KEYS:
        if rule.get(k) != want[k]:
            bad.append(f"choke_rule.{k} {rule.get(k)!r} != {want[k]!r} (impeller / калибровка изменились - пересобрать задания)")
    src = doc.get("source") or {}
    if src.get("path") != L3CH["src"] or src.get("sha256") != _sha_rel(L3CH["src"]):
        bad.append(f"исходные задания {src.get('path')} sha256 {str(src.get('sha256'))[:12]} != {L3CH['src']} "
                   f"{_sha_rel(L3CH['src'])[:12]}")
    orig = {s["id"]: s for v in json.load(open(_p(L3CH["src"]), encoding="utf-8"))["variants"] for s in v["stages"]}
    by = {s.get("id"): s for v in doc.get("variants", []) for s in v.get("stages", [])}
    dup = _dup_stage_ids(doc)
    if dup:
        bad.append(f"повтор id колёс в заданиях: {dup} (l3_line.py берёт первую запись, проверка - последнюю)")
    for sid in stages:
        st = by.get(sid)
        if st is None:
            bad.append(f"{sid}: нет в заданиях")
            continue
        inc, rec = st["args"].get("incidence"), st.get("choke") or {}
        if rec.get("refused"):
            bad.append(f"{sid}: отказ правила запаса по запиранию ({rec['refused'].get('code')}) - вход мал, пересчёт уровня 1")
            continue
        if inc is None:
            bad.append(f"{sid}: нет args.incidence (правило запаса по запиранию)")
            continue
        rest = {k: v for k, v in st["args"].items() if k != "incidence"}
        if sid in orig and rest != orig[sid]["args"]:
            bad.append(f"{sid}: args (кроме incidence) не как в исходных заданиях {L3CH['src']}")
        if rec.get("incidence_deg") != inc:
            bad.append(f"{sid}: choke.incidence_deg {rec.get('incidence_deg')!r} != args.incidence {inc!r}")
        m = CC.l3_impeller(st).choke()["margin"]
        if m < I.CHOKE_K:
            bad.append(f"{sid}: запас по запиранию {m:.4f} < {I.CHOKE_K}")
        if not isinstance(rec.get("margin"), (int, float)) or not math.isclose(m, rec["margin"], rel_tol=L3CH_REL_TOL):
            bad.append(f"{sid}: запас по запиранию пересчётом {m:.6f} != записанного {rec.get('margin')!r}")
    return bad


def main_l3_choke_cases(a):
    """--l3-choke-cases [--l3-select v34]: пишет файл заданий отбора (l3ch_selects: L3CH["out"] - v3.3 и v3.2, L3V34["cases"] -
    v34) или --out-l3; другие файлы не трогаются"""
    doc = l3_choke_cases(a.l3_select, a.l3_workers)
    path = a.out_l3 or _p(l3ch_selects(a.l3_select)[1])
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
        fh.write("\n")
    sm = doc["summary"]
    print(f"{os.path.relpath(path, REPO)}: {doc['n_variants']} вариантов, {doc['n_stages']} колёс; угол атаки {sm['incidence_deg']} град "
          f"(без раскрытия {sm['at_zero_incidence']}, раскрыто {sm['opened']}, отказ throat_choke {sm['refused']}: {doc['refused']}); "
          f"запирает {sm['limit']}; запас при угле 0 {sm['margin_at_zero_incidence']}, после {sm['margin']}; до признака срыва "
          f"уровня 1 не меньше {sm['inc_to_l1_stall_deg_min']:.2f} град")
    return 0


def l3v3_selection(select=None):
    """отбор уровня 3 итога L2: ключ L3V3_SELECT -> путь итога, ключ summary.l3, варианты (по убыванию оценки уровня 1), sha256"""
    key = select or L3V3_SELECT_DEFAULT
    if key not in L3V3_SELECT:
        raise SystemExit(f"--l3-select {key!r}: есть {sorted(L3V3_SELECT)}")
    path, l3key, what = L3V3_SELECT[key]
    if not os.path.isfile(_p(path)):
        raise SystemExit(f"нет итога уровня 2 {path} (отбор {key}) - сначала закоммитить итог L2"
                         + (" (отбор v3.4 choke - make_jobs_l23.py --l3-v34-select)" if key == "v34" else ""))
    res = json.load(open(_p(path), encoding="utf-8"))
    sel = (res.get("summary", {}).get("l3") or {}).get(l3key)
    if not sel:
        raise SystemExit(f"{path}: нет summary.l3.{l3key}")
    if key == "v34":
        bad = l3v34_check(res)
        if bad:
            raise SystemExit(f"{path}: отбор v3.4 choke не по текущим входам (l3v34_check): " + "; ".join(bad)
                             + " - пересобрать make_jobs_l23.py --l3-v34-select")
    return dict(key=key, path=path, l3_key=f"summary.l3.{l3key}", what=what, variants=list(sel), sha256=_sha_rel(path))


def l3v34_scan(workers=1):
    """перепись правила запаса по запиранию по всем вариантам заданий L2 v3.1 (L3CH src): каждое колесо компрессора - _l3ch_stage
    (тот же путь, что задания уровня 3); вариант проходит, если ни одно колесо не в отказе throat_choke. По колесу - угол атаки,
    запас, запирающее сечение, запас при угле 0; у отказа - причина, запас при CHOKE_INC_MIN и его сечение"""
    src = json.load(open(_p(L3CH["src"]), encoding="utf-8"))
    stages = [st for v in src["variants"] for st in v["stages"]]
    pre = [st["id"] for st in stages if st["args"].get("incidence") is not None]
    if pre:
        raise SystemExit(f"{L3CH['src']}: в исходных заданиях уже есть incidence: {pre} (правило подбирает угол само)")
    res = _l3ch_map(stages, workers)
    bad = [e for _, e in res if e]
    if bad:
        raise SystemExit("перепись правила запаса не собрана: " + "; ".join(bad))
    by = {s["id"]: s["choke"] for s, _ in res}
    out = []
    for v in src["variants"]:
        wheels = []
        for st in v["stages"]:
            c = by[st["id"]]
            w = dict(id=st["id"], stage_n=st.get("stage_n"), m=st["args"]["m"])
            if c.get("refused"):
                w.update(passed=False, refused=c["refused"]["code"], reason=c["refused"]["reason"],
                         margin_at_zero_incidence=c["margin_at_zero_incidence"], margin_at_inc_min=c["margin_at_inc_min"],
                         limit_at_inc_min=c["limit_at_inc_min"])
            else:
                w.update(passed=True, incidence_deg=c["incidence_deg"], margin=c["margin"], limit=c["limit"],
                         margin_at_zero_incidence=c["margin_at_zero_incidence"], inc_to_l1_stall_deg=c["inc_to_l1_stall_deg"])
            wheels.append(w)
        out.append(dict(key=v["key"], div_rank=v.get("div_rank"), arch=v.get("arch"), score_l1=v.get("score_l1"),
                        passed=all(w["passed"] for w in wheels), wheels=wheels))
    return out


def _l3v34_rows(base):
    """строки итога L2 базового отбора (L3V34 base) и проход по нему (v33.pass)"""
    res = json.load(open(_p(base["path"]), encoding="utf-8"))
    vk = base["l3_key"].split(".")[-1]
    return res["rows"], vk


def l3v34_pick(rows, vk, choke_pass):
    """отбор v3.4: funnel_l2_thermal.l3_select (правило v3.3, порядок строк итога - как у него) по проходу vk и правилу запаса"""
    import funnel_l2_thermal as L2T
    return L2T.l3_select([dict(r, p=bool(r[vk]["pass"] and choke_pass[r["key"]])) for r in rows], "p")


def l3v34_select_doc(workers=1):
    """файл отбора v3.4 choke (L3V34 select): перепись правила запаса (l3v34_scan) по 50 вариантам, отбор правилом v3.3 среди
    прошедших итог L2 v3.3 и правило запаса, что сохранено, что выбыло и что вошло (архетип, место по оценке уровня 1, разница
    оценки). Ворота: правило повторяет отбор v3.3 по строкам итога; варианты переписи и итога L2 - одни и те же"""
    import funnel_l2_thermal as L2T
    base = l3v3_selection(L3V34["base"])
    rows, vk = _l3v34_rows(base)
    re0 = L2T.l3_select([dict(r, p=r[vk]["pass"]) for r in rows], "p")
    if re0 != base["variants"]:
        raise SystemExit(f"правило l3_select не повторяет отбор {base['key']} по строкам итога: {re0} != {base['variants']}")
    scan = l3v34_scan(workers)
    by = {x["key"]: x for x in scan}
    keys = [r["key"] for r in rows]
    if sorted(keys) != sorted(by):
        raise SystemExit(f"варианты итога L2 и заданий L2 v3.1 разные: {sorted(set(keys) ^ set(by))}")
    choke = {k: x["passed"] for k, x in by.items()}
    sel = l3v34_pick(rows, vk, choke)
    order = sorted(rows, key=lambda r: -r["score_l1"])
    place = {r["key"]: i for i, r in enumerate(order, 1)}
    rv = {r["key"]: r for r in rows}

    def brief(k):
        r = rv[k]
        return dict(key=k, arch=r["arch"], score_l1=r["score_l1"], rank_l1=place[k], div_rank=r.get("div_rank"))

    dropped = [dict(brief(k), refused=[w["id"] for w in by[k]["wheels"] if not w["passed"]]) for k in base["variants"] if k not in sel]
    added = [k for k in sel if k not in base["variants"]]
    replaced, pos = [], {r["key"]: i for i, r in enumerate(order)}
    for d in dropped:                          # выбывший -> вошедший того же архетипа (по порядку внутри архетипа)
        same = [x for x in dropped if x["arch"] == d["arch"]]
        new = [k for k in added if rv[k]["arch"] == d["arch"]]
        k_in = new[same.index(d)] if same.index(d) < len(new) else None
        hi = pos[k_in] if k_in else len(order)
        skipped = [dict(key=r["key"], rank_l1=place[r["key"]], v33_pass=r[vk]["pass"], choke_pass=choke[r["key"]],
                        in_v34=r["key"] in sel)
                   for r in order[pos[d["key"]] + 1:hi] if r["arch"] == d["arch"]]
        rep = {"out": d["key"], "arch": d["arch"], "refused": d["refused"], "in": k_in, "rank_l1_out": d["rank_l1"],
               "score_l1_out": d["score_l1"], "skipped": skipped,
               "why": ("правило v3.3 (не больше 2 на архетип): следующий по оценке уровня 1 вариант того же архетипа, прошедший итог "
                       "L2 v3.3 и правило запаса; skipped - пропущенные между ними (не прошли одно из двух или уже в отборе)")}
        if k_in:
            rep.update(rank_l1_in=place[k_in], score_l1_in=rv[k_in]["score_l1"], d_score_l1=rv[k_in]["score_l1"] - d["score_l1"],
                       div_rank_out=d["div_rank"], div_rank_in=rv[k_in].get("div_rank"))
        replaced.append(rep)
    arch = {}
    for r in order:
        arch.setdefault(r["arch"], []).append(dict(key=r["key"], rank_l1=place[r["key"]], score_l1=r["score_l1"],
                                                   v33_pass=r[vk]["pass"], choke_pass=choke[r["key"]],
                                                   in_v33=r["key"] in base["variants"], in_v34=r["key"] in sel))
    n_w = sum(len(x["wheels"]) for x in scan)
    n_wp = sum(1 for x in scan for w in x["wheels"] if w["passed"])
    for x in scan:
        x.update(v33_pass=rv[x["key"]][vk]["pass"], rank_l1=place[x["key"]], in_v33=x["key"] in base["variants"],
                 in_v34=x["key"] in sel)
    res = json.load(open(_p(base["path"]), encoding="utf-8"))
    return dict(
        title="уровень 3: отбор v3.4 choke - правило отбора v3.3 среди вариантов, у которых все колёса компрессора проходят правило "
              "запаса по запиранию входа",
        date=L3V34["date"], kv=json.load(open(_p(L3CH["src"]), encoding="utf-8")).get("kv"), status="оценка",
        method=("перепись: каждое колесо компрессора каждого варианта заданий L2 v3.1 - правило запаса по запиранию тем же путём, что "
                "задания уровня 3 (make_jobs_l23._l3ch_stage: impeller.Impeller(choke_margin=K), запирание - наименьшее по сечениям "
                "входа); вариант проходит, если ни одно колесо не в отказе throat_choke. Отбор - funnel_l2_thermal.l3_select (правило "
                "funnel_l2.merge, как отбор v3.3) по строкам итога L2 v3.3, проход - v33.pass и правило запаса. Сгенерировано "
                "make_jobs_l23.py --l3-v34-select"),
        base=dict(key=base["key"], path=base["path"], sha256=base["sha256"], l3_key=base["l3_key"], variants=base["variants"],
                  rule_reproduces=True),
        source=dict(path=L3CH["src"], sha256=_sha_rel(L3CH["src"])),
        choke_rule=l3ch_rule(),
        n_variants=len(scan), n_wheels=n_w, n_wheels_pass=n_wp, n_choke_pass=sum(choke.values()),
        **{f"n_{vk}_pass": sum(1 for r in rows if r[vk]["pass"]),
           f"n_{vk}_and_choke_pass": sum(1 for r in rows if r[vk]["pass"] and choke[r["key"]])},
        summary=dict(l3=dict(v34=sel, n_v34=len(sel), stop_point=len(sel) < L2T.L3_MIN, rule=(res.get("summary", {}).get("l3") or {}).get("rule"),
                             base=base["variants"], kept=[k for k in base["variants"] if k in sel], dropped=dropped,
                             added=[brief(k) for k in added], replaced=replaced,
                             arch_v34=dict(Counter(rv[k]["arch"] for k in sel)),
                             function="make_jobs_l23.l3v34_pick -> funnel_l2_thermal.l3_select (правило funnel_l2.merge)")),
        archetypes=arch,
        variants=scan)


def l3v34_check(doc):
    """ворота файла отбора v3.4 choke (без пересчёта колёс): базовый итог L2 и задания L2 v3.1 - те же (sha256), правило запаса -
    текущее (l3ch_rule), правило отбора повторяет базовый отбор по строкам итога и даёт summary.l3.v34 по записанной переписи
    (вариант проходит - все его колёса прошли), у каждого колеса отбора нет отказа. Возвращает список нарушений"""
    bad = []
    b, src = doc.get("base") or {}, doc.get("source") or {}
    want = L3V3_SELECT.get(L3V34["base"])
    if not want or b.get("path") != want[0] or b.get("sha256") != (_sha_rel(want[0]) if os.path.isfile(_p(want[0])) else None):
        bad.append(f"базовый итог L2 {b.get('path')} sha256 {str(b.get('sha256'))[:12]} - не текущий {want and want[0]}")
        return bad
    if src.get("path") != L3CH["src"] or src.get("sha256") != _sha_rel(L3CH["src"]):
        bad.append(f"задания L2 {src.get('path')} sha256 {str(src.get('sha256'))[:12]} != {L3CH['src']} {_sha_rel(L3CH['src'])[:12]}")
    rule, cur = doc.get("choke_rule") or {}, l3ch_rule()
    for k in L3CH_RULE_KEYS:
        if rule.get(k) != cur[k]:
            bad.append(f"choke_rule.{k} {rule.get(k)!r} != {cur[k]!r}")
    vs = {x["key"]: x for x in doc.get("variants") or []}
    if any(x["passed"] != all(w["passed"] for w in x["wheels"]) for x in vs.values()):
        bad.append("проход варианта не равен «все колёса прошли»")
    rows, vk = _l3v34_rows(dict(path=want[0], l3_key=f"summary.l3.{want[1]}"))
    if sorted(r["key"] for r in rows) != sorted(vs):
        bad.append("варианты переписи и итога L2 разные")
        return bad
    sel = (doc.get("summary", {}).get("l3") or {}).get("v34")
    if l3v34_pick(rows, vk, {k: x["passed"] for k, x in vs.items()}) != sel:
        bad.append("summary.l3.v34 не повторяется правилом по записанной переписи")
    if l3v34_pick(rows, vk, {k: True for k in vs}) != b.get("variants"):
        bad.append("правило без переписи не повторяет базовый отбор")
    bad += [f"{k}: колесо в отказе правила запаса" for k in sel or [] if not (vs.get(k) or {}).get("passed")]
    return bad


def main_l3v34_select(a):
    """--l3-v34-select: пишет L3V34["select"] (или --out-l3); другие файлы не трогаются"""
    doc = l3v34_select_doc(a.l3_workers)
    path = a.out_l3 or _p(L3V34["select"])
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
        fh.write("\n")
    l3 = doc["summary"]["l3"]
    print(f"{os.path.relpath(path, REPO)}: правило запаса прошли {doc['n_choke_pass']} из {doc['n_variants']} вариантов "
          f"({doc['n_wheels_pass']} из {doc['n_wheels']} колёс); итог L2 и правило - {doc['n_v33_and_choke_pass']}; отбор v3.4 "
          f"{l3['n_v34']}: {l3['v34']}; выбыли {[d['out'] for d in l3['replaced']]}, вошли {[d['in'] for d in l3['replaced']]}")
    return 0


def l3v3_wheels(select=None, cases=None):
    """колёса отбора уровня 3 (l3v3_selection — по убыванию оценки уровня 1) из файла заданий: ступень, вариант, место, π и M1t
    одномерной модели, b2/D2, двусторонний вход"""
    sel = l3v3_selection(select)["variants"]
    doc = json.load(open(_p(cases or l3v3_cases(select)), encoding="utf-8"))
    by = {v["key"]: v for v in doc["variants"]}
    miss = [k for k in sel if k not in by]
    if miss:
        raise SystemExit(f"в заданиях нет вариантов отбора L3: {miss}")
    out = []
    for rank, k in enumerate(sel, 1):
        for st in by[k]["stages"]:
            a, ml = st["args"], st.get("meanline") or {}
            out.append(dict(stage=st["id"], variant=k, rank=rank, stage_n=st.get("stage_n"), pr_1d=ml.get("PRs"), m1t=ml.get("M1t"),
                            u2=ml.get("U2"), b2_d2=a["b2"] / a["d2"], double_sided=bool(a.get("double_sided")), m=a["m"], rpm=a["rpm"]))
    return out


def l3v3_probe_pick(wheels):
    """три колеса пробы по L3V3_PROBE_RULE"""
    picked = []

    def take(cands, why):
        for w in cands:
            if w["stage"] not in [p["stage"] for p in picked]:
                picked.append(dict(w, why=why))
                return
    take(sorted(wheels, key=lambda w: (w["rank"], w["stage_n"])), "первая ступень лучшего по уровню 1 варианта")
    take(sorted(wheels, key=lambda w: -(w["m1t"] or 0)), "наибольшее M1t (трансзвуковой вход)")
    take(sorted(wheels, key=lambda w: w["b2_d2"]), "наименьшее b2/D2 (узкий выход)")
    return picked


def l3v3_times(nodes, setup, tm, launches, l_typ):
    """время пакета (8 точек параллельно по L3V3_NP процессов, одна сетка; пакет — самая медленная точка): ожидаемое — C и
    итерации победителя перебора v3 (вердикт, точка 0,75); до потолка — точка у помпажа идёт до потолка итераций при наибольшем C
    первого порядка 7edd; срок — C_sizing и потолок итераций; сторож — загрузка + сборка SU2 + сетка + срок + агрегаты + сбор +
    резерв выгрузки"""
    FS, MJ3 = _su2_mods()
    c_lo, c_hi = tm["C_us_winner"]
    c_cap = float(tm["C_us_first_order_success"][1])
    it_lo, it_hi = setup["iters_expected_winner"]
    cap, csz = int(setup["iter_cap"]), float(tm["C_sizing_us"])
    ls = MJ3.LAUNCH_S[0] + MJ3.LAUNCH_S[1] * nodes
    lo = it_lo * c_lo * 1e-6 * nodes / L3V3_NP + l_typ * ls
    hi = it_hi * c_hi * 1e-6 * nodes / L3V3_NP + l_typ * ls
    at_cap = cap * c_cap * 1e-6 * nodes / L3V3_NP + launches * ls
    lim = cap * csz * 1e-6 * nodes / L3V3_NP + launches * ls + 300
    tl = int(math.ceil(lim / 60.0) * 60)
    mesh_min = max(1.0, L3V3_MESH_S_MAX * L3V3_MESH_K / 60)
    fixed = MJ3.BOOT_MIN + MJ3.SETUP_MIN + mesh_min
    max_min = int(math.ceil(fixed + tl / 60 + MJ3.AGGR_MIN + MJ3.FINISH_MIN + MJ3.RUNNER_RESERVE_MIN + 4))
    if max_min > 720:
        raise SystemExit(f"сторож {max_min} мин > 720 (узлов {nodes})")
    tail = MJ3.AGGR_MIN + MJ3.FINISH_MIN
    return dict(nodes=nodes, run_min_expected=[round(lo / 60, 1), round(hi / 60, 1)], time_limit_s=tl, max_min=max_min,
                machine_min_expected=[round(fixed + lo / 60 + tail, 1), round(fixed + hi / 60 + tail, 1)],
                run_min_at_cap=round(at_cap / 60, 1), machine_min_at_cap=round(fixed + at_cap / 60 + tail, 1),
                run_min_at_cap_sizing=round(lim / 60, 1), mesh_min=round(mesh_min, 1))


def l3v3_command(stage, t, cases_sha, setup_sha, cases=None):
    """команда пакета: коды l3_line.py pack 4 (sha256 заданий/постановки) и 3 (сетка) - задача падает; 2 и прочее - в pack_exit.txt"""
    FS, MJ3 = _su2_mods()
    args = ["--cases", cases or L3V3["cases"], "--cases-sha", cases_sha, "--setup", L3V3["verdict"], "--setup-sha", setup_sha, "--stage", stage,
            "--pfracs", ",".join(f"{x:g}" for x in L3V3_PFRACS), "--np", str(L3V3_NP), "--time-limit", str(t["time_limit_s"]),
            "--job-max-min", str(t["max_min"]), "--work", "\"$W\"", "--out", "\"$GTU_OUT\"", "--su2-src", "/opt/SU2-src"]
    return "\n".join(list(MJ3.M.ENV_LINES) + ["python routes/gtu/platform/su2/l3_line.py pack " + " ".join(args)
                                              + " > \"$GTU_OUT/pack.out\" 2>&1 || { rc=$?; echo \"pack exit $rc\" >> "
                                                "\"$GTU_OUT/pack_exit.txt\"; if [ $rc -eq 3 ] || [ $rc -eq 4 ]; then exit $rc; fi; }"])


def l3v3_estimate(packs, kind):
    """смета по журналу раннера (eu-north-1, окно L3V3_LEDGER): медиана спота, верх MaxPrice, частота потерь (верхняя оценка) и
    ожидаемое время с повторами (make_jobs_su2_v3.expected_with_losses); сценарий «до потолка» — в каждом пакете одна точка
    (у помпажа) идёт до потолка итераций (пакет ждёт самую медленную точку); верхняя граница - как у раннера"""
    FS, MJ3 = _su2_mods()
    lg_all = MJ3.ledger_stats(since=L3V3_LEDGER[0], until=L3V3_LEDGER[1])
    region = MJ3.LAUNCH_REGIONS[0]
    lg = lg_all.get(region) or {}
    price = (lg.get("spot_usd_h") or {}).get("median") or MJ3.M.PRICE_EXPECTED
    p_upper = max((v.get("max_usd_h") or [0, 0])[1] for v in lg_all.values()) if lg_all else MJ3.M.PRICE_UPPER
    lam = (lg.get("lost_per_machine_h") or [None, None])[1] or 0.0
    disk_gb = MJ3.DISK_GB
    usd_h = price + MJ3.M.IPV4_USD_H + disk_gb * MJ3.M.DISK_USD_GB_H
    lo = sum(p["machine_min_expected"][0] for p in packs) / 60
    hi = sum(p["machine_min_expected"][1] for p in packs) / 60
    cap_h = sum(p["machine_min_at_cap"] for p in packs) / 60
    losses = [MJ3.expected_with_losses(p["machine_min_expected"][1] / 60, lam) for p in packs]
    losses_cap = [MJ3.expected_with_losses(p["machine_min_at_cap"] / 60, lam) for p in packs]
    tot_loss = sum(x["hours"] for x in losses)
    tot_loss_cap = sum(x["hours"] for x in losses_cap)
    gb = sum(len(L3V3_PFRACS) * (0.01 + p["nodes"] * 13 * 8 / 1e9) for p in packs)
    storage = gb * (MJ3.M.S3_USD_GB_MONTH + MJ3.M.EGRESS_USD_GB)
    one = sum((p_upper + disk_gb * MJ3.M.DISK_USD_GB_H + MJ3.M.IPV4_USD_H) * (p["max_min"] + GRACE_MIN) / 60 for p in packs)
    slots = max(1, (lg.get("quota_spot_vcpu") or 448) // 64)
    waves = math.ceil(len(packs) / slots)
    return dict(kind=kind, jobs=len(packs), points=len(packs) * len(L3V3_PFRACS), instance_type=f"{MJ3.ITYPE}, без запасного (D7)",
                launch=dict(regions=[region], retries=MJ3.RETRIES, flags=f"--regions {region} --retries {MJ3.RETRIES}"),
                machine_hours=dict(expected=[round(lo, 2), round(hi, 2)], with_spot_losses=round(tot_loss, 2)),
                usd_expected=dict(total=[round(lo * usd_h + storage, 1), round(hi * usd_h + storage, 1)],
                                  with_spot_losses=round(tot_loss * usd_h + storage, 1), rate_usd_h=round(usd_h, 4),
                                  spot_price_usd_h=price,
                                  spot_price_source=(f"медиана спота {MJ3.ITYPE} в {region} по журналу раннера {L3V3_LEDGER[0]} – {L3V3_LEDGER[1]} "
                                                     f"(n {(lg.get('spot_usd_h') or {}).get('n')})")),
                at_cap=dict(machine_hours=round(cap_h, 2), machine_hours_with_spot_losses=round(tot_loss_cap, 2),
                            usd=round(cap_h * usd_h + storage, 1), usd_with_spot_losses=round(tot_loss_cap * usd_h + storage, 1),
                            wall_clock_h=round(max(p["machine_min_at_cap"] for p in packs) / 60 * waves, 1),
                            rule=("в каждом пакете самая медленная точка (у помпажа, доля 1,0–1,2; перебор 7edd считал только 0,75) "
                                  "идёт до потолка 15 000 итераций при наибольшем C первого порядка 7edd (C_us_first_order_success); "
                                  "срок задачи (C_sizing 18 мкс) это покрывает")),
                spot_losses=dict(region=region, lost_per_machine_h=lam,
                                 p_loss_per_job=[round(min(x["p_loss"] for x in losses), 3), round(max(x["p_loss"] for x in losses), 3)],
                                 p_fail_all_attempts_max=round(max(x["p_fail_all"] for x in losses), 4)),
                upper_bound_usd=round(one, 1), upper_bound_usd_all_retries=round(one * (MJ3.RETRIES + 1), 1),
                upper_bound_rule=(f"с запасом: (наибольший MaxPrice журнала за окно по всем регионам {p_upper} + диск {disk_gb} ГБ + IPv4) x "
                                  f"(max_min + {GRACE_MIN})/60 на машину; all_retries - все {MJ3.RETRIES + 1} попытки каждой задачи до сторожа; "
                                  "MaxPrice, который ставит plan для eu-north-1, - plan_max_price_usd_h"),
                wall_clock_h=round(max(p["machine_min_expected"][1] for p in packs) / 60 * waves, 1),
                wall_clock_rule=f"машины параллельно (квота спота {lg.get('quota_spot_vcpu') or 448} vCPU / 64 = {slots}), верх ожидаемого времени",
                outputs_gb=round(gb, 2),
                ledger=dict(path="routes/gtu/platform/aws/ledger.jsonl", since=L3V3_LEDGER[0], until=L3V3_LEDGER[1], itype=MJ3.ITYPE,
                            regions=lg_all),
                usd_per_point_expected=round(hi * usd_h / max(1, len(packs) * len(L3V3_PFRACS)), 2))


def l3v3_same_probe_wheels(pr_sha, cases, stages):
    """проба на другом файле заданий уровня 3 ветки (L3V3["cases"] или L3V3_SELECT_CASES) с sha256 pr_sha: правило запаса
    (choke_rule) и исходные задания (source) те же, записи колёс пробы (id, args с углом атаки, meanline, choke) в нём и в файле
    cases одинаковы - колёса, сетки и точки пробы те же. Возврат: (файл пробы или None, [расхождения])"""
    known = [L3V3["cases"]] + list(L3V3_SELECT_CASES.values())
    other = next((c for c in known if c != cases and os.path.isfile(_p(c)) and _sha_rel(c) == pr_sha), None)
    if other is None:
        return None, ["файла заданий с этим sha256 в ветке нет"]
    a, b = (json.load(open(_p(x), encoding="utf-8")) for x in (other, cases))
    bad = [f"{k} файла пробы и текущего разные" for k in ("choke_rule", "source") if a.get(k) != b.get(k)]
    for nm, d in (("пробы", a), ("текущем", b)):                # повтор id: словарь берёт последнюю запись, l3_line - первую
        dup = _dup_stage_ids(d)
        if dup:
            bad.append(f"повтор id колёс в файле {nm}: {dup}")
    sa = {s["id"]: s for v in a["variants"] for s in v["stages"]}
    sb = {s["id"]: s for v in b["variants"] for s in v["stages"]}
    bad += [f"{s}: запись колеса пробы разная" for s in stages if s not in sa or s not in sb or sa[s] != sb[s]]
    return other, bad


def l3v3_probe_gate(pr, wheels, cases=None):
    """ворота полного L3 по итогу пробы (l3_line.py merge): passed is True; постановка пробы (setup_sha256 итога и каждого пакета) —
    текущий вердикт; задания (cases_sha256) — текущие или другой файл заданий уровня 3 ветки с теми же записями колёс пробы
    (l3v3_same_probe_wheels: отбор v3.4 choke и проба на заданиях v3.3); ожидались и есть колёса пробы по текущему отбору; проблем
    нет. Возвращает список нарушений (пусто — ворота открыты)."""
    bad = []
    cases = cases or L3V3["cases"]
    vsha, csha = _sha_rel(L3V3["verdict"]), _sha_rel(cases)
    if pr.get("passed") is not True:
        bad.append(f"passed {pr.get('passed')!r} (нужно true)")
    if pr.get("setup_sha256") != vsha:
        bad.append(f"постановка пробы setup_sha256 {str(pr.get('setup_sha256'))[:12]} != текущий вердикт {vsha[:12]} - вердикт "
                   "пересобран после пробы: полный L3 на непроверенной постановке")
    want = sorted(p["stage"] for p in l3v3_probe_pick(wheels))
    psha, ok_sha = pr.get("cases_sha256"), {csha}
    if psha != csha:
        other, diff = l3v3_same_probe_wheels(psha, cases, want)
        if other and not diff:
            ok_sha.add(psha)
        else:
            bad.append(f"задания пробы cases_sha256 {str(psha)[:12]} != текущие {csha[:12]}"
                       + (f" ({other}: {'; '.join(diff)})" if other else ""))
    if sorted(pr.get("expected") or []) != want:
        bad.append(f"колёса пробы {sorted(pr.get('expected') or [])} != колёса пробы по текущему отбору {want}")
    ws = pr.get("wheels") or {}
    for s in want:
        w = ws.get(s)
        if not w:
            bad.append(f"нет колеса пробы {s}")
            continue
        if not (w.get("probe") or {}).get("pass"):
            bad.append(f"{s}: проба колеса не пройдена")
        if w.get("setup_sha256") != vsha or w.get("cases_sha256") not in ok_sha:
            bad.append(f"{s}: пакет считался не на текущих вердикте и заданиях (sha256)")
    if pr.get("missing") or pr.get("problems"):
        bad.append(f"нет {pr.get('missing')}, проблем {len(pr.get('problems') or [])}")
    return bad


def l3v3_doc(stages, kind, wheels, picked=None, probe_results=None, selection=None, decisions=None):
    """файл задач уровня 3 v3: проба (kind probe) или полный (kind full); раннер берёт defaults и jobs"""
    FS, MJ3 = _su2_mods()
    vd = json.load(open(_p(L3V3["verdict"]), encoding="utf-8"))
    setup, tm, fit = vd["l3_setup"], vd["time_model"], vd["fitness"]
    if not setup:
        raise SystemExit("вердикт SU2 v3 без l3_setup: постановки для L3 нет")
    miss = [s for s in stages if s not in L3V3_NODES]
    if miss:
        raise SystemExit(f"нет замера узлов сетки (L3V3_NODES): {miss} - l3_line.py mesh")
    sel = selection or l3v3_selection()
    cases = l3v3_cases(sel["key"])
    bad = l3ch_check(json.load(open(_p(cases), encoding="utf-8")), stages)
    if bad:
        raise SystemExit(f"задания уровня 3 {cases} не проходят ворота запирания (l3ch_check): " + "; ".join(bad))
    imb_tol = setup["criteria_thresholds"]["imb_tol"]
    strat = FS.build_strategy_v3(dict(setup["levels"]), {}, {"base_load": L3V3_PFRACS[0], "iter_cap": setup["iter_cap"]})
    launches, l_typ = MJ3.launches(strat), len(strat["steps"])
    files = {f: _sha_rel(f) for f in L3V3_CODE + (L3V3["verdict"], cases)}
    src = json.load(open(os.path.join(GTU, "platform", "su2", "jobs_aws_su2_kv3_v3.json"), encoding="utf-8"))["defaults"]
    defaults = dict(src, container_setup=[code_check_cmd(files)] + list(src["container_setup"]), disk_gb=MJ3.DISK_GB)
    tag = "l3v3p" if kind == "probe" else "l3v3"
    packs, jobs = [], []
    for st in stages:
        t = l3v3_times(L3V3_NODES[st], setup, tm, launches, l_typ)
        t.update(stage=st, job=f"{tag}-{st.replace('_', '-')}")
        packs.append(t)
    for t in sorted(packs, key=lambda x: -x["max_min"]):
        jobs.append(dict(name=t["job"], max_min=t["max_min"],
                         command=l3v3_command(t["stage"], t, files[cases], files[L3V3["verdict"]], cases)))
    est = l3v3_estimate(packs, kind)
    out_dir = L3V3["probe_results"] if kind == "probe" else L3V3["full_results"]
    merge = dict(command=(f"python3 routes/gtu/platform/su2/l3_line.py merge --in {task_dirs(jobs)} --cases {cases} --setup "
                          f"{L3V3['verdict']} --expect {','.join(stages)} --out {out_dir}"),
                 note=("папки задач - после runner.py collect; линия пересчитывается по l3_point.json (второй способ) и сверяется с "
                       "пакетом; sha256 постановки и заданий каждого пакета сверяются с текущими"))
    doc = dict(
        _comment=(f"Уровень 3 воронки, SU2 v3 ({'проба' if kind == 'probe' else 'полный'}): линия частоты колёс на постановке вердикта "
                  f"SU2 v3 (su2_v3_verdict.json, l3_setup {setup['combo']}); на машину - одно колесо, {len(L3V3_PFRACS)} точек по "
                  f"{L3V3_NP} процессов, каждая точка - свой разгон с нуля до доли pfrac оценки давления выхода. Раннер берёт только "
                  "defaults и jobs. AWS не вызывался; runner.py plan - без AWS. Числа сметы - оценка. Сгенерировано make_jobs_l23.py "
                  + (f"--l3-v3-probe --l3-select {sel['key']}." if kind == "probe" else f"--l3-v3 --l3-select {sel['key']}.")),
        defaults=defaults, jobs=jobs,
        input=dict(cases=cases, verdict=L3V3["verdict"], code_sha256=files,
                   selection=dict(sel, wheels=len(wheels),
                                  about=f"{sel['l3_key']} ({len(sel['variants'])} вариантов, {len(wheels)} колёс): {sel['what']}"),
                   pfracs=list(L3V3_PFRACS),
                   pfracs_about=("доли оценки давления выхода (char_points.p_out_estimate по одномерной модели колеса), а не "
                                 "расчётной точки; перебор 7edd считал одну долю 0,75"),
                   np=L3V3_NP),
        setup=dict(combo=setup["combo"], levels=setup["levels"], mesh=setup["mesh"], iter_cap=setup["iter_cap"], stop=setup["stop"],
                   criteria=setup["criteria"], criteria_version=setup.get("criteria_version"), imb_tol=imb_tol,
                   imb_tol_provenance=_imb_tol_basis(vd), launches_max=launches, steps=[x["name"] for x in strat["steps"]],
                   eta_bias_pp_kv3=vd["eta_bias_first_order"].get("kv3_stage1", {}).get("d_eta_pp_range")),
        verdict_fitness=dict(full_l3=fit["full_l3"], probe=fit["probe"], reasons=fit["reasons"],
                             fixes=[dict(id=x["id"], status=x["status"]) for x in fit["fixes"]],
                             gates_full_l3=fit.get("gates_full_l3")),
        wheels=[dict(w, nodes=L3V3_NODES.get(w["stage"])) for w in wheels if w["stage"] in stages],
        packs=packs, estimate=est, merge=merge,
        time_model=dict(C_us_winner=tm["C_us_winner"], C_us_at_cap=tm["C_us_first_order_success"][1], C_sizing_us=tm["C_sizing_us"],
                        iters_expected=setup["iters_expected_winner"], iter_cap=setup["iter_cap"], np=L3V3_NP, launches_max=launches,
                        steps=l_typ, launch_s=f"{MJ3.LAUNCH_S[0]:g} с + {MJ3.LAUNCH_S[1]:g} с x узлы", mesh_s_local_max=L3V3_MESH_S_MAX,
                        mesh_k=L3V3_MESH_K,
                        rule=("пакет - самая медленная из 8 точек (общая сетка): ожидаемое - итерации и C победителя перебора v3 "
                              "(c06: 4389–7303 итераций, 12,1–14,8 мкс) при доле 0,75; до потолка (machine_min_at_cap) - точка у "
                              "помпажа идёт до 15 000 итераций при C 15,3 мкс; срок - потолок 15 000 x C_sizing 18 мкс"),
                        nodes_source=("L3V3_NODES - локальная сборка l3_line.py mesh 06.12.2026 по заданиям уровня 3 с углом "
                                      "атаки (тот же код, один поток)")))
    if kind == "probe":
        doc["probe"] = dict(rule=L3V3_PROBE_RULE, picked=[dict(stage=p["stage"], variant=p["variant"], why=p["why"], pr_1d=p["pr_1d"],
                                                               m1t=p["m1t"], b2_d2=round(p["b2_d2"], 4), double_sided=p["double_sided"])
                                                          for p in picked or []],
                            pass_rule=(f"колесо: сетка; все точки оценены {setup.get('criteria_version')}; success >= 4 из 8 точек, "
                                       "подряд по давлению >= 3; расход одномерной модели внутри линии (l3_line.probe_pass); проба "
                                       "пройдена - все 3 колеса (merge passed)"),
                            checks_not=(f"проба судит по {setup.get('criteria_version')} с тем же порогом дисбаланса {_pct(imb_tol)} %: "
                                        "она проверяет, что порог держится на новых колёсах, но не что дисбаланс - погрешность сетки "
                                        "(это сетка medium)"))
        e5 = (vd.get("v32") or {}).get("etalon_step05") or {}
        doc["gates"] = dict(
            etalon_v32=dict(ok=None, check=(f"до запуска: шаг 0.5 по {setup.get('criteria_version')} - эталон шага 0 по истории с S3 "
                                            "(повтор criteria_v3.py etalon, блок v32): ворота - v32.gate.ok, то есть вердикт success, "
                                            "imbalance_rows_le_tol is True (пары MassFlowIn_k/Out_k каждого венца за 500 итераций <= "
                                            f"{_pct(imb_tol)} %) и венцов >= 2; пар нет - not_checked, ворота закрыты; сессия с "
                                            "ключами, без машин"),
                            expected=("по числам шага 0.5 v3.1 (венцы " + ", ".join(f"{_pct(x, 3)} %" for x in
                                                                               (e5.get("rows_imbalance_mean") or {}).values())
                                      + f") - каждый венец <= {_pct(imb_tol)} %: ворота откроются (rows_within_tol "
                                      f"{(e5.get('rows_within_tol') or {}).get('v3.2')}); подтверждает только повтор по истории"),
                            v31_result=("шаг 0.5 по v3.1 по истории с S3: " + str((e5.get("v31_reported") or {}).get("verdict"))
                                        + ", gate.ok " + str(((e5.get("v31_reported") or {}).get("gate") or {}).get("ok")).lower()
                                        + " - сошедшийся эталон не прошёл порог 1,5 % (ошибка критерия) -> v3.2"),
                            why="лестница доверия: критерий сначала проверяется на сошедшемся эталоне"),
            code=dict(ok=None, check=("закоммитить и запушить код и данные input.code_sha256 в ветку " + BRANCH +
                                      " - первая строка container_setup сверяет sha256, иначе отказ до apt")),
            plan=dict(ok=None, check="runner.py plan - код 0 (plan_check)"))
        doc["full_l3_preview"] = None
    else:
        doc["gates"] = dict(probe=dict(ok=bool(probe_results is not None and not l3v3_probe_gate(probe_results, wheels, cases)),
                                       source=L3V3["probe_results"],
                                       check=("итог пробы l3_line.py merge: passed is True, постановка и задания - текущие (sha256) "
                                              "или файл заданий ветки с теми же записями колёс пробы (l3v3_same_probe_wheels), "
                                              "колёса - проба по текущему отбору (l3v3_probe_gate)")),
                            owner={k: dict(ok=bool((decisions or {}).get(k)), decision=(decisions or {}).get(k), flag=f, what=w)
                                   for k, f, w in L3V3_DECISIONS},
                            code=dict(ok=None, check="закоммитить и запушить код и данные input.code_sha256 в ветку " + BRANCH),
                            plan=dict(ok=None, check="runner.py plan - код 0 (plan_check)"))
    return doc


def _pct(x, n=2):
    """доля -> проценты для текста: запятая, n знаков"""
    return f"{x * 100:.{n}f}".replace(".", ",")


def _imb_tol_basis(vd):
    """происхождение порога дисбаланса из вердикта (v32.provenance): правило, эталон, множитель, решение"""
    pv = (vd.get("v32") or {}).get("provenance") or {}
    if not pv:
        return None
    return dict(version=pv.get("version"), imb_tol=pv.get("imb_tol"), rule=pv.get("rule"), factor=pv.get("factor"),
                max_row_imbalance=pv.get("max_row_imbalance"), raw=pv.get("raw"), ndigits=pv.get("ndigits"),
                etalon_run=(pv.get("etalon") or {}).get("run_id"), rows=(pv.get("etalon") or {}).get("rows_imbalance_mean"),
                decision=pv.get("decision"))


def l3v3_write(doc, path, plan=True):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    if plan:
        FS, MJ3 = _su2_mods()
        est = dict(ledger=doc["estimate"]["ledger"], usd_expected=doc["estimate"]["usd_expected"])
        doc["plan_check"] = MJ3.plan_check(path, est)
        doc["gates"]["plan"]["ok"] = doc["plan_check"]["exit_code"] == 0
        mps = [float(x) for ln in doc["plan_check"].get("lines") or [] for x in re.findall(r"MaxPrice ([0-9.]+)/ч", ln)]
        if mps:                                                  # верхняя граница по MaxPrice, который ставит раннер для этого пакета
            e, mp = doc["estimate"], max(mps)
            e["plan_max_price_usd_h"] = mp
            e["upper_bound_usd_plan_maxprice"] = round(sum((mp + MJ3.DISK_GB * MJ3.M.DISK_USD_GB_H + MJ3.M.IPV4_USD_H)
                                                           * (p["max_min"] + GRACE_MIN) / 60 for p in doc["packs"]), 1)
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
    return doc


def main_l3v3(a):
    """--l3-v3-probe: проба на 3 колёсах (jobs_l3_v3_probe.json, с превью сметы полного L3); --l3-v3: полный L3 (все колёса отбора) -
    только при итоге пробы, прошедшем ворота l3v3_probe_gate (--probe-results, по умолчанию aws/l3_v3/l3_v3_probe_results.json), и
    со ссылками на решения владельца (--decision-threshold, --decision-mesh-medium); иначе отказ. Другие файлы не трогаются."""
    sel = l3v3_selection(a.l3_select)
    wheels = l3v3_wheels(a.l3_select)
    cases = l3v3_cases(sel["key"])
    name = L3V3["out_full"] if a.l3_v3 else L3V3["out_probe"]
    if not a.out_l3 and os.path.isfile(os.path.join(HERE, name)):         # файл задач другого отбора (например, уже на AWS) не трогается
        old = ((json.load(open(os.path.join(HERE, name), encoding="utf-8")).get("input") or {}).get("selection") or {}).get("key")
        if old and old != sel["key"]:
            raise SystemExit(f"{name} собран по отбору {old}, а не {sel['key']} - не перезаписывается; путь - --out-l3")
    if a.l3_v3:
        dec = {k: (getattr(a, f[2:].replace("-", "_")) or "").strip() for k, f, _ in L3V3_DECISIONS}
        nod = [f"{f} ({w})" for k, f, w in L3V3_DECISIONS if not dec[k]]
        if nod:
            raise SystemExit("полный L3 v3: нет ссылки на решение владельца: " + "; ".join(nod) + " - окно владельцу, а не запуск")
        pr_path = _p(a.probe_results or L3V3["probe_results"])
        if not os.path.isfile(pr_path):
            raise SystemExit(f"полный L3 v3: нет итога пробы {os.path.relpath(pr_path, REPO)} - сначала проба (--l3-v3-probe), "
                             "runner.py collect и l3_line.py merge")
        pr = json.load(open(pr_path, encoding="utf-8"))
        bad = l3v3_probe_gate(pr, wheels, cases)
        if bad:
            raise SystemExit(f"полный L3 v3: проба не открывает ворота ({os.path.relpath(pr_path, REPO)}): " + "; ".join(bad)
                             + " - разбор, а не запуск")
        doc = l3v3_doc([w["stage"] for w in wheels], "full", wheels, probe_results=pr, selection=sel, decisions=dec)
        path = a.out_l3 or os.path.join(HERE, L3V3["out_full"])
    else:
        picked = l3v3_probe_pick(wheels)
        doc = l3v3_doc([p["stage"] for p in picked], "probe", wheels, picked=picked, selection=sel)
        ref = l3ch_refused(json.load(open(_p(cases), encoding="utf-8")))
        full = l3v3_doc([w["stage"] for w in wheels if w["stage"] not in ref], "full", wheels, selection=sel)
        doc["full_l3_preview"] = dict(jobs=len(full["jobs"]), estimate={k: full["estimate"][k] for k in
                                                                        ("points", "machine_hours", "usd_expected", "at_cap",
                                                                         "upper_bound_usd", "upper_bound_usd_all_retries",
                                                                         "wall_clock_h")},
                                      refused_throat_choke=[w["stage"] for w in wheels if w["stage"] in ref],
                                      gate=("итог пробы проходит l3v3_probe_gate и есть решения владельца (--decision-threshold, "
                                            "--decision-mesh-medium) -> make_jobs_l23.py --l3-v3 -> jobs_l3_v3.json; колёса с "
                                            "отказом правила запаса по запиранию (refused_throat_choke) в превью не входят, полный "
                                            "L3 с ними не собирается (l3ch_check) - сначала пересчёт уровня 1"))
        path = a.out_l3 or os.path.join(HERE, L3V3["out_probe"])
    doc = l3v3_write(doc, path, plan=not a.no_plan)
    e = doc["estimate"]
    print(f"{os.path.basename(path)}: отбор {sel['key']}, {len(doc['jobs'])} задач ({', '.join(j['name'] for j in doc['jobs'])}); "
          f"ожидаемо {e['usd_expected']['total']} долл. (с потерями спота {e['usd_expected']['with_spot_losses']}), до потолка "
          f"{e['at_cap']['usd']}, верхняя граница {e['upper_bound_usd']} ({e['upper_bound_usd_all_retries']} со всеми повторами); "
          f"plan: код {(doc.get('plan_check') or {}).get('exit_code')}")
    return 0 if a.no_plan or doc["plan_check"]["exit_code"] == 0 else 1


# =========================================================================== сводная смета
def ledger_runs():
    rows = [json.loads(x) for x in open(os.path.join(GTU, "platform", "aws", "ledger.jsonl"), encoding="utf-8")]
    launch = {r["iid"]: r for r in rows if r["ev"] == "launch"}
    by = defaultdict(lambda: dict(usd=0.0, machine_min=0.0, jobs=[]))
    for r in rows:
        if r["ev"] != "end":
            continue
        l = launch[r["iid"]]
        dur = max(60.0, r["t_end"] - l["t_launch"])
        b = by[r["run_id"]]
        b["usd"] += (l["spot_usd_h"] + l["ebs_usd_h"] + l["ip_usd_h"]) * dur / 3600
        b["machine_min"] += dur / 60
        b["jobs"].append(r["job"])
    return {k: dict(usd=round(v["usd"], 3), machine_min=round(v["machine_min"], 1), jobs=sorted(v["jobs"])) for k, v in by.items()}


FUNNEL_RUNS = {   # прогоны воронки двигателя в журнале (README узла, разделы уровня 0)
    "20261114T231900Z-b7cc": dict(level="L0", what="отладка, выборка v1 (заменена)", results="снято (выборка v1 заменена v2)"),
    "20261114T232200Z-7ce3": dict(level="L0", what="полный, выборка v1 (заменена)", results="S3: <префикс ALPHA_O_S3>/gtu/funnel/l0_full_20261114T232200Z-7ce3/"),
    "20261115T010201Z-1a6e": dict(level="L0", what="отладка, выборка v2, N = 2000 × 3 точки", results=f"{REL}/l0_aws_debug/"),
    "20261115T010625Z-8893": dict(level="L0", what="полный, выборка v2: KV-3 200 000, KV-1 и KV-6 по 50 000", results=(
        f"{REL}/l0_aws_full/ (JSON); CSV - S3 <префикс ALPHA_O_S3>/gtu/funnel/l0v2_full_20261115T010625Z-8893/")),
}


def pkg(path):
    d = json.load(open(os.path.join(REPO, path), encoding="utf-8"))
    e = d.get("estimate") or {}
    u = e.get("usd") or {}
    exp = u.get("total_expected") if isinstance(u, dict) else None
    up = e.get("upper_bound_usd")
    if isinstance(up, dict):
        up = up.get("total")
    up = up if up is not None else (e.get("usd_upper_bound") or (d.get("plan_check") or {}).get("forecast_usd"))
    return dict(file=path, jobs=len(d["jobs"]), expected=exp, upper=up, planning=e.get("usd_planning"),
                pending_expected=(e.get("pending_usd") or {}).get("expected", 0.0), pending_planning=(e.get("pending_usd") or {}).get("planning", 0.0))


def budget(l2, l3, plans):
    runs = ledger_runs()
    spent = round(sum(v["usd"] for v in runs.values()), 3)
    funnel_spent = round(sum(runs.get(k, {}).get("usd", 0.0) for k in FUNNEL_RUNS), 3)
    rows = []
    for lev, f, status in [("L0", f"{REL}/jobs_l0_debug.json", "сделан: 20261115T010201Z-1a6e"), ("L0", f"{REL}/jobs_l0.json", "сделан: 20261115T010625Z-8893"),
                           ("L1", f"{REL}/jobs_l1_debug.json", "ждёт"), ("L1", f"{REL}/jobs_l1.json", "ждёт"), ("L1", f"{REL}/jobs_l1_fea.json", "ждёт входа"),
                           ("L2", f"{REL}/jobs_l2.json", "ждёт уровня 1 и ворот SU2"), ("L3", f"{REL}/jobs_l3.json", "ждёт уровня 2")]:
        p = pkg(f)
        p.update(level=lev, status=status, plan_exit_code=plans.get(os.path.basename(f)))
        if lev == "L0":
            rid = status.split(": ")[1]
            p["actual_usd"] = runs.get(rid, {}).get("usd")
            p["actual_machine_min"] = runs.get(rid, {}).get("machine_min")
        rows.append(p)
    l1fea = next(r for r in rows if r["file"].endswith("jobs_l1_fea.json"))
    l1fea["expected"] = l1fea["expected"] or round(0.5 * PRICE["alt"], 2)        # оценка: машина ~30 мин (300 вариантов × до 3 колёс по 5-20 с)
    eng = dict(expected=round(sum((r["actual_usd"] if r.get("actual_usd") is not None else (r["expected"] or 0)) for r in rows), 2),
               planning=round(sum((r["actual_usd"] if r.get("actual_usd") is not None else (r.get("planning") or r["expected"] or 0)) + r["pending_planning"] for r in rows), 2),
               upper=round(sum((r["actual_usd"] if r.get("actual_usd") is not None else (r["upper"] or 0)) + r["pending_planning"] for r in rows), 2),
               pending_planning=round(sum(r["pending_planning"] for r in rows), 2))
    l01_upper = round(sum((r["actual_usd"] if r.get("actual_usd") is not None else (r["upper"] or 0)) for r in rows if r["level"] in ("L0", "L1")), 2)
    comb = json.load(open(os.path.join(GTU, "combustor", "comb_budget_results.json"), encoding="utf-8"))["totals"]
    others = [dict(name="воронка камеры: калибровка + уровни 1-3 + каналы (comb_budget_results.json)", expected=round(comb["combustor_expected"], 2),
                   planning=round(comb["combustor_planning"], 2), upper=round(comb["combustor_upper"], 2))]
    for name, f in [("камера L0, N = 262 144 (сделан 20261115T001745Z-f1da)", "routes/gtu/combustor/jobs_aws_comb_l0.json"),
                    ("SU2 KV-3: перебор стратегий разгона", "routes/gtu/platform/su2/jobs_aws_su2_kv3_sweep.json"),
                    ("SU2 KV-3: medium", "routes/gtu/platform/su2/jobs_aws_su2_kv3.json"),
                    ("SU2 KV-3: fine", "routes/gtu/platform/su2/jobs_aws_su2_kv3_fine.json"),
                    ("органические циклы (сделан 20261115T001745Z-f55e)", "routes/gtu/organic/jobs_aws_organic.json")]:
        p = pkg(f)
        done = "сделан" in name
        rid = name.split("сделан ")[1].rstrip(")") if done else None
        others.append(dict(name=name, file=f, expected=(runs.get(rid, {}).get("usd") if done else p["expected"]),
                           planning=(runs.get(rid, {}).get("usd") if done else p["expected"]),
                           upper=(runs.get(rid, {}).get("usd") if done else p["upper"])))
    oth = {k: round(sum((o[k] or 0) for o in others), 2) for k in ("expected", "planning", "upper")}
    other_spent = round(spent - funnel_spent - sum(runs.get(r, {}).get("usd", 0) for r in ("20261115T001745Z-f1da", "20261115T001745Z-f55e")), 3)
    total = {k: round(eng[k] + oth[k] + other_spent, 2) for k in ("expected", "planning", "upper")}
    # порядок запуска и пересечение порогов отчёта (накопленно, верхняя граница и ожидаемо)
    order = [("L1 отладка", "jobs_l1_debug.json"), ("L1 полный + l1-starts2x", "jobs_l1.json"), ("L1 CalculiX лучших 300", "jobs_l1_fea.json"),
             ("L2 геометрия + прочность", "l2.geomfea"), ("L2 SU2 coarse (после ворот)", "l2.su2"), ("L3 SU2 medium, 5 вариантов", "jobs_l3.json")]
    cum_e, cum_u, steps = spent, spent, []
    l2e = l2["estimate"]
    vals = {"jobs_l1_debug.json": (pkg(f"{REL}/jobs_l1_debug.json")["expected"], pkg(f"{REL}/jobs_l1_debug.json")["upper"]),
            "jobs_l1.json": (pkg(f"{REL}/jobs_l1.json")["expected"], pkg(f"{REL}/jobs_l1.json")["upper"]),
            "jobs_l1_fea.json": (l1fea["expected"], l1fea["upper"]),
            "l2.geomfea": (round(l2e["machine_hours"]["geomfea"] * PRICE["alt"], 2), l2e["upper_bound_usd"]["geomfea"]),
            "l2.su2": (round(l2e["usd"]["total_expected"] - l2e["machine_hours"]["geomfea"] * PRICE["alt"], 2), l2e["upper_bound_usd"]["su2"]),
            "jobs_l3.json": (l3["estimate"]["usd"]["total_expected"], l3["estimate"]["upper_bound_usd"]["total"])}
    for name, key in order:
        e, u = vals[key]
        cum_e += e or 0
        cum_u += u or 0
        steps.append(dict(step=name, expected=e, upper=u, cum_expected=round(cum_e, 2), cum_upper=round(cum_u, 2),
                          report_threshold_crossed=[t for t in (500, 1000, 1500, 2000) if cum_u - (u or 0) < t <= cum_u]))
    return dict(spent_ledger=spent, spent_funnel_runs=funnel_spent, runs=runs, engine_rows=rows, engine=eng, level01_upper=l01_upper,
                level01_budget=BUDGET_L01, level01_ok=l01_upper < BUDGET_L01, others=others, others_sum=oth, other_spent_outside_lists=other_spent,
                total=total, ceiling=CEILING, report_step=REPORT_STEP, headroom_upper=round(CEILING - total["upper"], 2),
                engine_launch_order=steps)


CRITERIA = {
    "L0": ["полнота: все части и индексы 0..N-1 ровно по разу, у всех частей один отпечаток выборки и кода (merge_l0 - иначе код 2)",
           "доля допустимых по точке отличается от отладки N = 2000 не больше чем вдвое (тот же код и выборка; KV-3 v2: 54,3 %, 393 ниши; "
           "KV-1 и KV-6 - по их results)",
           "сходимость: новых допустимых ниш при удвоении N - не больше 1 % (KV-3: +1 из 393 - сошлось); топ-50 по чистой оценке не обязан "
           "сходиться (27 новых при удвоении при приросте средней оценки +0,025 - плато): уровень 1 оптимизирует непрерывные оси внутри ниш",
           "отбор на уровень 1: каждая допустимая ниша хотя бы одним вариантом, 3000-5000 записей (KV-3: 3983)"],
    "L1": ["полнота: 3983 из 3983 вариантов, части 0..39 ровно по разу, один отпечаток кода и входа (merge_l1 - иначе код 2)",
           "время на вариант на AWS не больше 2 × сметного (307 с на ядро при 4 стартах) - иначе остановка и пересчёт сметы",
           "допустимых с оценкой >= 5,0 - не меньше 50 (иначе итог - меньше 50 вариантов, причины - reject_detail; это результат моделей)",
           "сходимость по стартам (l1-starts2x, 640 вариантов, 4 против 8 стартов): у >= 90 % вариантов оценка меняется меньше чем на 0,05 и "
           "допустимость не меняется; иначе - повтор с 8 стартами",
           "сходимость по объёму (таблица convergence, M/2 против M): общих ниш в отборе 50 >= 80 % и средняя оценка 50 разных меняется < 0,05; "
           "иначе - merge_l0 --target 10000 и повтор (смета ×2,5)",
           "цена разнообразия: средняя оценка 50 разных против чистого топ-50 и число вытесненных - записать (критерия нет: это мера)"],
    "L2": ["полнота: все колёса и диски 50 вариантов ровно по разу (funnel_l2 merge, иначе код 2)",
           "геометрия: impeller.py построил каждое центробежное колесо (код 0); предупреждения impeller.py просмотрены",
           "прочность (disk.py, сетка 80×12): запас по разрушающей частоте при 120 % >= 1,0 у всех посчитанных колёс и дисков; ресурс по "
           "ползучести >= 25 000 ч; колёса из материала без свойств в materials.json (Al) и керамические disk.py не считает - вариант не "
           "отсеивается, пометка rows[].strength_unchecked (и l3_select_strength_unchecked), решение по ним - до уровня 3",
           "SU2 coarse: линия частоты получена у >= 3 из 4 точек каждой ступени; в расчётной точке |Δη| <= 2 п. п. и |Δπ|/π <= 5 % против "
           "одномерной модели уровня 1 - иначе КПД варианта пересчитывается по SU2 и оценка обновляется",
           "на уровень 3 - прошедшие по убыванию оценки, не больше 2 на архетип; меньше 5 прошедших - стоп и разбор (уровень 3 не запускается)"],
    "L3": ["SU2 medium: запас по помпажу по линии частоты >= 10 % (граница - последняя устойчивая точка), КПД в расчётной точке отличается "
           "от coarse не больше 1 п. п. (иначе сетка не сошлась - fine для одного колеса)",
           "3D-прочность (когда будет код): запас по разрушению при 120 % >= 1,0; резонансы с порядками 1-4 и числом лопаток соплового аппарата "
           "вне ±10 % рабочих частот 90-105 % на диаграмме Кэмпбелла; ползучесть 25 000 ч",
           "сопряжённый теплообмен (когда будет код): температура металла не выше предела класса охлаждения и сплава (make_model.t41_limit, "
           "dT_cap печатных сплавов)",
           "камера (воронка камеры): её критерии - рост мод <= 0, пульсации <= 1 % p3, стенка <= 1173 K, ресурс 30 000 ч",
           "итог - 1-2 варианта на стенд"],
}
LOCAL = ["тесты: python3 -m pytest -q test_models.py test_funnel_l0.py test_funnel_l1.py test_funnel_l2.py (минуты)",
         "проба уровня 1: python3 merge_l1.py --probe (12 вариантов, 2 старта, ~15 мин на 4 ядрах)",
         "покрытие осей уровня 0: python3 coverage_l0.py (closure по всем шаблонам трёх точек, ~2 мин)",
         "уровень 2 на пробе: funnel_l2.py prepare по funnel_l1_top50.json, run --what geom,fea --no-mesh (STEP и disk.py, ~2 мин на вариант), "
         "run --what su2 --dry (команды); одна сетка coarse impeller.py - 37 с на 4 потоках",
         "проверка входов: funnel_l1.load_select для отборов l0_aws_debug и l0_aws_full (отпечатки выборки и кода)",
         "plan всех файлов задач: make_jobs_l1.py и make_jobs_l23.py (без AWS)",
         "нельзя локально: SU2 (сборки нет, 4 ядра), объёмы уровней 0-1 больше N 300 и 12 вариантов (решение владельца), 3D CalculiX и OpenFOAM"]


def runs_index(b, l2, l3):
    r = b["runs"]
    done = [dict(run_id=k, level=v["level"], what=v["what"], results=v["results"], usd=r.get(k, {}).get("usd"),
                 machine_min=r.get(k, {}).get("machine_min"), jobs=r.get(k, {}).get("jobs")) for k, v in FUNNEL_RUNS.items()]
    todo = [dict(level="L1", file=f"{REL}/jobs_l1_debug.json", results_dir=f"{REL}/aws/l1_debug/", s3="<префикс ALPHA_O_S3>/gtu/<run_id>/l1-debug-m*/"),
            dict(level="L1", file=f"{REL}/jobs_l1.json", results_dir=f"{REL}/aws/l1_full/", s3="<префикс ALPHA_O_S3>/gtu/<run_id>/l1-full-m*/, l1-starts2x/"),
            dict(level="L1", file=f"{REL}/jobs_l1_fea.json", results_dir=f"{REL}/aws/l1_fea/", s3="<префикс ALPHA_O_S3>/gtu/<run_id>/l1-fea300/"),
            dict(level="L2", file=f"{REL}/jobs_l2.json", results_dir=f"{REL}/aws/l2/ (su2 - aws/l2/su2/)", s3="<префикс ALPHA_O_S3>/gtu/<run_id>/l2-*/"),
            dict(level="L3", file=f"{REL}/jobs_l3.json", results_dir=f"{REL}/aws/l3/", s3="<префикс ALPHA_O_S3>/gtu/<run_id>/l3-*/")]
    return dict(title="воронка двигателя-заменителя: прогоны AWS", date=DATE, ledger="routes/gtu/platform/aws/ledger.jsonl",
                rule=("в ветку - слитые results-JSON, top50 и части уровня 1 (JSON .gz до 5 МБ); CSV больше 5 МБ, сетки, рестарты SU2 - в S3 "
                      "(<префикс ALPHA_O_S3>/gtu/<run_id>/<задача>/) и runs/<run_id>/ (в .gitignore); после каждого боевого прогона - "
                      "закоммитить ledger.jsonl и дописать run_id сюда (make_jobs_l23.py, словарь FUNNEL_RUNS)"),
                done=done, todo=todo, how_to_regenerate=f"python3 {REL}/make_jobs_l23.py")


def main_l2_only(a):
    """один файл задач уровня 2 (--l2-only, --v3): jobs_l2.json, jobs_l3.json, funnel_budget.json, aws/RUNS.json не трогаются"""
    base = V3 if a.v3 else {}
    top50, cases = a.top50 or base.get("top50"), a.cases or base.get("cases")
    out, tag = a.out_l2 or base.get("out"), a.tag or base.get("tag")
    if not (top50 and cases and out and tag):
        raise SystemExit("--l2-only: нужны --top50, --cases, --out-l2, --tag (или --v3)")
    if os.path.basename(out) in ("jobs_l2.json", "jobs_l3.json") or os.path.dirname(out):
        raise SystemExit(f"--out-l2 {out}: только новое имя файла в папке узла (jobs_l2.json и jobs_l3.json не затираются)")
    doc = level2_from_cases(top50, cases, tag, a.shards, a.machines, a.su2_shards, l1_fea=a.l1_fea or base.get("l1_fea"),
                            probe=a.probe or base.get("probe"), results_dir=base.get("results_dir"), l1_runs=base.get("l1_runs"),
                            su2_cases=a.su2_cases, sweep_results=a.sweep_results)
    path = os.path.join(HERE, out)
    if _launched(path):
        raise SystemExit(f"{out} уже запущен ({_launched(path)}): файл - запись запущенного, не перезаписывается; новый - --out-l2 <другое имя>")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    doc["plan_check"] = J0.plan_check(path, a.plan_out)
    doc["gates"]["geomfea"]["plan"] = dict(ok=doc["plan_check"]["exit_code"] == 0, check="runner.py plan - код 0 (plan_check)")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    e, s = doc["estimate"], doc["su2_gated"]["estimate"]
    gg = doc["gates"]["geomfea"]
    print(f"{out}: {len(doc['jobs'])} задач geom+fea ({doc['input']['variants']} вариантов, {e['wheels']} колёс, {e['disks']} дисков, "
          f"{a.shards} частей); ожидаемо {e['usd']['total_expected']}, план. {e['usd_planning']}, верхняя граница {e['upper_bound_usd']['total']} "
          f"долл.; plan: код {doc['plan_check']['exit_code']}; ворота geomfea: решение по диску осевой турбины "
          f"{'есть' if gg['owner_axial_disc_T']['ok'] else 'нет'}, код - сверяет задача")
    print(f"  su2_gated (за воротами): {len(doc['su2_gated']['jobs'])} задач, ожидаемо {s['usd']['total_expected']}, план. {s['usd_planning']}, "
          f"верхняя граница {s['upper_bound_usd']} долл.; ворота: " +
          ", ".join(f"{k} {'открыты' if v['ok'] else 'закрыты'}" for k, v in doc["su2_gated"]["gates"].items() if isinstance(v, dict)))
    if a.su2_out:
        su2_release(doc, os.path.join(HERE, a.su2_out))
    return doc["plan_check"]["exit_code"]


def main_fea_only(a):
    """jobs_l2_v31_fea.json: повторный счёт только прочности по итогам geomfea L2 v3; jobs_l2_v3.json и прочие файлы не трогаются"""
    b = V31
    out = a.out_l2 or b["out"]
    if os.path.basename(out) != out or out in ("jobs_l2.json", "jobs_l3.json", "jobs_l2_v3.json"):
        raise SystemExit(f"--out-l2 {out}: только новое имя файла в папке узла")
    path = os.path.join(HERE, out)
    if _launched(path):
        raise SystemExit(f"{out} уже запущен ({_launched(path)}): не перезаписывается")
    doc = level2_fea_only(a.top50 or b["top50"], a.geom_cases or b["geom_cases"], a.cases or b["cases"], a.tag or b["tag"], a.shards,
                          a.machines, a.geom_run or b["geom_run"], b["geom_jobs_file"], probe=a.probe or b["probe"], results_dir=b["results_dir"])
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    doc["plan_check"] = J0.plan_check(path, a.plan_out)
    doc["gates"]["plan"] = dict(ok=doc["plan_check"]["exit_code"] == 0, check="runner.py plan - код 0 (plan_check)")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    e = doc["estimate"]
    print(f"{out}: {len(doc['jobs'])} задач fea ({e['variants']} вариантов, {e['disks']} дисков, из них чувствительности {e['disks_sens']} "
          f"{e['disks_sens_by']}; "
          f"{a.shards} частей); ожидаемо {e['usd']['total_expected']}, план. {e['usd_planning']}, верхняя граница {e['upper_bound_usd']['total']} "
          f"долл.; plan: код {doc['plan_check']['exit_code']}; части колёс {doc['gates']['geom_parts']['found']} из {doc['gates']['geom_parts']['need']}")
    return doc["plan_check"]["exit_code"]


def main_rerun(a):
    """jobs_l2_v31_rerun.json и подмножество заданий: повторный счёт geom+fea уровня 2 только для вариантов --only-keys (auto - варианты
    итога v3.1 с колесом без кода 0 или без STEP); прочие файлы задач не трогаются"""
    b = V31R
    out = a.out_l2 or b["out"]
    if os.path.basename(out) != out or out in ("jobs_l2.json", "jobs_l3.json", "jobs_l2_v3.json", V31["out"]):
        raise SystemExit(f"--out-l2 {out}: только новое имя файла в папке узла")
    path = os.path.join(HERE, out)
    if _launched(path):
        raise SystemExit(f"{out} уже запущен ({_launched(path)}): не перезаписывается")
    cases = a.cases or b["cases"]
    own = cases == b["cases"]                  # входы v3.1 по умолчанию: итог, файл задач основного прогона, v3.2
    base_results = a.rerun_results or (b["base_results"] if own else None)
    sub_cases = a.rerun_cases_out or (b["sub_cases"] if own else os.path.splitext(cases)[0] + "_rerun.json")
    if a.only_keys.strip() == "auto":
        if not base_results:
            raise SystemExit("--only-keys auto: нужен итог уровня 2 (--rerun-results)")
        keys, mode = list(rerun_keys(json.load(open(_p(base_results), encoding="utf-8")))), "auto"
        if not keys:
            raise SystemExit(f"--only-keys auto: в {base_results} нет колёс без кода 0 или без STEP - повторять нечего")
    else:
        keys, mode = [k.strip() for k in a.only_keys.split(",") if k.strip()], "explicit"
    doc = level2_rerun(a.top50 or b["top50"], cases, keys, sub_cases, a.tag or b["tag"], a.shards, a.machines or b["machines"],
                       base_results=base_results, base_jobs=(b["base_jobs"] if own else None), probe_geom=a.probe or b["probe_geom"],
                       probe_fea=b["probe_fea"] if own else None, results_dir=(b["results_dir"] if own else None),
                       thermal=(b["thermal"] if own else None), thermal_out=(b["thermal_out"] if own else None),
                       thermal_results=(b["thermal_results"] if own else None), keys_mode=mode, fix_commit=b["fix_commit"] if own else None,
                       preliminary=(b["preliminary"] if own else None))
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    doc["plan_check"] = J0.plan_check(path, a.plan_out)
    doc["gates"]["plan"] = dict(ok=doc["plan_check"]["exit_code"] == 0, check="runner.py plan - код 0 (plan_check)")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    e, g = doc["estimate"], doc["gates"]
    x = (doc.get("expect") or {}).get("v31") or {}
    print(f"{out}: {len(doc['jobs'])} задач geom+fea ({e['variants']} вариантов {doc['input']['keys']}, {e['wheels']} колёс, {e['disks']} "
          f"дисков, {a.shards} частей); подмножество {sub_cases}; ожидаемо {e['usd']['total_expected']}, план. {e['usd_planning']}, верхняя "
          f"граница {e['upper_bound_usd']['total']} долл.; plan: код {doc['plan_check']['exit_code']}; ворота: " +
          ", ".join(f"{k} " + ("проверка в задаче" if "ok" not in v else "да" if v["ok"] else "нет") for k, v in g.items()
                    if isinstance(v, dict)) +
          (f"; ожидается v3.1: прошли {x.get('n_pass_before')} -> {x.get('n_pass_after')}" if x else ""))
    return doc["plan_check"]["exit_code"]


def main(argv=None):
    global SWEEP_PLAN
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--l3-slots", type=int, default=5)
    ap.add_argument("--sweep-plan", default=None, help="план-победитель перебора разгона SU2 (путь в репозитории)")
    ap.add_argument("--plan-out", default=os.environ.get("TMPDIR", "/tmp"))
    ap.add_argument("--l2-only", action="store_true", help="только файл задач уровня 2 по --top50 и --cases (остальные файлы не трогаются)")
    ap.add_argument("--v3", action="store_true", help="--l2-only по отбору L1 v3 (aws/l1_v3) -> jobs_l2_v3.json")
    ap.add_argument("--top50", default=None, help="отбор уровня 1 (путь от корня репозитория)")
    ap.add_argument("--cases", default=None, help="файл заданий funnel_l2.py prepare (путь от корня репозитория)")
    ap.add_argument("--out-l2", default=None, help="имя файла задач в папке узла (не jobs_l2.json)")
    ap.add_argument("--tag", default=None, help="метка в именах задач l2-<метка>-*")
    ap.add_argument("--shards", type=int, default=SHARDS_GEOMFEA, help=f"частей геометрии+прочности (не меньше {MIN_SHARDS})")
    ap.add_argument("--machines", type=int, default=None,
                    help=f"машин геометрии+прочности (по умолчанию {MACH_GEOMFEA}; --only-keys - {V31R['machines']})")
    ap.add_argument("--su2-shards", type=int, default=SHARDS_SU2_L2, help=f"частей SU2 в блоке su2_gated (не меньше {MIN_SHARDS})")
    ap.add_argument("--l1-fea", default=None, help="итог CalculiX уровня 1 (strength_l1.run_cases) - в блок l1_fea")
    ap.add_argument("--probe", default=None, help="итог пробы funnel_l2.py probe - время диска для сметы")
    ap.add_argument("--su2-out", default=None, help="выпустить su2_gated отдельным файлом (отказ, пока ворота закрыты)")
    ap.add_argument("--su2-cases", default=None, help="задания SU2 по прошедшим прочность (funnel_l2.py prepare --passed)")
    ap.add_argument("--sweep-results", default=None, help="сводка перебора разгона sweep_ramp.py merge (вердикт для ворот sweep)")
    ap.add_argument("--l2-fea-only", action="store_true", help="только прочность по новым заданиям (aws/l2_v31) -> jobs_l2_v31_fea.json")
    ap.add_argument("--geom-cases", default=None, help="--l2-fea-only: задания прогона, чьи колёса берутся (по умолчанию L2 v3)")
    ap.add_argument("--geom-run", default=None, help="--l2-fea-only: run_id прогона geomfea (по умолчанию 20261203T231951Z-4c2c)")
    ap.add_argument("--only-keys", default=None,
                    help="повторный счёт geom+fea уровня 2 только для вариантов: ключи rNN_jNNN через запятую или auto (варианты итога "
                         "v3.1 с колесом без кода 0 или без STEP) -> jobs_l2_v31_rerun.json и подмножество заданий")
    ap.add_argument("--rerun-results", default=None, help="--only-keys: итог уровня 2, в который сливается повтор (по умолчанию v3.1)")
    ap.add_argument("--rerun-cases-out", default=None, help="--only-keys: файл подмножества заданий (по умолчанию <задания>_rerun.json)")
    ap.add_argument("--l3-choke-cases", action="store_true",
                    help="задания уровня 3 с правилом запаса по запиранию горла входа -> aws/l3_v3/l3_cases_KV-3_m3900_choke.json "
                         "(с --l3-select v34 - aws/l3_v3/l3_cases_KV-3_m3900_v34_choke.json)")
    ap.add_argument("--l3-v34-select", action="store_true",
                    help="отбор v3.4 choke: перепись правила запаса по 50 вариантам L2 v3.1 и отбор -> aws/l3_v3/l3_select_v34_choke.json")
    ap.add_argument("--l3-workers", type=int, default=1,
                    help="--l3-choke-cases / --l3-v34-select: процессов для правила запаса по колёсам (итог тот же)")
    ap.add_argument("--l3-v3-probe", action="store_true", help="уровень 3 SU2 v3: проба на 3 колёсах -> jobs_l3_v3_probe.json")
    ap.add_argument("--l3-v3", action="store_true", help="уровень 3 SU2 v3: полный (все колёса отбора) -> jobs_l3_v3.json, только при "
                                                           "пробе, прошедшей ворота, и решениях владельца")
    ap.add_argument("--l3-select", default=None, choices=sorted(L3V3_SELECT),
                    help=f"--l3-v3-probe / --l3-v3 / --l3-choke-cases: отбор уровня 3 (по умолчанию {L3V3_SELECT_DEFAULT})")
    ap.add_argument("--decision-threshold", default=None,
                    help="--l3-v3: ссылка на решение владельца - порог дисбаланса v3.2 1,66 %% (эталон x 1,1) для полного L3")
    ap.add_argument("--decision-mesh-medium", default=None, help="--l3-v3: ссылка на решение владельца - сетка medium до или после полного L3")
    ap.add_argument("--probe-results", default=None, help="--l3-v3: итог пробы l3_line.py merge (по умолчанию aws/l3_v3/l3_v3_probe_results.json)")
    ap.add_argument("--out-l3", default=None, help="--l3-v3-probe / --l3-v3: путь файла задач (по умолчанию в папке узла); "
                                                     "--l3-choke-cases: путь файла заданий")
    ap.add_argument("--no-plan", action="store_true", help="--l3-v3-probe / --l3-v3: без runner.py plan")
    a = ap.parse_args(argv)
    if a.l3_v34_select:
        if a.l3_choke_cases or a.l3_v3_probe or a.l3_v3:
            raise SystemExit("--l3-v34-select - отдельно от --l3-choke-cases, --l3-v3-probe и --l3-v3")
        return main_l3v34_select(a)
    if a.l3_choke_cases:
        if a.l3_v3_probe or a.l3_v3:
            raise SystemExit("--l3-choke-cases - отдельно от --l3-v3-probe и --l3-v3")
        return main_l3_choke_cases(a)
    if a.l3_v3_probe or a.l3_v3:
        if a.l3_v3_probe and a.l3_v3:
            raise SystemExit("--l3-v3-probe и --l3-v3 - по отдельности")
        return main_l3v3(a)
    if a.sweep_plan:
        SWEEP_PLAN = a.sweep_plan
    if a.only_keys is not None:
        if a.l2_fea_only or a.l2_only or a.v3:
            raise SystemExit("--only-keys не задаётся вместе с --l2-fea-only, --l2-only, --v3")
        return main_rerun(a)
    a.machines = a.machines or MACH_GEOMFEA
    if a.l2_fea_only:
        return main_fea_only(a)
    if a.v3 or a.l2_only:
        return main_l2_only(a)
    if not 5 <= a.l3_slots <= 10:
        raise SystemExit("уровень 3 - от 5 до 10 вариантов")
    docs = {"jobs_l2.json": level2(), "jobs_l3.json": level3(a.l3_slots)}
    plans = {}
    for f in ("jobs_l0_debug.json", "jobs_l0.json", "jobs_l1_debug.json", "jobs_l1.json", "jobs_l1_fea.json"):
        plans[f] = J0.plan_check(os.path.join(HERE, f), a.plan_out)["exit_code"]
    for f, doc in docs.items():
        path = os.path.join(HERE, f)
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
        doc["plan_check"] = J0.plan_check(path, a.plan_out)
        plans[f] = doc["plan_check"]["exit_code"]
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False, indent=1)
        e = doc["estimate"]
        print(f"{f}: {len(doc['jobs'])} задач, ожидаемо {e['usd']['total_expected']} долл., верхняя граница {e['upper_bound_usd']['total']} долл., "
              f"ожидают кода {len(doc['pending_jobs'])} (план. {e['pending_usd']['planning']} долл.); plan: код {plans[f]}")
    b = budget(docs["jobs_l2.json"], docs["jobs_l3.json"], plans)
    out = dict(title="Воронка двигателя-заменителя: сводная смета уровней 0-3 против потолка 2000 долл.", date=DATE, status="оценка",
               method=("машино-часы × тариф спота c7a.16xlarge us-east-1 (ожидаемо 0,748 долл./ч - us-east-1b, запас к 0,706 us-east-1c; "
                       "верхняя граница - MaxPrice раннера 1,4206 × (max_min + 10 мин) на машину) + диск gp3 и IPv4 (ставки раннера) + "
                       "хранение S3 3 мес. и передача (0,023 долл./ГБ·мес, 0,09 долл./ГБ - допущения); сделанные прогоны - по ledger.jsonl "
                       "(цена спота фактической зоны × время машины); задачи без кода (pending) - по планируемой сумме"),
               software=f"python {sys.version.split()[0]}; runner.py plan (раннер v2 в рабочей копии)",
               inputs=[dict(file=f"{REL}/{f}") for f in ("jobs_l0_debug.json", "jobs_l0.json", "jobs_l1_debug.json", "jobs_l1.json", "jobs_l1_fea.json",
                                                          "jobs_l2.json", "jobs_l3.json")]
               + [dict(file="routes/gtu/platform/aws/ledger.jsonl"), dict(file="routes/gtu/combustor/comb_budget_results.json"),
                  dict(file="routes/gtu/platform/su2/jobs_aws_su2_kv3.json", field="estimate.time_model")],
               price=PRICE, plan_exit_codes=plans, budget=b, criteria=CRITERIA, local_before_aws=LOCAL,
               stop_points=["предохранитель раннера: итого (израсходовано + в работе + новая) <= 2000 долл. перед каждым запуском - жёсткий стоп",
                            "отчёт владельцу после каждых 500 долл. общего расхода (report_step раннера; решение владельца 14.11.2026) - "
                            "продолжение после ответа",
                            "уровни 0 + 1 - до 1500 долл. (решение владельца); по смете - доли процента, объём ограничен пользой",
                            "после отладки уровня 1: фактическое время на вариант > 2 × сметы - стоп, пересчёт make_jobs_l1.py",
                            "после двух первых задач l2-su2: нет линии частоты (база разошлась) - стоп SU2 уровня 2 (остальные 15 машин не запускать)",
                            "уровень 2 прошли меньше 5 - уровень 3 не запускается, разбор",
                            "расширение уровня 3 до 10 вариантов - только если после уровня 3 на 5 запас до 2000 по верхней границе больше её удвоения"])
    with open(os.path.join(HERE, "funnel_budget.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    os.makedirs(os.path.join(HERE, "aws"), exist_ok=True)
    with open(os.path.join(HERE, "aws", "RUNS.json"), "w", encoding="utf-8") as fh:
        json.dump(runs_index(b, docs["jobs_l2.json"], docs["jobs_l3.json"]), fh, ensure_ascii=False, indent=1)
    t = b["total"]
    print(f"funnel_budget.json: воронка ожидаемо {b['engine']['expected']}, план. {b['engine']['planning']}, верхняя граница {b['engine']['upper']} долл.; "
          f"всё вместе (с камерой и SU2 KV-3) по верхней границе {t['upper']} из {CEILING} (запас {b['headroom_upper']}); израсходовано {b['spent_ledger']}")
    return 0 if all(v == 0 for v in plans.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
