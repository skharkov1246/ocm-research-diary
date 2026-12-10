"""Продувка полостей и температура обода диска турбины газогенератора двухвального гибрида (сборный ротор, вставные
неохлаждаемые лопатки SC на ёлочном замке, диск IN718).

Вопрос (L1 v3.6, отложенный патч .agent/held/2026-12-10/0002): уровень 1 проектирует диск осевой ступени при T обода = Tb - 150
(strength_l1.disc_axial), правило v3.6 ограничивает обод сборного диска IN718 650 °C (предел γ''). Даёт ли продувка полостей
0,5-2 % G ядра обод на 230-250 K холоднее лопатки при T41 925-960 °C - то есть проходит ли по ободу без охлаждения ротора этот
вариант (j, по умолчанию 1746): один вариант, граничные условия - корреляции disc_thermal (оценки); отказ не закрывает
двухвальные гибриды вообще, а переносится на них только через перепад «лопатка - обод» (Tb - 150; с патчем 0002 -
funnel_space.T41_DISC_DROP). Тот же перепад 150 K заложен в потолок T41 уровня 0: если расчёт даст другой перепад, потолок
пересчитывается disc_cap_gap.py (он меряет перепад «T41 - металл лопатки», funnel_space.T41_DISC_GAP; его DROP_K - те же
150 K) и отбор уровня 0 на нём повторяется - поэтому это задание идёт до отбора уровня 0 v3e.

Подкоманды:
  prepare    - локально (нужны funnel_l1 и Cantera): итоговая точка варианта j из CSV L1 v3.5 без повторной оптимизации, T41
               заменена значением случая; вход задания - v (как элемент selected файла top50: concept, G, pi, geometry,
               meanline, strength) и диск турбины (funnel_l2._axial_disc_case, обод «a», сплошной, как вердикт уровня 2)
  run        - на машине (numpy, scipy, ccx): для каждого случая disc_thermal.PURGE_DEFAULT = доля продувки,
               bc_from_variant(..., purge=True) и solve() - тепловой расчёт диска; итог - T обода и ступицы, Tb - T обода,
               сравнение с допущением уровня 1 (Tb - 150) и пределом 650 °C
  make-jobs  - файл задач runner.py (одна машина, контейнер ubuntu:24.04 + calculix-ccx, проверка sha256 входа и кода);
               --plan-check - записать в файл задач итог холостого runner.py plan (без обращения к AWS)

disc_thermal.py не меняется: доля продувки задаётся в этом скрипте через модульную константу PURGE_DEFAULT (bc_from_variant
читает её при вызове). Вставные лопатки: phi_att = PHI_FIRTREE (сплав диска IN718 не равен сплаву лопаток SC - не блиск).
Все числа итога - расчёт ccx по граничным условиям disc_thermal.py (оценки корреляций свободного диска, см. его SOURCES)."""
import argparse, csv, hashlib, json, os, subprocess, sys, tempfile, time
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(GTU))
FEA = os.path.join(GTU, "platform", "fea")
for p in (HERE, FEA):
    if p not in sys.path:
        sys.path.insert(0, p)

CSV_REL = "routes/gtu/funnel/aws/l1_v35/funnel_l1_KV-3_m3644.csv"
SELECT_REL = "routes/gtu/funnel/l0_aws_v3d/funnel_l0_select_KV-3_n200000.json"
IN_REL = "routes/gtu/funnel/aws/disc_purge_hyb/disc_purge_hyb_input.json"
JOBS_REL = "routes/gtu/funnel/jobs_disc_purge_hyb.json"
J_DEFAULT = 1746                 # лучший по оценке двухвальный гибрид L1 v3.5 с неохлаждаемым ротором (cool N, SC, сборный)
# план случаев: углы окна T41 925-960 °C × продувка 0,5-2 % и центр (940 °C, 1 %)
CASES = ((925.0, 0.005), (925.0, 0.02), (940.0, 0.01), (960.0, 0.005), (960.0, 0.02))
T_RIM_CAP_C = 650.0              # предел обода сборного диска IN718 (γ''), правило v3.6 funnel_l1.DISC_T_RIM_MAX
DROP_L1 = 150.0                  # допущение уровня 1: обод = Tb - 150 (strength_l1.disc_axial, funnel_l2.T_DISC_RIM_DROP)
DROP_ASK = (230.0, 250.0)        # вопрос: обод на 230-250 K холоднее лопатки; в итоге - обе границы: drop_ge_lo (перепад
#                                  Tb - T обода >= 230 K), drop_ge_hi (>= 250 K). Решает rim_ok_650 (обод <= 650 °C в своём случае)
# код, который читает run на машине (проверка sha256 в задании). make_model.py (disc_thermal: COOL_AIR, rotor_cooled) сюда не
# входит: отложенный патч 0002 меняет в нём только таблицу MAT; run сверяет то, что из него берёт (доля воздуха на ротор и
# признак охлаждения ротора), со значениями prepare - расхождение = отказ случая
PLAN_BRANCH = "claude/lucid-allen-yvps5d"
PLAN_PRICE = "0.748"                                             # допущение цены спота, долл./ч (как jobs_disc_thermal_l2v31.json)
PLAN_ZONES = "us-east-1a=0.955,us-east-1b=0.748,us-east-1c=0.706"
CODE = ("routes/gtu/platform/fea/disc_thermal.py", "routes/gtu/platform/fea/disk.py", "routes/gtu/platform/fea/materials.json",
        "routes/gtu/funnel/disc_purge_hyb.py")
# код точки и профиля диска (prepare) - отпечатки в входе задания, справочно
PREP_CODE = ("routes/gtu/funnel/funnel_l1.py", "routes/gtu/funnel/funnel_space.py", "routes/gtu/funnel/strength_l1.py",
             "routes/gtu/funnel/strength_l1_3d.py", "routes/gtu/funnel/make_model.py", "routes/gtu/funnel/funnel_l2.py")


def _sha(rel):
    return hashlib.sha256(open(os.path.join(REPO, rel), "rb").read()).hexdigest()


def _row(j):
    with open(os.path.join(REPO, CSV_REL), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if int(r["j"]) == int(j):
                return r
    raise KeyError(f"j={j} нет в {CSV_REL}")


def point(j, t41):
    """итоговая точка L1 v3.5 варианта j (оси var_spec из CSV), T41 = t41; v - как элемент selected top50"""
    import funnel_space as FS, funnel_l1 as L1                       # noqa: E401  (Cantera - только здесь)
    sel = json.load(open(os.path.join(REPO, SELECT_REL), encoding="utf-8"))
    n, seed, kv = int(sel["n"]), int(sel["seed"]), sel["kv"]
    r = _row(j)
    cap = getattr(FS, "DISC_CAP_V36", None)        # 0002: потолок T41 по ободу меняет design() (сплав, окно) - концепция как в L0 v3d
    if cap is not None:
        FS.DISC_CAP_V36 = False
    try:
        c0 = FS.apply_case(FS.concept(int(r["idx"]), n, kv, seed), r["case_arch"])
        spec = L1.var_spec(c0)
    finally:
        if cap is not None:
            FS.DISC_CAP_V36 = cap
    c = dict(c0)
    for name, lo, hi, kind in spec:
        v = float(r[name])
        c[name] = int(round(v)) if kind == "int" else v
    t41_csv = c["t41"]
    c["t41"] = float(t41)
    ev = L1.evaluate_point(c, FS.target(kv))
    if not ev.get("sol"):
        raise RuntimeError(f"j={j}, T41 {t41}: точка не строится ({[b['code'] for b in ev['bad']]})")
    sol, stg = ev["sol"], ev["strength"]
    ccs = [cc for cc in sol["ccs"] if cc]
    v = dict(j=int(j), idx=int(r["idx"]), arch=r["arch"], niche=r["niche"], div_rank=0, concept={k: L1._r(x, 6) for k, x in c.items()},
             G=L1._r(ev["perf"]["G"], 5), pi=L1._r(c["pi"], 6), t41_C=float(t41), n_rpm=L1._r(float(sol["n"]), 0),
             geometry=L1._clean(ev["layout"]),
             meanline=dict(compressor=[L1._ml_cc(cc) for cc in ccs], turbine=L1._ml_t(sol["tm"], c["turb"]),
                           power_turbine=L1._ml_t(sol["pm"], "О") if sol["pm"] else None),
             strength=L1._clean(stg), recuperator=L1._clean(ev["rec"]) if ev.get("rec") else None)
    rules = dict(ok=bool(ev["ok"]), viol=round(float(ev["viol"]), 6), failed=[b["code"] for b in ev["bad"]])
    return v, rules, t41_csv


def prepare(a):
    import funnel_l2 as L2, funnel_l1 as L1, make_model as MK          # noqa: E401
    rules_ver = "v3.6" if getattr(L1, "DISC_V36", False) else "v3.5"   # v3.6 - код с отложенным патчем 0002
    dT_forged = (MK.MAT.get("IN718_forged") or {}).get("dT_cap")       # сдвиг кривой поковки (0002: -161,4 K по точке 650 °C)
    cases, pts = [], {}
    for t41, purge in CASES:
        if t41 not in pts:
            pts[t41] = point(a.j, t41)
        v, rules, t41_csv = pts[t41]
        t = v["strength"]["turb"]
        if v["concept"]["turb"] != "О" or not t.get("disc"):
            raise RuntimeError(f"j={a.j}: не осевая турбина с диском")
        key = f"j{a.j}_t{t41:.0f}_p{purge * 1000:.0f}"
        case = L2._axial_disc_case(f"dph_{key}", t["disc"], v["n_rpm"], float(t["T_blade_C"]), "a", L2.R_BORE_VERDICT, L2.T_HUB_DROP)
        cc = v["concept"]
        x_rot = float(MK.COOL_AIR.get(cc.get("cool"), (0.0, 0.0))[1])
        expect = dict(x_rot=x_rot, cooled_rotor=bool(MK.rotor_cooled(cc.get("cool"), cc.get("m_tw")) and x_rot > 0))
        cases.append(dict(id=f"{key}:turb_disc", t41_C=t41, purge=purge, Tb_C=float(t["T_blade_C"]), disc_l1=t["disc"],
                          rules_l1=rules, case=case, v_key=f"t{t41:.0f}", expect_make_model=expect))
    doc = dict(title="Продувка полостей и T обода диска турбины двухвального гибрида: вход задания",
               date=time.strftime("%Y-%m-%d"), j=a.j, csv=CSV_REL, csv_sha256=_sha(CSV_REL), select=SELECT_REL,
               select_sha256=_sha(SELECT_REL), t41_csv_C=pts[CASES[0][0]][2], cases_plan=[list(x) for x in CASES],
               l1_rules=rules_ver,
               note=("точки - итог L1 v3.5 без повторной оптимизации, T41 заменена значением случая (вердикт правил уровня 1 "
                     f"{rules_ver} при новой T41 - в rules_l1, справочно); диск - профиль уровня 1 по правилам {rules_ver} "
                     f"(v3.5: IN718 с кривой печатного, сдвиг -225 K; v3.6: поковка IN718_forged, сдвиг {dT_forged} K), обод «a» "
                     "Tb - 150 только для профиля: поле температур считает disc_thermal"),
               code_sha256_prepare={p: _sha(p) for p in PREP_CODE},
               code_sha256_run={p: _sha(p) for p in CODE if p != "routes/gtu/funnel/disc_purge_hyb.py"},
               variants={f"t{t:.0f}": pts[t][0] for t in pts}, cases=cases)
    out = os.path.join(REPO, IN_REL)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    json.dump(doc, open(out, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    for x in cases:
        print(x["id"], "Tb", round(x["Tb_C"], 1), "R", round(x["disc_l1"]["R"], 4), "ratio", x["disc_l1"]["ratio"],
              x["disc_l1"].get("material"), x["disc_l1"].get("T_rim_C"), x["rules_l1"]["failed"])
    print("->", IN_REL)


def _jd(o):
    """json.dump(default=...): numpy в типы Python - скаляр (numpy.bool_, numpy.float64, numpy.int64) - .tolist() даёт
    bool / float / int, массив - список. disc_thermal.solve отдаёт numpy.bool_ (quality.converged): без этого run() падал
    на записи итога (TypeError, итог обрезан)"""
    if hasattr(o, "tolist"):
        return o.tolist()
    raise TypeError(f"Object of type {type(o).__name__} is not JSON serializable")


def _plain(o):
    """итог случая - только типы Python (dict, list, str, int, float, bool, None): numpy - через _jd, рекурсивно.
    numpy.float64 - подкласс float, поэтому проверка по type(), а не isinstance"""
    if isinstance(o, dict):
        return {str(k): _plain(x) for k, x in o.items()}
    if isinstance(o, (list, tuple)):
        return [_plain(x) for x in o]
    if o is None or type(o) in (str, int, float, bool):
        return o
    return _plain(_jd(o))


def _one(args):
    x, v = args
    import disc_thermal as DT
    DT.PURGE_DEFAULT = float(x["purge"])
    t0 = time.time()
    try:
        bc = DT.bc_from_variant(x["case"], v, x["id"], purge=True)
        exp = x.get("expect_make_model") or {}
        got = dict(x_rot=float(bc["x_rot"]), cooled_rotor=bool(bc["cooled_rotor"]))
        if exp and got != exp:
            raise RuntimeError(f"make_model на машине не тот, что при prepare: {got} вместо {exp}")
        res = DT.solve(x["case"], bc)                                # своя временная папка ccx, удаляется после решения
    except Exception as e:                                           # noqa: BLE001 - итог случая с причиной
        return dict(id=x["id"], error=f"{type(e).__name__}: {e}", seconds=round(time.time() - t0, 1))
    s, Tb = res["summary"], float(x["Tb_C"])
    T_rim = float(s["T_rim_mid_C"])
    drop = Tb - T_rim
    q = res["quality"]
    return _plain(dict(id=x["id"], t41_C=x["t41_C"], purge=x["purge"], Tb_C=round(Tb, 2), T_rim_mid_C=round(T_rim, 2),
                       T_hub_mid_C=round(float(s["T_hub_mid_C"]), 2), T_max_C=round(float(s.get("T_max_C", T_rim)), 2),
                       drop_K=round(drop, 2), drop_l1_K=DROP_L1, rim_cap_C=T_RIM_CAP_C, rim_ok_650=bool(T_rim <= T_RIM_CAP_C),
                       drop_ask_K=list(DROP_ASK), drop_ge_lo=bool(drop >= DROP_ASK[0]), drop_ge_hi=bool(drop >= DROP_ASK[1]),
                       T_air_in_C=round(float(s["T_air_in_C"]), 2),
                       m_face_kg_s=[float(s["m_face_F1_kg_s"]), float(s["m_face_F3_kg_s"])], G_core=float(bc["G_core"]),
                       bleed_ok=bool(bc["bleed_ok"]),
                       quality=dict(passed=bool(q["passed"]), converged=bool(q["converged"]), fe_balance=float(q["fe_balance"]),
                                    air_balance=float(q["air_balance"])),
                       flags=list(res["flags"]) + list(bc["flags"]), summary=s, seconds=round(time.time() - t0, 1)))


def run(a):
    doc = json.load(open(os.path.join(REPO, a.input), encoding="utf-8"))
    os.makedirs(a.out, exist_ok=True)
    jobs = [(x, doc["variants"][x["v_key"]]) for x in doc["cases"]]
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=max(1, min(int(a.workers), len(jobs)))) as ex:
        res = list(ex.map(_one, jobs))
    ok = [r for r in res if "error" not in r]
    out = dict(title="Продувка полостей и T обода диска турбины двухвального гибрида (disc_thermal.solve, ccx)",
               date=time.strftime("%Y-%m-%d"), input=a.input, input_sha256=_sha(a.input), j=doc["j"],
               question=f"обод на {DROP_ASK[0]:.0f}-{DROP_ASK[1]:.0f} K холоднее лопатки при продувке 0,5-2 % G ядра?",
               rim_cap_C=T_RIM_CAP_C, drop_l1_K=DROP_L1, drop_ask_K=list(DROP_ASK), results=res,
               summary=dict(n=len(res), n_ok=len(ok), n_rim_ok_650=sum(r["rim_ok_650"] for r in ok),
                            n_drop_ge_lo=sum(r["drop_ge_lo"] for r in ok), n_drop_ge_hi=sum(r["drop_ge_hi"] for r in ok),
                            drop_K_range=[min((r["drop_K"] for r in ok), default=None), max((r["drop_K"] for r in ok), default=None)],
                            gates_passed=sum(r["quality"]["passed"] for r in ok)),
               seconds=round(time.time() - t0, 1))
    with open(os.path.join(a.out, "disc_purge_hyb_result.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1, default=_jd)
    for r in res:
        print(r["id"], r.get("error") or f"Tb {r['Tb_C']} обод {r['T_rim_mid_C']} перепад {r['drop_K']} 650: {r['rim_ok_650']}")
    return 0 if len(ok) == len(res) else 1


def make_jobs(a):
    doc = json.load(open(os.path.join(REPO, IN_REL), encoding="utf-8"))
    pins = {p: _sha(p) for p in CODE}
    pins[IN_REL] = _sha(IN_REL)
    chk = " ".join(f"{h} {p}" for p, h in pins.items())
    setup = [f"printf '%s  %s\\n' {chk} | sha256sum --check --strict --quiet - || {{ echo 'отказ: код или вход в клоне ветки не те, "
             "что при сборке файла задач (input.code_sha256) - закоммитить, запушить, пересобрать disc_purge_hyb.py make-jobs'; exit 1; }",
             "apt-get update -q",
             "apt-get install -y -q --no-install-recommends python3 python3-venv calculix-ccx libgomp1 ca-certificates",
             "python3 -m venv /opt/venv",
             "/opt/venv/bin/pip install -q --no-cache-dir numpy==2.5.3 scipy==1.18.1",
             "/opt/venv/bin/python -c 'import numpy, scipy; print(\"py ok\", numpy.__version__, scipy.__version__)'",
             "ccx -v || true"]
    cmd = (f"/opt/venv/bin/python routes/gtu/funnel/disc_purge_hyb.py run --input {IN_REL} --workers \"$NPROC\" --out \"$GTU_OUT\"\n"
           "rc=$?\nls -l \"$GTU_OUT\" > \"$GTU_OUT/_parts_list.txt\"\nexit $rc")
    jobs = dict(_comment=(f"Продувка полостей 0,5-2 % G ядра и T обода диска турбины двухвального гибрида L1 v3.5 j={doc['j']} (сборный "
                          f"ротор, неохлаждаемые лопатки SC на ёлочном замке, T41 925-960 °C): {len(doc['cases'])} тепловых расчётов "
                          "disc_thermal.solve. Вопрос - обод на 230-250 K холоднее лопатки (предел 650 °C правила v3.6). Раннер берёт "
                          "только defaults и jobs. Сгенерировано disc_purge_hyb.py make-jobs; правки - в нём. НЕ ЗАПУСКАЛОСЬ."),
                defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=30),
                input=dict(file=IN_REL, j=doc["j"], cases=[x["id"] for x in doc["cases"]], code_sha256=pins,
                           estimate=("одна машина, %d случаев параллельно (по процессу на случай): один тепловой расчёт диска "
                                     "(итерации ccx) в пробе 4 дисков L2 v3.1 занял 6,9-10,9 с (platform/fea/disc_thermal_results.json, "
                                     "discs[0].thermal.*.seconds); сторож %d мин - запас на установку контейнера (apt, pip; оценка)")
                                    % (len(doc["cases"]), a.max_min),
                           command="cd routes/gtu/funnel && python3 disc_purge_hyb.py make-jobs --max-min %d%s"
                                   % (a.max_min, " --plan-check" if a.plan_check else "")),
                jobs=[dict(name="disc-purge-hyb-m0", container="ubuntu:24.04", container_setup=setup, max_min=int(a.max_min),
                           command=cmd)])
    json.dump(jobs, open(os.path.join(REPO, JOBS_REL), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    if a.plan_check:                    # холостой plan по только что записанному файлу: без AWS, журнал plan - во временную папку
        opts = ["--branch", PLAN_BRANCH, "--assume-price", PLAN_PRICE, "--assume-zone-prices", PLAN_ZONES]
        with tempfile.TemporaryDirectory() as tmp:
            pr = subprocess.run([sys.executable, os.path.join(GTU, "platform", "aws", "runner.py"), "plan",
                                 os.path.join(REPO, JOBS_REL)] + opts + ["--out", tmp],
                                capture_output=True, text=True, cwd=REPO, timeout=300)
        jobs["plan_check"] = dict(command=" ".join(["python3 routes/gtu/platform/aws/runner.py plan", JOBS_REL] + opts
                                                   + ["--out <папка>"]),
                                  exit_code=pr.returncode,
                                  lines=[x for x in (pr.stdout + pr.stderr).splitlines() if x.startswith("[")][-30:],
                                  note="без обращения к AWS (plan); строки с меткой [..] (параметры run_instances не записаны); "
                                       "цены зон - допущение, как у jobs_disc_thermal_l2v31.json")
        json.dump(jobs, open(os.path.join(REPO, JOBS_REL), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        print("\n".join(jobs["plan_check"]["lines"][-3:]))
        print("plan: код", jobs["plan_check"]["exit_code"])
    print("->", JOBS_REL)
    return 1 if a.plan_check and jobs["plan_check"]["exit_code"] != 0 else 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("prepare")
    s.add_argument("--j", type=int, default=J_DEFAULT)
    s = sub.add_parser("run")
    s.add_argument("--input", default=IN_REL)
    s.add_argument("--workers", default=str(len(CASES)))
    s.add_argument("--out", required=True)
    s = sub.add_parser("make-jobs")
    s.add_argument("--max-min", type=int, default=30)
    s.add_argument("--plan-check", action="store_true", help="записать итог холостого runner.py plan (без AWS)")
    a = ap.parse_args(argv)
    return dict(prepare=prepare, run=run, **{"make-jobs": make_jobs})[a.cmd](a) or 0


if __name__ == "__main__":
    sys.exit(main())
