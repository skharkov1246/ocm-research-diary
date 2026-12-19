"""Точка в пакете SGT-A05 KB7HE (задача A14): та же дискретная схема вариантов L1 v3.6 на точке генераторного SGT-A05 KB7HE.

Точка регистрируется только в памяти процесса: process/blocks/_track.extra_target(funnel_space, "KB7HE-3", "SGT-A05 KB7HE",
"генератор") кладёт её в кэш точек воронки funnel_space._TGT (поля - слот gtu_family_results.json и паспорт fleet/gtu_fleet_sgta05.json).
funnel_space.target эту точку не строит: в funnel_space.FLEET нет SGT-A05, а shafts0 слота - «single (single-shaft, ...)», не "single".
Файлы воронки, gtu_family_results.json и файлы L1 v3.6 не меняются. Ключ "KB7HE-3": funnel_l1._rng_seed берёт целую часть после
дефиса, поэтому зёрна оптимизации - те же, что у KV-3 (парные потоки дифференциальной эволюции; см. test_slot_point.py).
_track.py загружается отдельным файлом, без пакета blocks: его __init__ тянет блоки процесса, которые машина читать не должна.

Набор вариантов (designs): отбор 50 после повторного слияния L1 v3.6 с правилом ресурса диска CalculiX (l1_v36_fea_life_remerge.json,
selected_after) ∪ допустимые варианты с рекуператором (CSV слияния L1 v3.6, recup != "нет"), кроме отсеянных правилом ресурса
(rejected того же файла). Концепция варианта - из funnel_l1_top50_KV-3_m3805.json (concept), если вариант был в прежнем отборе 50, иначе -
из CSV слияния (concept_from_csv: те же дискретные оси, idx и ось «корпус» - всё, что читает funnel_l1.scale_concept).

Подкоманды:
  python3 slot_point.py register                        # точка и производные пределы (без счёта)
  python3 slot_point.py designs                         # набор вариантов: отбор 50 ∪ рекуперативные, 12 для локального счёта
  python3 slot_point.py scale --set local --out DIR     # локально: 12 лучших рекуперативных, 2 старта (предел владельца, funnel_l1)
  python3 slot_point.py scale --set aws --out "$GTU_OUT" # машина AWS (GTU_RUN_ID): весь набор, 4 старта
  python3 slot_point.py compare --rows ROWS --out OUT   # сравнение той же моделью с KB7HE по L04 и посадка в пакет
  python3 slot_point.py local [--rows ROWS]             # scale --set local + compare -> slot_kb7he_local.json (предварительно)
  python3 slot_point.py jobs [--branch B]               # jobs_slot_kb7he.json + runner.py plan (без ключей, AWS не вызывается)
  python3 slot_point.py merge --in runs/<run_id>/slot-kb7he-s0   # выход машины -> aws/slot_kb7he/ (сверка набора, кода, стартов)
Деньги тратит только runner.py run --live в сессии с ключами; этот файл AWS не вызывает. Всё - оценка уровня 1 (одномерные модели).
"""
import argparse, csv, datetime, gzip, hashlib, importlib.util, json, math, os, shutil, statistics, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(GTU))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import funnel_space as FS        # noqa: E402
import funnel_l1 as L1           # noqa: E402
import plugplay_model as PP      # noqa: E402

REL = "routes/gtu/funnel"
KEY = "KB7HE-3"                  # ключ точки: целая часть "3" -> зёрна funnel_l1._rng_seed те же, что у KV-3
MODEL, VARIANT = "SGT-A05 KB7HE", "генератор"
REF_KV = "KV-3"
N0 = 200000                      # объём выборки уровня 0 v3e (концепции L1 v3.6)
TRACK = os.path.join(GTU, "process", "blocks", "_track.py")
FLEET_FILE = os.path.join(GTU, "fleet", "gtu_fleet_sgta05.json")
FAMILY = os.path.join(GTU, "gtu_family_results.json")
L1_DIR = os.path.join(HERE, "aws", "l1_v36")
TOP50 = os.path.join(L1_DIR, "funnel_l1_top50_KV-3_m3805.json")
CSV_L1 = os.path.join(L1_DIR, "funnel_l1_KV-3_m3805.csv")
REMERGE = os.path.join(HERE, "l1_v36_fea_life_remerge.json")
PASSPORTS = os.path.join(GTU, "validation", "l1_on_oem_passports.json")
PASSPORT_ID = "sgta05:KB7HE"
LOCAL_OUT = os.path.join(HERE, "slot_kb7he_local.json")
JOBS = os.path.join(HERE, "jobs_slot_kb7he.json")
JOB_NAME = "slot-kb7he-s0"       # не l1-v36-*: сводка полосы K (kv1_v23_summary) считает задачи с этим началом
AWS_DIR = os.path.join(HERE, "aws", "slot_kb7he")
BRANCH = "claude/gtu-kv3-resume-17976814841932"
AWS_STARTS, MAXFEV = 4, 200
LOCAL_N, LOCAL_STARTS = L1.LOCAL_MAX_VARIANTS, L1.LOCAL_MAX_STARTS     # решение владельца 14.11.2026: 12 вариантов, 2 старта
ROWS_NAME = "slot_kb7he_rows_{kv}_s{starts}.json"
DETAIL_NAME = "slot_kb7he_detail_{kv}_s{starts}.json.gz"
RESULTS_NAME = "slot_kb7he_results.json"
PIN_WHO = "код или данные масштабирования на точку SGT-A05 KB7HE (slot_point.py, код уровней 1 и 0, данные точки, входы набора L1 v3.6)"
# столбцы строки уровня 1 (funnel_l1.COLUMNS), которые идут в отчёт
ROW_KEEP = ("j", "idx", "kv", "arch", "niche", "rotors", "recup", "turb", "feasible", "reject", "reject_detail", "soft", "score",
            "eta_th_shaft", "eta_el", "G", "dG_pct", "EGT", "dEGT", "n_rpm", "pi", "t41", "eps_rec", "L_env", "W_env", "H_env", "SM_min",
            "mass_kg", "burst_min_120", "life_min_h", "evals", "starts", "t_cpu_s")
KV3_KEEP = ("feasible", "score", "eta_el", "G", "dG_pct", "EGT", "dEGT", "n_rpm", "L_env", "W_env", "H_env", "starts")
STATUS_LOCAL = "предварительно, 2 старта"
UNDERSTATE_NOTE = ("2 старта занижают итог оптимизации против 4 стартов AWS: контроль - вариант j 72 на KV-3 тем же кодом и 2 стартами "
                   "даёт 36,37 % на клеммах против 37,26 % у AWS (4 старта); окончательные числа - задача AWS slot-kb7he-s0")
# контроль занижения (j 72 на KV-3, 2 старта, тот же код уровня 1; scratchpad сессии A14, 19.12.2026 - файл в репозиторий не вошёл,
# data/known_gaps.json, gtu-slot-kb7he-a14); AWS - CSV слияния L1 v3.6 (4 старта)
CONTROL_KV3_J72_LOCAL = dict(j=72, kv=REF_KV, starts=2, maxfev=200, eta_el=36.374, score=5.0701, G=22.665, EGT=403.8, t_cpu_s=238.1,
                             src="scratchpad сессии A14 19.12.2026 (funnel_l1.scale_variant, тот же код уровня 1); в репозитории файла нет "
                                 "- data/known_gaps.json, gtu-slot-kb7he-a14")


# =========================================================================== точка
_MOD = {}


def track():
    """process/blocks/_track.py отдельным модулем (без пакета blocks: его __init__ загружает блоки процесса)"""
    if "track" not in _MOD:
        spec = importlib.util.spec_from_file_location("_slot_track", TRACK)
        m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m)
        _MOD["track"] = m
    return _MOD["track"]


def register(fs=None):
    """точка KB7HE-3 в кэше точек воронки (только память процесса): _track.extra_target; повторный вызов - та же точка"""
    fs = fs or FS
    if KEY in fs._TGT:
        return fs._TGT[KEY]
    return track().extra_target(fs, KEY, MODEL, VARIANT)


def point(t=None):
    """точка и производные пределы правил уровня 1: мягкий допуск расхода и выхлопа (plugplay_model.SOFT), отсек пакета
    (funnel_l1.env_limits), нужная работа (funnel_space.w_need)"""
    t = t or register()
    W, H, L = L1.env_limits(t)
    keep = ("kv", "model", "variant", "P_shaft_kW", "P_kW", "G0", "EGT0", "eta0", "n_pkg", "pi0", "pkg_L", "pkg_W", "pkg_H", "rotors0",
            "engine_kg0", "engine_kg0_note", "pkg_dims_note", "eta_gen", "eta_gen_src")
    return dict({k: t.get(k) for k in keep}, soft_G=t["G0"] * (1 + PP.SOFT["alpha"]), soft_EGT=FS.egt_max(t),
                soft_basis=f"plugplay_model.SOFT: расход до +{PP.SOFT['alpha'] * 100:g} %, выхлоп до +{PP.SOFT['dT']:g} K (решение владельца "
                           "14.11.2026; допуски заказчика не известны)",
                env_W=W, env_H=H, env_L=L, env_basis="funnel_l1.env_limits: ширина и высота пакета, длина пакета × ENV_BAY_L_FRAC (оценка)",
                w_need_kJkg=FS.w_need(t) / 1e3, rng_key_int=L1._rng_seed(0, t["kv"])[2])


# =========================================================================== набор вариантов
def _csv_val(v):
    """ячейка CSV слияния уровня 1: пусто - None, целое без точки - int, число - float, иначе строка (то же правило, что
    merge_l1._csv_val; тест сверяет оба способа)"""
    if v == "":
        return None
    try:
        f = float(v)
    except ValueError:
        return v
    return int(f) if f.is_integer() and "." not in v and "e" not in v.lower() else f


def load_csv(path=CSV_L1):
    """записи CSV слияния L1 v3.6 по j"""
    with open(path, encoding="utf-8") as fh:
        return {int(r["j"]): {k: _csv_val(v) for k, v in r.items()} for r in csv.DictReader(fh)}


SCALE_KEYS = ["idx", "arch"] + [a for a in FS.CAT if a != "arch"] + ["case_arch"]     # что читает funnel_l1.scale_concept


def concept_from_csv(rec, n=N0, seed=FS.SEED, kv=REF_KV):
    """концепция варианта из строки CSV слияния: дискретные оси, idx и ось «корпус» (итог оптимизации KV-3) - всё, что читает
    funnel_l1.scale_concept; непрерывные оси scale_concept строит заново (окна design на новой точке)"""
    c = {k: rec[k] for k in SCALE_KEYS}
    c.update(n=int(n), seed=int(seed), kv=kv)
    return c


def _load(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def design_set():
    """набор масштабирования: отбор 50 после повторного слияния (selected_after) ∪ допустимые рекуперативные варианты CSV, кроме
    отсеянных правилом ресурса диска (rejected); порядок - отбор 50 по месту, затем рекуперативные вне отбора по КПД KV-3"""
    rem = _load(REMERGE)
    recs = load_csv()
    old = {s["j"]: s for s in _load(TOP50)["selected"]}
    life_rej = {r["j"] for r in rem["rejected"]}
    sel = [r["j"] for r in sorted(rem["selected_after"], key=lambda r: r["div_rank"])]
    if life_rej & set(sel):
        raise ValueError(f"в отборе после повторного слияния есть отсеянные по ресурсу: {sorted(life_rej & set(sel))}")
    recup_all = [j for j, r in recs.items() if r["feasible"] == 1 and r["recup"] != "нет"]
    recup = [j for j in recup_all if j not in life_rej]
    order = sel + sorted((j for j in recup if j not in sel), key=lambda j: (-recs[j]["eta_el"], -recs[j]["score"], j))
    items = []
    for j in order:
        r = recs[j]
        src = "top50_json" if j in old else "csv"
        c = dict(old[j]["concept"]) if j in old else concept_from_csv(r)
        if int(c["idx"]) != int(r["idx"]):
            raise ValueError(f"j {j}: idx концепции {c['idx']} не равен idx CSV {r['idx']}")
        items.append(dict(j=j, idx=int(r["idx"]), arch=r["arch"], niche=r["niche"], source=src,
                          div_rank_after=next((x["div_rank"] for x in rem["selected_after"] if x["j"] == j), None),
                          in_top50_after=j in sel, recup=j in recup, concept=c,
                          kv3_aws={k: r.get(k) for k in KV3_KEEP}))
    return dict(items=items, n=len(items), n_top50_after=len(sel), n_recup_feasible_before_life=len(recup_all),
                n_recup_after_life=len(recup), n_recup_rejected_life=len(recup_all) - len(recup),
                n_recup_in_top50=sum(1 for j in recup if j in sel), n_from_csv=sum(1 for x in items if x["source"] == "csv"),
                recup_turb=_count(recs[j]["turb"] for j in recup_all), recup_kind=_count(recs[j]["recup"] for j in recup_all),
                life_rejected_turb=_count(recs[j]["turb"] for j in life_rej),
                life_rejected=sorted(life_rej), added_after=[r["j"] for r in rem["added"]], dropped_after=[r["j"] for r in rem["dropped"]])


def _count(vals):
    """число вариантов по значению оси (турбина «О»/«Р», рекуператор) - для текста README"""
    out = {}
    for v in vals:
        out[v] = out.get(v, 0) + 1
    return dict(sorted(out.items()))


def local_set(ds=None, n=LOCAL_N):
    """локальный счёт (предел владельца - 12 вариантов): лучшие рекуперативные после правила ресурса по КПД на клеммах KV-3
    (AWS, 4 старта), при равенстве - по оценке, затем по j"""
    ds = ds or design_set()
    rec = [x for x in ds["items"] if x["recup"]]
    rec.sort(key=lambda x: (-x["kv3_aws"]["eta_el"], -x["kv3_aws"]["score"], x["j"]))
    return rec[:n]


# =========================================================================== счёт
def _job(x, starts, maxfev):
    return (x["j"], x["concept"], KEY, N0, FS.SEED, starts, maxfev)


def _init_worker():
    register()


def scale_rows(items, starts, maxfev, workers=1):
    """масштабирование вариантов на точку KB7HE-3: funnel_l1.scale_variant (оптимизация непрерывных осей в той же схеме) - строка
    уровня 1 и разбор по каждому; точка регистрируется до запуска пула (и в каждом процессе - инициализатор)"""
    register()
    L1._prep(N0, FS.SEED, KEY)
    jobs = [_job(x, starts, maxfev) for x in items]
    if workers > 1 and len(jobs) > 1:
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor
        ctx = mp.get_context("fork") if "fork" in mp.get_all_start_methods() else None
        with ProcessPoolExecutor(min(workers, len(jobs)), mp_context=ctx, initializer=_init_worker) as ex:
            got = list(ex.map(L1.scale_variant, jobs))
    else:
        got = [L1.scale_variant(jb) for jb in jobs]
    return got


def sha256(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def code_info():
    return dict(l1_code_sha=L1.code_sha(), slot_point_sha256=sha256(os.path.abspath(__file__)), track_sha256=sha256(TRACK),
                family_sha256=sha256(FAMILY), fleet_sha256=sha256(FLEET_FILE))


def software():
    out = dict(python=sys.version.split()[0])
    for m in ("numpy", "scipy", "cantera"):
        try:
            out[m] = __import__(m).__version__
        except ImportError:
            out[m] = None
    return out


def run_scale(which, out_dir, starts, maxfev, workers, only=None, de_gens=None, detail=True):
    """счёт набора which ("local" - 12 рекуперативных, предел владельца; "aws" - весь набор, только на машине AWS) -> файл строк
    out_dir/ROWS_NAME (и разбор DETAIL_NAME у набора aws)"""
    ds = design_set()
    if which == "local":
        items = local_set(ds)
        if starts > LOCAL_STARTS or len(items) > LOCAL_N:
            raise SystemExit(f"локально - не больше {LOCAL_N} вариантов и {LOCAL_STARTS} стартов (решение владельца 14.11.2026)")
    elif which == "aws":
        if not os.environ.get("GTU_RUN_ID") and only is None:
            raise SystemExit("весь набор - на машине AWS (GTU_RUN_ID): локально - --set local (12 вариантов, 2 старта) или --only")
        items = ds["items"]
    else:
        raise SystemExit(f"набор {which!r}: local или aws")
    if only is not None:
        items = [x for x in items if x["j"] in set(only)]
        if not items or (not os.environ.get("GTU_RUN_ID") and (len(items) > LOCAL_N or starts > LOCAL_STARTS)):
            raise SystemExit(f"--only: локально - от 1 до {LOCAL_N} вариантов набора и не больше {LOCAL_STARTS} стартов")
    if de_gens is not None:
        L1.DE_GENS = int(de_gens)          # только отладка и замер чтения файлов (тест); в задаче AWS не задаётся
    code = code_info()                     # до счёта: отпечатки кода, которым считаются строки
    t0, c0 = time.time(), time.process_time()
    got = scale_rows(items, starts, maxfev, workers)
    rows = [row for row, _ in got]
    doc = dict(title=f"Масштабирование вариантов L1 v3.6 на точку {MODEL} ({KEY}): строки уровня 1",
               kind=which, date=time.strftime("%Y-%m-%d"), software=software(), kv=KEY, ref_kv=REF_KV, point=point(), n0=N0,
               seed=FS.SEED, starts=starts, maxfev=maxfev, de_gens=L1.DE_GENS if de_gens is not None else None, workers=workers,
               code=code, run=dict(run_id=os.environ.get("GTU_RUN_ID"), job=os.environ.get("GTU_JOB"),
                                          itype=os.environ.get("GTU_ITYPE")),
               designs=[{k: x[k] for k in ("j", "idx", "source", "in_top50_after", "recup")} for x in items],
               timing=dict(elapsed_s=round(time.time() - t0, 1), cpu_s_parent=round(time.process_time() - c0, 1),
                           cpu_s_rows=round(sum((r.get("t_cpu_s") or 0.0) for r in rows), 1)),
               rows=[L1._clean(r) for r in rows])
    os.makedirs(out_dir, exist_ok=True)
    p = os.path.join(out_dir, ROWS_NAME.format(kv=KEY, starts=starts))
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    if detail and which == "aws":
        with gzip.open(os.path.join(out_dir, DETAIL_NAME.format(kv=KEY, starts=starts)), "wt", encoding="utf-8") as fh:
            json.dump([L1._clean(d) for _, d in got if d is not None], fh, ensure_ascii=False)
    return p, doc


# =========================================================================== сравнение той же моделью (L04)
def _sd(x):
    return statistics.stdev(x) if len(x) > 1 else None


def _band(vals):
    return dict(n=len(vals), min=min(vals), max=max(vals), bias=statistics.fmean(vals), sd=_sd(vals))


def l04_reference(path=PASSPORTS):
    """KB7HE той же моделью (validation/l1_on_oem_passports.json, запись sgta05:KB7HE): КПД на клеммах цепочек L1 (eta_p с привязкой
    AX_SHIFT - как уровень 1 воронки) и L1raw (eta_p_model); ошибка модели - d_eta_pp записей выборки independent этой цепочки без
    KB7HE (своя ошибка на сравниваемой точке в полосу не входит) и та же выборка без точки с наибольшей |ошибкой|"""
    d = _load(path)
    recs = {r["passport"]["id"]: r for r in d["records"]}
    kb = recs[PASSPORT_ID]
    out = dict(passport_id=PASSPORT_ID, model=kb["passport"]["model"], file=os.path.relpath(path, REPO).replace(os.sep, "/"),
               sha256=sha256(path), chains={})
    for ch in ("L1", "L1raw"):
        c = kb["chains"][ch]
        if c.get("status") != "ok":
            raise ValueError(f"{PASSPORT_ID}: цепочка {ch} - {c.get('status')}")
        ids = [i for i in d["summary"][ch]["independent"]["ids"] if i != PASSPORT_ID]
        err = {i: recs[i]["chains"][ch]["d_eta_pp"] for i in ids}
        drop = max(ids, key=lambda i: abs(err[i]))
        b = _band(list(err.values()))
        b2 = _band([v for i, v in err.items() if i != drop])
        out["chains"][ch] = dict(eta_iface_pct=c["eta_iface_pct"], d_eta_pp_self=c["d_eta_pp"], field=c["aux"].get("l1_field"),
                                 sample="independent без " + PASSPORT_ID, ids=ids, band=b, without_max_abs=dict(b2, dropped=drop),
                                 two_sqrt2_sd=[2 * math.sqrt(2) * b["sd"], 2 * math.sqrt(2) * b2["sd"]],
                                 two_sd=[2 * b["sd"], 2 * b2["sd"]])
    return out


def _r(x, k=3):
    return None if x is None else round(float(x), k)


def compare_row(row, x, ref, pt):
    """вариант на KB7HE-3: посадка по правилам воронки (оценка), КПД против KB7HE той же моделью, топливо, тот же вариант на KV-3"""
    kb = {k: row.get(k) for k in ROW_KEEP}
    feas = bool(row.get("feasible"))
    n_out = pt["n_pkg"] if row.get("rotors") == 2 else row.get("n_rpm")
    kb["n_out_rpm"] = n_out
    fit = None
    if row.get("G") is not None and row.get("L_env") is not None:
        fit = dict(G_ok=row["G"] <= pt["soft_G"], EGT_ok=row["EGT"] <= pt["soft_EGT"], W_ok=row["W_env"] <= pt["env_W"],
                   H_ok=row["H_env"] <= pt["env_H"], L_ok=row["L_env"] <= pt["env_L"],
                   rpm_ok=n_out is not None and abs(n_out - pt["n_pkg"]) < 0.5,
                   G_margin_pct=_r((pt["soft_G"] - row["G"]) / pt["soft_G"] * 100, 2), EGT_margin_K=_r(pt["soft_EGT"] - row["EGT"], 1),
                   W_margin_m=_r(pt["env_W"] - row["W_env"]), H_margin_m=_r(pt["env_H"] - row["H_env"]),
                   L_margin_m=_r(pt["env_L"] - row["L_env"]))
        fit["all_ok"] = all(fit[k] for k in ("G_ok", "EGT_ok", "W_ok", "H_ok", "L_ok", "rpm_ok"))
    cmp = None
    if feas and row.get("eta_el"):
        e = float(row["eta_el"])
        cmp = {}
        for ch, c in ref["chains"].items():
            dlt = e - c["eta_iface_pct"]
            cmp[f"d_eta_vs_{ch}_pp"] = _r(dlt)
            cmp[f"fuel_vs_{ch}_pct"] = _r((c["eta_iface_pct"] / e - 1) * 100, 2)
            cmp[f"within_model_error_{ch}"] = not all(abs(dlt) > t for t in c["two_sqrt2_sd"])
        kv3 = x["kv3_aws"].get("eta_el")
        cmp["d_eta_kb7he_minus_kv3_pp"] = _r(e - kv3) if kv3 is not None else None
    return dict(j=x["j"], idx=x["idx"], arch=x["arch"], niche=x["niche"], source=x["source"], in_top50_after=x["in_top50_after"],
                div_rank_after=x["div_rank_after"], recup=x["recup"], kv3_aws=x["kv3_aws"], kb7he=kb, fit=fit, compare=cmp)


def _rng(vals):
    v = [a for a in vals if a is not None]
    return [min(v), max(v)] if v else None


def report(rows_doc, kind):
    """отчёт по файлу строк: сверка набора, посадка, сравнение с KB7HE той же моделью (L04)"""
    if rows_doc.get("kv") != KEY:
        raise ValueError(f"строки не той точки: {rows_doc.get('kv')} (нужно {KEY})")
    if (rows_doc.get("code") or {}).get("l1_code_sha") != L1.code_sha():
        raise ValueError(f"строки посчитаны другим кодом уровня 1: {(rows_doc.get('code') or {}).get('l1_code_sha')} (сейчас {L1.code_sha()})")
    ds = design_set()
    by = {x["j"]: x for x in ds["items"]}
    want = [x["j"] for x in (local_set(ds) if kind == "local" else ds["items"])]
    got = [r["j"] for r in rows_doc["rows"]]
    if sorted(got) != sorted(want) or len(set(got)) != len(got):
        raise ValueError(f"набор строк не тот: нет {sorted(set(want) - set(got))}, лишние {sorted(set(got) - set(want))}")
    if kind == "local" and (rows_doc["starts"] > LOCAL_STARTS or len(got) > LOCAL_N):
        raise ValueError("локальный счёт вне предела владельца")
    if kind == "aws" and rows_doc["starts"] != AWS_STARTS:
        raise ValueError(f"задача AWS: стартов {rows_doc['starts']}, нужно {AWS_STARTS}")
    ref = l04_reference()
    pt = point()
    order = {j: k for k, j in enumerate(want)}
    designs = [compare_row(r, by[r["j"]], ref, pt) for r in sorted(rows_doc["rows"], key=lambda r: order[r["j"]])]
    ok = [d for d in designs if d["compare"]]
    fit = [d for d in designs if d["fit"] and d["fit"]["all_ok"]]
    best = max(ok, key=lambda d: d["kb7he"]["eta_el"]) if ok else None
    summ = dict(n=len(designs), feasible=sum(1 for d in designs if d["kb7he"]["feasible"]), fit_all=len(fit),
                eta_el_pct=_rng([d["kb7he"]["eta_el"] for d in ok]),
                best=dict(j=best["j"], idx=best["idx"], eta_el=best["kb7he"]["eta_el"]) if best else None,
                d_eta_vs_L1_pp=_rng([d["compare"]["d_eta_vs_L1_pp"] for d in ok]),
                d_eta_vs_L1raw_pp=_rng([d["compare"]["d_eta_vs_L1raw_pp"] for d in ok]),
                fuel_vs_L1_pct=_rng([d["compare"]["fuel_vs_L1_pct"] for d in ok]),
                fuel_vs_L1raw_pct=_rng([d["compare"]["fuel_vs_L1raw_pct"] for d in ok]),
                within_model_error_L1=sum(1 for d in ok if d["compare"]["within_model_error_L1"]),
                within_model_error_L1raw=sum(1 for d in ok if d["compare"]["within_model_error_L1raw"]),
                d_eta_kb7he_minus_kv3_pp=_rng([d["compare"]["d_eta_kb7he_minus_kv3_pp"] for d in ok]),
                G_pct_of_G0=_rng([_r(d["kb7he"]["G"] / pt["G0"] * 100, 1) for d in ok]),
                EGT_C=_rng([d["kb7he"]["EGT"] for d in ok]), dEGT_K=_rng([d["kb7he"]["dEGT"] for d in ok]),
                env_L_m=_rng([d["kb7he"]["L_env"] for d in ok]), env_W_m=_rng([d["kb7he"]["W_env"] for d in ok]),
                env_H_m=_rng([d["kb7he"]["H_env"] for d in ok]))
    status = STATUS_LOCAL if kind == "local" else "оценка уровня 1, 4 старта (AWS)"
    doc = dict(
        title=f"Точка в пакете {MODEL} (A14): варианты L1 v3.6 на точке {KEY} - " + status,
        date=time.strftime("%Y-%m-%d"), status=status, kind=kind,
        method=("та же дискретная схема варианта L1 v3.6 на точке KB7HE-3 (funnel_l1.scale_variant: непрерывные оси - заново в окнах "
                "design() новой точки, оптимизация - DE + COBYLA, нерасчётные режимы, правила уровня 1 с пределами пакета KB7HE); "
                "точка - слот gtu_family_results.json через process/blocks/_track.extra_target (в памяти процесса). Сравнение - только "
                "той же моделью: КПД на клеммах против KB7HE, посчитанного цепочками L1 и L1raw оценки L04 на паспортах "
                "(validation/l1_on_oem_passports.json); с паспортом KB7HE варианты не сравниваются. Всё - оценка."),
        scope=("одна модель турбин (meanline_l1.ax_turbine, Kacker & Okapuu) и одно ядро цикла; компрессор в моделях разный: у вариантов "
               "- центробежные ступени уровня 1 (meanline_l1), у KB7HE в L04 - осевые ступени по формуле уровня 0; у рекуперативных "
               "вариантов рекуператор (recup_l1), у KB7HE - нет; рекуператор паспортами не проверен (Mercury 50 - единственная "
               "рекуперативная машина L04, степень регенерации не опубликована). Уровень 1 воронки берёт КПД осевых турбин eta_p с "
               "привязкой AX_SHIFT - как цепочка L1; L1raw (без привязки) - справочно"),
        rule_within=("«в пределах ошибки модели» - |разность| не больше 2·√2 ско ошибки цепочки хотя бы в одной из двух выборок (independent "
                     "без KB7HE; она же без точки с наибольшей |ошибкой|): в разности две ошибки модели (на варианте и на KB7HE) - "
                     "то же правило, что verdict.publish L04"),
        fuel_rule="расход топлива против KB7HE той же моделью: eta_KB7HE / eta_варианта − 1 (при той же мощности на клеммах); минус - меньше",
        point=pt, reference=ref,
        set_rule=(f"локально - {LOCAL_N} лучших рекуперативных по КПД на клеммах KV-3 (AWS, 4 старта) после правила ресурса диска "
                  f"(предел владельца: {LOCAL_N} вариантов, {LOCAL_STARTS} старта, maxfev {MAXFEV})" if kind == "local" else
                  "отбор 50 после повторного слияния L1 v3.6 ∪ допустимые рекуперативные после правила ресурса диска"),
        design_set={k: v for k, v in ds.items() if k != "items"},
        rows_meta={k: rows_doc.get(k) for k in ("kind", "date", "software", "starts", "maxfev", "de_gens", "workers", "code", "run",
                                               "timing")},
        inputs={os.path.relpath(p, REPO).replace(os.sep, "/"): sha256(p) for p in (TOP50, CSV_L1, REMERGE, PASSPORTS, FAMILY, FLEET_FILE,
                                                                               TRACK, os.path.abspath(__file__))},
        summary=summ, designs=designs,
        kv3_note="kv3_aws - тот же вариант на KV-3 (Taurus 60 GS) из CSV слияния L1 v3.6 (AWS 20261219T194117Z-92f6, 4 старта)",
        caveats=["посадка в пакет - по правилам воронки (мягкий допуск +20 % расхода, +100 K выхлопа, отсек длиной в треть пакета - "
                 "оценки); допуски заказчика не известны - итогового вердикта по пакету нет",
                 "интерфейсы SGT-A05 (муфта, опоры, масляная система, САУ, пуск) не опубликованы - нет данных",
                 "масса двигателя SGT-A05 не опубликована (паспорт fleet: engine_kg пуст) - нет данных; модели баллов считают без неё",
                 "прочность дисков масштабированных вариантов CalculiX не считалась - только быстрые модели уровня 1",
                 "рекуператор паспортами не проверен"])
    if kind == "local":
        doc["understates"] = dict(note=UNDERSTATE_NOTE, control_local=CONTROL_KV3_J72_LOCAL,
                                  control_aws=dict(j=72, kv=REF_KV, starts=by[72]["kv3_aws"]["starts"],
                                                   eta_el=by[72]["kv3_aws"]["eta_el"], src="CSV слияния L1 v3.6 (AWS, 4 старта)"))
        doc["next"] = dict(jobs=f"{REL}/jobs_slot_kb7he.json", merge=f"python3 {REL}/slot_point.py merge --in "
                                                                     f"routes/gtu/platform/aws/runs/<run_id>/{JOB_NAME}")
    return doc


def write_json(path, doc):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
        fh.write("\n")


# =========================================================================== задача AWS
OVERHEAD_RUN = "20261219T194117Z-92f6"       # прогон L1 v3.6 KV-3: машина против счёта (ledger.jsonl + results timing.calls)
LEDGER = os.path.join(GTU, "platform", "aws", "ledger.jsonl")
L1_RESULTS = os.path.join(L1_DIR, "funnel_l1_results_KV-3_m3805.json")


def overhead_min():
    """минуты машины сверх счёта в прогоне L1 v3.6 (ledger: end − launch; results: timing.calls[].elapsed_s; задача l1-v36-m<k>
    считала части k, k+5, ...) - наибольшее по машинам"""
    ev = [json.loads(ln) for ln in open(LEDGER, encoding="utf-8") if ln.strip()]
    ev = [e for e in ev if e.get("run_id") == OVERHEAD_RUN]
    la = {e["iid"]: e for e in ev if e.get("ev") == "launch"}
    en = {e["iid"]: e for e in ev if e.get("ev") == "end" and e.get("t_end")}
    calls = {c["shards"][0]: c for c in _load(L1_RESULTS)["timing"]["calls"]}
    out = []
    for iid, e in la.items():
        name = e["job"]
        if iid in en and name.startswith("l1-v36-m") and int(name[len("l1-v36-m"):]) in calls:
            out.append((en[iid]["t_end"] - e["t_launch"]) / 60 - calls[int(name[len("l1-v36-m"):])]["elapsed_s"] / 60)
    if not out:
        raise ValueError(f"нет машин прогона {OVERHEAD_RUN} в ledger")
    return max(out), len(out)


def pins():
    """sha256 файлов, которые читает машина: набор L1 v3.6 (make_jobs_l1.v36_pin_files - код уровней 1 и 0, калибровка 3D;
    make_jobs_l1.V36_DATA_PIN - gtu_explore.py и данные; gtu_family_results.json - текущий) + точка (_track.py, паспорт SGT-A05) +
    этот файл + входы набора (отбор 50 L1 v3.6, CSV слияния, повторное слияние с правилом ресурса). Вход L1 v3.6 (отбор уровня 0 v3e)
    машина не читает - не сверяется"""
    import make_jobs_l1 as MJ
    out = {f"{REL}/{f}": MJ._sha256(os.path.join(HERE, f)) for f in MJ.v36_pin_files()}
    out.update({p: MJ._sha256(os.path.join(REPO, *p.split("/"))) for p in MJ.V36_DATA_PIN})
    for p in (TRACK, FLEET_FILE, os.path.abspath(__file__), TOP50, CSV_L1, REMERGE):
        out[os.path.relpath(p, REPO).replace(os.sep, "/")] = MJ._sha256(p)
    return out


def aws_command(starts=AWS_STARTS, maxfev=MAXFEV):
    return (f"python {REL}/slot_point.py scale --set aws --starts {starts} --maxfev {maxfev} --workers \"$NPROC\" --out \"$GTU_OUT\""
            "\nrc=$?\nls -l \"$GTU_OUT\" > \"$GTU_OUT/_files.txt\"\nexit $rc")


def estimate(ds):
    """смета: время варианта - процессорное время тех же вариантов на KV-3 в прогоне L1 v3.6 (CSV, 4 старта, maxfev 200) × запас
    make_jobs_l1.SAFETY; вариантов не больше ядер - одна волна, машина = подготовка + самый долгий вариант + выгрузка"""
    import make_jobs_l1 as MJ
    import make_jobs_l0 as J0
    recs = load_csv()
    t = [recs[x["j"]]["t_cpu_s"] for x in ds["items"]]
    waves = math.ceil(len(t) / J0.VCPU)
    comp_min = waves * max(t) * MJ.SAFETY / 60
    ov, n_ov = overhead_min()
    machine_min = J0.SETUP_MIN + comp_min + J0.UPLOAD_MIN
    max_min = max(30, int(math.ceil(J0.SETUP_MIN + 2 * comp_min + 10)))
    ebs = J0.EBS_GB * J0.EBS_USD_GB_MONTH / 730
    mh = machine_min / 60
    usd = dict(spot_expected=round(mh * J0.PRICE["expected"], 3), spot_alt=round(mh * J0.PRICE["alt"], 3),
               disk_ipv4=round(mh * (ebs + J0.IPV4_USD_H), 4))
    usd["total_expected"] = round(usd["spot_alt"] + usd["disk_ipv4"], 3)
    bound = (J0.PRICE["upper"] + ebs + J0.IPV4_USD_H) * (max_min + 10) / 60
    return dict(variants=len(t), starts=AWS_STARTS, maxfev=MAXFEV, waves=waves,
                t_cpu_s_kv3=dict(mean=round(statistics.fmean(t), 1), max=round(max(t), 1),
                                 src="CSV слияния L1 v3.6 (t_cpu_s тех же вариантов на KV-3, 4 старта, maxfev 200)"),
                safety=MJ.SAFETY, compute_min=round(comp_min, 1), setup_min=J0.SETUP_MIN, upload_min=J0.UPLOAD_MIN,
                overhead_measured_min=round(ov, 2), overhead_measured_note=(f"прогон {OVERHEAD_RUN}: машина сверх счёта у {n_ov} машин "
                                                                            "l1-v36-m* - не больше этого; в смете - подготовка "
                                                                            "SETUP_MIN + выгрузка UPLOAD_MIN"),
                machine_min=round(machine_min, 1), max_min=max_min, usd=usd, upper_bound_usd=round(bound, 2),
                upper_bound_rule="раннер: (MaxPrice + диск + IPv4) × (max_min + 10) / 60", price=J0.PRICE,
                note=_tcpu_note())


def _tcpu_note():
    """процессорное время одного варианта на двух точках тем же кодом и 2 стартами: j 72 на KB7HE-3 (slot_kb7he_local.json) и на KV-3
    (контроль CONTROL_KV3_J72_LOCAL)"""
    base = "оценка: точка KB7HE-3 может считаться дольше или быстрее KV-3"
    if not os.path.exists(LOCAL_OUT):
        return base
    kb = next((d["kb7he"]["t_cpu_s"] for d in _load(LOCAL_OUT)["designs"] if d["j"] == CONTROL_KV3_J72_LOCAL["j"]), None)
    if kb is None:
        return base
    return (f"{base} (локально, 2 старта, j {CONTROL_KV3_J72_LOCAL['j']}: {kb:.0f} с на KB7HE-3 против "
            f"{CONTROL_KV3_J72_LOCAL['t_cpu_s']:.0f} с на KV-3)")


def build_jobs(branch=BRANCH, plan_out=None, path=JOBS, plan=True):
    """jobs_slot_kb7he.json: одна машина slot-kb7he-s0 (c7a.16xlarge спот), весь набор × 4 старта на KB7HE-3; первая строка команды
    сверяет sha256 файлов машины (pins) - иначе отказ до счёта; plan_check - runner.py plan без ключей"""
    import make_jobs_l0 as J0
    ds = design_set()
    pn = pins()
    est = estimate(ds)
    cmd = J0.pin_check_line(pn, who=PIN_WHO, remake="slot_point.py jobs") + "\n" + aws_command()
    doc = dict(_comment=(f"A14: варианты L1 v3.6 на точке {MODEL} ({KEY}): отбор 50 после повторного слияния с правилом ресурса диска ∪ "
                         "допустимые рекуперативные после того же правила, по 4 старта. Раннер берёт только defaults и jobs; блоки input, "
                         f"merge, estimate, plan_check - для сессии с ключами. Код - ветка {branch}; первая строка команды сверяет sha256 "
                         "файлов, которые читает машина (input.code_sha256), иначе отказ до счёта; пакеты pip не сверяются. Имя задачи - "
                         "не l1-v36-* (сводка полосы K считает те задачи). Сгенерировано slot_point.py jobs; правки - в нём."),
               defaults=dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=J0.EBS_GB,
                             python="3.12", pip=J0.PIP),
               jobs=[dict(name=JOB_NAME, command=cmd, max_min=est["max_min"])],
               input=dict(branch=branch, code_sha256=pn, l1_code_sha=L1.code_sha(), kv=KEY, model=MODEL, variant=VARIANT,
                          designs=dict(n=ds["n"], top50_after=ds["n_top50_after"], recup_after_life=ds["n_recup_after_life"],
                                       recup_in_top50=ds["n_recup_in_top50"], from_csv=ds["n_from_csv"],
                                       j=[x["j"] for x in ds["items"]]),
                          starts=AWS_STARTS, maxfev=MAXFEV, command=f"python3 {REL}/slot_point.py jobs --branch {branch}"),
               merge=dict(command=f"python3 {REL}/slot_point.py merge --in routes/gtu/platform/aws/runs/<run_id>/{JOB_NAME} "
                                  f"--out-dir {REL}/aws/slot_kb7he",
                          where="сессия с ключами после run (раннер скачивает выход в routes/gtu/platform/aws/runs/<run_id>/<задача>/)"),
               estimate=est)
    write_json(path, doc)
    if plan:
        doc["plan_check"] = J0.plan_check(path, plan_out or os.environ.get("TMPDIR", "/tmp"), branch)
        write_json(path, doc)
    return doc


# =========================================================================== слияние выхода AWS
def merge(in_dir, out_dir=AWS_DIR, jobs_path=JOBS):
    """выход машины slot-kb7he-s0 -> out_dir: _DONE.json (задача, код выхода 0), строки (точка, 4 старта, весь набор, sha256 кода
    машины = пины файла задач), отчёт RESULTS_NAME; разбор копируется, если есть"""
    done = _load(os.path.join(in_dir, "_DONE.json"))
    if done.get("job") != JOB_NAME or done.get("exit_code") != 0:
        raise ValueError(f"_DONE.json: задача {done.get('job')!r}, код выхода {done.get('exit_code')!r} (нужно {JOB_NAME}, 0)")
    p = os.path.join(in_dir, ROWS_NAME.format(kv=KEY, starts=AWS_STARTS))
    rows = _load(p)
    if rows.get("kind") != "aws":
        raise ValueError(f"строки набора {rows.get('kind')!r}, нужно aws")
    jb = _load(jobs_path)
    pn = jb["input"]["code_sha256"]
    rel = f"{REL}/slot_point.py"
    if rows["code"]["slot_point_sha256"] != pn[rel] or rows["code"]["l1_code_sha"] != jb["input"]["l1_code_sha"]:
        raise ValueError("код машины не тот, что в файле задач (slot_point.py или отпечаток уровня 1)")
    doc = report(rows, "aws")
    doc["run"] = dict(done=done, rows_file=os.path.basename(p), jobs_file=os.path.relpath(jobs_path, REPO).replace(os.sep, "/"))
    os.makedirs(out_dir, exist_ok=True)
    shutil.copyfile(p, os.path.join(out_dir, os.path.basename(p)))
    shutil.copyfile(os.path.join(in_dir, "_DONE.json"), os.path.join(out_dir, "_DONE.json"))
    dp = os.path.join(in_dir, DETAIL_NAME.format(kv=KEY, starts=AWS_STARTS))
    if os.path.exists(dp):
        shutil.copyfile(dp, os.path.join(out_dir, os.path.basename(dp)))
    write_json(os.path.join(out_dir, RESULTS_NAME), doc)
    return doc


# =========================================================================== CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("register", help="точка KB7HE-3 и производные пределы")
    sub.add_parser("designs", help="набор вариантов и 12 для локального счёта")
    s = sub.add_parser("scale", help="счёт набора на KB7HE-3 -> файл строк")
    s.add_argument("--set", dest="which", choices=("local", "aws"), required=True)
    s.add_argument("--starts", type=int, default=None)
    s.add_argument("--maxfev", type=int, default=MAXFEV)
    s.add_argument("--workers", type=int, default=1)
    s.add_argument("--out", required=True)
    s.add_argument("--only", default=None, help="только эти j набора (через запятую; отладка)")
    s.add_argument("--de-gens", type=int, default=None, help="поколений DE (только отладка и замер чтения файлов)")
    c = sub.add_parser("compare", help="файл строк -> отчёт")
    c.add_argument("--rows", required=True)
    c.add_argument("--out", required=True)
    lo = sub.add_parser("local", help="12 рекуперативных, 2 старта -> slot_kb7he_local.json")
    lo.add_argument("--rows", default=None, help="готовый файл строк (без счёта)")
    lo.add_argument("--rows-out", default=os.environ.get("TMPDIR", "/tmp"))
    lo.add_argument("--workers", type=int, default=2)
    lo.add_argument("--out", default=LOCAL_OUT)
    jb = sub.add_parser("jobs", help="jobs_slot_kb7he.json + runner.py plan")
    jb.add_argument("--branch", default=BRANCH)
    jb.add_argument("--plan-out", default=os.environ.get("TMPDIR", "/tmp"))
    m = sub.add_parser("merge", help="выход AWS -> aws/slot_kb7he/")
    m.add_argument("--in", dest="in_dir", required=True)
    m.add_argument("--out-dir", default=AWS_DIR)
    a = ap.parse_args(argv)
    if a.cmd == "register":
        print(json.dumps(point(), ensure_ascii=False, indent=1))
    elif a.cmd == "designs":
        ds = design_set()
        print(json.dumps(dict({k: v for k, v in ds.items() if k != "items"}, order=[x["j"] for x in ds["items"]],
                              local=[x["j"] for x in local_set(ds)]), ensure_ascii=False, indent=1))
    elif a.cmd == "scale":
        starts = a.starts or (LOCAL_STARTS if a.which == "local" else AWS_STARTS)
        only = [int(x) for x in a.only.split(",")] if a.only else None
        p, doc = run_scale(a.which, a.out, starts, a.maxfev, a.workers, only, a.de_gens)
        print(f"{len(doc['rows'])} строк, {doc['timing']['elapsed_s']} с -> {p}")
    elif a.cmd == "compare":
        rows = _load(a.rows)
        write_json(a.out, report(rows, rows["kind"]))
        print(f"отчёт -> {a.out}")
    elif a.cmd == "local":
        p = a.rows or run_scale("local", a.rows_out, LOCAL_STARTS, MAXFEV, a.workers)[0]
        doc = report(_load(p), "local")
        write_json(a.out, doc)
        print(json.dumps(doc["summary"], ensure_ascii=False))
    elif a.cmd == "jobs":
        doc = build_jobs(a.branch, a.plan_out)
        e = doc["estimate"]
        print(f"{JOBS}: {e['variants']} вариантов × {e['starts']} старта, машина {e['machine_min']} мин, ожидаемо "
              f"{e['usd']['total_expected']} долл., верхняя граница {e['upper_bound_usd']}; plan: код {doc['plan_check']['exit_code']}")
        return doc["plan_check"]["exit_code"]
    elif a.cmd == "merge":
        doc = merge(a.in_dir, a.out_dir)
        print(json.dumps(doc["summary"], ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
