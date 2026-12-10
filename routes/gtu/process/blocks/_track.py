"""Доступ к модулям трека «Простая литая ГТУ-заменитель» без их правки.

Модули импортируются как есть: gtu_cycle и gtu_explore при импорте делают chdir в папку трека, поэтому рабочая папка
возвращается обратно. Ничего в чужих файлах не меняется; единственное вмешательство — регистрация расчётной точки
в кэше funnel_space._TGT (словарь точек модуля воронки) для типоразмеров и частот вала, которых нет в funnel_space.KV
(функции воронки берут точку по ключу concept['kv']). Ключи регистрируются с префиксом PB: и не совпадают с KV-1/3/6.
"""
import importlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PROCESS = os.path.dirname(HERE)
GTU = os.path.dirname(PROCESS)
REPO = os.path.abspath(os.path.join(GTU, "..", ".."))
FUNNEL = os.path.join(GTU, "funnel")
CYCLES = os.path.join(GTU, "organic", "cycles")
COMB = os.path.join(GTU, "combustor")
FLEET = os.path.join(GTU, "fleet")

F_FAMILY = os.path.join(GTU, "gtu_family_results.json")
F_FRAME3 = os.path.join(GTU, "frame3", "frame3_point_results.json")
F_CYCLES = os.path.join(CYCLES, "cycles_results.json")
F_COMB_TARGETS = os.path.join(COMB, "targets.json")
F_COMB_L0 = os.path.join(COMB, "l0_aws", "comb_l0_KV-3_n262144_results.json")

_MOD = {}


def rel(p):
    return os.path.relpath(p, REPO)


def _imp(name, path):
    if name in _MOD:
        return _MOD[name]
    cwd = os.getcwd()
    if path not in sys.path:
        sys.path.insert(0, path)
    try:
        m = importlib.import_module(name)
    finally:
        os.chdir(cwd)
    _MOD[name] = m
    return m


def FS():
    """воронка, уровень 0: пространство, быстрый цикл, геометрия, правила (funnel/funnel_space.py); точки KV_EXTRA линейки -
    в кэше точек воронки (register_extra_targets)"""
    fs = _imp("funnel_space", FUNNEL)
    if not getattr(fs, "_process_extra_kv", False):
        register_extra_targets(fs)
    if any(kv not in fs._TGT for kv in SC_POINTS):      # v2.3: точки ветки «с запасом» (и после очистки кэша точек воронки)
        register_sc_targets(fs)
    return fs


# AWS v2 (ревью 04.12.2026): точки размеров линейки вне воронки - для перебора процесса. Воронка (funnel_space.KV) знает только
# KV-1, KV-3, KV-6; точка остальных считается той же формулой funnel_space.target (слот gtu_family_results.json + масса двигателя
# из паспорта fleet) и кладётся в кэш точек воронки (extra_target). Раскладка 1411 (gtu_lineup_results.json): KV-2, KV-4, KV-5,
# KV-7, представитель - генераторное исполнение с наибольшим расходом воздуха в размере (lineup_representative(kv, "1411"): то же
# правило даёт Saturn 20, Taurus 60, Titan 130 - выбор воронки для KV-1, KV-3, KV-6; проверка - test_process.py).
KV_EXTRA_1411 = {"KV-2": ("SGT-A05 KB5S", "генератор"), "KV-4": ("Taurus 70", "генератор"),
                 "KV-5": ("SGT-400 (13 MW version)", "генератор"), "KV-7": ("SGT-500", "генератор")}
# Решение владельца 04.12.2026 «Линейка по нужной работе, KV-6 по Mars 100» (gtu_lineup_w_results.json): точка размера -
# исполнение с наибольшей нужной w = P_вал/(1,2·G0) (point; KV-3 закреплён за Taurus 60 до решения владельца). KV-5 - SGT-300
# 9,1 МВт привод (253,7 кДж/кг; SGT-400 13 МВт - в ветке «с запасом»); KV-4 в простой линейке нет: Taurus 70 - в ветке
# «с запасом», SGT-300 8,4 МВт - в KV-5. Переключатель - funnel_space.LINEUP ("0412" / "1411"), этот словарь следует за ним.
KV_EXTRA_0412 = {"KV-2": ("SGT-A05 KB5S", "генератор"), "KV-5": ("SGT-300 (9.1 MW)", "привод"), "KV-7": ("SGT-500", "генератор")}
KV_EXTRA_BY = {"1411": KV_EXTRA_1411, "0412": KV_EXTRA_0412}
KV_EXTRA = dict(KV_EXTRA_BY.get(os.environ.get("GTU_LINEUP", "0412"), KV_EXTRA_0412))


def _lineup_name():
    fs = _imp("funnel_space", FUNNEL)
    return getattr(fs, "LINEUP", "1411")


def lineup_point(kv):
    """(модель, исполнение) расчётной точки размера kv в действующей раскладке (funnel_space.LINEUP): «1411» - генераторное
    исполнение с наибольшим расходом воздуха (gtu_lineup_results.json); «0412» - поле point (gtu_lineup_w_results.json)"""
    if _lineup_name() == "1411":
        return lineup_representative(kv, "1411")
    f = next(x for x in load_json(os.path.join(GTU, "gtu_lineup_w_results.json"))["lineup"] if x["name"] == kv)
    return f["point"]["model"], f["point"]["variant"]


def lineup_representative(kv, rule=None):
    """(модель, исполнение) представителя размера kv: «1411» - генераторное исполнение с наибольшим расходом воздуха в линейке
    14.11.2026; «0412» - исполнение с наибольшей нужной w (gtu_lineup_w_results.json, поле representative)"""
    if (rule or _lineup_name()) == "1411":
        lineup = load_json(os.path.join(GTU, "gtu_lineup_results.json"))["lineup"]
        f = next(x for x in lineup if x["name"] == kv)
        gen = [m for m in f["members"] if m["variant"] == "генератор"]
        m = max(gen, key=lambda m: m["G_kg_s"])
        return m["model"], m["variant"]
    f = next(x for x in load_json(os.path.join(GTU, "gtu_lineup_w_results.json"))["lineup"] if x["name"] == kv)
    return f["representative"]["model"], f["representative"]["variant"]


def _fleet_file(model):
    return FLEET_FILE.get(model) or FLEET_FILE.get(model.split(" (")[0]) or FLEET_FILE.get(model.split(" ")[0])


def register_extra_targets(fs):
    """точки KV_EXTRA в кэше funnel_space._TGT (поля - как funnel_space.target); пустые габариты пакета паспорта - None"""
    KV_EXTRA.clear()
    KV_EXTRA.update(KV_EXTRA_BY[getattr(fs, "LINEUP", "1411")])
    for kv, (model, variant) in KV_EXTRA.items():
        if kv in fs._TGT or kv in fs.KV:
            continue
        extra_target(fs, kv, model, variant)
    fs._process_extra_kv = True


def extra_target(fs, kv, model, variant):
    """точка (model, variant) под ключом kv в кэше funnel_space._TGT - формула register_extra_targets (слот gtu_family_results.json,
    масса двигателя и габариты пакета - паспорт fleet); паспортный КПД генератора - funnel_space.eta_gen_point (поле только при паре)"""
    fam = load_json(os.path.join(GTU, "gtu_family_results.json"))
    s = next(x for x in fam["slots"] if x["model"] == model and x["variant"] == variant)
    fl = load_json(os.path.join(FLEET, _fleet_file(model)))
    kg = [r.get("engine_kg") for r in fl["records"] if r.get("engine_kg") and r.get("model", model) == model] or \
         [r.get("engine_kg") for r in fl["records"] if r.get("engine_kg")]
    pkg = list(s.get("pkg") or [None, None, None])
    pkg_note = "паспорт fleet (gtu_family_results.json, slot pkg)"
    if any(v is None for v in pkg):
        # SGT-500: на странице производителя размеров пакета нет; предварительные из копии брошюры (не открыта) - только
        # чтобы правило габарита считалось; запись несёт пометку, итог KV-7 - «предварительно» до размеров пакета заказчика
        pu = next((((r.get("extra") or {}).get("prelim_unverified")) for r in fl["records"]
                   if r.get("model") == model and (r.get("extra") or {}).get("prelim_unverified")), None)
        if pu:
            pkg = [pu.get("pkg_L_m"), pu.get("pkg_W_m"), pu.get("pkg_H_m")]
            pkg_note = ("предварительно: паспорт fleet без размеров пакета, взяты extra.prelim_unverified (копия брошюры, "
                        "не открыта) - нужны размеры пакета заказчика")
    fs._TGT[kv] = dict(kv=kv, model=model, variant=variant, P_shaft_kW=float(s["P_shaft_kW"]), P_kW=float(s["P_kW"]),
                       G0=float(s["G_air"]), EGT0=float(s["EGT0"]), eta0=float(s["eta0"]), n_pkg=float(s["rpm0"]),
                       pi0=float(s["PR0"]), pkg_L=pkg[0], pkg_W=pkg[1], pkg_H=pkg[2],
                       rotors0=1 if str(s["shafts0"]).startswith("single") else 2,
                       engine_kg0=float(kg[0]) if kg else None,
                       engine_kg0_note=("масса двигателя другого исполнения той же модели (паспорт fleet)" if kg else "нет в паспорте"),
                       pkg_dims_note=pkg_note, extra_kv=True)
    fs._TGT[kv].update(fs.eta_gen_point(s))
    return fs._TGT[kv]


def L0():
    """воронка, уровень 0: решение с поправками КПД, запись, оценка (funnel/funnel_l0.py)"""
    return _imp("funnel_l0", FUNNEL)


def MK():
    return _imp("make_model", FUNNEL)


def ST():
    """прочность уровня 1 воронки: длительная прочность, корень лопатки, колёса (funnel/strength_l1.py)"""
    return _imp("strength_l1", FUNNEL)


def PM():
    return _imp("parts_model", FUNNEL)


def SM():
    return _imp("service_model", FUNNEL)


def PP():
    return _imp("plugplay_model", FUNNEL)


def CY():
    """перебор циклов (organic/cycles/cycles.py): Cantera, 576 топологий, теплообменники, TRL, детали"""
    return _imp("cycles", CYCLES)


def CS():
    """воронка камеры сгорания (combustor/comb_space.py): схемы, TRL схем"""
    return _imp("comb_space", COMB)


def GC():
    """модель цикла трека (gtu_cycle.py: cycle, cycle_r, recup)"""
    return _imp("gtu_cycle", GTU)


def E():
    """свойства газа: таблицы gtu_explore (Cantera GRI-Mech 3.0) через funnel_space.FastGas"""
    return FS()._E()


_JSON = {}


def load_json(path):
    if path not in _JSON:
        with open(path, encoding="utf-8") as f:
            _JSON[path] = json.load(f)
    return _JSON[path]


# =========================================================================== точка пакета (стык)
FLEET_FILE = {"Taurus 60": "gtu_fleet_taurus60.json", "Saturn 20": "gtu_fleet_saturn20.json", "Titan 130": "gtu_fleet_titan130.json",
              "Centaur 40": "gtu_fleet_centaur40.json", "Centaur 50": "gtu_fleet_centaur50.json", "Taurus 65": "gtu_fleet_taurus65.json",
              "Taurus 70": "gtu_fleet_taurus70.json", "Mars 90": "gtu_fleet_mars90.json", "Mars 100": "gtu_fleet_mars100.json",
              "Mercury 50": "gtu_fleet_mercury50.json", "SGT-100": "gtu_fleet_sgt100.json", "SGT-300": "gtu_fleet_sgt300.json",
              "SGT-400": "gtu_fleet_sgt400.json", "SGT-500": "gtu_fleet_sgt500.json", "SGT-A05": "gtu_fleet_sgta05.json",
              "SGT-A05 KB5S": "gtu_fleet_sgta05.json", "SGT-400 (13 MW version)": "gtu_fleet_sgt400.json",
              "SGT-400 (15 MW version)": "gtu_fleet_sgt400.json"}


def package_target(kv="KV-3", n_out=None):
    """точка пакета: для KV-1/3/6 - funnel_space.target (gtu_family_results.json + паспорт fleet) без изменений;
    n_out - частота вала двигателя, отличная от частоты пакета (быстроходный вариант через редуктор пакета): копия точки
    регистрируется в кэше воронки под своим ключом, n_pkg_true хранит частоту пакета. Плюс расход выхлопа пакета
    (паспорт fleet, исполнение точки: генераторное - запись GS/PG, приводное - запись MD) - для допуска +20 % по выхлопу.
    Точки нет в действующей раскладке (KV-4 в 0412) - funnel_space.LineupError: прогон останавливается явно."""
    fs = FS()
    t0 = fs.target(kv)
    t = dict(t0)
    t["n_pkg_true"] = t0["n_pkg"]
    t["W_exh0"] = _exh_flow(t0["model"], t0.get("variant"))
    if n_out is not None and abs(n_out - t0["n_pkg"]) > 0.5:
        key = f"PB:{kv}:n{int(round(n_out))}"
        t.update(kv=key, n_pkg=float(n_out))
        fs._TGT[key] = t
        return t
    t["kv"] = kv
    return t


def _exh_flow(model, variant=None):
    if variant == "привод":
        # решение 04.12.2026: точка размера может быть приводной (KV-5 - SGT-300 9,1 МВт) - выхлоп из записи MD той же модели
        fn = _fleet_file(model)
        d = load_json(os.path.join(FLEET, fn)) if fn else {"records": []}
        md = [r for r in d["records"] if str(r.get("variant", "")).upper().startswith("MD") and r.get("model", d.get("model")) == model]
        return float(md[0]["exh_flow_kg_s"]) if md and md[0].get("exh_flow_kg_s") else None
    fn = FLEET_FILE.get(model)
    if not fn:
        return None
    d = load_json(os.path.join(FLEET, fn))
    gen = [r for r in d["records"] if r.get("variant") in ("GS", "PG") or str(r.get("variant", "")).startswith("PG")]
    same = [r for r in gen if r.get("model") == model]          # AWS v2: запись той же модели (SGT-A05 KB5S, SGT-400 13 МВт)
    rec = same[0] if same else (gen[0] if gen else d["records"][0])
    v = rec.get("exh_flow_kg_s")
    return float(v) if v else None


# =========================================================================== v2.3 (04.12.2026): точки ветки «с запасом»
# Решение владельца 04.12.2026 (второе окно, журнал решений routes/gtu/README.md): Titan 130, Taurus 65, Taurus 70, SGT-400 13/15 МВт -
# в ветку «с запасом» (охлаждаемая монокристаллическая 1-я ступень, профиль процесса «sc»). Точки ветки - свои ключи KVS-*, не
# зависящие от раскладки линейки (KV-4/5/6 раскладки 14.11 = Taurus 70 / SGT-400 13 МВт / Titan 130, раскладки 04.12 - другие
# машины; Taurus 65 и SGT-400 15 МВт своих точек не имели): генераторное исполнение каждой модели, как точки KV_EXTRA 14.11; поля -
# как register_extra_targets (слот gtu_family_results.json + масса двигателя той же модели из паспорта fleet).
SC_POINTS = {"KVS-1": ("Taurus 65", "генератор"), "KVS-2": ("Taurus 70", "генератор"),
             "KVS-3": ("SGT-400 (13 MW version)", "генератор"), "KVS-4": ("SGT-400 (15 MW version)", "генератор"),
             "KVS-5": ("Titan 130", "генератор")}
# частота вала пакета, не опубликованная в паспорте (fleet: out_rpm null) - ОЦЕНКА по модели того же пакета: Taurus 65 - редуктор и
# пакет 9,8 × 2,6 м те же, что у Taurus 60 (паспорта fleet); итог KVS-1 - «предварительно» до частоты пакета заказчика
SC_RPM_PROXY = {"Taurus 65": ("Taurus 60", "генератор")}


def register_sc_targets(fs):
    """точки SC_POINTS в кэше funnel_space._TGT (поля - как register_extra_targets; extra_kv, branch «sc»)"""
    fam = load_json(os.path.join(GTU, "gtu_family_results.json"))
    for kv, (model, variant) in SC_POINTS.items():
        if kv in fs._TGT:
            continue
        s = next(x for x in fam["slots"] if x["model"] == model and x["variant"] == variant)
        fl = load_json(os.path.join(FLEET, _fleet_file(model)))
        kg = [r.get("engine_kg") for r in fl["records"] if r.get("engine_kg") and r.get("model", model) == model] or \
             [r.get("engine_kg") for r in fl["records"] if r.get("engine_kg")]
        pkg = list(s.get("pkg") or [None, None, None])
        rpm, rpm_note = s["rpm0"], "паспорт fleet (gtu_family_results.json, slot rpm0)"
        if rpm is None and model in SC_RPM_PROXY:
            pm, pv = SC_RPM_PROXY[model]
            rpm = next(x for x in fam["slots"] if x["model"] == pm and x["variant"] == pv)["rpm0"]
            rpm_note = (f"оценка: частота вала {model} не опубликована (паспорт fleet out_rpm null) - взята {pm} ({pv}) того же пакета; "
                        "итог точки предварительный до частоты пакета заказчика")
        fs._TGT[kv] = dict(kv=kv, model=model, variant=variant, P_shaft_kW=float(s["P_shaft_kW"]), P_kW=float(s["P_kW"]),
                           G0=float(s["G_air"]), EGT0=float(s["EGT0"]), eta0=float(s["eta0"]), n_pkg=float(rpm), n_pkg_note=rpm_note,
                           pi0=float(s["PR0"]), pkg_L=pkg[0], pkg_W=pkg[1], pkg_H=pkg[2],
                           rotors0=1 if str(s["shafts0"]).startswith("single") else 2,
                           engine_kg0=float(kg[0]) if kg else None,
                           engine_kg0_note=("масса двигателя другого исполнения той же модели (паспорт fleet)" if kg else "нет в паспорте"),
                           pkg_dims_note="паспорт fleet (gtu_family_results.json, slot pkg)", extra_kv=True, branch="sc")
        # сведение с правкой линейки (extra_target): паспортный КПД генератора - то же поле, что у точек KV (только при паспортной
        # паре GS/MD, из точек ветки - KVS-4 SGT-400 15 МВт); действует при funnel_space.ETA_EL_BY_POINT, выключено - прежнее
        fs._TGT[kv].update(fs.eta_gen_point(s))
