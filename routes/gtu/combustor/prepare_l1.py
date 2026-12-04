"""Воронка камеры сгорания KV, уровень 1: отбор вариантов уровня 0 и входной файл кейсов (l1_inputs_*.json).

Идёт в сессии после слияния уровня 0 (нужны Cantera и файл границ того же кода). Формат уровня 0 определяется сам:

v1 (comb_l0.py / merge_l0.py). Отбор - K вариантов (по умолчанию 500) из допустимых (status = ok) по рейтингу
уровня 0 (merge_l0: взвешенная оценка × штраф жёстких целей) с разнообразием: по кругу ниш «схема × тип камеры ×
форсунка × пассивное деление», внутри ниши - по рейтингу; сначала члены фронта Парето. При N = 300 ни один вариант не
выполнил все жёсткие цели, поэтому отбор идёт по рейтингу со штрафом, а не по допуску (README, «Уровень 1»).
Для каждого варианта: оси (comb_space.concept по индексу), геометрия и гидравлика (comb_space.derive), по каждой
нагрузке 100/50/30 % - p3, T3, расходы, доля топлива пилота (comb_crn.pilot_share), доля воздуха, встречающая
топливо при самостратификации (comb_crn.strat_air_frac), состав и температура горячего поля для зажигания
(равновесие Cantera GRI-Mech 3.0 при phi зоны, температура не ниже 1600 K - только начальное поле).

v2 (comb_l0_v2.py / merge_l0_v2.py, решение владельца 15.11.2026). Вход - слитые итоги merge_l0_v2 (по одному на
серию: основная β = 1 и серии чувствительности к закону затухания при малом J, β = 0 и 2) или части comb_l0_v2
(их сначала сливает merge_l0_v2.merge с контролем полноты). Новую цель не выполнил ни один вариант, поэтому отбор -
по ярусам (README, «Уровень 1 для v2»):
  ярус 0 - головка пробы: в основной серии по одному варианту каждой схемы (ближайший к новой цели в схеме) и
           ближайший с делением «каналы» (своя геометрия ячейки) - comb_l1.py --n <голова> считает ровно их;
  ярус 1 - ближайший к новой цели в каждой ячейке «схема × пассивный элемент» (by_scheme_passive.best_new_idx -
           по всем допустимым серии);
  ярус 2 - устойчиво 30-100 % без RQL (сначала в области облика) - L1 проверяет догорание основной зоны;
  ярус 3 - каналы: ближайшие с поджиганием группы B газом группы A (верхняя оценка);
  ярус 4 - по кругу ниш «схема × камера × форсунка × пассивное сочетание» по рейтингу merge_l0_v2 (в пуле - рейтинг,
           фронт Парето, ближайшие и лучшие по тройкам итога слияния).
  ярус 4 внутри ниши - сначала горящие на 100 и 50 % по L0 (полнота >= 0,99: критерий L1 -> L2), затем по рейтингу.
Квоты серий: основная - K·(1 - 2·доля), каждая серия чувствительности - K·доля (--alt-share, по умолчанию 0,1;
обоснование пишется в файл: series_share_basis). Серии - те же геометрии (префикс выборки Соболя основной серии) при
другом законе. Один индекс - один вариант во всех сериях, кроме яруса 1: лучший в ячейке, где β влияет на лучший
вариант, серия чувствительности берёт и тогда, когда тот же индекс уже взяла другая серия (та же геометрия, другой
закон - другой вход L1: a_eff и S основного контура). Ячейки, где β на лучший вариант не влияет (cells_beta_insensitive),
серии чувствительности пропускают только на ярусе 1.
Каждый отобранный вариант пересчитывается по индексу (comb_v2.evaluate при β своей серии; отпечатки кода, данных и
границ обязаны совпасть с итогом AWS) и сверяется с числами итога слияния (второй способ: значение новой цели, NOx,
CO, полнота, запасы по нагрузкам, потери, стенка, рейтинг). Варианты серий β != 1 пересчитываются ещё и при β = 1
(l0_nominal: статус, устойчивость, значение новой цели) - счётчики устойчивых по своему и по номинальному закону
раздельны. У каждого варианта - флаг нагрузок по L0 (l0_load_flag: не держит 30-100 %, полнота по нагрузкам). Вход на нагрузку (по умолчанию 100/50/30 %, как ячейки
L1): p3, T3, расходы, доля топлива опорного контура из решения коллектора (пилот, полость, группа A), доля воздуха
основного контура, встречающая топливо (после затухания) и у входа, неравномерность S основного контура при J этой
нагрузки, контуры целиком, горячее поле (равновесие при phi основного контура, не ниже 1600 K).

Запуск:
  python prepare_l1.py runs/<run_id> --k 500 --out l1_inputs_KV-3.json         # v1: из частей уровня 0
  python prepare_l1.py comb_l0_debug_results.json --k 20 --out /tmp/l1.json    # v1: из слитого файла (top + pareto)
  python prepare_l1.py l0_aws_v2/comb_l0v2_KV-3_n524288_results.json l0_aws_v2/comb_l0v2_KV-3_n131072_b0_results.json \\
      l0_aws_v2/comb_l0v2_KV-3_n131072_b2_results.json --k 500 --out l1_inputs_KV-3.json --workers 4   # v2
"""
import argparse, hashlib, json, math, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import comb_space as CS  # noqa: E402
import comb_crn as CR    # noqa: E402
import merge_l0 as M0    # noqa: E402

SCHEMA = "kv.combustor.l1.inputs/1"
T_IGN_MIN = 1600.0       # температура горячего поля зажигания не ниже, K (начальное поле, не результат)


def niche(c):
    return f'{c["scheme"]}|{c["chamber"]}|{c["injector"]}|{c["passive"]}'


def _rows_from(paths):
    """полные строки уровня 0 из частей (папки/файлы comb_l0_*.json) или компактные из слитого файла"""
    full, compact, meta = [], [], {}
    for p in paths:
        if os.path.isfile(p) and "top" in json.load(open(p, encoding="utf-8")):
            m = json.load(open(p, encoding="utf-8"))
            ref = m["completeness"].get("ref", {})
            meta = dict(n=ref.get("n"), seed=ref.get("seed"), code_hash=ref.get("code_hash"), bc_key=ref.get("bc_key"),
                        source=os.path.basename(p), source_kind="merged")
            seen = set()
            for r in m.get("pareto", []) + m.get("top", []):
                if r["idx"] not in seen:
                    seen.add(r["idx"]); compact.append(r)
            continue
        parts = M0.load_parts([p])
        ok, rep, rows = M0.check_complete(parts)
        if not ok:
            raise SystemExit(f"уровень 0 неполон: {rep['problems'][:3]} пропущено частей {rep['missing_shards'][:5]}")
        ref = rep["ref"]
        meta = dict(n=ref["n"], seed=ref["seed"], code_hash=ref["code_hash"], bc_key=ref["bc_key"],
                    source=p, source_kind="parts")
        full += list(rows.values())
    return full, compact, meta


def select(full, compact, k):
    """отбор k вариантов: фронт Парето, затем по кругу ниш по рейтингу -> [(idx, причина, оценка, кратко)]"""
    M0.HARD = list(CR.TARGETS["funnel_interface"]["hard"])
    cand = []
    if full:
        ok = [r for r in full if r["status"] == "ok"]
        import numpy as np
        S, RAW, PEN = [], [], []
        for r in ok:
            s, raw = M0.objectives(r)
            S.append(s); RAW.append(raw); PEN.append(M0.penalty(r))
        base = [M0.score(s, p, M0.WEIGHTS) for s, p in zip(S, PEN)]
        F = np.array([[(raw[q] if sense == "min" else -raw[q]) for q, sense in M0.PARETO_OBJ] for raw in RAW]) \
            if ok else np.zeros((0, 6))
        pf = set(int(i) for i in M0.pareto(F)) if len(ok) else set()
        for j, r in enumerate(ok):
            cand.append(dict(idx=r["idx"], score=float(base[j]), pareto=j in pf, niche=niche(r["concept"]),
                             l0=M0.compact(r, float(base[j]), PEN[j])))
    else:
        pf_idx = set()
        for r in compact:
            cand.append(dict(idx=r["idx"], score=r.get("score") or 0.0, pareto=False,
                             niche=f'{r["scheme"]}|{r["chamber"]}|{r["injector"]}|{r["passive"]}', l0=r))
        _ = pf_idx
    cand.sort(key=lambda x: -x["score"])
    chosen, why = [], {}
    for x in cand:
        if x["pareto"] and len(chosen) < k:
            chosen.append(x); why[x["idx"]] = "фронт Парето"
    by = {}
    for x in cand:
        if x["idx"] not in why:
            by.setdefault(x["niche"], []).append(x)
    order = sorted(by, key=lambda n: -by[n][0]["score"])
    rnd = 0
    while len(chosen) < k and any(by[n] for n in order):
        for n in order:
            if by[n] and len(chosen) < k:
                x = by[n].pop(0)
                chosen.append(x); why[x["idx"]] = f"ниша {n}, круг {rnd + 1}"
        rnd += 1
    return [(x["idx"], why[x["idx"]], x["score"], x["l0"]) for x in chosen]


def _hot(K, phi, p, T3):
    """состав и температура горячего поля зажигания: равновесие HP метан - воздух при phi зоны (Cantera)"""
    G = K.GM
    G.set_equivalence_ratio(max(phi, 1e-3), "CH4:1", CR.AIR)
    G.TP = T3, p
    G.equilibrate("HP")
    Y = {s: float(G.Y[G.species_index(s)]) for s in ("CH4", "O2", "N2", "AR", "CO2", "H2O", "CO", "H2", "OH", "NO")}
    return dict(T=max(float(G.T), T_IGN_MIN), T_eq=float(G.T), phi=phi, Y=Y)


def entry(i, n, seed, kv, bc, K, why, score, l0):
    c = CS.concept(i, n, kv, seed)
    d = CS.derive(c, bc)
    x100 = CS.fuel_split100(c, bc["loads"][0]["phi_ov"])
    loads = []
    for L in bc["loads"]:
        m_rel = L["W_fuel"] / bc["loads"][0]["W_fuel"]
        if c["scheme"] == "TVC":
            x = CR.pilot_share(x100, m_rel) if c["passive"] == "гидравлика" else x100
        elif c["passive"] == "гидравлика":
            x = CR.pilot_share(x100, m_rel)
        else:
            x = 0.0
        a_eff = CR.strat_air_frac(c, m_rel) if c["passive"] == "струи" else 1.0
        if c["scheme"] == "RQL":
            phi_z = (L["W_fuel"] / (c["a_pz"] * L["W_air"])) / bc["far_st_CH4"]
        elif c["passive"] == "гидравлика" and c["scheme"] in ("LPP", "MM", "FLOX"):
            phi_z = ((1 - x) * L["W_fuel"] / ((1 - c["a_aux"]) * c["a_pz"] * L["W_air"])) / bc["far_st_CH4"]
        else:
            phi_z = ((1 - x) * L["W_fuel"] / (c["a_pz"] * L["W_air"])) / bc["far_st_CH4"]
        loads.append(dict(load=L["load"], p3_Pa=L["p3_Pa"], T3_K=L["T3_K"], W_air=L["W_air"], W_fuel=L["W_fuel"],
                          rho3=L["rho3"], T4_K=L["T4_K"], phi_ov=L["phi_ov"], m_rel=m_rel, x_pilot=x, a_eff=a_eff,
                          phi_zone=phi_z, hot_init=_hot(K, phi_z / max(a_eff, 1e-6), L["p3_Pa"], L["T3_K"])))
    keep = ("d_air_mm", "u_a", "A_air_m2", "n_jet", "d_jet_mm", "p_fuel_ratio", "u_fuel", "J", "holdeman_C", "S_mix",
            "S_tol", "S_unmix", "fuel_split100", "V_L", "a_cool", "a_aux_out", "a_dil", "D_L", "L_L", "H_L", "D_m",
            "D_h", "A_L", "A_wall", "A_ref", "D_case", "D_env", "L_mod", "dp_diff", "dp_duct", "dp_series_wall",
            "dpL_qref", "phi_pz_100", "dp_mix_fric", "tau_mix_ms")
    der = {k: d[k] for k in keep if k in d}
    der["zones"] = d["zones"]
    return dict(idx=i, why=why, l0_score=score, l0=l0, concept=c, derived=der, loads=loads,
                n_can=CS.N_CAN[c["chamber"]], far_st=bc["far_st_CH4"], D2_m=bc["D2_m"],
                lhv={k: bc["LHV_J_kg"][k] for k in ("CH4", "CO", "H2")})


# =========================================================================== v2 (comb_l0_v2 / merge_l0_v2)
SCHEMA_V2 = "kv.combustor.l1.inputs/2"
L0V2_SHARD_SCHEMA = "kv.combustor.l0v2.shard/1"
PART_BETA_RE = re.compile(r"_n\d+_b([0-9.]+)_s\d{3}of\d{3}\.json")
DATE_V2 = "2026-12-03"
L1_LOADS = (1.0, 0.5, 0.3)          # ячейки L1 (README, «Уровень 1»; merge_l1 читает cell_100/50/30)
SCHEMES_V2 = ("LPP", "MM", "FLOX", "TVC", "RQL")
CHECK_TOL = 1e-3                     # сверка пересчёта с итогом AWS: относительная разница (или абсолютная 1e-6)
CHECK_FAIL = 1e-2                    # выше - сверка не прошла (README: машины расходятся на ~1e-5)
PPM_FLOOR = 1.0                      # NOx и CO ниже 1 ppm - по абсолютной разнице (знаменатель не меньше 1 ppm): на
                                     # нагрузках, где зона не горит (полнота не выше 0,07), реактор даёт 1e-5...1e-2 ppm, и
                                     # пересчёт на другом процессоре расходится в разы при разнице до 3e-3 ppm (сверка
                                     # 500 вариантов 03.12.2026); пределы - 9 и 15 ppm
EMIS = ("NOx", "CO", "NOx_100", "NOx_30", "CO_100", "CO_30")
TIER_NAMES = {0: "головка пробы: представитель схемы", 1: "ближайший к новой цели в ячейке",
              2: "устойчиво 30-100 % без RQL", 3: "каналы: ближайший с поджиганием группы B",
              4: "по кругу ниш по рейтингу"}
ETA_OK = 0.99                        # горит: полнота не ниже 0,99 (README, «Критерии прохода на L2»)
LOAD_TAGS = ("100", "75", "50", "30")   # comb_v2.LOADS - порядок массивов eta, NOx, CO в строках слияния


def _sha16(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def prepare_code_hash():
    """отпечаток кода отбора и сборки входов v2 (этот файл и слияние v2 с рейтингом v1)"""
    h = hashlib.sha256()
    for f in ("prepare_l1.py", "merge_l0_v2.py", "merge_l0.py"):
        h.update(open(os.path.join(HERE, f), "rb").read())
    return h.hexdigest()[:16]


def _is_v2_merged(path):
    """слитый итог merge_l0_v2 (не часть): completeness.ref.schema - схема частей v2"""
    import merge_l0_v2 as M2
    if not (os.path.isfile(path) and path.endswith(".json")) or M2.PART_RE.match(os.path.basename(path)):
        return False
    try:
        m = json.load(open(path, encoding="utf-8"))
    except (OSError, ValueError):
        return False
    return isinstance(m, dict) and (m.get("completeness") or {}).get("ref", {}).get("schema") == L0V2_SHARD_SCHEMA


def is_v2(paths):
    """True - уровень 0 v2: слитый итог merge_l0_v2 или части comb_l0_v2 (comb_l0v2_*.json[.gz])"""
    import merge_l0_v2 as M2
    if all(_is_v2_merged(p) for p in paths):
        return True
    return bool(M2.part_files(paths))


def series_name(beta):
    import comb_v2 as V
    return "main" if abs(beta - V.BETA_LOWJ_NOMINAL) < 1e-12 else f"b{beta:g}"


def _niche_v2(r):
    return f'{r["scheme"]}|{r["chamber"]}|{r["injector"]}|{r["passive"]}'


def load_series_v2(paths, top_pool=2000, tmpdir=None):
    """серии уровня 0 v2: [{name, beta, n, seed, ref, merged, source, cands, cells}]; части сначала сливаются
    merge_l0_v2.merge (полнота, отпечатки) - итог тот же, что у слитого файла, но с рейтингом top_pool строк"""
    import tempfile
    import comb_v2 as V
    import comb_l0_v2 as L0
    import merge_l0_v2 as M2
    merged, parts = [], []
    for p in paths:
        (merged if _is_v2_merged(p) else parts).append(p)
    docs = []
    for p in merged:
        docs.append((p, json.load(open(p, encoding="utf-8")), "merged"))
    if parts:
        groups = {}
        for f in M2.part_files(parts):                       # серия - по имени части (comb_l0_v2.shard_name: _b<β>)
            mb = PART_BETA_RE.search(os.path.basename(f))
            groups.setdefault(float(mb.group(1)) if mb else V.BETA_LOWJ_NOMINAL, []).append(f)
        for beta, files in sorted(groups.items()):
            out = os.path.join(tmpdir or tempfile.mkdtemp(), f"merged_beta{beta:g}.json")
            M2.merge(files, out, top=top_pool)                 # отпечатки, β и полнота - проверки слияния
            docs.append((",".join(sorted(set(os.path.dirname(f) or "." for f in files))),
                         json.load(open(out, encoding="utf-8")), "parts"))
    now = dict(code_hash=V.code_hash(), data_hash=L0.data_hash(), bc_key=V.boundary(write=False)["key"])
    series = []
    for src, m, kind in docs:
        ref = m["completeness"]["ref"]
        if not m.get("complete"):
            raise SystemExit(f"уровень 0 v2 неполон ({src}): {m['completeness'].get('problems', [])[:3]}")
        for k in ("code_hash", "data_hash", "bc_key"):
            if ref.get(k) != now[k]:
                raise SystemExit(f"{src}: {k} уровня 0 {ref.get(k)} != текущий {now[k]} - пересчёт по индексу не повторит "
                                 f"итог AWS; нужен код того прогона")
        beta = float(ref["beta"])
        n, seed = int(ref["n"]), int(ref["seed"])
        cands = {}

        def put(r, src_list, known_kind):
            i = int(r["idx"])
            x = cands.get(i)
            if x is None:
                x = cands[i] = dict(idx=i, score=None, new_value=None, value_cross=None, stable_30_100=False,
                                    stable_cross=False, in_domain=False, scheme=None, passive=None, niche=None,
                                    pareto=False, known=[], src=[])
            x["src"].append(src_list)
            if known_kind == "compact":
                x.update(scheme=r["scheme"], passive=r["passive"], niche=_niche_v2(r), new_value=r["new_value"],
                         value_cross=r.get("value_cross"), stable_30_100=bool(r["stable_30_100"]),
                         stable_cross=bool(r.get("stable_cross")), in_domain=bool(r.get("in_domain")))
                if r.get("score") is not None:
                    x["score"] = r["score"]
                if src_list == "pareto":
                    x["pareto"] = True
            elif known_kind == "feed" and x["score"] is None:
                x["score"] = r.get("score")
            x["known"].append(dict(kind=known_kind, src=src_list, row=r))
        for lst in ("top", "pareto", "nearest_to_new_target", "nearest_cross_ignition"):
            for r in m.get(lst, []):
                put(r, lst, "compact")
        for key, r in (m.get("feed_to_engine_funnel") or {}).get("best", {}).items():
            put(dict(r, idx=r["idx"]), "feed", "feed")
        cells = {}
        for key, b in m["by_scheme_passive"].items():
            if b.get("best_new_idx") is None:
                continue
            i = int(b["best_new_idx"])
            cells[key] = dict(idx=i, value=float(b["new_value_min"]), feasible=b["ok"], stable_30_100=b["stable_30_100"])
            put(dict(idx=i, new_value=b["new_value_min"], cell=key), "cell_best", "cell")
        for x in cands.values():                                   # ниша без строки итога - по осям (concept дёшев)
            if x["niche"] is None:
                c = V.concept(x["idx"], n, ref["kv"], seed)
                x.update(scheme=c["scheme"], passive=c["passive"], niche=niche(c))
                for kn in x["known"]:
                    if kn["kind"] == "cell":
                        x["new_value"] = kn["row"]["new_value"]
        series.append(dict(name=series_name(beta), beta=beta, n=n, seed=seed, kv=ref["kv"], ref=ref, kind=kind,
                           source=src, sha16=_sha16(src) if kind == "merged" else None, counts=m["counts"],
                           by_cell=m["by_scheme_passive"], cands=cands, cells=cells))
    names = [s["name"] for s in series]
    if len(set(names)) != len(names):
        raise SystemExit(f"серии с одинаковым β: {names}")
    return series


def series_share_basis(series, alt_share):
    """обоснование доли серий чувствительности - из итогов слияния (числа - уровень облика, оценка). Серии β != 1 -
    префикс выборки основной серии (n/4 тех же индексов), поэтому сравнение с основной серией по ячейкам частично
    отражает размер выборки: где лучший индекс основной серии вне префикса, сравнимы только b0 и b2 между собой"""
    main = next(s for s in series if s["name"] == "main")
    alts = [s for s in series if s["name"] != "main"]
    out = dict(rule=("основная серия (β = 1) - номинальный закон, основа решения; каждой серии чувствительности - доля "
                     f"{alt_share:g} от K: ярус 1 (ближайший к новой цели в каждой из ячеек «схема × пассивный элемент», "
                     "где β влияет на лучший вариант) плюс немногие ярусов 2-3; доля меньше доли строк серий (каждая - "
                     "n/4 основной), потому что ни в одной ячейке серия чувствительности не дала устойчивости 30-100 %, "
                     "которой нет при β = 1 (выборки разного размера: n серии против n основной)"),
               alt_share=alt_share, cells=len(main["cells"]), main_n=main["n"],
               samples_note=("серии β != 1 - те же геометрии, что первые n индексов основной серии (префикс выборки "
                             "Соболя), при другом законе затухания; строк, которых нет в основной серии, у них нет"),
               series={})
    insens = beta_insensitive_cells(alts)
    out["cells_beta_insensitive"] = sorted(insens)
    out["cells_beta_insensitive_rule"] = ("у всех серий чувствительности лучший вариант ячейки - тот же индекс с тем же "
                                          "значением новой цели: закон затухания на него не влияет; на ярусе 1 эти "
                                          "ячейки серии чувствительности не берут (их представляет основная серия)")
    for s in alts:
        better = sorted(k for k, c in s["cells"].items() if k in main["cells"]
                        and c["value"] < 0.9 * main["cells"][k]["value"])
        stable_only = sorted(k for k, c in s["by_cell"].items() if c["stable_30_100"] > 0
                             and main["by_cell"].get(k, {}).get("stable_30_100", 0) == 0)
        differ = [k for k, c in s["cells"].items() if main["cells"].get(k, {}).get("idx") != c["idx"]]
        outside = [k for k in differ if main["cells"].get(k, {}).get("idx", -1) >= s["n"]]
        st = lambda ss: sum(b["stable_30_100"] for kk, b in ss["by_cell"].items() if not kk.startswith("RQL|"))
        out["series"][s["name"]] = dict(
            beta=s["beta"], n=s["n"], rows_share_of_all=s["n"] / sum(x["n"] for x in series),
            cells_better_by_10pct=len(better), cells_better_list=better, cells_stable_only_here=len(stable_only),
            cells_stable_only_here_note=(f"ячейки с устойчивыми у серии (выборка {s['n']}) и без устойчивых у основной "
                                         f"(выборка {main['n']}): выборка серии вчетверо меньше"),
            cells_best_idx_differs_from_main=len(differ),
            cells_best_idx_differs_main_best_outside_prefix=len(outside),
            cells_best_idx_differs_comparable=len(differ) - len(outside),
            cells_best_idx_differs_note=(f"у {len(outside)} из {len(differ)} ячеек лучший индекс основной серии >= "
                                         f"{s['n']}, то есть вне выборки серии: различие - от размера выборки, не от "
                                         f"закона; сравнимы {len(differ) - len(outside)}"),
            stable_30_100_nonRQL_share=st(s) / s["n"], stable_30_100_nonRQL_share_main=st(main) / main["n"])
    if len(alts) >= 2:                                         # одна и та же выборка: сравнение законов без размера
        a0, a1 = alts[0], alts[-1]
        keys = sorted(set(a0["cells"]) & set(a1["cells"]))
        out["alt_vs_alt"] = dict(
            series=[a0["name"], a1["name"]], n=a0["n"], cells=len(keys),
            cells_best_idx_differs=sum(1 for k in keys if a0["cells"][k]["idx"] != a1["cells"][k]["idx"]),
            cells_value_differs_by_10pct=sum(1 for k in keys if abs(a0["cells"][k]["value"] - a1["cells"][k]["value"])
                                             > 0.1 * min(a0["cells"][k]["value"], a1["cells"][k]["value"])),
            stable_30_100_nonRQL=[sum(b["stable_30_100"] for kk, b in x["by_cell"].items() if not kk.startswith("RQL|"))
                                  for x in (a0, a1)],
            note="та же выборка (n серии): различие лучшего индекса и значения - от закона затухания")
    return out


def beta_insensitive_cells(alts):
    """ячейки, где лучший вариант не зависит от β: у всех серий чувствительности тот же индекс и то же значение новой
    цели (серии - те же индексы, различаются только законом затухания); нужно не меньше двух серий"""
    if len(alts) < 2:
        return set()
    keys = set.intersection(*(set(a["cells"]) for a in alts))
    return {k for k in keys if len({a["cells"][k]["idx"] for a in alts}) == 1
            and max(a["cells"][k]["value"] for a in alts) - min(a["cells"][k]["value"] for a in alts) <= 1e-9}


def _compact_row(x):
    """первая сохранённая строка итога слияния (compact) кандидата или None (только «лучший в ячейке» / feed)"""
    return next((k["row"] for k in x["known"] if k["kind"] == "compact"), None)


def _burns_100_50(x):
    """горит на 100 и 50 % по L0 (полнота >= ETA_OK); None - строки с полнотой в пуле нет"""
    r = _compact_row(x)
    if r is None or not r.get("eta"):
        return None
    return r["eta"][0] >= ETA_OK and r["eta"][LOAD_TAGS.index("50")] >= ETA_OK


def _select_series(s, quota, taken, probe, skip_cells=frozenset()):
    """отбор одной серии по ярусам 0-4 -> [dict(series, idx, tier, why, cand)].
    taken - {индекс: [серии]}: индекс, взятый другой серией, не берётся, кроме яруса 1 (лучший в ячейке, где β влияет:
    та же геометрия при другом законе - другой вход L1); skip_cells - ячейки «схема × пассивный элемент», которые серии
    не нужны на ярусе 1 (у серий чувствительности - ячейки, где β не влияет на лучший вариант)"""
    picks = []
    sb = f"β = {s['beta']:g}"

    def add(i, tier, why, allow_dup=False):
        if len(picks) >= quota or s["name"] in taken.get(i, []):
            return False
        if i in taken and not allow_dup:
            return False
        if skip_cells and tier == 1 and f'{s["cands"][i]["scheme"]}|{s["cands"][i]["passive"]}' in skip_cells:
            return False
        dup = ""
        if i in taken:
            dup = (f"; та же геометрия, что у серии {', '.join(taken[i])} (закон своей серии - другой вход L1: a_eff и S "
                   f"основного контура)")
        taken.setdefault(i, []).append(s["name"])
        picks.append(dict(series=s["name"], idx=i, tier=tier, why=f"{why}; серия {s['name']} ({sb}){dup}",
                          cand=s["cands"][i], dup_of=[x for x in taken[i] if x != s["name"]]))
        return True
    cells = s["cells"]
    if probe:                                                   # ярус 0: головка пробы
        reps = []
        for sch in SCHEMES_V2:
            cs = [(c["value"], k, c["idx"]) for k, c in cells.items() if k.split("|")[0] == sch]
            if cs:
                v, k, i = min(cs)
                if add(i, 0, f"проба: схема {sch} - ближайший к новой цели (ячейка {k}, значение {v:.4g})"):
                    reps.append(k)
        if not any("каналы" in k.split("|")[1] for k in reps):
            cs = [(c["value"], k, c["idx"]) for k, c in cells.items() if "каналы" in k.split("|")[1]]
            if cs:
                v, k, i = min(cs)
                add(i, 0, f"проба: деление «каналы» (ячейка - центральный аналог группы A) - ближайший к новой цели "
                          f"(ячейка {k}, значение {v:.4g})")
    for v, k, i in sorted((c["value"], k, c["idx"]) for k, c in cells.items()):      # ярус 1
        add(i, 1, f"ближайший к новой цели в ячейке {k} (значение {v:.4g})", allow_dup=True)
    st = [x for x in s["cands"].values() if x["stable_30_100"] and x["scheme"] != "RQL"]
    for x in sorted(st, key=lambda x: (not x["in_domain"], x["new_value"], x["idx"])):   # ярус 2
        add(x["idx"], 2, f"устойчиво 30-100 % без RQL ({'в области облика' if x['in_domain'] else 'вне области облика'}), "
                         f"значение новой цели {x['new_value']:.4g}")
    cr = [x for x in s["cands"].values() if x["value_cross"] is not None and "nearest_cross_ignition" in x["src"]]
    for x in sorted(cr, key=lambda x: (x["value_cross"], x["idx"])):                     # ярус 3
        r = _compact_row(x) or {}
        eta30 = (r.get("eta") or [None] * 4)[LOAD_TAGS.index("30")]
        own = "устойчиво 30-100 %" if x["stable_30_100"] else (
            "не держит 30-100 %" + (f" (полнота 30 % = {eta30:.3g})" if eta30 is not None else ""))
        add(x["idx"], 3, f"каналы: значение {x['value_cross']:.4g} только с поджиганием группы B газом группы A "
                         f"(верхняя оценка; {'устойчиво' if x['stable_cross'] else 'неустойчиво'} 30-100 % - тоже "
                         f"только с поджиганием, comb_cfd его отдельно не моделирует); без поджигания - "
                         f"{x['new_value']:.4g}, {own}")
    by = {}
    for x in sorted((x for x in s["cands"].values() if x["score"] is not None),
                    key=lambda x: (_burns_100_50(x) is not True, -x["score"], x["idx"])):  # ярус 4
        by.setdefault(x["niche"], []).append(x)
    order = sorted(by, key=lambda n: (-max(x["score"] for x in by[n]), n))
    rnd = 0
    while len(picks) < quota and any(by[n] for n in order):
        for n in order:
            while by[n] and len(picks) < quota:
                x = by[n].pop(0)
                b = _burns_100_50(x)
                if add(x["idx"], 4, f"ниша {n}, круг {rnd + 1} (рейтинг merge_l0_v2 {x['score']:.4g}"
                                    f"{', фронт Парето' if x['pareto'] else ''}; "
                                    f"{'горит' if b else ('не горит' if b is False else 'полнота не сохранена')} "
                                    f"на 100 и 50 % по L0)"):
                    break
        rnd += 1
    return picks


def select_v2(series, k, alt_share=0.1):
    """квоты серий и отбор по ярусам; головка пробы - первые позиции файла"""
    main = [s for s in series if s["name"] == "main"]
    if not main:
        raise SystemExit("нужна основная серия уровня 0 v2 (β = 1)")
    alts = sorted((s for s in series if s["name"] != "main"), key=lambda s: s["beta"])
    q_alt = int(round(k * alt_share)) if alts else 0
    quotas = dict(main=k - q_alt * len(alts), **{s["name"]: q_alt for s in alts})
    if quotas["main"] < 1:
        raise SystemExit(f"--alt-share {alt_share} оставляет основной серии {quotas['main']} вариантов")
    insens = beta_insensitive_cells(alts)
    taken, picks = {}, []
    for s in main + alts:
        picks += _select_series(s, quotas[s["name"]], taken, probe=s is main[0],
                                skip_cells=frozenset() if s is main[0] else frozenset(insens))
    probe_n = sum(1 for p in picks if p["tier"] == 0)
    return picks, quotas, probe_n


def _rating_v2(r, hard):
    """рейтинг строки v2 так же, как merge_l0_v2: веса и нормировки v1 × штраф жёстких v2 × множитель готовности"""
    import merge_l0 as M1
    import merge_l0_v2 as M2
    s, _ = M1.objectives(r)
    pen = math.exp(-M1.PENALTY_K * sum(min(r["targets"][t]["viol"], 3.0) for t in hard))
    W = M1.WEIGHTS
    return pen * M2.trl_mult(r["module"]["trl_min_v2"]) * sum(W[k] * s[k] for k in W) / sum(W.values())


def _rel(a, b, floor=0.0):
    if a is None or b is None:
        return None
    a, b = float(a), float(b)
    if abs(a - b) <= 1e-6:
        return 0.0
    return abs(a - b) / max(abs(a), abs(b), floor)


def check_vs_l0(cp, score, known, terms=None):
    """второй способ: пересчёт по индексу против чисел итога слияния AWS (строка итога, лучшие по тройкам, ячейка).
    NOx и CO - со знаменателем не меньше PPM_FLOOR; связывающий член новой цели - расхождение, если член итога AWS
    в пересчёте (terms - члены comb_v2.lowem_value) меньше наибольшего больше чем на CHECK_TOL, иначе - равенство
    членов (например, полнота 0 на 30 и 50 %: оба члена 100), записывается отдельно"""
    pairs, disc, ties = [], [], []
    fl = lambda f: PPM_FLOOR if f in EMIS else 0.0
    for kn in known:
        k, src = kn["row"], kn["src"]
        if kn["kind"] == "compact":
            for f in ("new_value", "dp_total", "T_wall_K", "PF", "mass_kg", "parts", "dyn_index"):
                pairs.append((f"{src}:{f}", cp[f], k.get(f), 0.0))
            for f in ("NOx", "CO", "eta", "margin_lbo"):
                for j, (a, b) in enumerate(zip(cp[f], k.get(f) or [])):
                    pairs.append((f"{src}:{f}[{j}]", a, b, fl(f)))
            for f in ("stable_30_100", "new_binding", "hard_fail", "in_domain"):
                if cp[f] == k.get(f):
                    continue
                if (f == "new_binding" and terms and k.get(f) in terms
                        and terms[k[f]] >= max(terms.values()) * (1 - CHECK_TOL)):
                    ties.append(f"{src}:{f} {cp[f]!r} ~ {k.get(f)!r} (члены равны: {terms[k[f]]:.6g})")
                else:
                    disc.append(f"{src}:{f} {cp[f]!r} != {k.get(f)!r}")
            if k.get("score") is not None:
                pairs.append((f"{src}:score", score, k["score"], 0.0))
        elif kn["kind"] == "feed":
            f100 = cp["feed"]
            for f in ("dp_comb", "NOx_100", "NOx_30", "CO_100", "CO_30", "T_metal_max_K", "PF", "m_comb"):
                pairs.append((f"feed:{f}", f100.get(f), k.get(f), fl(f)))
            if k.get("score") is not None:
                pairs.append(("feed:score", score, k["score"], 0.0))
        elif kn["kind"] == "cell":
            pairs.append(("cell_best:new_value", cp["new_value"], k["new_value"], 0.0))
    rels = [(f, _rel(a, b, flo)) for f, a, b, flo in pairs if _rel(a, b) is not None]
    on_floor = sum(1 for f, a, b, flo in pairs if a is not None and b is not None and flo
                   and max(abs(float(a)), abs(float(b))) < flo)
    raw = max((_rel(a, b) for f, a, b, flo in pairs if _rel(a, b) is not None), default=0.0)
    worst = max(rels, key=lambda x: x[1]) if rels else (None, 0.0)
    return dict(n_compared=len(rels), max_rel_diff=worst[1], worst_field=worst[0], max_rel_diff_no_floor=raw,
                pairs_below_floor=on_floor, discrete_mismatch=disc, binding_ties=ties,
                ok=bool(worst[1] <= CHECK_FAIL and not disc), within_tol=bool(worst[1] <= CHECK_TOL and not disc),
                against=sorted(set(kn["src"] for kn in known)))


def _a0_inlet(c, circ_main):
    """доля воздуха основного контура, встречающая топливо у входа канала (до затухания): comb_v2.strat_frac"""
    import comb_space as CS_
    if c.get("strat") != "струи":
        return 1.0
    return min(1.0, (max(circ_main["C"], 1e-6) / CS_.C_OPT) ** c["k_str"])


def entry_v2(r, ser, bc, K, loads=L1_LOADS):
    """вход уровня 1 по строке comb_v2.evaluate: совместим с comb_cfd/comb_l1/merge_l1 (поля v1) + контуры v2"""
    import comb_v2 as V
    c, d = r["concept"], r["derived"]
    cir = {k["kind"]: k for k in r["circuits"]}
    anchor = next((k for k in ("pilot", "cavity", "grpA") if k in cir), None)
    main_k = "grpB" if "grpB" in cir else "main"
    W100 = bc["loads"][0]["W_fuel"]
    out = []
    for ld in loads:
        li = V.li_of(ld)
        L, st = bc["loads"][li], r["load_states"][li]
        mc = st["circ"][main_k]
        x = st["circ"][anchor]["share"] if anchor else 0.0
        out.append(dict(load=L["load"], p3_Pa=L["p3_Pa"], T3_K=L["T3_K"], W_air=L["W_air"], W_fuel=L["W_fuel"],
                        rho3=L["rho3"], T4_K=L["T4_K"], phi_ov=L["phi_ov"], m_rel=L["W_fuel"] / W100,
                        x_pilot=x, anchor=anchor,
                        anchor_air_frac=(cir[anchor]["air"] / c["a_pz"]) if anchor in ("pilot", "grpA") else None,
                        a_eff=mc["a_eff"], a0_inlet=_a0_inlet(c, mc), S_unmix=mc["S"], phi_zone=mc["phi"],
                        p_sup_ratio=st["p_sup_ratio"], backflow_margin=st["backflow_margin"],
                        circ={k: dict(v) for k, v in st["circ"].items()},
                        hot_init=_hot(K, mc["phi_reached"], L["p3_Pa"], L["T3_K"])))
    keep = ("d_air_mm", "u_a", "A_air_m2", "n_jet", "d_jet_mm", "p_fuel_ratio", "u_fuel", "J", "holdeman_C", "S_mix",
            "S_tol", "S_unmix", "fuel_split100", "V_L", "a_cool", "a_aux_out", "a_dil", "D_L", "L_L", "H_L", "D_m",
            "D_h", "A_L", "A_wall", "A_ref", "D_case", "D_env", "L_mod", "dp_diff", "dp_duct", "dp_series_wall",
            "dpL_qref", "phi_pz_100", "dp_mix_fric", "tau_mix_ms", "dp_ej_fric", "p_sup_window_ratio", "S_unmix_fb",
            "fb_circuit_100")
    der = {k: d[k] for k in keep if k in d}
    der["zones"] = r["zones"]
    circuits = [{k: v for k, v in x.items() if k in ("kind", "air", "x100", "n_el", "k_je", "back", "porous", "n_jet",
                                                      "d_jet_mm", "S_tol")} for x in r["circuits"]]
    return dict(idx=r["idx"], version="v2", series=ser["name"], beta=ser["beta"], n=ser["n"], seed=ser["seed"],
                concept=c, derived=der, circuits=circuits, loads=out, n_can=CS.N_CAN[c["chamber"]],
                far_st=bc["far_st_CH4"], D2_m=bc["D2_m"], lhv={k: bc["LHV_J_kg"][k] for k in ("CH4", "CO", "H2")})


_W = {}


def _winit(beta):
    import comb_v2 as V
    V.BETA_LOWJ = beta
    _W["bc"] = V.boundary(write=False)
    _W["K"] = CR.kin()
    _W["hard"] = list(CR.TARGETS["funnel_interface"]["hard"]) + [V.NEW_TARGET]


def _wjob(args):
    i, ser, loads = args
    import comb_v2 as V
    import merge_l0_v2 as M2
    r = V.evaluate(i, ser["n"], ser["kv"], ser["seed"])
    if r["status"] != "ok":
        return i, None, None, None, dict(status=r["status"], reject=[b["code"] for b in r.get("reject", [])],
                                         error=r.get("error"))
    sc = _rating_v2(r, _W["hard"])
    cp = M2.compact(r, _W["hard"], V.NEW_TARGET)
    _, terms, _ = V.lowem_value(r)
    return i, entry_v2(r, ser, _W["bc"], _W["K"], loads), dict(cp, _terms=terms), sc, None


def _wnom(args):
    """вариант серии β != 1 при номинальном законе (β = 1): статус, устойчивость, значение новой цели"""
    i, ser = args
    import comb_v2 as V
    import merge_l0_v2 as M2
    r = V.evaluate(i, ser["n"], ser["kv"], ser["seed"])
    out = dict(beta=V.BETA_LOWJ, status=r["status"], reject=[b["code"] for b in r.get("reject", [])],
               error=r.get("error"))
    if r["status"] == "ok":
        cp = M2.compact(r, _W["hard"], V.NEW_TARGET)
        out.update(stable_30_100=bool(cp["stable_30_100"]), new_value=cp["new_value"], in_domain=bool(cp["in_domain"]),
                   eta=cp["eta"], NOx=cp["NOx"], CO=cp["CO"])
    else:
        out.update(stable_30_100=False, new_value=None, in_domain=False)
    return i, out


def load_flag(cp):
    """флаг нагрузок по L0 (закон своей серии): None - устойчиво 30-100 %; иначе - текст с полнотой по нагрузкам"""
    eta = dict(zip(LOAD_TAGS, cp["eta"]))
    if cp["stable_30_100"]:
        return None
    burn = "горит" if eta["100"] >= ETA_OK and eta["50"] >= ETA_OK else "не горит"
    return (f"не держит 30-100 % по L0: полнота 100/75/50/30 % = {eta['100']:.3g}/{eta['75']:.3g}/{eta['50']:.3g}/"
            f"{eta['30']:.3g} ({burn} на 100 и 50 %)")


def build_v2(series, picks, workers=1, loads=L1_LOADS):
    """пересчёт отобранных по индексу (β своей серии) -> входы, сверка с итогом AWS; серии β != 1 - ещё при β = 1"""
    from multiprocessing import Pool
    import comb_v2 as V
    by_ser = {}
    for p in picks:
        by_ser.setdefault(p["series"], []).append(p)
    res = {}
    for s in series:
        ps = by_ser.get(s["name"], [])
        if not ps:
            continue
        ser = dict(name=s["name"], beta=s["beta"], n=s["n"], seed=s["seed"], kv=s["kv"])
        tasks = [(p["idx"], ser, tuple(loads)) for p in ps]
        if workers <= 1:
            _winit(s["beta"])
            got = list(map(_wjob, tasks))
        else:
            with Pool(workers, initializer=_winit, initargs=(s["beta"],)) as pool:
                got = pool.map(_wjob, tasks, chunksize=1)
        V.BETA_LOWJ = V.BETA_LOWJ_NOMINAL
        for i, e, cp, sc, bad in got:
            res[(s["name"], i)] = (e, cp, sc, bad)
    nominal = {}
    for s in series:                                           # серии β != 1 при номинальном законе
        ps = by_ser.get(s["name"], [])
        if not ps or abs(s["beta"] - V.BETA_LOWJ_NOMINAL) < 1e-12:
            continue
        ser = dict(name=s["name"], beta=s["beta"], n=s["n"], seed=s["seed"], kv=s["kv"])
        tasks = [(p["idx"], ser) for p in ps]
        if workers <= 1:
            _winit(V.BETA_LOWJ_NOMINAL)
            got = list(map(_wnom, tasks))
        else:
            with Pool(workers, initializer=_winit, initargs=(V.BETA_LOWJ_NOMINAL,)) as pool:
                got = pool.map(_wnom, tasks, chunksize=1)
        V.BETA_LOWJ = V.BETA_LOWJ_NOMINAL
        for i, o in got:
            nominal[(s["name"], i)] = o
    ents, problems = [], []
    for pos, p in enumerate(picks):
        e, cp, sc, bad = res[(p["series"], p["idx"])]
        if e is None:
            problems.append(f"{p['series']}:{p['idx']}: пересчёт дал статус {bad} - не совпадает с итогом AWS (ok)")
            continue
        terms = cp.pop("_terms", None)
        chk = check_vs_l0(cp, sc, p["cand"]["known"], terms)
        if not chk["ok"]:
            problems.append(f"{p['series']}:{p['idx']}: сверка с итогом AWS не прошла: {chk}")
        why = p["why"]
        nom = nominal.get((p["series"], p["idx"]))
        if nom is not None:
            if nom["status"] != "ok":
                why += f"; при номинальном законе (β = 1) - {nom['status']} ({', '.join(nom['reject']) or nom['error']})"
            elif cp["stable_30_100"] and not nom["stable_30_100"]:
                why += (f"; устойчиво 30-100 % только при законе своей серии, при β = 1 - нет (значение новой цели "
                        f"{nom['new_value']:.4g})")
        flag = load_flag(cp)
        if flag and p["tier"] != 3:                              # у яруса 3 полнота 30 % - уже в причине
            why += f"; {flag}"
        e.update(why=why, tier=p["tier"], l0_score=sc, l0=dict(cp, score=sc), l0_check=chk, l0_load_flag=flag,
                 l0_burns_100_50=bool(cp["eta"][0] >= ETA_OK and cp["eta"][LOAD_TAGS.index("50")] >= ETA_OK),
                 l0_nominal=nom, same_geometry_as=p.get("dup_of") or None)
        ents.append(e)
    dup = {}
    for e in ents:                                             # та же геометрия в двух сериях - вход L1 обязан отличаться
        dup.setdefault(e["idx"], []).append(e)
    for i, es in dup.items():
        if len(es) > 1:
            key = lambda e: [(L["a_eff"], L["S_unmix"], L["x_pilot"], L["phi_zone"]) for L in e["loads"]]
            if len({json.dumps(key(e)) for e in es}) < len(es):
                problems.append(f"idx {i}: в сериях {[e['series'] for e in es]} одинаковый вход L1 - повтор не нужен")
    return ents, problems


def niches_space(n, kv, seed):
    """ниши «схема × камера × форсунка × пассивное сочетание» всего пространства v2 (comb_v2.concept по всем n индексам
    основной серии; без оценки - только оси)"""
    import comb_v2 as V
    from collections import Counter
    return Counter(niche(V.concept(i, n, kv, seed)) for i in range(n))


def selection_counts(ents, targets):
    """счётчики отобранных по L0: устойчивость по своему и номинальному закону, полнота по нагрузкам, критерий L2"""
    from collections import Counter
    t = {x["id"]: x for x in targets["targets"]}
    lim_nox, lim_co = t["nox_gas"]["target"]["max"], t["co_gas"]["target"]["max"]
    i50 = LOAD_TAGS.index("50")
    own = lambda e: bool(e["l0"]["stable_30_100"])
    nominal = lambda e: own(e) if e["l0_nominal"] is None else bool(e["l0_nominal"]["stable_30_100"])
    non_rql = lambda e: e["concept"]["scheme"] != "RQL"
    l2 = lambda e: all(e["l0"]["eta"][j] >= ETA_OK and e["l0"]["NOx"][j] <= lim_nox and e["l0"]["CO"][j] <= lim_co
                       for j in (0, i50))
    by_tier = lambda f: {TIER_NAMES[k]: v for k, v in sorted(Counter(e["tier"] for e in ents if f(e)).items())}
    return dict(
        stable_30_100_own_law=sum(map(own, ents)), stable_30_100_own_law_nonRQL=sum(own(e) and non_rql(e) for e in ents),
        stable_30_100_nominal=sum(map(nominal, ents)),
        stable_30_100_nominal_nonRQL=sum(nominal(e) and non_rql(e) for e in ents),
        stable_only_own_law={sr: sum(1 for e in ents if e["series"] == sr and own(e) and not nominal(e))
                             for sr in sorted(set(e["series"] for e in ents)) if sr != "main"},
        infeasible_at_nominal=[f'{e["series"]}:{e["idx"]} ({", ".join(e["l0_nominal"]["reject"])})' for e in ents
                               if e["l0_nominal"] is not None and e["l0_nominal"]["status"] != "ok"],
        stable_rule=("own_law - при β своей серии (как в итоге слияния серии); nominal - при β = 1 (у основной серии - "
                     "то же, у серий β != 1 - пересчёт l0_nominal)"),
        not_stable_30_100=sum(not own(e) for e in ents), not_stable_by_tier=by_tier(lambda e: not own(e)),
        eta_below_0_99={tag: sum(1 for e in ents if e["l0"]["eta"][j] < ETA_OK) for j, tag in enumerate(LOAD_TAGS)},
        eta50_below_0_99_by_tier=by_tier(lambda e: e["l0"]["eta"][i50] < ETA_OK),
        eta50_below_0_5=sum(1 for e in ents if e["l0"]["eta"][i50] < 0.5),
        burns_100_50=sum(1 for e in ents if e["l0_burns_100_50"]),
        l2_criteria_by_l0=sum(map(l2, ents)),
        l2_criteria_rule=(f"по L0 (закон своей серии): полнота >= {ETA_OK} и NOx <= {lim_nox:g}, CO <= {lim_co:g} ppm на "
                          f"100 и 50 % - критерий L1 -> L2 (README, «Критерии прохода на L2») без сходимости и сверки"),
        same_geometry_two_series=sum(1 for e in ents if e.get("same_geometry_as")),
        in_domain=sum(e["l0"]["in_domain"] for e in ents))


def main_v2(a):
    import comb_v2 as V
    import comb_l0_v2 as L0
    series = load_series_v2(a.paths, top_pool=a.top_pool)
    picks, quotas, probe_n = select_v2(series, a.k, a.alt_share)
    loads = tuple(float(x) / 100 for x in a.loads.split(","))
    ents, problems = build_v2(series, picks, a.workers, loads)
    if list(V.LOADS) != [float(x) / 100 for x in LOAD_TAGS]:
        raise SystemExit(f"comb_v2.LOADS {V.LOADS} != LOAD_TAGS {LOAD_TAGS}")
    main_s = next(s for s in series if s["name"] == "main")
    sp = niches_space(main_s["n"], main_s["kv"], main_s["seed"])
    got_n = set(niche(e["concept"]) for e in ents)
    unc = sorted(set(sp) - got_n)
    basis = series_share_basis(series, a.alt_share)
    for sr, b in basis["series"].items():                      # лучшие в ячейках, которыми обоснована квота, при β = 1
        s_ = next(x for x in series if x["name"] == sr)
        b["cells_better_nominal"] = {}
        for k in b["cells_better_list"]:
            i = s_["cells"][k]["idx"]
            e = next((e for e in ents if e["series"] == sr and e["idx"] == i), None)
            nom = (e or {}).get("l0_nominal")
            b["cells_better_nominal"][k] = dict(
                idx=i, value_own_law=s_["cells"][k]["value"], in_l1=e is not None,
                stable_own_law=bool(e["l0"]["stable_30_100"]) if e else None,
                status_nominal=nom["status"] if nom else None, value_nominal=nom["new_value"] if nom else None,
                stable_nominal=nom["stable_30_100"] if nom else None)
        b["cells_better_stable_only_own_law"] = sum(1 for v in b["cells_better_nominal"].values()
                                                    if v["stable_own_law"] and v["stable_nominal"] is False)
    blob = json.dumps(ents, ensure_ascii=False, sort_keys=True).encode()
    bc = V.boundary(write=False)
    from collections import Counter
    chk = [e["l0_check"] for e in ents]
    worst = max(chk, key=lambda x: x["max_rel_diff"]) if chk else {}
    res = dict(
        schema=SCHEMA_V2, title=f"Входы уровня 1 воронки камеры {a.kv}: {len(ents)} вариантов уровня 0 v2",
        method=("отбор по ярусам (README, «Уровень 1 для v2»): 0 - головка пробы (по варианту каждой схемы и деление "
                "«каналы»), 1 - ближайший к новой цели в каждой ячейке «схема × пассивный элемент», 2 - устойчиво 30-100 % "
                "без RQL, 3 - каналы с поджиганием группы B, 4 - по кругу ниш по рейтингу merge_l0_v2; квоты серий - "
                "series_share_basis; каждый вариант пересчитан по индексу comb_v2.evaluate при β своей серии и сверен с "
                "итогом слияния AWS (l0_check); нагрузки - точки границ v2; доля топлива опорного контура и смешение "
                "основного контура - из решения коллектора и согласованного смешения v2; горячее поле - равновесие HP "
                "Cantera GRI-Mech 3.0 при phi основного контура (T не ниже 1600 K, только начальное поле)"),
        software=f"python {sys.version.split()[0]}, cantera {CR.ct.__version__}, numpy {CR.np.__version__}",
        date=DATE_V2, status="входы расчёта (не результат); числа уровня 0 - облик, оценка для отбора",
        kv=a.kv, version="v2",
        l0=[dict(series=s["name"], beta=s["beta"], n=s["n"], seed=s["seed"], source=os.path.relpath(s["source"], HERE)
                 if s["kind"] == "merged" else s["source"], source_kind=s["kind"], source_sha256_16=s["sha16"],
                 fingerprint=s["ref"]["fingerprint"], code_hash=s["ref"]["code_hash"], data_hash=s["ref"]["data_hash"],
                 bc_key=s["ref"]["bc_key"], feasible=s["counts"]["feasible"], stable_30_100=s["counts"]["stable_30_100"],
                 lowem_30_100_1valve=s["counts"]["lowem_30_100_1valve"], pool=len(s["cands"]), cells=len(s["cells"]))
            for s in series],
        code_hash_l0_now=V.code_hash(), data_hash_now=L0.data_hash(), bc_key=bc["key"],
        prepare_code_hash=prepare_code_hash(), loads_pct=[int(round(100 * x)) for x in loads],
        k=len(ents), k_requested=a.k, quotas=quotas, alt_share=a.alt_share,
        series_share_basis=basis,
        probe_head=dict(n=probe_n, idx=[e["idx"] for e in ents[:probe_n]],
                        schemes=[e["concept"]["scheme"] for e in ents[:probe_n]],
                        passive=[e["concept"]["passive"] for e in ents[:probe_n]],
                        note="первые n позиций файла: comb_l1.py --n <n> --shard 0 --shards 1 считает ровно их (проба "
                             "до сходимости на v2512, README «Что сделать до пакета L1», п. 2)"),
        selection=dict(by_tier={TIER_NAMES[t]: v for t, v in sorted(Counter(e["tier"] for e in ents).items())},
                       by_series=dict(Counter(e["series"] for e in ents)),
                       by_series_tier={sr: {TIER_NAMES[t]: v for t, v in sorted(Counter(
                           e["tier"] for e in ents if e["series"] == sr).items())} for sr in quotas},
                       by_scheme=dict(Counter(e["concept"]["scheme"] for e in ents)),
                       by_cell=dict(Counter(f'{e["concept"]["scheme"]}|{e["concept"]["passive"]}' for e in ents)),
                       unique_idx=len(set(e["idx"] for e in ents)),
                       **selection_counts(ents, CR.TARGETS)),
        niches_space=dict(n=main_s["n"], total=len(sp), covered=len(got_n & set(sp)), uncovered=len(unc),
                          uncovered_by_scheme=dict(Counter(k.split("|")[0] for k in unc)),
                          uncovered_list=unc,
                          note=("ниши всего пространства основной серии (comb_v2.concept по всем индексам); есть ли в "
                                "непокрытых допустимые варианты, по итогам слияния не проверить: пул отбора - сохранённые "
                                "строки, допустимые по нишам итог не хранит (нужны части уровня 0 в S3)")),
        l0_check=dict(rule=f"пересчёт по индексу против итога слияния AWS: относительная разница не больше {CHECK_TOL:g} - "
                           f"в допуске, больше {CHECK_FAIL:g} или расхождение статуса, связывающего члена, нарушенных "
                           f"целей - сверка не прошла; NOx и CO - со знаменателем не меньше {PPM_FLOOR:g} ppm (ниже - "
                           f"по абсолютной разнице: на нагрузках, где зона не горит, реактор даёт сотые и тысячные ppm, и "
                           f"процессоры расходятся в разы); связывающий член - равенство членов не считается расхождением",
                      floor_ppm=PPM_FLOOR, entries=len(chk), compared_values=sum(x["n_compared"] for x in chk),
                      within_tol=sum(x["within_tol"] for x in chk), ok=sum(x["ok"] for x in chk),
                      max_rel_diff=worst.get("max_rel_diff"), worst_field=worst.get("worst_field"),
                      max_rel_diff_no_floor=max((x["max_rel_diff_no_floor"] for x in chk), default=None),
                      entries_differ_without_floor=sum(1 for x in chk if x["max_rel_diff_no_floor"] > CHECK_FAIL),
                      pairs_below_floor=sum(x["pairs_below_floor"] for x in chk),
                      binding_ties=[f'{e["series"]}:{e["idx"]}: {t}' for e in ents for t in e["l0_check"]["binding_ties"]],
                      problems=problems),
        fingerprint=hashlib.sha256(blob).hexdigest()[:16],
        niches=sorted(set(niche(e["concept"]) for e in ents)), entries=ents)
    json.dump(res, open(a.out, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(f"записано {a.out}: {len(ents)} вариантов ({dict(Counter(e['series'] for e in ents))}), ниш {len(res['niches'])}, "
          f"головка пробы {probe_n}, сверка: {res['l0_check']['ok']}/{len(chk)} (наибольшая разница "
          f"{res['l0_check']['max_rel_diff']}), отпечаток {res['fingerprint']}")
    return 2 if problems else 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("paths", nargs="+", help="части уровня 0 (папки/файлы) или слитые файлы merge_l0 / merge_l0_v2")
    ap.add_argument("--k", type=int, default=500)
    ap.add_argument("--kv", default="KV-3")
    ap.add_argument("--out", required=True)
    ap.add_argument("--alt-share", type=float, default=0.1, help="v2: доля K на каждую серию чувствительности (β ≠ 1)")
    ap.add_argument("--loads", default="100,50,30", help="v2: нагрузки ячеек L1, %% (точки границ v2)")
    ap.add_argument("--workers", type=int, default=1, help="v2: процессов пересчёта по индексу")
    ap.add_argument("--top-pool", type=int, default=2000, help="v2 из частей: строк рейтинга в пуле отбора")
    a = ap.parse_args(argv)
    if is_v2(a.paths):
        return main_v2(a)
    full, compact, meta = _rows_from(a.paths)
    if meta.get("code_hash") and meta["code_hash"] != CS.code_hash():
        print(f"[внимание] код уровня 0 частей {meta['code_hash']} != текущий {CS.code_hash()}: варианты по индексу "
              f"пересчитываются текущим кодом", file=sys.stderr)
    sel = select(full, compact, a.k)
    bc = CR.boundary()
    K = CR.kin()
    ents = [entry(i, meta["n"], meta["seed"], a.kv, bc, K, why, sc, l0) for i, why, sc, l0 in sel]
    blob = json.dumps(ents, ensure_ascii=False, sort_keys=True).encode()
    res = dict(schema=SCHEMA, title=f"Входы уровня 1 воронки камеры {a.kv}: {len(ents)} вариантов уровня 0",
               method=("отбор - фронт Парето, затем по кругу ниш (схема × камера × форсунка × деление) по рейтингу "
                       "merge_l0; оси - comb_space.concept, геометрия - comb_space.derive, нагрузки - comb_bc_results.json, "
                       "пилот и самостратификация - comb_crn.pilot_share / strat_air_frac, горячее поле - равновесие HP "
                       "Cantera GRI-Mech 3.0 (T не ниже 1600 K, только начальное поле)"),
               software=f"python {sys.version.split()[0]}, cantera {CR.ct.__version__}", date=CS.DATE,
               status="входы расчёта (не результат)", kv=a.kv, l0=meta, code_hash_now=CS.code_hash(), bc_key=bc["key"],
               k=len(ents), fingerprint=hashlib.sha256(blob).hexdigest()[:16],
               niches=sorted(set(niche(e["concept"]) for e in ents)), entries=ents)
    json.dump(res, open(a.out, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(f"записано {a.out}: {len(ents)} вариантов, ниш {len(res['niches'])}, отпечаток {res['fingerprint']}")


if __name__ == "__main__":
    sys.exit(main())
