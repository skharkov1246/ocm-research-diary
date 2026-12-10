#!/usr/bin/env python3
"""Лейн КПД KV-3 с рекуператором (06.12.2026): какой КПД на клеммах и какую массу даёт KV-3 с рекуператором, оставаясь литым
(K418/K438, класс K - не больше одной охлаждаемой ступени, без монокристалла), при TRL не ниже 5, и встаёт ли он в пакет Taurus 60 GS
(KV-3 - двигатель-заменитель).

  scan    - строки сводок AWS v2.3 KV-3 (process_aws_v23_*_KV-3.json: все сохранённые списки и фронты) с рекуператором: фильтр лейна
            с причинами отсева, фронт «КПД - масса», признаки строк фронта, TRL по таблицам модели (по подписи строки - геном в сводке
            не хранится)
  dropin  - лучшие концепции архива профиля recup_k1 (папка частей мини-прогона или слитый архив AWS): повторная оценка с деталями,
            стык пакета Taurus 60 GS (расход и температура выхлопа, потери тракта по навыку gtu-dropin разд. 5, масса и габарит
            двигателя, рекуператор, пуск, Plug&Play) и вклад признаков (рекуператор, ε, ПО, ПП, подогрев топлива, камера, подшипники)
  all     - scan + dropin -> recup_k1_results.json

  python3 recup_lane.py scan
  python3 recup_lane.py all --archive <папка частей | архив.json.gz> --mini-summary <сводка мини-прогона> --out recup_k1_results.json
Все числа - оценка уровня облика (модели трека: цепочка блоков, модель массы, правила воронки); строки мини-прогона - «предварительно».
"""
import argparse
import copy
import glob
import gzip
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import process_space as PS  # noqa: E402

PROFILE = "recup_k1"
OBJECTIVE, MIN_TRL = "eff", 5
KV = "KV-3"
OUT = os.path.join(HERE, "recup_k1_results.json")
CAST_FAMILIES = ("литьё КНР", "традиционная", "ковка + литьё КНР", "ТК-практика")     # без печати и гибрида
CAST_TMAT = ("K418", "K438")
CLASSES = ("U", "N", "K")                 # класс K2 (две охлаждаемые ступени), P (печатное охлаждение), C (керамика) - нет
SECTIONS = ("top_no_creep", "top_constrained", "top_trl", "pareto_global", "pareto_parts", "heat_recovery")
T0_K = 273.15


# =========================================================================== разбор строк сводок v2.3
def summary_rows(paths):
    """все сохранённые строки сводок: best, top, списки SECTIONS, лучшие по дескрипторам, фронты ниш, detail_top. Ключ - (файл, uid);
    TRL строки без поля trl (лучшие по дескрипторам) - из другой строки того же uid в том же файле"""
    rows = {}
    for p in paths:
        d = json.load(open(p, encoding="utf-8"))
        fn = os.path.basename(p)

        def add(r, src):
            if not isinstance(r, dict) or not r.get("label"):
                return
            e = rows.setdefault((fn, r.get("uid") or r["label"]), dict(r, _file=fn, _src=[]))
            e["_src"].append(src)
            for k, v in r.items():
                if e.get(k) is None and v is not None:
                    e[k] = v
        add(d.get("best"), "best")
        for r in d.get("top") or []:
            add(r, "top")
        for sec in SECTIONS:
            for r in (d.get(sec) or {}).get("rows") or []:
                add(r, sec)
        for dn, dd in (d.get("best_by_descriptor") or {}).items():
            for r in dd.values():
                add(r, "по дескриптору: " + dn)
        for fr in d.get("fronts_top_niches") or []:
            for r in fr.get("points") or []:
                add(dict(r, niche=fr["niche"]), "фронт ниши")
        for r in d.get("detail_top") or []:
            add(dict(r, eff=r.get("eff_el"), mass=r.get("mass_t")), "detail_top")
    return list(rows.values())


_LABEL_FAM = ("ковка + литьё КНР", "литьё КНР", "традиционная", "гибрид", "печать", "ТК-практика")


def parse_label(lab):
    """подпись строки (process_space.summary) -> признаки концепции"""
    p = [s.strip() for s in lab.split(",")]
    m = re.match(r"(осевая|радиальная)×(\S+) (\S+) (\S+)", p[1]) if len(p) > 1 else None
    rec = re.search(r"(?:^|, )Р (0\.\d+) ([^,\s]+)", lab)
    rh = re.search(r", ПП x(0\.\d+) (\d+)", lab)
    fuel = next((s.split(" S/C")[0].split(" R ")[0] for s in p if s.startswith(("подогрев", "паровой риформинг", "сухой риформинг"))),
                "нет")
    return dict(turb=(m.group(1) if m else None), nt=(m.group(2) if m else None), cls=(m.group(3) if m else None),
                tmat=(m.group(4) if m else None), sc_st1="1-я ступень SC" in lab,
                family=next((s for s in p if s in _LABEL_FAM), None), comp=p[0].split(" ")[0], scheme=p[3].split(" ")[0] if len(p) > 3 else None,
                drive=p[4] if len(p) > 4 else None, recup=float(rec.group(1)) if rec else 0.0, recup_make=rec.group(2) if rec else None,
                ic="ПО" in p, rh=bool(rh), ibc="IBC" in p, fuel=fuel,
                bear="лепестковые" if "лепестковые" in p else ("магнит" if "магнит" in p else "масло"),
                support="консоль" in p, fuelman="литой коллектор" in p, npt1="СТ×1" in p,
                rjoint=next((s.split(": ", 1)[1] for s in p if s.startswith("ротор: ")), None))


def trl_items_label(f):
    """пункты TRL по признакам подписи - таблицы самой модели (те же, что blocks.evaluator собирает для концепции): камера
    (blocks.combustor.trl), рекуператор, ПО, ПП, IBC (organic/cycles TRL), подготовка топлива (blocks.fuel.trl), подшипники
    (make_model.TRL, blocks.evaluator.TRL_V2G), рычаги упрощения (TRL_V2G), стык ротора (blocks.rotor.TRL_V22), печать и SC
    (make_model.TRL). Неполно: пункты способа изготовления, не видные в подписи, сюда не входят - нижняя граница набора"""
    from blocks import _track as T, combustor as BC, fuel as BF, evaluator as BE, rotor as BR
    CY, MK = T.CY(), T.MK()
    out = []
    if f["scheme"]:
        t, _ = BC.trl(dict(combustor=dict(scheme=f["scheme"])))
        if t is not None:
            out.append((f"камера {f['scheme']}", t))
    if f["recup"]:
        out.append(("рекуператор: фольга" if f["recup_make"] == "фольга" else "рекуператор: печать",
                    CY.TRL["rec"] if f["recup_make"] == "фольга" else MK.TRL["печать_рекуператор"]["trl"]))
    for key, name, on in (("ic", "промохлаждение", f["ic"]), ("rh", "повторный подогрев", f["rh"]), ("ibc", "IBC", f["ibc"])):
        if on:
            out.append((name, CY.TRL[key]))
    if f["fuel"] != "нет":
        out.append((f"топливо: {f['fuel']}", BF.trl(f["fuel"])[0]))
    if f["bear"] == "магнит":
        out.append(("подшипники: магнитные", MK.TRL["магнитные_подшипники"]["trl"]))
    elif f["bear"] == "лепестковые":
        out.append(("подшипники: лепестковые", BE.TRL_V2G["лепестковые"][0]))
    if f["support"] and f["nt"] in ("1", "2", "3"):
        out.append(("консольная турбина ГГ", BE.TRL_V2G["консоль_1" if (f["turb"] == "радиальная" or f["nt"] == "1") else "консоль_2"][0]))
    if f["fuelman"]:
        out.append(("литой коллектор топлива", BE.TRL_V2G["коллектор"][0]))
    if f["npt1"]:
        out.append(("силовая турбина: 1 ступень", BE.TRL_V2G["СТ_1"][0]))
    rj = {"блиск": BR.RJ_BLISK, "Hirth + болты": BR.RJ_HIRTH, "сварка трением": BR.RJ_WELD}.get(f["rjoint"] or "")
    if rj:
        out.append((f"ротор: {f['rjoint']}", BR.TRL_V22[rj][0]))
    if f["family"] == "печать":
        out.append(("печатное колесо турбины", MK.TRL["печать_колесо_турбины"]["trl"]))
    if f["cls"] == "P":
        out.append(("печатное охлаждение", MK.TRL["печатное_охлаждение"]["trl"]))
    if f["tmat"] == "SC" or f["sc_st1"]:
        out.append(("лопатки SC", MK.TRL["лопатки_SC"]["trl"]))
    return out


def lane_reasons(r):
    """причины, по которым строка с рекуператором не входит в лейн (пусто - входит)"""
    out = []
    if r["family"] not in CAST_FAMILIES:
        out.append(f"изготовление: {r['family']} (не литьё)")
    if r["tmat"] not in CAST_TMAT:
        out.append(f"колесо турбины {r['tmat']} (не K418/K438)")
    if r["cls"] not in CLASSES:
        out.append(f"класс {r['cls']}" + (" (две охлаждаемые ступени)" if r["cls"] == "K2" else ""))
    if r["sc_st1"]:
        out.append("1-я ступень SC")
    if r.get("trl") is None:
        out.append("TRL нет в сводке")
    elif r["trl"] < MIN_TRL:
        out.append(f"TRL {r['trl']} < {MIN_TRL}")
    return out


def pareto_eff_mass(rows):
    """недоминируемые по (КПД max, масса min)"""
    pts = sorted([r for r in rows if r.get("eff") is not None and r.get("mass") is not None], key=lambda r: (r["mass"], -r["eff"]))
    out, best = [], -1.0
    for r in pts:
        if r["eff"] > best + 1e-9:
            out.append(r)
            best = r["eff"]
    return out


def _share(rows, fn):
    return round(sum(1 for r in rows if fn(r)) / max(len(rows), 1), 3)


def features(rows):
    """доли признаков в наборе строк"""
    sch = {}
    for r in rows:
        sch[r["scheme"]] = sch.get(r["scheme"], 0) + 1
    return dict(n=len(rows), recup_eps_mean=round(sum(r["recup"] for r in rows) / max(len(rows), 1), 3),
                ic=_share(rows, lambda r: r["ic"]), rh=_share(rows, lambda r: r["rh"]), ibc=_share(rows, lambda r: r["ibc"]),
                fuel_heat=_share(rows, lambda r: r["fuel"] == "подогрев"), reform=_share(rows, lambda r: "риформинг" in r["fuel"]),
                bear_foil=_share(rows, lambda r: r["bear"] == "лепестковые"), bear_magnet=_share(rows, lambda r: r["bear"] == "магнит"),
                pgc=_share(rows, lambda r: r["scheme"] in ("RDC", "ВР")), schemes=dict(sorted(sch.items(), key=lambda kv: -kv[1])),
                cast=_share(rows, lambda r: r["family"] in CAST_FAMILIES), k418=_share(rows, lambda r: r["tmat"] in CAST_TMAT))


def scan(paths=None):
    paths = paths or sorted(glob.glob(os.path.join(HERE, f"process_aws_v23_*_{KV}.json")))
    rows = summary_rows(paths)
    for r in rows:
        r.update(parse_label(r["label"]))
    rec = [r for r in rows if r["recup"]]
    reasons, first = {}, {}
    passed, near = [], []
    for r in rec:
        rs = lane_reasons(r)
        r["_why"] = rs
        items = trl_items_label(r)
        r["_trl_items"] = items
        r["_trl_label"] = min((t for _, t in items), default=None)
        for x in rs:
            k = x.split(" (")[0] if not x.startswith("TRL ") else ("TRL < 5" if "<" in x else x)
            reasons[k] = reasons.get(k, 0) + 1
        if rs:
            k = rs[0].split(" (")[0]
            first[k] = first.get(k, 0) + 1
            if len(rs) == 1:
                near.append(r)
        else:
            passed.append(r)
    front = pareto_eff_mass(rec)
    trl_known = [r for r in rec if r.get("trl") is not None]

    def row(r, why=True):
        o = dict(file=r["_file"], uid=r.get("uid"), eff=r["eff"], mass=r["mass"], trl=r.get("trl"), trl_by_label=r["_trl_label"],
                 trl_limiting=[n for n, t in r["_trl_items"] if r.get("trl") is not None and t == r["trl"]], label=r["label"])
        if why:
            o["not_in_lane"] = r["_why"]
        return o
    foil = [r for r in rec if r["bear"] == "лепестковые"]
    return dict(
        files=[os.path.relpath(p, HERE) for p in paths], rows_total=len(rows), rows_recup=len(rec),
        rows_recup_by_file={fn: sum(1 for r in rec if r["_file"] == fn) for fn in sorted({r["_file"] for r in rows})},
        rule=("строки с рекуператором (топология «Р…»), входящие в лейн: изготовление литьё (литьё КНР, традиционная, ковка + литьё КНР, "
              "ТК-практика), колесо турбины K418/K438, класс U/N/K (одна охлаждаемая ступень), без SC, TRL >= 5; сводки хранят не архив, "
              "а списки лучших по КПД/т, фронты 12 лучших ниш и лучших по дескрипторам - отсутствие строки не значит, что такой концепции "
              "нет (нижняя оценка)"),
        lane_rows=[row(r, False) for r in sorted(passed, key=lambda r: -r["eff"])],
        not_in_lane_reasons=dict(sorted(reasons.items(), key=lambda kv: -kv[1])),
        not_in_lane_first_reason=dict(sorted(first.items(), key=lambda kv: -kv[1])),
        nearest_one_reason=[row(r) for r in sorted(near, key=lambda r: -r["eff"])][:10],
        front_eff_mass=[row(r) for r in front],
        features_front=features(front), features_all_recup=features(rec),
        trl_check=dict(rows_with_trl=len(trl_known),
                       label_min_equals_trl=sum(1 for r in trl_known if r["_trl_label"] == r["trl"]),
                       label_min_above_trl=sum(1 for r in trl_known if r["_trl_label"] is not None and r["_trl_label"] > r["trl"]),
                       rule="TRL по подписи - наименьший из пунктов таблиц модели, видных в подписи; выше записанного - ограничивает пункт, "
                            "которого в подписи нет (способ изготовления деталей)"),
        foil_rows=dict(n=len(foil), trl=sorted({r.get("trl") for r in foil if r.get("trl") is not None}),
                       eff_max=max((r["eff"] for r in foil), default=None)),
    )


# =========================================================================== архив профиля recup_k1 и стык пакета
def _state():
    import make_jobs_process as MJ
    return MJ._ps_state(PROFILE, OBJECTIVE, MIN_TRL)


def archive_points(src):
    """допустимые точки архива (лучшие и фронты ниш): папка частей process_elites (process_KV-3_part*.json.gz) или слитый архив"""
    paths = sorted(glob.glob(os.path.join(src, "**", f"process_{KV}_part*.json.gz"), recursive=True)) if os.path.isdir(src) else [src]
    cells = []
    for p in paths:
        op = gzip.open if p.endswith(".gz") else open
        with op(p, "rt", encoding="utf-8") as f:
            d = json.load(f)
        cells += d.get("archive") or []            # часть и слитый архив - одно поле archive (список ниш)
    pts = {}
    for e in cells:
        for q in [e.get("best")] + list(e.get("front") or []):
            if q and q.get("feas") and q.get("g"):
                pts.setdefault(q["uid"], q)
    return list(pts.values())


def select(points, top=6):
    """фронт «КПД - масса» архива + лучшие по КПД (top), без повторов; по убыванию КПД"""
    front = pareto_eff_mass([dict(p, eff=p["eff"], mass=p["mass"]) for p in points])
    best = sorted(points, key=lambda p: (-p["eff"], p["uid"]))[:top]
    seen, out = set(), []
    for p in sorted(front + best, key=lambda p: (-p["eff"], p["uid"])):
        if p["uid"] not in seen:
            seen.add(p["uid"])
            out.append(p)
    return out, {p["uid"] for p in front}


def _t60gs():
    fl = os.path.join(os.path.dirname(HERE), "fleet", "gtu_fleet_taurus60.json")
    return next(r for r in json.load(open(fl, encoding="utf-8"))["records"] if r["variant"] == "GS")


def pkg_fit(env, L_engine, V_hx_m3, pkg):
    """габарит против пакета (оценка): правило выполнимости envelope проверяет только D_env (корпус + 0,5 м обвязки), вынесенный
    рекуператор funnel_l0.envelope кладёт сбоку рядами модулей - ширину W с ним с пакетом не сверяет никто; здесь - сверка W и H с
    паспортом пакета и вариант «рекуператор слоем над двигателем»: слой = объём с коллекторами / (длина двигателя × ширина пакета)"""
    W, H = pkg["pkg_W_m"], pkg["pkg_H_m"]
    eW, eH = float(env["W"]), float(env["H"])
    out = dict(pkg_LWH_m=[pkg["pkg_L_m"], W, H], side_W_m=round(eW, 3), side_fits=eW <= W, H_m=round(eH, 3), H_fits=eH <= H)
    if V_hx_m3 and L_engine:
        lay = float(V_hx_m3) / (float(L_engine) * W)
        out.update(top_layer_m=round(lay, 3), top_H_m=round(eH + lay, 3), top_fits=eH + lay <= H)
    return out


def dropin_fields(rec, pkg=None):
    """стык пакета Taurus 60 GS по записи оценки с деталями: расход и температура выхлопа против мягкого допуска (+20 %, +100 °C,
    решение владельца 14.11.2026), потери тракта входа и выхлопа (навык gtu-dropin разд. 5: вход ×(G1/G0)², выхлоп ×(W1/W0)²·T1/T0),
    объём выхлопа, тепло выхлопа над 120 °C (cp постоянна - оценка), двигатель против исходного (масса Taurus 60 MD 3290 кг - у GS не
    опубликована), габарит против пакета (pkg_fit), рекуператор (сердцевина cycles.size_hx; с коллекторами и корпусом ×2 - правило
    cycles.parts), энергия раскрутки ГГ против исходного ротора (порог START_E_ADAPT 1,5 - ветка свободной СТ; у одновального - справка),
    состояния Plug&Play"""
    pkg = pkg or _t60gs()
    bl = rec["blocks"]
    pk, it = bl["package"], bl["interface"]
    g_r, w_r = it["G_air"] / pk["G0"], it["W_exh"] / pk["W_exh0"]
    t1, t0 = it["EGT_C"], pk["EGT0"]
    sz = bl.get("sizing") or {}
    hx = (sz.get("hx") or {}).get("рекуператор") or {}
    env = (sz.get("engine") or {}).get("envelope") or {}
    m = rec.get("mass") or {}
    return dict(
        package=f"{pk['model']} ({pk['variant']}): {pk['P_kW']} кВт, воздух {pk['G0']} кг/с, выхлоп {pk['W_exh0']} кг/с при {t0} °C, "
                f"вал {pk['n_pkg']} об/мин",
        G_air=it["G_air"], dG_pct=it["dG_pct"], W_exh=it["W_exh"], dWexh_pct=it["dWexh_pct"], W_exh_cap=it["W_exh_cap"],
        EGT_C=t1, dEGT=it["dEGT"], P_margin_at_G_cap_pct=it["P_margin_at_G_cap_pct"],
        dp_inlet_x=round(g_r ** 2, 3), dp_exhaust_x=round(w_r ** 2 * (t1 + T0_K) / (t0 + T0_K), 3),
        exh_volume_x=round(w_r * (t1 + T0_K) / (t0 + T0_K), 3),
        exh_heat_above_120C_x=round(w_r * (t1 - 120.0) / (t0 - 120.0), 3),
        engine_full_t=rec.get("engine_full_t"), engine_vs_t60md=rec.get("engine_vs_engine0"), mass_noframe_t=rec.get("mass_noframe_t"),
        hx_t=rec.get("hx_t"), frame_t=rec.get("frame_t"), L_engine_m=rec.get("L_engine"), D_case_max_m=rec.get("D_case_max"),
        envelope_m=dict(L=env.get("L"), W=env.get("W"), H=env.get("H")) if env else None,
        recup_core=dict(A_m2=hx.get("A_m2"), V_core_m3=hx.get("V_core_m3"), mass_kg=hx.get("mass_kg"),
                        V_with_headers_m3=round(2.0 * hx["V_core_m3"], 3) if hx.get("V_core_m3") else None) if hx else None,
        rotor_spool_kg=m.get("rotor_spool_kg"), start_E_ratio=m.get("E_ratio"),
        pkg_fit=pkg_fit(env, rec.get("L_engine"), 2.0 * hx["V_core_m3"] if hx.get("V_core_m3") else None, pkg) if env else None,
        n_rpm=rec.get("n_rpm"), pnp=rec.get("pnp"), pnp_states=(bl.get("plugplay") or {}).get("states"),
        status="оценка: модели трека; только ISO; пакет - паспорт fleet Taurus 60 GS (вход и выхлоп пакета без потерь - база паспорта)")


def _variant(C, name, fn):
    C2 = copy.deepcopy(C)
    if fn(C2) is False:
        return None
    return name, C2


def ablation(g):
    """вклад признаков: та же концепция, меняется один признак (остальные гены те же; π, T41 - прежние). Недопустимая - с причинами"""
    import process_eval as PE
    C = PS.decode(g, KV)
    base = PE.evaluate(concept=C, uid="base")
    c, hx, t = C["compressor"], C["hx"], C["turbine"]
    V = []

    def set_ic(C2):
        st = {"1Ц": 1, "Д": 1, "2Ц": 2, "ОЦ": int(C2["compressor"]["n_ax"]) + 1}[C2["compressor"]["arch"]]
        if C2["compressor"]["intercool"] != "нет":
            C2["compressor"].update(intercool="нет", ic_after=None)
        elif st >= 2:
            C2["compressor"].update(intercool="воздух", ic_after=st - 2)
        else:
            return False

    def set_rh(C2):
        if C2["hx"]["reheat"]:
            C2["hx"].update(reheat=False, t_rh=None)
        elif C2["turbine"]["type"] == "О":
            C2["hx"].update(reheat=True, x_rh=0.5, t_rh=C2["turbine"]["t41"])
        else:
            return False

    def set_fuel(C2):
        C2["fuel"]["prep"] = "нет" if C2["fuel"]["prep"] == "подогрев" else "подогрев"

    V.append(_variant(C, "без рекуператора (те же π и T41)", lambda C2: C2["hx"].update(recup=0.0)))
    for e in (0.70, 0.80, 0.92):
        if abs(hx["recup"] - e) > 0.005:
            V.append(_variant(C, f"рекуператор ε {e:.2f}", lambda C2, e=e: C2["hx"].update(recup=e)))
    V.append(_variant(C, "промохлаждение: " + ("убрать" if c["intercool"] != "нет" else "добавить (перед последней ступенью)"), set_ic))
    V.append(_variant(C, "повторный подогрев: " + ("убрать" if hx["reheat"] else "добавить (x 0,5, до T41)"), set_rh))
    V.append(_variant(C, "подогрев топлива: " + ("убрать" if C["fuel"]["prep"] == "подогрев" else "добавить"), set_fuel))
    for s in ("LPP", "FLOX", "TVC", "CAT", "RDC"):
        if s != C["combustor"]["scheme"]:
            V.append(_variant(C, f"камера {s}", lambda C2, s=s: C2["combustor"].update(scheme=s)))
    for bname in ("магнит", "лепестковые"):
        V.append(_variant(C, f"подшипники: {bname}", lambda C2, b=bname: C2["build"].update(bear=b, oil="трубы")))
    out = [dict(variant="как есть", eff_el=base.get("eff_el"), feasible=base["feasible"], mass_t=base.get("mass_t"), trl=base.get("trl"),
                reject=base.get("reject"))]
    for v in V:
        if not v:
            continue
        name, C2 = v
        r = PE.evaluate(concept=C2, uid=name)
        out.append(dict(variant=name, eff_el=r.get("eff_el"), d_eff_pp=(round(r["eff_el"] - base["eff_el"], 3)
                                                                         if r.get("eff_el") is not None and base.get("eff_el") is not None else None),
                        feasible=r["feasible"], mass_t=r.get("mass_t"), trl=r.get("trl"), reject=r.get("reject") or [],
                        EGT_C=r.get("EGT_C"), dG_pct=(r.get("interface") or {}).get("dG_pct")))
    return out


def dropin(src, top=6, n_ablation=2):
    import process_eval as PE
    with _state():
        pts = archive_points(src)
        sel, front_ids = select(pts, top)
        pkg = _t60gs()
        rows = []
        for p in sel:
            rec = PE.evaluate(p["g"], KV, detail=True, uid=p["uid"])
            tr = (rec.get("blocks") or {}).get("trl") or {}
            rows.append(dict(uid=p["uid"], on_front=p["uid"] in front_ids, feasible=rec["feasible"], eff_el=rec.get("eff_el"),
                             eff_shaft=rec.get("eff_shaft"), mass_t=rec.get("mass_t"), mass_band_t=[rec.get("mass_lo_t"), rec.get("mass_hi_t")],
                             kpd_per_t=rec.get("kpd_per_t"), trl=rec.get("trl"),
                             trl_limiting=[x["tech"] for x in tr.get("items", []) if x["trl"] == tr.get("min")],
                             parts=rec.get("parts"), label=rec.get("label"), niche=rec.get("cell_label"), life_x2_h=rec.get("life_hot_min_x2_h"),
                             flags=rec.get("flags") or [], reproduced=abs((rec.get("fitness") or 0.0) - p["fit"]) < 1e-6,
                             dropin=dropin_fields(rec, pkg) if rec["feasible"] else None, g=[round(float(v), 6) for v in p["g"]]))
        abl = [dict(uid=r["uid"], eff_el=r["eff_el"], mass_t=r["mass_t"], variants=ablation(r["g"])) for r in rows[:n_ablation]]
    return dict(archive_points=len(pts), rows=rows, ablation=abl)


def mini_stats(path):
    d = json.load(open(path, encoding="utf-8"))
    b = d.get("best") or {}
    return dict(evals=d["evals"], feasible=d["feasible"], feasible_share=d["feasible_share"], niches_feasible=d["niches"]["feasible"],
                topologies=d["niches"]["per_descriptor"]["топология"]["labels"], config_space=d["config"]["space"],
                profile=d["config"].get("profile"), objective=d["config"].get("objective"), min_trl=d["config"].get("min_trl"),
                best=dict(uid=b.get("uid"), eff=b.get("eff"), mass=b.get("mass"), kpt=b.get("kpt"), trl=b.get("trl"), label=b.get("label")),
                rejects_top=dict(list(d["rejects_top"].items())[:10]), wall_s=d.get("run_wall_s"),
                command=("GTU_PROCESS_PROFILE=recup_k1 GTU_PROCESS_OBJECTIVE=eff GTU_PROCESS_MIN_TRL=5 python3 routes/gtu/process/"
                         f"process_elites.py mini --kv KV-3 --n {d['evals']} --islands {d['config']['n_islands']} --workers 4 --out <папка> "
                         "--out-json <сводка>"))


def mercury50_ref():
    """единственный рекуперативный прецедент линейки - паспорта fleet: Mercury 50 GS против Taurus 60 GS (пакеты)"""
    fl = os.path.join(os.path.dirname(HERE), "fleet")
    m = json.load(open(os.path.join(fl, "gtu_fleet_mercury50.json"), encoding="utf-8"))["records"][0]
    t = _t60gs()
    keys = ("power_kW", "eff_pct", "exh_flow_kg_s", "exh_temp_C", "PR", "pkg_L_m", "pkg_W_m", "pkg_H_m", "pkg_kg")
    return dict(mercury50_gs={k: m.get(k) for k in keys}, taurus60_gs={k: t.get(k) for k in keys},
                delta={k: round(m[k] - t[k], 2) for k in ("pkg_L_m", "pkg_W_m", "pkg_H_m", "pkg_kg", "exh_temp_C")},
                engine_removal=dict(mercury50=(m.get("extra") or {}).get("engine_removal", {}).get("method", "")[:200],
                                    taurus60=str((t.get("extra") or {}).get("engine_removal", ""))[:200]),
                source="routes/gtu/fleet/gtu_fleet_mercury50.json, gtu_fleet_taurus60.json (листы данных изготовителя, открыты)")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("scan")
    for name in ("dropin", "all"):
        sp = sub.add_parser(name)
        sp.add_argument("--archive", required=True, help="папка частей process_elites или слитый архив .json.gz профиля recup_k1")
        sp.add_argument("--top", type=int, default=6)
        sp.add_argument("--mini-summary", default=None, help="сводка мини-прогона (process_elites mini --out-json)")
        sp.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    if a.cmd == "scan":
        print(json.dumps(scan(), ensure_ascii=False, indent=1))
        return 0
    res = dict(title="Лейн КПД KV-3 с рекуператором: литая машина K418/K438, класс K (одна охлаждаемая ступень), TRL >= 5; посадка в "
                     "Taurus 60 GS", date="2026-12-06", script="routes/gtu/process/recup_lane.py",
               status="оценка уровня облика (цепочка блоков, модель массы, правила воронки - модели трека); строки мини-прогона - "
                      "предварительно; стык пакета - только ISO")
    if a.cmd == "all":
        res["scan_v23"] = scan()
    if a.mini_summary:
        res["mini"] = mini_stats(a.mini_summary)
    res.update(dropin(a.archive, a.top))
    res["mercury50_ref"] = mercury50_ref()
    out = a.out or (OUT if a.cmd == "all" else None)
    if out:
        with open(out, "w", encoding="utf-8") as f:
            json.dump(res, f, ensure_ascii=False, indent=1)
        print(os.path.relpath(out, os.getcwd()))
    else:
        print(json.dumps(res, ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
