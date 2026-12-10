#!/usr/bin/env python3
"""Терминальный КПД элит турбины v2 на базисе frame3 (KV-3) и выбор лидера — оценка уровня облика.

Элиты — выбранные вердиктом CalculiX обоих профилей: simple (turb_v2_elites_verdict.json, все литые) и full
(turb_v2_elites_full_verdict.json, печатные и литые). eff_cycle турбины v2 (turb_v2.evaluate) — сравнительная мера
(P_t − W_air·w_c)/(Wf·LHV): без механического КПД, без сжатия воздуха утечек 1,5 % (W_air = W_exh − Wf), без генератора и
редуктора и без поправок приёмов (изгиб, закрутка, бугорки) — они входят только в цель поиска (eta = η_cyc + Σ). Здесь — учёт
точки frame3 (frame3_point_results.json, gtu_cycle.cycle):

  P_вал = η_m·P_t − G·w_c,   КПД на клеммах = P_вал·η_ген·η_ред / (Wf·LHV);

  P_t   — мощность турбины элиты при степени расширения точки: W_exh·w(η_т), η_т = η_eq + Σ поправок приёмов (основной вариант;
          без поправок — колонка *_nocorr, это базис eff_cycle). η_eq — КПД неохлаждаемой турбины полного расхода с той же
          мощностью вала охлаждаемой элиты (насосная работа воздуха ротора вычтена), ER точки — turb_v2.evaluate;
  G·w_c — сжатие всего воздуха компрессора frame3 (inputs: G 25,55 кг/с, с утечками x_leak 1,5 %; power_balance.P_comp_cantera_kW);
  η_m   — power_balance.eta_m (0,99); η_ген·η_ред — inputs (gtu_family.py: 0,972·0,985);
  Wf    — топливо элиты: воздух охлаждения ротора (и СА со второй ступени) минует камеру и топлива не получает — так же, как в
          gtu_cycle.cycle (Wcomb_air = W1·(1 − x_ngv − x_rot − x_leak)); проверка — тем же gtu_cycle (Cantera) с воздухом элиты.

Самопроверка: точка frame3 тем же расчётом (η_т = cycle.frame3.eta_t, Wf frame3, без охлаждения) — отличие КПД вала и на клеммах
от файла не больше 0,05 п. п. (TOL_PP; остаток — невязка баланса мощности самого frame3, power_balance.residual_pct: турбина у
frame3 по таблицам, вал — Cantera). Без поправок приёмов то же число ещё алгеброй из записанного eff_cycle (не больше 1e-6 п. п.;
это проверка учёта, а не независимый расчёт турбины).

Правило выбора лидера (по шагам, допуски — в RULE): терминальный КПД на базисе frame3 (лучшие в пределах 0,05 п. п. — допуск
самопроверки: разницу меньше погрешности воспроизведения базиса не различаем), затем меньшая масса (в пределах 1 % — равны), затем
меньше деталей ротора, затем больший запас ресурса дисков (наименьший по ступеням ресурс CalculiX по минимальной кривой / 25 000 ч).
Лидер — на каждый профиль и литой лидер (то же правило по литым элитам обоих профилей; его ступени — turb_v2_cad.py).

Оговорка печатного маршрута: преимущество печатных элит опирается на допущения модели — эффективность охлаждения 0,75 против 0,5
у литых (turb_v2.ETA_C, exergy.cooling_model — оценка), более тонкая стенка (blade_geom.T_MIN 1,0 мм против 1,5 мм) и свойства
литого IN713C для печатного металла (длительная прочность, предел прочности — без поправки на печать). Чувствительность к первому
допущению считается: печатные элиты при эффективности охлаждения литых (printed_caveat.sensitivity_eta_c).

  python3 turb_v2_frame3_basis.py                 # → turb_v2_frame3_basis_KV-3.json (≈ 1,5 мин: Cantera ≈ 0,9 с на элиту)
  python3 turb_v2_frame3_basis.py --no-cantera --no-write
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(os.path.dirname(HERE))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import turb_v2 as T2              # noqa: E402

VERDICTS = {"simple": os.path.join(HERE, "turb_v2_elites_verdict.json"),
            "full": os.path.join(HERE, "turb_v2_elites_full_verdict.json")}
VERDICT = VERDICTS["simple"]
FRAME3 = T2.FRAME3
OUT = os.path.join(HERE, "turb_v2_frame3_basis_KV-3.json")
TOL_PP = 0.05                     # допуск самопроверки, п. п. (задание лейна 06.12)
RULE = dict(eff_band_pp=TOL_PP, mass_band_rel=0.01, life_h=T2.LIFE_H,
            order=["терминальный КПД на базисе frame3 (с поправками приёмов): лучшие в пределах eff_band_pp",
                   "меньшая масса ротора: в пределах mass_band_rel от наименьшей — равны",
                   "меньше деталей ротора",
                   "больший запас ресурса дисков: min по ступеням ресурса CalculiX по минимальной кривой / life_h"])


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def frame3_basis():
    """постоянные учёта frame3 из frame3_point_results.json (не из памяти): G, x_leak, η_m, η_ген, η_ред, PR, T41, η_pc, точка"""
    d = json.load(open(FRAME3, encoding="utf-8"))
    cy, pb = d["cycle"]["frame3"], d["cycle"]["power_balance"]
    inp = [x for x in d["inputs"] if isinstance(x["used"], dict)]

    def used(file, *keys):
        return next(x["used"] for x in inp if x["file"] == file and all(k in x["used"] for k in keys))
    fam_slot = used("routes/gtu/gtu_family_results.json", "G", "PR", "T41_C")
    fam_py = used("routes/gtu/gtu_family.py", "x_leak", "eta_gen", "eta_gearbox")
    cyc_py = used("routes/gtu/gtu_cycle.py", "LHV")
    K = dict(G=float(fam_slot["G"]), PR=float(fam_slot["PR"]), T41_C=float(fam_slot["T41_C"]), x_leak=float(fam_py["x_leak"]),
             eta_gen=float(fam_py["eta_gen"]), eta_gb=float(fam_py["eta_gearbox"]), eta_m=float(pb["eta_m"]),
             LHV=float(cyc_py["LHV"]), eta_pc=float(cy["eta_pc"]), eta_t=float(cy["eta_t"]), Wf=float(cy["Wf"]),
             eff_shaft=float(cy["eff_shaft"]), eff_el=float(cy["eff_el"]), P_shaft_kW=float(cy["P_shaft_kW"]),
             P_el_kW=float(cy["P_el_kW"]), P_turb_tables_kW=float(pb["P_turb_tables_kW"]), P_comp_cantera_kW=float(pb["P_comp_cantera_kW"]),
             W_exh=float(cy["W_exh"]), wc_kJkg=float(cy["wc_kJkg"]))
    P = T2.point()
    E = T2.ML._E()
    # турбина v2 берёт ту же точку: расход воздуха турбины = G·(1 − x_leak), LHV — тот же
    if abs(P["W_air"] - K["G"] * (1 - K["x_leak"])) > 1e-3 or abs(E.LHV - K["LHV"]) > 1.0:
        raise ValueError(f"turb_v2.point() не совпадает с frame3: W_air {P['W_air']} против G·(1 − x_leak) "
                         f"{K['G'] * (1 - K['x_leak'])}, LHV {E.LHV} против {K['LHV']}")
    return K


def turbine_power(eta_t):
    """мощность турбины при политропном КПД η_т, Вт: W_exh·w(η_т) от T41 при ER точки (как eff_cycle турбины v2)"""
    P = T2.point()
    E = T2.ML._E()
    return P["W_exh"] * T2.w_of_eta(E, P["T41"], eta_t, P["ER"], E.bfrac(P["far"]))


def terminal(eta_t, Wf, K):
    """учёт frame3: P_вал = η_m·P_t − G·w_c; КПД вала и на клеммах"""
    P = T2.point()
    P_t = turbine_power(eta_t)
    P_c = K["G"] * P["wc"]
    P_sh = K["eta_m"] * P_t - P_c
    eff_sh = P_sh / (Wf * K["LHV"])
    k_el = K["eta_gen"] * K["eta_gb"]
    return dict(P_t_kW=P_t / 1e3, P_c_kW=P_c / 1e3, P_shaft_kW=P_sh / 1e3, P_el_kW=P_sh * k_el / 1e3, eff_shaft=eff_sh, eff_el=eff_sh * k_el)


def selfcheck(K):
    """точка frame3 тем же расчётом: η_т frame3, топливо frame3, без охлаждения"""
    r = terminal(K["eta_t"], K["Wf"], K)
    d_sh = (r["eff_shaft"] - K["eff_shaft"]) * 100
    d_el = (r["eff_el"] - K["eff_el"]) * 100
    return dict(eta_t=K["eta_t"], Wf=K["Wf"], computed=r,
                file=dict(eff_shaft=K["eff_shaft"], eff_el=K["eff_el"], P_shaft_kW=K["P_shaft_kW"], P_el_kW=K["P_el_kW"],
                          P_turb_tables_kW=K["P_turb_tables_kW"], P_comp_cantera_kW=K["P_comp_cantera_kW"]),
                d_eff_shaft_pp=d_sh, d_eff_el_pp=d_el, d_P_t_pct=(r["P_t_kW"] / K["P_turb_tables_kW"] - 1) * 100,
                d_P_c_pct=(r["P_c_kW"] / K["P_comp_cantera_kW"] - 1) * 100, tol_pp=TOL_PP,
                passed=bool(abs(d_sh) <= TOL_PP and abs(d_el) <= TOL_PP),
                note="турбина — таблицы свойств turb_v2 (meanline_l1._E), у frame3 — Cantera; остаток баланса мощности frame3 "
                     "power_balance.residual_pct того же порядка")


_GC = {}


def gtu_cycle():
    """gtu_cycle (Cantera) без смены текущей папки (модуль при импорте делает chdir)"""
    if "m" not in _GC:
        cwd = os.getcwd()
        if GTU not in sys.path:
            sys.path.insert(0, GTU)
        try:
            import gtu_cycle as GC   # noqa: E402
        finally:
            os.chdir(cwd)
        _GC["m"] = GC
    return _GC["m"]


def cantera_fuel(x_ngv_w1, x_byp_w1, K):
    """топливо gtu_cycle.cycle при воздухе СА1 x_ngv и воздухе мимо камеры и СА1 x_rot (доли W1 = G); η турбины на топливо не
    влияет (берётся frame3)"""
    GC = gtu_cycle()
    cwd = os.getcwd()
    try:
        r = GC.cycle(K["PR"], K["T41_C"], eta_pc=K["eta_pc"], eta_pt_gg=K["eta_t"], eta_pt_pt=K["eta_t"], x_ngv=x_ngv_w1, x_rot=x_byp_w1,
                     x_leak=K["x_leak"], dp_duct=0.0, W1=K["G"])
    finally:
        os.chdir(cwd)
    return float(r["Wf"])


def disc_life_margin(e):
    v = e.get("ccx_verdict") or {}
    h = v.get("life_curve_min_h")
    return (float(h) / RULE["life_h"]) if h is not None else None


def variant(e, K, cantera=True, reeval=True):
    m = e["meta"]
    corr = float(sum(m["corrections"].values()))
    main = terminal(m["eta_eq"] + corr, m["Wf"], K)
    noc = terminal(m["eta_eq"], m["Wf"], K)
    P = T2.point()
    # второй путь без поправок: алгебра из записанного eff_cycle (P_t − W_air·w_c = eff_cycle·Wf·LHV)
    Pt_alg = m["eff_cycle"] * m["Wf"] * K["LHV"] + P["P_c"]
    eff_sh_alg = (K["eta_m"] * Pt_alg - K["G"] * P["wc"]) / (m["Wf"] * K["LHV"])
    eff_c_re = (noc["P_t_kW"] * 1e3 - P["P_c"]) / (m["Wf"] * K["LHV"])
    k_el = K["eta_gen"] * K["eta_gb"]
    # мост eff_cycle → клеммы (п. п.): утечки, η_m, генератор и редуктор, поправки приёмов
    e0 = m["eff_cycle"]
    e1 = (noc["P_t_kW"] * 1e3 - K["G"] * P["wc"]) / (m["Wf"] * K["LHV"])
    e2 = noc["eff_shaft"]
    e3 = noc["eff_el"]
    e4 = main["eff_el"]
    steps = [("eff_cycle турбины v2 (файл вердикта)", e0, None),
             ("сжатие воздуха утечек 1,5 % (G·w_c вместо W_air·w_c)", e1, e1 - e0),
             ("механический КПД η_m на мощность турбины", e2, e2 - e1),
             ("генератор и редуктор (η_ген·η_ред)", e3, e3 - e2),
             ("поправки приёмов в КПД турбины (изгиб, закрутка, бугорки)", e4, e4 - e3)]
    row = dict(id=e["id"], profile=e["profile"], cls=e["cls"], nst=int(m["nst"]), route=m["route"], n_cooled=int(m["n_cooled"]),
               eta=m["eta"], eta_eq=m["eta_eq"], corrections=m["corrections"], corr_sum=corr, eta_t_frame3_basis=m["eta_eq"] + corr,
               Wf=m["Wf"], x_cool_total=m["x_cool_total"], x_ngv=m["x_ngv"], x_rot=m["x_rot"], P_pump_kW=m["P_pump_kW"],
               eff_cycle_file=e0, eff_cycle_recalc=eff_c_re,
               P_t_kW=main["P_t_kW"], P_c_kW=main["P_c_kW"], P_shaft_kW=main["P_shaft_kW"], P_el_kW=main["P_el_kW"],
               eff_shaft=main["eff_shaft"], eff_el=main["eff_el"], eff_shaft_nocorr=noc["eff_shaft"], eff_el_nocorr=noc["eff_el"],
               check_nocorr_two_ways_pp=(noc["eff_shaft"] - eff_sh_alg) * 100 * k_el,
               bridge=[dict(step=s, eff_pct=v * 100, d_pp=None if d is None else d * 100) for s, v, d in steps],
               mass_kg=m["mass_kg"], parts=int(m["parts"]), parts_unique=int(m["parts_unique"]),
               burst_min=(e.get("ccx_verdict") or {}).get("burst_min"), disc_life_curve_min_h=(e.get("ccx_verdict") or {}).get("life_curve_min_h"),
               disc_life_margin=disc_life_margin(e), Dtip=m["Dtip"], f=e.get("f"))
    if cantera:
        xl = K["x_leak"]
        x_ngv1 = float(m["x_ngv"][0]) * (1 - xl)                         # доли W_air → доли W1 = G
        x_byp = (float(sum(m["x_ngv"][1:])) + float(sum(m["x_rot"]))) * (1 - xl)
        wf_c = cantera_fuel(x_ngv1, x_byp, K)
        row["fuel_cantera"] = dict(Wf_gtu_cycle=wf_c, d_rel=wf_c / m["Wf"] - 1, x_ngv_W1=x_ngv1, x_bypass_W1=x_byp)
    if reeval:
        r = T2.evaluate(np.asarray(e["g"], float), e["profile"])
        mm = r["meta"]
        bad = [k for k in ("eta", "eta_eq", "Wf", "eff_cycle", "mass_kg", "parts") if abs(mm[k] - m[k]) > 1e-9 * max(1.0, abs(m[k]))]
        row["reeval"] = dict(feasible=bool(r["feasible"]), match=not bad, mismatch=bad)
    return row


def choose_leader(rows, rule=RULE):
    """правило по шагам; возврат: id лидера, шаги (множество после каждого шага и причина)"""
    S = list(rows)
    steps = []
    best = max(r["eff_el"] for r in S)
    S = [r for r in S if (best - r["eff_el"]) * 100 <= rule["eff_band_pp"] + 1e-12]
    steps.append(dict(step=rule["order"][0], best_eff_el=best, kept=[r["id"] for r in S]))
    mmin = min(r["mass_kg"] for r in S)
    S = [r for r in S if r["mass_kg"] <= mmin * (1 + rule["mass_band_rel"]) + 1e-12]
    steps.append(dict(step=rule["order"][1], min_mass_kg=mmin, kept=[r["id"] for r in S]))
    pmin = min(r["parts"] for r in S)
    S = [r for r in S if r["parts"] == pmin]
    steps.append(dict(step=rule["order"][2], min_parts=pmin, kept=[r["id"] for r in S]))
    S = sorted(S, key=lambda r: -(r["disc_life_margin"] if r["disc_life_margin"] is not None else -1.0))
    steps.append(dict(step=rule["order"][3], kept=[S[0]["id"]], margin=S[0]["disc_life_margin"]))
    decided = next(i for i, s in enumerate(steps) if len(s["kept"]) == 1)
    return S[0]["id"], steps, decided


def profile_block(profile, K, cantera=True, reeval=True, verdict=None):
    """элиты одного профиля: строки, порядок по терминальному КПД, лидер по правилу, проверки"""
    verdict = verdict or VERDICTS[profile]
    d = json.load(open(verdict, encoding="utf-8"))
    E = {e["id"]: e for e in d["elites"]}
    chosen = d["verdict"]["chosen"]
    if d["verdict"].get("profile") != profile:
        raise ValueError(f"{os.path.basename(verdict)}: профиль {d['verdict'].get('profile')}, ожидался {profile}")
    rows = [variant(E[i], K, cantera=cantera, reeval=reeval) for i in chosen]
    order = sorted(rows, key=lambda r: -r["eff_el"])
    for k, r in enumerate(order, start=1):
        r["rank"] = k
    for k, r in enumerate(sorted(rows, key=lambda r: -r["eff_el_nocorr"]), start=1):
        r["rank_nocorr"] = k
    lead, steps, decided = choose_leader(rows)
    second, _, _ = choose_leader([r for r in rows if r["id"] != lead])
    L = next(r for r in rows if r["id"] == lead)
    S2 = next(r for r in rows if r["id"] == second)
    lead_nc = max(rows, key=lambda r: r["eff_el_nocorr"])["id"]
    lead_fc = max(rows, key=lambda r: r["eff_cycle_file"])["id"]
    gap = (L["eff_el"] - S2["eff_el"]) * 100
    why = (f"{lead}: наибольший терминальный КПД на базисе frame3 {L['eff_el'] * 100:.3f} % ({L['route']}, {L['cls']}, "
           f"{L['nst']} ступени, {L['mass_kg']:.1f} кг, {L['parts']} деталей); следующий по тому же правилу — {second} "
           f"({S2['eff_el'] * 100:.3f} %, на {gap:.3f} п. п. ниже, {S2['route']}, {S2['mass_kg']:.1f} кг, {S2['parts']} деталей). "
           f"Решил шаг {decided + 1} («{steps[decided]['step']}»); без поправок приёмов лидер — {lead_nc}; по eff_cycle — {lead_fc}")
    chk = dict(nocorr_two_ways_max_abs_pp=max(abs(r["check_nocorr_two_ways_pp"]) for r in rows),
               eff_cycle_recalc_max_abs_pp=max(abs(r["eff_cycle_recalc"] - r["eff_cycle_file"]) * 100 for r in rows))
    if cantera:
        chk["fuel_cantera_max_abs_rel"] = max(abs(r["fuel_cantera"]["d_rel"]) for r in rows)
    if reeval:
        chk["reeval_all_match"] = all(r["reeval"]["match"] for r in rows)
        chk["reeval_all_feasible"] = all(r["reeval"]["feasible"] for r in rows)
    routes = sorted({r["route"] for r in rows})
    return dict(
        profile=profile,
        sources=dict(verdict=os.path.relpath(verdict, os.path.dirname(GTU)), verdict_sha256=sha256(verdict),
                     verdict_code_hash=d["verdict"].get("code_hash"), comp=d["verdict"].get("comp"), n_chosen=len(chosen),
                     routes={k: sum(1 for r in rows if r["route"] == k) for k in routes}),
        checks=chk,
        leader=dict(id=lead, route=L["route"], decided_at_step=decided + 1, steps=steps, why=why, second_by_rule=second,
                    gap_to_second_pp=gap, leader_nocorr=lead_nc, leader_eff_cycle=lead_fc),
        ranking=[dict(rank=r["rank"], id=r["id"], route=r["route"], cls=r["cls"], nst=r["nst"], eff_el_pct=r["eff_el"] * 100,
                      eff_el_nocorr_pct=r["eff_el_nocorr"] * 100, eff_cycle_pct=r["eff_cycle_file"] * 100, mass_kg=r["mass_kg"],
                      parts=r["parts"], disc_life_margin=r["disc_life_margin"], burst_min=r["burst_min"]) for r in order],
        variants=order)


def eval_eta_c(e, eta_c_print):
    """turb_v2.evaluate элиты при другой эффективности охлаждения печатного маршрута (на время вызова; ETA_C модуля — назад)"""
    T2.reference(e["profile"])                 # опорный облик (неохлаждаемый) — до подмены, чтобы кэш не зависел от неё
    old = dict(T2.ETA_C)
    try:
        T2.ETA_C["print"] = float(eta_c_print)
        return T2.evaluate(np.asarray(e["g"], float), e["profile"])
    finally:
        T2.ETA_C.clear()
        T2.ETA_C.update(old)


def printed_caveat(blocks, cast_lead_row, K, sensitivity=True):
    """оговорка печатного маршрута: разрыв лучших печатных к литому лидеру и он же при эффективности охлаждения литых"""
    full = blocks["full"]
    pr = [r for r in full["variants"] if r["route"] == "print"]
    out = dict(
        assumptions=[dict(what="эффективность охлаждения (exergy.cooling_model, оценка)", cast=T2.ETA_C["cast"], print=T2.ETA_C["print"],
                          source="turb_v2.ETA_C"),
                     dict(what="наименьшая стенка пера, м (оценка)", cast=T2.BG.T_MIN["cast"], print=T2.BG.T_MIN["print"],
                          source="blade_geom.T_MIN; гены hwall, cwall"),
                     dict(what="свойства металла печатного пера и диска", cast="IN713C литой (materials.json in713c)",
                          print="те же свойства литого IN713C — поправки на печать нет", source="turb_v2.evaluate: lmp_fast, in713c")],
        n_printed=len(pr))
    if not pr:
        return out
    best = max(pr, key=lambda r: r["eff_el"])
    out.update(best_printed=best["id"], best_printed_eff_el_pct=best["eff_el"] * 100, cast_leader=cast_lead_row["id"],
               cast_leader_eff_el_pct=cast_lead_row["eff_el"] * 100,
               gap_best_printed_to_cast_leader_pp=(best["eff_el"] - cast_lead_row["eff_el"]) * 100,
               full_leader=full["leader"]["id"], full_leader_route=full["leader"]["route"])
    if sensitivity:
        sens = []
        E = {e["id"]: e for e in json.load(open(VERDICTS["full"], encoding="utf-8"))["elites"]}
        for r in pr:
            rr = eval_eta_c(E[r["id"]], T2.ETA_C["cast"])
            mm = rr["meta"]
            row = dict(id=r["id"], eff_el_pct=r["eff_el"] * 100, feasible=bool(rr["feasible"]), why=None if rr["feasible"] else mm.get("why"))
            if "eta_eq" in mm:
                t = terminal(mm["eta_eq"] + float(sum(mm["corrections"].values())), mm["Wf"], K)
                row.update(eff_el_eta_c_cast_pct=t["eff_el"] * 100, d_pp=(t["eff_el"] - r["eff_el"]) * 100,
                           x_cool_total=mm["x_cool_total"], x_cool_total_base=r["x_cool_total"])
            sens.append(row)
        ok = [s for s in sens if s.get("eff_el_eta_c_cast_pct") is not None]
        okf = [s for s in ok if s["feasible"]]
        best_s = max(okf, key=lambda s: s["eff_el_eta_c_cast_pct"]) if okf else None
        out["sensitivity_eta_c"] = dict(
            what=(f"печатные элиты full при эффективности охлаждения литых ({T2.ETA_C['cast']}); стенка и металл — как в модели; "
                  "годность — быстрая оценка turb_v2.evaluate (вердикта CalculiX при этом допущении нет)"),
            rows=sens, n_feasible=len(okf),
            d_pp_min=min(s["d_pp"] for s in ok) if ok else None, d_pp_max=max(s["d_pp"] for s in ok) if ok else None,
            best=best_s and best_s["id"], best_eff_el_pct=best_s and best_s["eff_el_eta_c_cast_pct"],
            gap_best_to_cast_leader_pp=best_s and (best_s["eff_el_eta_c_cast_pct"] - cast_lead_row["eff_el"] * 100),
            note=("остаток преимущества лучшего годного печатного при той же эффективности охлаждения — на двух других допущениях "
                  "(тонкая стенка, свойства литого металла) и на блиске без замков; они здесь не проверены"))
    out["text"] = ("Преимущество печатного маршрута — следствие допущений модели, а не проверенного свойства: эффективность "
                   f"охлаждения {T2.ETA_C['print']} против {T2.ETA_C['cast']}, стенка {T2.BG.T_MIN['print'] * 1e3:.1f} мм против "
                   f"{T2.BG.T_MIN['cast'] * 1e3:.1f} мм и свойства литого IN713C для печатного металла. Литой лидер для CAD и "
                   "прототипа выбирается среди литых элит; печатный путь — после испытаний образцов печати (длительная прочность, "
                   "проливка охлаждения)")
    return out


def build(cantera=True, reeval=True, sensitivity=True, profiles=("simple", "full")):
    K = frame3_basis()
    sc = selfcheck(K)
    fuel0 = None
    if cantera:
        wf0 = cantera_fuel(0.0, 0.0, K)
        fuel0 = dict(Wf_gtu_cycle=wf0, Wf_file=K["Wf"], d_rel=wf0 / K["Wf"] - 1)
    blocks = {p: profile_block(p, K, cantera=cantera, reeval=reeval) for p in profiles}
    cast_rows = [r for b in blocks.values() for r in b["variants"] if r["route"] == "cast"]
    c_lead, c_steps, c_dec = choose_leader(cast_rows)
    c_second, _, _ = choose_leader([r for r in cast_rows if r["id"] != c_lead])
    CL = next(r for r in cast_rows if r["id"] == c_lead)
    C2 = next(r for r in cast_rows if r["id"] == c_second)
    cast_leader = dict(id=c_lead, profile=CL["profile"], decided_at_step=c_dec + 1, steps=c_steps, n_cast=len(cast_rows),
                       eff_el_pct=CL["eff_el"] * 100, eff_shaft_pct=CL["eff_shaft"] * 100, mass_kg=CL["mass_kg"], parts=CL["parts"],
                       second_by_rule=c_second, gap_to_second_pp=(CL["eff_el"] - C2["eff_el"]) * 100,
                       why=(f"{c_lead} ({CL['profile']}): наибольший терминальный КПД среди {len(cast_rows)} литых элит обоих "
                            f"профилей {CL['eff_el'] * 100:.3f} %; следующий — {c_second} ({C2['profile']}, {C2['eff_el'] * 100:.3f} %). "
                            f"Решил шаг {c_dec + 1}"))
    chk = dict(selfcheck_passed=sc["passed"])
    for p, b in blocks.items():
        for k, v in b["checks"].items():
            chk[f"{p}.{k}"] = v
    if cantera:
        chk["fuel_cantera_frame3_rel"] = fuel0["d_rel"]
    if reeval:
        chk["reeval_all_match"] = all(b["checks"]["reeval_all_match"] for b in blocks.values())
        chk["model_hash"] = T2.model_hash()
    out = dict(
        title="Турбина v2: терминальный КПД элит на базисе frame3 (KV-3) и лидер",
        status=("оценка уровня облика: КПД узлов — модель средней линии с привязкой AX_SHIFT; поправки приёмов — оценка "
                "(blade_eval.TECH); преимущество печатного маршрута — на допущениях модели (printed_caveat)"),
        date="2026-12-06",
        method=("P_вал = η_m·W_exh·w(η_т) − G·w_c; КПД на клеммах = P_вал·η_ген·η_ред/(Wf·LHV); η_т = η_eq + Σ поправок приёмов "
                "(без поправок — *_nocorr); Wf — топливо элиты (воздух охлаждения ротора и СА2… минует камеру, как gtu_cycle.cycle); "
                "ER, T41, W_exh, w_c — точка frame3 (turb_v2.point)"),
        basis=dict(K, LHV_MJkg=K["LHV"] / 1e6, k_el=K["eta_gen"] * K["eta_gb"]),
        sources=dict(frame3=os.path.relpath(FRAME3, os.path.dirname(GTU)), frame3_sha256=sha256(FRAME3),
                     verdicts={p: b["sources"] for p, b in blocks.items()}),
        selfcheck=sc, fuel_check_frame3=fuel0, checks=chk, rule=RULE,
        leaders={p: b["leader"] for p, b in blocks.items()},
        cast_leader=cast_leader,
        printed_caveat=printed_caveat(blocks, CL, K, sensitivity=sensitivity) if "full" in blocks else None,
        profiles={p: dict(ranking=b["ranking"], variants=b["variants"]) for p, b in blocks.items()},
        note=("eff_cycle (поле meta) — сравнительная мера поиска, не КПД установки. Топливо: у турбины v2 и у gtu_cycle воздух "
              "охлаждения ротора топлива не получает (проверка Cantera — fuel_cantera); шаг «топливо неохлаждаемого цикла» моста "
              "eff_lane/bridge_a — замена турбины элиты на неохлаждаемую турбину frame3, а не поправка учёта. Числа элит — на "
              "базисе таблиц свойств турбины (как самопроверка: +0,03 п. п. к Cantera-валу frame3)"),
    )
    return out


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        v = float(o)
        return None if not math.isfinite(v) else float(f"{v:.12g}")
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--no-cantera", action="store_true", help="без проверки топлива gtu_cycle (Cantera)")
    ap.add_argument("--no-reeval", action="store_true", help="без пересчёта элит turb_v2.evaluate")
    ap.add_argument("--no-sensitivity", action="store_true", help="без пересчёта печатных элит при эффективности охлаждения литых")
    ap.add_argument("--no-write", action="store_true")
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args(argv)
    res = _clean(build(cantera=not a.no_cantera, reeval=not a.no_reeval, sensitivity=not a.no_sensitivity))
    sc = res["selfcheck"]
    print(f"самопроверка frame3: КПД вала {sc['computed']['eff_shaft'] * 100:.3f} % (файл {sc['file']['eff_shaft'] * 100:.3f}), "
          f"на клеммах {sc['computed']['eff_el'] * 100:.3f} % (файл {sc['file']['eff_el'] * 100:.3f}), Δ {sc['d_eff_el_pp']:+.3f} п. п. — "
          f"{'проходит' if sc['passed'] else 'НЕ проходит'}")
    for p, b in res["profiles"].items():
        print(f"профиль {p}:")
        for r in b["ranking"][:6]:
            print(f"  {r['rank']:2d} {r['id']} {r['route']} {r['cls']}/{r['nst']}  {r['eff_el_pct']:.3f} % "
                  f"(без поправок {r['eff_el_nocorr_pct']:.3f}; eff_cycle {r['eff_cycle_pct']:.2f})  {r['mass_kg']:.1f} кг  {r['parts']} дет.")
        print("  лидер:", res["leaders"][p]["why"])
    print("литой лидер:", res["cast_leader"]["why"])
    pc = res.get("printed_caveat") or {}
    if pc.get("sensitivity_eta_c"):
        s = pc["sensitivity_eta_c"]
        print(f"печать при η охлаждения литых: Δ {s['d_pp_min']:+.3f}…{s['d_pp_max']:+.3f} п. п., годных {s['n_feasible']}/{pc['n_printed']}, "
              f"лучший годный {s['best']} {s['best_eff_el_pct']:.3f} % (к литому лидеру {s['gap_best_to_cast_leader_pp']:+.3f} п. п.)")
    print("проверки:", res["checks"])
    if not a.no_write:
        with open(a.out, "w", encoding="utf-8") as f:
            json.dump(res, f, ensure_ascii=False, indent=1)
            f.write("\n")
        print("→", os.path.relpath(a.out, HERE))
    ok = sc["passed"] and res["checks"].get("reeval_all_match", True)
    return 0 if ok else 2


if __name__ == "__main__":
    sys.exit(main())
