#!/usr/bin/env python3
"""CAD лидера турбины v2: каждая ступень — диск и лопатки одним телом, STEP через gmsh / Open CASCADE (оценка уровня облика).

Геометрия — из turb_v2.evaluate(want_geom=True) элиты из вердикта (turb_v2_elites_verdict.json или _full_; по умолчанию литой
лидер turb_v2_frame3_basis_KV-3.json → cast_leader), пересчёт сверяется с записанной метой (масса, детали, КПД) — иначе отказ.

  * Перо — линейчатый лофт (LOFT_RULED) сечений модели (blade_geom.turbine_rotor_blade: средняя линия, NACA, бугорки, смещения центров), каждое сечение
    навёрнуто на свой цилиндр r_j (θ = y/r_j), а не плоское (пакет Кими: вершина выходила за расчётную). Втулка — цилиндр r_h модели
    (корень пера и обод диска); периферия — конус корпуса через (x входа, r_m + H2/2) и (x выхода, r_m + H3/2), x — осевые края
    сечения на радиусе Dtip/2 меты; так наибольший радиус пера = (Dm + H3)/2 = Dtip/2 меты (H2, H3 — высоты канала на входе и выходе
    ротора, средняя высота пера модели Hr = (H2 + H3)/2). Перо продолжено сечениями того же закона под втулку и над корпусом
    (плоские крышки — только для замыкания лофта) и обрезано: снизу r ≥ r_h − EPS_ROOT, сверху — конусом корпуса.
  * Лопатки в ёлочном замке (cast, D > 0,50 м или охлаждаемая ступень — turb_v2.evaluate) показаны слитно с диском; замок не
    рисуется. Массы — по правилу модели (turb_v2.turb_disk_v2): полотно — тело вращения профиля h_eff (r от оси до живого обода;
    ребра «рыбьей кости» — эквивалентной толщиной); «мёртвая» зона замка — сплошное кольцо r_live…r_live + h_ft шириной
    FILL_DZ·w_rim (масса модели FILL_DZ·2π·r·h_ft·w_rim·ρ); полки и шейки (масса модели z·K_PN·ρ_лоп·c²·шаг) — полка толщиной
    T_PLAT_MM·s (frame3 turb1: полка r_hub − 1,5 мм) шириной по корневому сечению + 2·PLAT_OVER_MM, шейка — от верха замка до полки,
    ширина — из массы модели за вычетом полки. Блиск — полотно до r_h и перья, без замка и полок. Профиль полотна — каждая
    N_WEB_STEP-я точка сетки модели (161 → 41: объём меняется меньше 2e-4, граней тела вращения вчетверо меньше).
  * Плотности: полотно и замок — ρ диска (in713c), полка, шейка и перо — ρ лопатки (K418 / K438, turb_v2.RHO).
  * Полость охлаждаемого пера (стенка cwall) не вырезана: перо охлаждаемой ступени тяжелее модели на долю полости (hollow).

Самопроверки на ступень: одно тело; баланс объёма слияния (V = V_тела вращения + zt·(V_пера − V_заход пера в полку), TOL_VOL);
наибольший радиус (рёбра тела, выборка) в пределах TOL_TIP от Dtip/2 меты; лопаток = zt (два способа: связные группы граней выше
втулки и торцы перьев на конусе корпуса); правило массы — масса CAD (объём × плотность по зонам: полотно и замок — ρ диска,
полка, шейка и перо — ρ лопатки) в пределах TOL_MASS от массы ступени модели m_disk_kg + zt·m_blade_kg (полость охлаждаемого пера
не вырезана — справочно масса пера CAD против сплошного пера модели ρ·∫A dr). Повтор — по записанному STEP (импорт: одно тело,
объём, радиус, лопатки). Булевы операции OCC — с нечёткостью TOL_BOOL_MM (без неё слияние падает или перо на угле π остаётся
отдельным телом). STEP: заголовок без времени записи (STEP_STAMP) — md5 повторяем при тех же gmsh и OCC; в репозиторий — только
при сумме не больше STEP_LIMIT_MB, иначе скрипт и метаданные (md5, размер, команда пересборки).

  python3 turb_v2_cad.py                        # литой лидер, все ступени → cad/<id>/<id>_stage<k>.step + turb_v2_cad_<id>.json
  python3 turb_v2_cad.py --id turb2-0761 --stages 1 2 --out-dir /tmp/cad
"""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import math
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import turb_v2 as T2              # noqa: E402
import blade_geom as BG           # noqa: E402
import blade_eval as BE           # noqa: E402
import disk1d as D1               # noqa: E402

VERDICT = os.path.join(HERE, "turb_v2_elites_verdict.json")
BASIS = os.path.join(HERE, "turb_v2_frame3_basis_KV-3.json")
CAD_DIR = os.path.join(HERE, "cad")
TOL_TIP = 0.005                   # наибольший радиус против Dtip/2 меты (задание 06.12)
TOL_MASS = 0.03                   # масса CAD против массы ступени модели (задание 06.12)
TOL_VOL = 5e-3                    # объём слитого тела (getMass OCC) против V_тела + zt·(V_пера − V_захода): грубый сбой слияния;
                                  # интегрирование OCC по слитому телу расходится на 1–2,5 % объёма пера на перо, обоих знаков
                                  # (≈ 0,1–0,2 % ступени; вычитание тела вращения из слитого — перья целы), потерю пера ловит счёт лопаток
TOL_BOOL_MM = 1e-4                # нечёткость булевых операций OCC (Geometry.ToleranceBoolean), мм
N_WEB_STEP = 4                    # профиль полотна — каждая 4-я точка сетки модели
EPS_ROOT_MM = 0.3                 # перо заходит в полку (обод) на 0,3 мм: слияние без совпадающих граней
EXT_ROOT_MM = 3.0                 # продолжение пера под втулку (обрезается)
EXT_TIP_MM = 2.0                  # продолжение пера над корпусом (обрезается)
T_PLAT_MM = 3.0                   # толщина полки на подобии s = 1 (frame3 turb1: центр полки r_hub − 1,5 мм)
PLAT_OVER_MM = 1.0                # полка шире корневого сечения на 1 мм с каждой стороны
STEP_LIMIT_MB = 10.0              # STEP в репозиторий — только при сумме не больше 10 МБ (задание 06.12)
STEP_STAMP = "2026-12-06T00:00:00"
N_EDGE = 101                      # точек выборки на ребро (наибольший радиус)
LOFT_RULED = True                 # лофт пера линейчатый между соседними сечениями: гладкий сливался 43 лопатками дольше 9 мин


# =========================================================================== элита и геометрия модели


def load_elite(eid, verdict=None):
    verdict = verdict or verdict_of(eid)
    d = json.load(open(verdict, encoding="utf-8"))
    e = next((x for x in d["elites"] if x["id"] == eid), None)
    if e is None:
        raise KeyError(f"{eid}: нет в {os.path.basename(verdict)}")
    if eid not in d["verdict"]["chosen"]:
        raise ValueError(f"{eid}: не выбрана вердиктом CalculiX")
    return e


VERDICT_FULL = os.path.join(HERE, "turb_v2_elites_full_verdict.json")


def leader_id(basis=BASIS):
    """литой лидер базиса frame3 (правило turb_v2_frame3_basis: КПД на клеммах, масса, детали, запас ресурса дисков)"""
    return json.load(open(basis, encoding="utf-8"))["cast_leader"]["id"]


def verdict_of(eid):
    return VERDICT_FULL if eid.startswith("turb2full-") else VERDICT


def model_geometry(e):
    """turb_v2.evaluate(want_geom) и сверка с метой вердикта (масса, детали, КПД, масса ступеней)"""
    r = T2.evaluate(np.asarray(e["g"], float), e["profile"], want_geom=True)
    m, m0 = r["meta"], e["meta"]
    bad = [k for k in ("mass_kg", "parts", "eta", "eta_eq") if abs(m[k] - m0[k]) > 1e-9 * max(1.0, abs(m0[k]))]
    for a, b in zip(m["stages"], m0["stages"]):
        for k in ("m_disk_kg", "m_blade_kg", "Dtip", "zt"):
            if abs(a[k] - b[k]) > 1e-9 * max(1.0, abs(b[k])):
                bad.append(f"stage{a['stage']}.{k}")
    if bad or not r["feasible"]:
        raise ValueError(f"{e['id']}: пересчёт turb_v2 не совпал с вердиктом ({bad}; feasible {r['feasible']}) — модель изменилась")
    return r


def sections(st, p, taper, s_list):
    """сечения пера на долях высоты s (s вне [0, 1] — тот же закон, продолжение): копия blade_geom.turbine_rotor_blade (тест —
    совпадение с bl['secs'] при s = 0…1). Возврат: [(r, контур (n, 2): x — ось, y — окружность, м)]"""
    rm = st["Dm"] / 2
    Hr = 0.5 * (st["H2"] + st["H3"])
    rh = rm - Hr / 2
    phi, psi, nv = st["phi"], st["psi"], p["vortex"]
    k_c = math.sqrt(max(taper, 1e-3))
    out = []
    for s_ in s_list:
        r = rh + s_ * Hr
        b_in = math.atan((psi * (r / rm) ** nv - r / rm) / phi)
        b_out = math.atan((r / rm) / phi)
        chord = st["chord_R"] * (1 - (1 - k_c) * s_)
        tub = p["tub_A"] * chord * math.sin(2 * math.pi * int(p["tub_n"]) * s_) if p["tub_A"] > 0 else 0.0
        e_th = Hr * (math.tan(math.radians(p["lean"])) * s_ + 4 * p["bow"] * s_ * (1 - s_))
        e_x = Hr * math.tan(math.radians(p["sweep"])) * s_
        poly = BG.section(chord, b_in, b_out, p["tmax_c"], le_ext=max(tub, 0.0))[0]
        pr = BG.props_from_raw(BG.raw_moments(poly))
        out.append((r, poly - np.array([pr["cx"], pr["cy"]]) + np.array([e_x, e_th])))
    return out


def stage_layout(e, r, k):
    """размеры ступени k (мм): сечения, корпус, обод (полотно, замок, шейка, полка), плотности, массы модели"""
    g = r["geom"]
    st, bl, dk, sm = g["stages"][k - 1], g["blades"][k - 1], g["disks"][k - 1], r["meta"]["stages"][k - 1]
    p = T2.decode(np.asarray(e["g"], float))
    nst = int(r["meta"]["nst"])
    taper = p["taper_L"] if k == nst else p["taper"]
    zt = int(sm["zt"])
    rm = st["Dm"] / 2
    Hr = 0.5 * (st["H2"] + st["H3"])
    rh = rm - Hr / 2
    r_tip = sm["Dtip"] / 2                          # = rm + H3/2
    s_dt = (r_tip - rh) / Hr
    s_top = (r_tip + EXT_TIP_MM / 1e3 - rh) / Hr
    s_neg = -EXT_ROOT_MM / 1e3 / Hr
    s_list = [s_neg] + list(np.linspace(0.0, 1.0, len(bl["secs"]))) + [s_top]
    secs = sections(st, p, taper, s_list)
    root = secs[1][1]
    dx = -0.5 * (root[:, 0].min() + root[:, 0].max())      # середина корневого сечения — на плоскость диска x = 0
    secs = [(rr, poly + np.array([dx, 0.0])) for rr, poly in secs]
    sdt = sections(st, p, taper, [s_dt])[0][1] + np.array([dx, 0.0])
    x_a, x_b = float(sdt[:, 0].min()), float(sdt[:, 0].max())
    cooled = bool(sm["cooled"])
    rho_b = T2.RHO["K438"] if cooled else T2.RHO["K418"]
    rho_d = float(D1.material("in713c")["density"])
    inserted = bool(dk["inserted"])
    rr_d = np.asarray(dk["r"], float)
    he = np.asarray(dk["h_eff"], float)
    m_web = D1.mass_inertia(rr_d, he, rho_d)[0]
    idx = list(range(0, len(rr_d), N_WEB_STEP))
    if idx[-1] != len(rr_d) - 1:
        idx.append(len(rr_d) - 1)
    rr_d, he = rr_d[idx], he[idx]
    m_bl_solid = rho_b * float(np.trapezoid([q["A"] for q in bl["props"]], bl["r"]))      # перо без полости (как CAD)
    lay = dict(stage=k, zt=zt, cooled=cooled, inserted=inserted, blisk=not inserted, rho_blade=rho_b, rho_disk=rho_d, taper=taper,
               rm=rm, Hr=Hr, rh=rh, H2=st["H2"], H3=st["H3"], r_tip=r_tip, x_a=x_a, x_b=x_b, dx=dx, s_list=s_list, secs=secs,
               r_web=rr_d, h_web=he, m_web_model=m_web, m_disk_model=float(sm["m_disk_kg"]), m_blade_model=float(sm["m_blade_kg"]),
               hollow=float(sm["hollow"]), alloy_blade=sm["alloy_blade"], m_blade_solid_model=m_bl_solid)
    lay["m_stage_model"] = lay["m_disk_model"] + zt * lay["m_blade_model"]
    if inserted:
        F = BE.point()["fea"]["turb%d" % int(dk["k_ref"])]["geometry"]
        sc = rh / F["r_hub_m"]                          # подобие обода по радиусу (turb_v2.turb_disk_v2)
        r_live, h_ft = float(dk["r_live"]), float(dk["h_ft"])
        r_ft = r_live + h_ft
        t_p = T_PLAT_MM / 1e3 * sc
        w_p = float(root[:, 0].max() - root[:, 0].min()) + 2 * PLAT_OVER_MM / 1e3
        m_pn_tot = zt * float(dk["m_pn"])
        m_plat = rho_b * math.pi * (rh ** 2 - (rh - t_p) ** 2) * w_p
        a_neck = math.pi * ((rh - t_p) ** 2 - r_ft ** 2)
        if rh - t_p <= r_ft or m_plat >= m_pn_tot:
            raise ValueError(f"ступень {k}: полка не помещается в массу полок и шеек модели ({m_plat:.3f} ≥ {m_pn_tot:.3f} кг) "
                             f"или в зазор замок — втулка")
        w_n = (m_pn_tot - m_plat) / (rho_b * a_neck)
        w_dz = T2.FILL_DZ * float(dk["w_rim"])
        lay.update(scale=sc, r_live=r_live, h_ft=h_ft, r_ft=r_ft, t_plat=t_p, w_plat=w_p, w_neck=w_n, w_dz=w_dz,
                   m_dz_model=float(dk["m_dz"]), m_pn_model=m_pn_tot, m_plat=m_plat, m_neck=m_pn_tot - m_plat)
    return lay


def axisym_profile(lay):
    """замкнутый контур тела вращения в плоскости (x, r), мм; и контур только зоны диска (полотно + замок)"""
    r = lay["r_web"] * 1e3
    h = lay["h_web"] * 1e3
    lo = [(-hh / 2, rr) for rr, hh in zip(r, h)]
    up = [(hh / 2, rr) for rr, hh in zip(r[::-1], h[::-1])]
    if not lay["inserted"]:
        return lo + up, lo + up
    rl, rf, rh = lay["r_live"] * 1e3, lay["r_ft"] * 1e3, lay["rh"] * 1e3
    wd, wn, wp, tp = lay["w_dz"] * 1e3 / 2, lay["w_neck"] * 1e3 / 2, lay["w_plat"] * 1e3 / 2, lay["t_plat"] * 1e3
    rim = [(-wd, rl), (-wd, rf), (-wn, rf), (-wn, rh - tp), (-wp, rh - tp), (-wp, rh),
           (wp, rh), (wp, rh - tp), (wn, rh - tp), (wn, rf), (wd, rf), (wd, rl)]
    disk_zone = lo + [(-wd, rl), (-wd, rf), (wd, rf), (wd, rl)] + up
    return lo + rim + up, disk_zone


def _dedup(pts, tol=1e-9):
    out = []
    for q in pts:
        if not out or abs(q[0] - out[-1][0]) > tol or abs(q[1] - out[-1][1]) > tol:
            out.append(q)
    if len(out) > 1 and abs(out[0][0] - out[-1][0]) <= tol and abs(out[0][1] - out[-1][1]) <= tol:
        out.pop()
    return out


def pappus_volume(pts):
    """объём тела вращения многоугольника (x, r) вокруг оси x, мм³ (формула Паппа — Гюльдена)"""
    P = np.asarray(_dedup(pts), float)
    x, rr = P[:, 0], P[:, 1]
    x1, r1 = np.roll(x, -1), np.roll(rr, -1)
    cr = x * r1 - x1 * rr
    A = 0.5 * cr.sum()
    rc = ((rr + r1) * cr).sum() / (6 * A)
    return abs(2 * math.pi * rc * A)


# =========================================================================== Open CASCADE через gmsh


@contextlib.contextmanager
def _quiet():
    """OCC пишет статистику записи STEP в stdout (fd 1) — глушим"""
    sys.stdout.flush()
    fd = os.dup(1)
    nul = os.open(os.devnull, os.O_WRONLY)
    os.dup2(nul, 1)
    try:
        yield
    finally:
        sys.stdout.flush()
        os.dup2(fd, 1)
        os.close(fd)
        os.close(nul)


def _revolve(occ, pts):
    P = _dedup(pts)
    tags = [occ.addPoint(x, rr, 0.0) for x, rr in P]
    lines = [occ.addLine(tags[i], tags[(i + 1) % len(tags)]) for i in range(len(tags))]
    s = occ.addPlaneSurface([occ.addCurveLoop(lines)])
    out = occ.revolve([(2, s)], 0, 0, 0, 1, 0, 0, 2 * math.pi)
    vols = [t for d, t in out if d == 3]
    if len(vols) != 1:
        raise RuntimeError(f"тело вращения: {out}")
    return vols[0]


def _section_wire(occ, poly_m, r_m, flat_r_mm=None):
    """контур сечения из трёх рёбер — сплайн спинки (вход → выход), отрезок выходной кромки, сплайн корыта (выход → вход):
    навёрнутый на цилиндр r (θ = y/r) или плоский на высоте flat_r_mm (крышка лофта). Замкнутый периодический сплайн не годится:
    объём тела с такой гранью Open CASCADE (getMass) считает с ошибкой до 30 % (проверено сеткой)"""
    x = poly_m[:, 0] * 1e3
    y = poly_m[:, 1] * 1e3
    if flat_r_mm is None:
        R = r_m * 1e3
        th = y / R
        P = np.c_[x, R * np.cos(th), R * np.sin(th)]
    else:
        P = np.c_[x, np.full_like(x, flat_r_mm), y]
    n_up = (len(P) + 2) // 2                         # blade_geom.section: 41 точка спинки, затем 39 корыта (без концов)
    tags = [occ.addPoint(*q) for q in P]
    c = [occ.addSpline(tags[:n_up]), occ.addLine(tags[n_up - 1], tags[n_up]), occ.addSpline(tags[n_up:] + [tags[0]])]
    return occ.addWire(c), c, tags


def build_blade(occ, lay):
    """перо: лофт навёрнутых сечений + плоские крышки, обрезка втулкой (r ≥ r_h − EPS_ROOT) и конусом корпуса. Возврат: тег тела"""
    secs = lay["secs"]
    wires, junk = [], []
    r0, p0 = secs[0]
    y0 = float(np.abs(p0[:, 1]).max()) * 1e3
    r_cap0 = r0 * 1e3 - 2.0 - y0 ** 2 / (2 * r0 * 1e3)          # все точки плоской крышки ниже первого навёрнутого сечения
    w, c, t = _section_wire(occ, p0, r0, flat_r_mm=r_cap0)
    wires.append(w)
    junk += [(1, x) for x in c] + [(0, x) for x in t]
    for rr, poly in secs:
        w, c, t = _section_wire(occ, poly, rr)
        wires.append(w)
        junk += [(1, x) for x in c] + [(0, x) for x in t]
    r1, p1 = secs[-1]
    w, c, t = _section_wire(occ, p1, r1, flat_r_mm=r1 * 1e3 + 2.0)
    wires.append(w)
    junk += [(1, x) for x in c] + [(0, x) for x in t]
    out = occ.addThruSections(wires, makeSolid=True, makeRuled=LOFT_RULED)
    vols = [t for d, t in out if d == 3]
    if len(vols) != 1:
        raise RuntimeError(f"лофт пера: {out}")
    occ.remove(junk, recursive=True)          # сплайны и точки сечений (провода — свой счёт тегов, не трогаем)
    # огибающая: r_h − EPS ≤ r ≤ r_корпуса(x); корпус — цилиндр r_m + H2/2 до входной кромки периферийного сечения (x_a), конус до
    # выходной (x_b, r_m + H3/2 = Dtip/2 меты), дальше цилиндр Dtip/2
    xa, xb = lay["x_a"] * 1e3, lay["x_b"] * 1e3
    ra, rb = (lay["rm"] + lay["H2"] / 2) * 1e3, (lay["rm"] + lay["H3"] / 2) * 1e3
    xs = np.concatenate([p[:, 0] for _, p in secs]) * 1e3
    x_lo, x_hi = min(float(xs.min()), xa) - 20.0, max(float(xs.max()), xb) + 20.0
    r_in = lay["rh"] * 1e3 - EPS_ROOT_MM
    env = _revolve(occ, [(x_lo, r_in), (x_hi, r_in), (x_hi, rb), (xb, rb), (xa, ra), (x_lo, ra)])
    out, _ = occ.intersect([(3, vols[0])], [(3, env)])
    vols = [t for d, t in out if d == 3]
    if len(vols) != 1:
        raise RuntimeError(f"обрезка пера: {out}")
    return vols[0], dict(x_a=xa, x_b=xb, r_a=ra, r_b=rb)


def _faces_of(gm, vols):
    out = gm.getBoundary([(3, v) for v in vols], combined=False, oriented=False, recursive=False)
    return sorted({abs(t) for d, t in out if d == 2})


def _edges_of(gm, faces):
    out = gm.getBoundary([(2, f) for f in faces], combined=False, oriented=False, recursive=False)
    return sorted({abs(t) for d, t in out if d == 1})


def _edge_points(gm, t, n=N_EDGE):
    lo, hi = gm.getParametrizationBounds(1, t)
    u = np.linspace(lo[0], hi[0], n)
    return np.asarray(gm.getValue(1, t, u)).reshape(-1, 3)


def edge_rmax(gm, vols):
    """наибольший радиус тела — по рёбрам его граней (N_EDGE точек на ребро; рамка OCC завышает)"""
    rmax = 0.0
    for t in _edges_of(gm, _faces_of(gm, vols)):
        P = _edge_points(gm, t)
        rmax = max(rmax, float(np.hypot(P[:, 1], P[:, 2]).max()))
    return rmax


def casing_r(x, cone):
    """радиус корпуса, мм: цилиндр r_a до x_a, конус до (x_b, r_b), цилиндр r_b"""
    return np.interp(x, [cone["x_a"], cone["x_b"]], [cone["r_a"], cone["r_b"]])


def _groups(angs, zt):
    """число групп углов с разрывом больше половины шага"""
    if not angs:
        return 0
    a = np.sort(np.mod(angs, 2 * math.pi))
    gaps = np.diff(np.r_[a, a[0] + 2 * math.pi])
    return int((gaps > math.pi / zt).sum())


def count_blades(gm, vols, lay, cone):
    """лопаток на теле, два способа: (1) связные группы граней выше втулки (общие рёбра; полка и обод — ниже r_h + 0,5 мм —
    в счёт не входят); (2) торцы перьев — грани на поверхности корпуса, группы по углу (разрыв больше половины шага). Группы
    граней по углу для (1) не годятся: у пера турбины с большим поворотом окружной размах больше половины шага"""
    rh = lay["rh"] * 1e3
    sel, edges, angs_tip = [], {}, []
    for f in _faces_of(gm, vols):
        E = _edges_of(gm, [f])
        P = np.vstack([_edge_points(gm, t, 21) for t in E])
        rr = np.hypot(P[:, 1], P[:, 2])
        if rr.max() <= rh + 0.5:
            continue
        sel.append(f)
        edges[f] = E
        if np.abs(rr - casing_r(P[:, 0], cone)).max() < 0.05:
            th = np.arctan2(P[:, 2], P[:, 1])
            angs_tip.append(math.atan2(np.sin(th).mean(), np.cos(th).mean()))
    parent = {f: f for f in sel}

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    owner = {}
    for f in sel:
        for t in edges[f]:
            if t in owner:
                parent[find(f)] = find(owner[t])
            else:
                owner[t] = f
    return len({find(f) for f in sel}), _groups(angs_tip, lay["zt"])


def _gmsh_start(name):
    import gmsh
    if not gmsh.isInitialized():
        gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setNumber("Geometry.ToleranceBoolean", TOL_BOOL_MM)
    gmsh.clear()
    gmsh.model.add(name)
    return gmsh


def _purge(occ, gm, vols):
    """свободные грани, рёбра и точки (исходные контуры вращения, остатки построения) — из модели: иначе они уходят в STEP
    отдельными изделиями сборки"""
    faces = set(_faces_of(gm, vols))
    edges = set(_edges_of(gm, sorted(faces)))
    pts = {abs(t) for d, t in gm.getBoundary([(1, c) for c in sorted(edges)], combined=False, oriented=False) if d == 0}
    junk = ([(2, t) for _, t in gm.getEntities(2) if t not in faces] + [(1, t) for _, t in gm.getEntities(1) if t not in edges]
            + [(0, t) for _, t in gm.getEntities(0) if t not in pts])
    if junk:
        occ.remove(junk)
        occ.synchronize()
    return len(junk)


def _normalize_step(txt, name):
    """время записи и счётчик переводчика OCC в процессе («… translator 7.8 2» у второй записи) — постоянные: md5 повторяем"""
    head, sep, body = txt.partition("ENDSEC;")
    head = re.sub(r"FILE_NAME\('([^']*)','[^']*'", lambda m_: f"FILE_NAME('{name}','{STEP_STAMP}'", head, count=1)
    body = re.sub(r"Open CASCADE STEP translator (\d+\.\d+) \d+(?:\.\d+)*", r"Open CASCADE STEP translator \1", body)
    return head + sep + body


def build_stage(lay, step_path=None, keep_open=False):
    """тело ступени: тело вращения (полотно, замок, шейка, полка) + z перьев, слияние; проверки; STEP. Возврат: словарь ступени"""
    t0 = time.time()
    gmsh = _gmsh_start(f"stage{lay['stage']}")
    occ, gm = gmsh.model.occ, gmsh.model
    prof, dzone = axisym_profile(lay)
    body = _revolve(occ, prof)
    blade, cone = build_blade(occ, lay)
    occ.synchronize()
    v_blade1 = occ.getMass(3, blade)
    r_blade = edge_rmax(gm, [blade])
    v_body = occ.getMass(3, body)
    # заход корня пера в полку (обод): пересечение копий — для баланса объёма слияния
    ov, _ = occ.intersect(occ.copy([(3, blade)]), occ.copy([(3, body)]))
    occ.synchronize()
    v_ov = sum(occ.getMass(3, t) for d, t in ov if d == 3)
    occ.remove(ov, recursive=True)
    # соседние перья не пересекаются (иначе объём по включению — исключению неверен)
    c1 = occ.copy([(3, blade)])
    occ.rotate(c1, 0, 0, 0, 1, 0, 0, 2 * math.pi / lay["zt"])
    bb, _ = occ.intersect(occ.copy([(3, blade)]), c1)
    occ.synchronize()
    v_bb = sum(occ.getMass(3, t) for d, t in bb if d == 3)
    occ.remove(bb, recursive=True)
    copies = [blade]
    for i in range(1, lay["zt"]):
        c = occ.copy([(3, blade)])
        occ.rotate(c, 0, 0, 0, 1, 0, 0, 2 * math.pi * i / lay["zt"])
        copies.append(c[0][1])
    out, _ = occ.fuse([(3, body)], [(3, c) for c in copies])
    occ.synchronize()
    vols = [t for d, t in out if d == 3]
    n_junk = _purge(occ, gm, vols)
    v_tot = sum(occ.getMass(3, t) for t in vols)
    v_exp = v_body + lay["zt"] * (v_blade1 - v_ov)      # объём тела ступени: включение — исключение (перья не пересекаются)
    r_max = edge_rmax(gm, vols)
    n_grp, n_tip = count_blades(gm, vols, lay, cone)
    v_dz = pappus_volume(dzone)                         # зона диска: полотно + замок (ρ диска)
    m_cad = lay["rho_disk"] * v_dz * 1e-9 + lay["rho_blade"] * (v_exp - v_dz) * 1e-9
    d_mass = m_cad / lay["m_stage_model"] - 1
    d_tip = r_max / (lay["r_tip"] * 1e3) - 1
    m_solid = lay["m_disk_model"] + lay["zt"] * lay["m_blade_solid_model"]
    res = dict(stage=lay["stage"], zt=lay["zt"], cooled=lay["cooled"], inserted=lay["inserted"], alloy_blade=lay["alloy_blade"],
               rho_blade=lay["rho_blade"], rho_disk=lay["rho_disk"], n_volumes=len(vols),
               r_tip_meta_mm=lay["r_tip"] * 1e3, r_max_mm=r_max, r_max_blade_mm=r_blade, d_tip_rel=d_tip,
               r_hub_mm=lay["rh"] * 1e3, r_mid_tip_model_mm=(lay["rh"] + lay["Hr"]) * 1e3, casing=cone,
               blades_by_faces=n_grp, blades_by_tip_face=n_tip,
               volume_mm3=v_exp, volume_fused_occ_mm3=v_tot, d_volume_rel=v_tot / v_exp - 1, volume_body_mm3=v_body,
               d_volume_body_pappus_rel=v_body / pappus_volume(prof) - 1,
               volume_disk_zone_mm3=v_dz, volume_blade1_mm3=v_blade1, volume_root_overlap_mm3=v_ov, volume_adjacent_blades_mm3=v_bb,
               n_purged=n_junk,
               m_cad_kg=m_cad, m_model_kg=lay["m_stage_model"], d_mass_rel=d_mass,
               m_model_solid_blades_kg=m_solid, d_mass_solid_rel=m_cad / m_solid - 1,
               parts=dict(web_cad_kg=lay["rho_disk"] * pappus_volume(axisym_profile(dict(lay, inserted=False))[0]) * 1e-9,
                          web_model_kg=lay["m_web_model"], blade1_cad_kg=lay["rho_blade"] * v_blade1 * 1e-9, blade1_model_kg=lay["m_blade_model"],
                          blade1_model_solid_kg=lay["m_blade_solid_model"],
                          d_blade1_solid_rel=lay["rho_blade"] * v_blade1 * 1e-9 / lay["m_blade_solid_model"] - 1, hollow_model=lay["hollow"]),
               checks=dict(one_body=len(vols) == 1, volume_balance=abs(v_tot / v_exp - 1) <= TOL_VOL,
                           blades_disjoint=v_bb <= 1e-6 * v_blade1, tip=abs(d_tip) <= TOL_TIP,
                           blades=(n_grp == lay["zt"] and n_tip == lay["zt"]), mass=abs(d_mass) <= TOL_MASS),
               seconds=None)
    if lay["inserted"]:
        res["rim"] = {k: lay[k] * 1e3 for k in ("r_live", "h_ft", "r_ft", "t_plat", "w_plat", "w_neck", "w_dz")}
        res["rim"].update(scale=lay["scale"], m_dz_model_kg=lay["m_dz_model"], m_plat_neck_model_kg=lay["m_pn_model"],
                          m_plat_kg=lay["m_plat"], m_neck_kg=lay["m_neck"])
    res["passed"] = all(res["checks"].values())
    if step_path:
        os.makedirs(os.path.dirname(os.path.abspath(step_path)), exist_ok=True)
        tmp = step_path + ".tmp.step"
        with _quiet():
            gmsh.write(tmp)
        txt = _normalize_step(open(tmp, encoding="latin-1").read(), os.path.basename(step_path))
        os.remove(tmp)
        with open(step_path, "w", encoding="latin-1", newline="") as f:
            f.write(txt)
        n_prod = len(re.findall(r"=\s*PRODUCT\(", txt))
        res.update(step=os.path.basename(step_path), step_bytes=os.path.getsize(step_path), step_md5=md5(step_path), step_products=n_prod)
        res["checks"]["step_one_product"] = n_prod == 1
        res["passed"] = all(res["checks"].values())
    res["seconds"] = time.time() - t0
    if not keep_open:
        gmsh.clear()
    return res


def md5(path):
    with open(path, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def read_step_checks(path, lay):
    """вторая проверка — по записанному файлу: импорт STEP, одно тело, объём, наибольший радиус, число лопаток"""
    gmsh = _gmsh_start("read")
    occ, gm = gmsh.model.occ, gmsh.model
    with _quiet():
        out = occ.importShapes(path)
    occ.synchronize()
    vols = [t for d, t in out if d == 3]
    v = sum(occ.getMass(3, t) for t in vols)
    r_max = edge_rmax(gm, vols)
    xa, xb = lay["x_a"] * 1e3, lay["x_b"] * 1e3
    cone = dict(x_a=xa, x_b=xb, r_a=(lay["rm"] + lay["H2"] / 2) * 1e3, r_b=(lay["rm"] + lay["H3"] / 2) * 1e3)
    n_grp, n_tip = count_blades(gm, vols, lay, cone)
    gmsh.clear()
    return dict(n_volumes=len(vols), volume_mm3=v, r_max_mm=r_max, blades_by_faces=n_grp, blades_by_tip_face=n_tip)


# =========================================================================== запуск


def occ_version():
    """версия Open CASCADE сборки gmsh (gmsh -info); None — если программы gmsh нет"""
    import subprocess
    try:
        txt = subprocess.run(["gmsh", "-info"], capture_output=True, text=True, timeout=30).stdout
    except (OSError, subprocess.SubprocessError):
        return None
    m = re.search(r"OCC version\s*:\s*(\S+)", txt)
    return m.group(1) if m else None


def _basis_leader():
    try:
        d = json.load(open(BASIS, encoding="utf-8"))
    except OSError:
        return None
    c = d.get("cast_leader") or {}
    return dict(cast_leader=c.get("id"), eff_el_pct=c.get("eff_el_pct"), basis_file=os.path.basename(BASIS))


def run(eid, stages=None, out_dir=None, write_step=True, meta_path=None):
    import gmsh
    e = load_elite(eid)
    r = model_geometry(e)
    nst = int(r["meta"]["nst"])
    stages = stages or list(range(1, nst + 1))
    out_dir = out_dir or os.path.join(CAD_DIR, eid)
    rows = []
    for k in stages:
        lay = stage_layout(e, r, k)
        path = os.path.join(out_dir, f"{eid}_stage{k}.step") if write_step else None
        res = build_stage(lay, step_path=path)
        if path:
            res["reread"] = read_step_checks(path, lay)
            rr = res["reread"]
            rr["d_volume_rel"] = rr["volume_mm3"] / res["volume_mm3"] - 1          # интегрирование OCC по импорту — тот же шум
            res["checks"]["reread"] = bool(rr["n_volumes"] == 1 and abs(rr["d_volume_rel"]) <= TOL_VOL
                                           and abs(rr["r_max_mm"] / (lay["r_tip"] * 1e3) - 1) <= TOL_TIP
                                           and rr["blades_by_faces"] == lay["zt"] and rr["blades_by_tip_face"] == lay["zt"])
            res["passed"] = all(res["checks"].values())
        rows.append(res)
        print(f"ступень {k}: тел {res['n_volumes']}, r_max {res['r_max_mm']:.3f} мм (Dtip/2 {res['r_tip_meta_mm']:.3f}, "
              f"{res['d_tip_rel'] * 100:+.3f} %), лопаток {res['blades_by_faces']}/{res['blades_by_tip_face']} (zt {lay['zt']}), "
              f"масса CAD {res['m_cad_kg']:.3f} кг / модель {res['m_model_kg']:.3f} ({res['d_mass_rel'] * 100:+.2f} %), "
              f"баланс объёма {res['d_volume_rel']:+.1e}, "
              f"{res.get('step_bytes', 0) / 1e6:.2f} МБ, {res['seconds']:.0f} с — {'проходит' if res['passed'] else 'НЕ проходит'}")
    if gmsh.isInitialized():
        gmsh.finalize()
    tot = sum(x.get("step_bytes", 0) for x in rows)
    full = sorted(x["stage"] for x in rows) == list(range(1, nst + 1))
    m_cad = sum(x["m_cad_kg"] for x in rows) if full else None
    vpath = verdict_of(eid)
    meta = dict(
        title=f"CAD турбины v2: {eid}, ступени — диск и лопатки одним телом (STEP, мм)",
        status="оценка уровня облика: геометрия модели turb_v2 (средняя линия, сечения NACA), замок не рисуется; не чертёж",
        date="2026-12-06", id=eid, profile=e["profile"], cls=e["cls"], nst=nst, route=r["meta"]["route"], parts=int(r["meta"]["parts"]),
        mass_model_kg=float(r["meta"]["mass_kg"]), mass_cad_kg=m_cad,
        d_mass_total_rel=(m_cad / float(r["meta"]["mass_kg"]) - 1) if full else None,
        model_hash=T2.model_hash(), verdict=os.path.basename(vpath), verdict_sha256=hashlib.sha256(open(vpath, "rb").read()).hexdigest(),
        basis_leader=_basis_leader(),
        tools=dict(gmsh=gmsh.__version__, occ=occ_version(), step_stamp=STEP_STAMP),
        rules=dict(tol_tip=TOL_TIP, tol_mass=TOL_MASS, tol_vol=TOL_VOL, tol_bool_mm=TOL_BOOL_MM, n_web_step=N_WEB_STEP,
                   eps_root_mm=EPS_ROOT_MM, ext_root_mm=EXT_ROOT_MM, ext_tip_mm=EXT_TIP_MM,
                   t_plat_mm_at_s1=T_PLAT_MM, plat_over_mm=PLAT_OVER_MM, fill_dz=T2.FILL_DZ, k_pn=T2.K_PN, loft_ruled=LOFT_RULED,
                   mass=("проверка: |масса CAD / (m_disk + zt·m_blade модели) − 1| ≤ tol_mass на ступень. Модель: m_disk = полотно "
                         "(disk1d.mass_inertia по h_eff) + замок FILL_DZ·2π·r·h_ft·w_rim·ρ_диска + z·K_PN·ρ_лоп·c²·шаг (полки и "
                         "шейки); перо — m_blade (у охлаждаемого — с полостью). CAD: объём по зонам × плотность — полотно (тело "
                         "вращения того же профиля, каждая n_web_step-я точка) и замок (кольцо шириной FILL_DZ·w_rim) — ρ диска; полка "
                         "(толщина T_PLAT·s, ширина по корневому сечению + 2·PLAT_OVER), шейка (ширина из остатка массы полок и шеек "
                         "модели) и перо — ρ лопатки; полость охлаждаемого пера не вырезана (справочно — против сплошного пера, "
                         "d_mass_solid_rel). Тело вращения повторяет массу модели по построению, проверка содержательна для перьев"),
                   tip=("наибольший радиус по рёбрам тела (N_EDGE точек на ребро) против Dtip/2 меты = (Dm + H3)/2: сечения "
                        "навёрнуты на свои цилиндры, периферия обрезана конусом корпуса (x_a, r_m + H2/2) → (x_b, r_m + H3/2)"),
                   blades="связные группы граней выше втулки и торцы перьев на конусе корпуса — оба равны zt",
                   volume="V_слияния = V_тела вращения + zt·(V_пера − V_захода корня в полку) в пределах tol_vol"),
        stages=rows, step_total_bytes=tot, step_limit_mb=STEP_LIMIT_MB,
        step_in_repo=bool(write_step and full and tot <= STEP_LIMIT_MB * 1e6),
        step_note=(None if not write_step else ("STEP в репозитории (cad/)" if full and tot <= STEP_LIMIT_MB * 1e6 else
                   f"STEP {tot / 1e6:.1f} МБ больше {STEP_LIMIT_MB:.0f} МБ — в репозитории только скрипт и эти метаданные; файлы "
                   "пересобираются командой regenerate, совпадение — по step_md5 ступеней (те же gmsh и OCC)")),
        regenerate=f"cd routes/gtu/evo/blades && python3 turb_v2_cad.py --id {eid}",
        passed=all(x["passed"] for x in rows))
    if meta_path:
        with open(meta_path, "w", encoding="utf-8") as f:
            json.dump(_clean(meta), f, ensure_ascii=False, indent=1)
            f.write("\n")
    return meta


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        v = float(o)
        return None if not math.isfinite(v) else float(f"{v:.10g}")
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--id", default=None, help="элита (по умолчанию — литой лидер turb_v2_frame3_basis_KV-3.json)")
    ap.add_argument("--stages", type=int, nargs="*", default=None)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--meta", default=None, help="файл метаданных (по умолчанию turb_v2_cad_<id>.json рядом со скриптом)")
    ap.add_argument("--no-step", action="store_true", help="только проверки, без STEP")
    a = ap.parse_args(argv)
    eid = a.id or leader_id()
    meta_path = a.meta or os.path.join(HERE, f"turb_v2_cad_{eid}.json")
    meta = run(eid, stages=a.stages, out_dir=a.out_dir, write_step=not a.no_step, meta_path=meta_path)
    print(f"STEP всего {meta['step_total_bytes'] / 1e6:.2f} МБ (предел {STEP_LIMIT_MB} МБ: "
          f"{'в репозиторий' if meta['step_in_repo'] else 'только скрипт и метаданные'}); → {os.path.relpath(meta_path, HERE)}")
    return 0 if meta["passed"] else 2


if __name__ == "__main__":
    sys.exit(main())
