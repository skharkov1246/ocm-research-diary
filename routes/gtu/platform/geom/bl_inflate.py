#!/usr/bin/env python3
"""Пристенный призматический слой для сетки одного канала колеса (SU2; тетраэдры impeller.py / frame3_geom.py).

Почему не средствами Gmsh (проверено на Gmsh 4.15.2, scripts/gmsh_native_test.py): поле BoundaryLayer — только
2D (есть CurvesList, нет SurfacesList); у ядра OCC нет extrudeBoundaryLayer; geo.extrudeBoundaryLayer по
сетке грани OCC строит слой призм, но тетраэдры объёма по-прежнему заполняют всю область (слой не вырезается
из неё) — смежные грани (вход, выход, периодические, покрышка) пришлось бы перестраивать заново, и
периодичность узел в узел терялась бы.

Метод — «раздувание» готовой сетки:
  * поверхностная сетка стенок (по умолчанию blade и hub, вариант — и shroud) выдавливается по нормалям
    узлов n слоями призм: шаги c·h1·g^k, k = 0..n-1 (h1 — первый шаг, g — рост, c ≤ 1 — местный множитель);
  * тетраэдрическая сетка отодвигается от стенки на толщину стопки: в тетраэдрах узел стенки заменяется
    верхним узлом своей стопки, внутренние узлы сдвигаются гладким полем (гармоническое продолжение по графу
    сетки на K рёбер от стенки, дальше смещение 0);
  * узлы стенки и смещаемые узлы на гранях без слоя (вход, выход, периодические, покрышка без слоя) скользят
    по своей поверхности (проекция на касательную плоскость, на ребре двух граней — по линии ребра);
    у периодической пары (periodic_2 = поворот periodic_1) направление и смещение второго узла — поворот
    первого, поэтому периодичность узел в узел сохраняется;
  * c < 1 там, где стопка не помещается (радиальный зазор, кромки, узкие места): сначала по высоте соседей, затем
    итерациями — пока у всех тетраэдров и призм масштабированный якобиан не станет выше порога;
  * боковые грани стопок на краю стенки (стык со входом, выходом, периодическими гранями, покрышкой без слоя)
    — четырёхугольники в маркере той грани. Маркеры и их имена прежние.

Запуск: python bl_inflate.py --su2 passage.su2 --json impeller.json --out passage_bl.su2 [--walls blade,hub]
Сетки и выводы — вне репозитория.
"""
import argparse
import gzip
import json
import math
import os
import sys
import time
import warnings
from itertools import islice

import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore", category=DeprecationWarning)

MARKERS = ("inlet", "outlet", "hub", "shroud", "blade", "periodic_1", "periodic_2")
NNODE = {3: 2, 5: 3, 9: 4, 10: 4, 12: 8, 13: 6, 14: 5}
NAME = {5: "tri", 9: "quad", 10: "tet", 13: "prism", 12: "hex", 14: "pyramid"}

# параметры по уровням (принятые; y+ - оценка y_plus_estimate, см. README узла)
LEVEL_BL = {
    "coarse": dict(h1=10e-6, growth=1.2, layers=15),
    "medium": dict(h1=5e-6, growth=1.2, layers=20),
    "fine": dict(h1=2e-6, growth=1.2, layers=25),
}


# ----------------------------------------------------------------------------- чтение и запись SU2 (ASCII)
def _typed_block(fh, n, has_index):
    lines = list(islice(fh, n))
    if len(lines) != n:
        raise ValueError("файл SU2 оборван")
    typ = np.fromiter((int(ln[:ln.index(" ")]) for ln in lines), dtype=np.int16, count=n)
    out = {}
    for t in np.unique(typ):
        sel = np.flatnonzero(typ == t)
        k = NNODE[int(t)]
        txt = "".join(lines[i] for i in sel) if len(sel) < n else "".join(lines)
        arr = np.fromstring(txt, dtype=np.int64, sep=" ")
        ncol = 1 + k + (1 if has_index else 0)
        if arr.size != len(sel) * ncol:  # индекс элемента в маркерах бывает не у всех писателей
            ncol = arr.size // len(sel)
        out[int(t)] = arr.reshape(len(sel), ncol)[:, 1:1 + k]
    return out


def read_su2(path):
    """ASCII SU2 (можно .gz): X (N,3), elems {тип VTK: связность}, markers {имя: {тип: связность}}"""
    out = {"markers": {}, "elems": {}, "marker_order": []}
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("NDIME="):
                out["ndime"] = int(s.split("=")[1])
            elif s.startswith("NELEM="):
                out["elems"] = _typed_block(fh, int(s.split("=")[1].split()[0]), True)
            elif s.startswith("NPOIN="):
                n = int(s.split("=")[1].split()[0])
                arr = np.fromstring("".join(islice(fh, n)), dtype=float, sep=" ")
                arr = arr.reshape(n, arr.size // n)
                if arr.shape[1] > 3 and not np.array_equal(arr[:, 3].astype(np.int64), np.arange(n)):
                    raise ValueError("узлы SU2 не по порядку индексов")
                out["X"] = np.ascontiguousarray(arr[:, :3])
            elif s.startswith("MARKER_TAG="):
                tag = s.split("=", 1)[1].strip()
                n = int(next(fh).split("=")[1])
                out["markers"][tag] = _typed_block(fh, n, False)
                out["marker_order"].append(tag)
    return out


def write_su2(path, X, elems, markers, marker_order, fmt_x="%.15g"):
    """elems: список (тип VTK, связность); markers: {имя: список (тип, связность)}"""
    op = (lambda p: gzip.open(p, "wt", compresslevel=3)) if path.endswith(".gz") else (lambda p: open(p, "w"))
    ne = sum(len(c) for _, c in elems)
    with op(path) as fh:
        fh.write(f"NDIME= 3\nNELEM= {ne}\n")
        k0 = 0
        for t, c in elems:
            arr = np.column_stack([np.full(len(c), t, np.int64), c, np.arange(k0, k0 + len(c), dtype=np.int64)])
            np.savetxt(fh, arr, fmt="%d")
            k0 += len(c)
        fh.write(f"NPOIN= {len(X)}\n")
        np.savetxt(fh, np.column_stack([X, np.arange(len(X))]), fmt=[fmt_x, fmt_x, fmt_x, "%d"])
        fh.write(f"NMARK= {len(marker_order)}\n")
        for tag in marker_order:
            parts = markers[tag]
            fh.write(f"MARKER_TAG= {tag}\nMARKER_ELEMS= {sum(len(c) for _, c in parts)}\n")
            for t, c in parts:
                if len(c):
                    np.savetxt(fh, np.column_stack([np.full(len(c), t, np.int64), c]), fmt="%d")


# ----------------------------------------------------------------------------- геометрия ячеек
def _rot(angle_deg):
    a = math.radians(angle_deg)
    return np.array([[math.cos(a), -math.sin(a), 0.0], [math.sin(a), math.cos(a), 0.0], [0.0, 0.0, 1.0]])


def tet_quality(X, T):
    """объём со знаком (SU2: (p1-p0)x(p2-p0)·(p3-p0) > 0) и масштабированный якобиан (Verdict, правильный = 1)"""
    p = [X[T[:, k]] for k in range(4)]
    e = {(i, j): p[j] - p[i] for i in range(4) for j in range(4) if i < j}
    V6 = np.einsum("ij,ij->i", np.cross(e[0, 1], e[0, 2]), e[0, 3])
    L = {k: np.linalg.norm(v, axis=1) for k, v in e.items()}
    prod = np.max(np.stack([L[0, 1] * L[0, 2] * L[0, 3], L[0, 1] * L[1, 2] * L[1, 3],
                            L[0, 2] * L[1, 2] * L[2, 3], L[0, 3] * L[1, 3] * L[2, 3]]), axis=0)
    return V6 / 6.0, math.sqrt(2.0) * V6 / prod


def prism_quality(X, P):
    """призма VTK 13 (SU2): основание (0,1,2) смотрит от верха (3,4,5). Масштабированный якобиан - минимум по 6
    углам (у правильной призмы 1), объём - сумма трёх тетраэдров разбиения."""
    p = [X[P[:, k]] for k in range(6)]
    corners = [(0, 2, 1, 3), (1, 0, 2, 4), (2, 1, 0, 5), (3, 4, 5, 0), (4, 5, 3, 1), (5, 3, 4, 2)]
    sj = None
    for a, b, c, d in corners:
        e1, e2, e3 = p[b] - p[a], p[c] - p[a], p[d] - p[a]
        j = np.einsum("ij,ij->i", np.cross(e1, e2), e3) / (
            np.linalg.norm(e1, axis=1) * np.linalg.norm(e2, axis=1) * np.linalg.norm(e3, axis=1))
        sj = j if sj is None else np.minimum(sj, j)
    sj = sj * 2.0 / math.sqrt(3.0)
    vol = 0.0
    for a, b, c, d in ((0, 2, 1, 3), (1, 3, 2, 4), (2, 3, 5, 4)):  # три тетраэдра, ориентированные как у SU2
        vol = vol + np.einsum("ij,ij->i", np.cross(p[b] - p[a], p[c] - p[a]), p[d] - p[a]) / 6.0
    return vol, sj


def _angles(pts):
    """внутренние углы многоугольника (список массивов вершин по порядку), градусы"""
    k = len(pts)
    out = []
    for i in range(k):
        a, b, c = pts[i - 1], pts[i], pts[(i + 1) % k]
        u, v = a - b, c - b
        cs = np.einsum("ij,ij->i", u, v) / (np.linalg.norm(u, axis=1) * np.linalg.norm(v, axis=1))
        out.append(np.degrees(np.arccos(np.clip(cs, -1, 1))))
    return np.stack(out)


def equiangle_skew(X, conn, faces):
    """равноугольная скошенность ячейки: максимум по граням max((θmax-θe)/(180-θe), (θe-θmin)/θe)"""
    sk = np.zeros(len(conn))
    for f in faces:
        ang = _angles([X[conn[:, k]] for k in f])
        te = 60.0 if len(f) == 3 else 90.0
        s = np.maximum((ang.max(0) - te) / (180 - te), (te - ang.min(0)) / te)
        sk = np.maximum(sk, s)
    return sk


TET_FACES = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
PRISM_FACES = ((0, 1, 2), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5))


def _tri_normals(X, tris):
    a, b, c = X[tris[:, 0]], X[tris[:, 1]], X[tris[:, 2]]
    nr = np.cross(b - a, c - a)
    A2 = np.linalg.norm(nr, axis=1)
    return nr / A2[:, None], 0.5 * A2


def _tri_angles(X, tris):
    return np.radians(_angles([X[tris[:, k]] for k in range(3)]))  # (3, m): углы при вершинах 0,1,2


def _sorted_rows_index(A, B):
    """индекс строки A (строки уникальны, узлы отсортированы) для каждой строки B; -1 - нет"""
    na = len(A)
    C = np.vstack([A, B])
    order = np.lexsort(C.T[::-1])
    Cs = C[order]
    same = np.all(Cs[1:] == Cs[:-1], axis=1)
    res = np.full(len(B), -1, dtype=np.int64)
    i = np.flatnonzero(same)
    a_idx, b_idx = order[i], order[i + 1]
    ab = (a_idx < na) & (b_idx >= na)
    res[b_idx[ab] - na] = a_idx[ab]
    ba = (b_idx < na) & (a_idx >= na)
    res[a_idx[ba] - na] = b_idx[ba]
    return res


def inward_normals(X, T, tris):
    """единичная нормаль треугольника границы внутрь области (к противолежащему узлу своего тетраэдра), площадь"""
    F = np.sort(np.concatenate([T[:, [1, 2, 3]], T[:, [0, 2, 3]], T[:, [0, 1, 3]], T[:, [0, 1, 2]]]), axis=1)
    opp = np.concatenate([T[:, 0], T[:, 1], T[:, 2], T[:, 3]])
    # у граничной грани один тетраэдр; внутренние грани повторяются, оставляем уникальные по ключу
    order = np.lexsort(F.T[::-1])
    Fs = F[order]
    dup = np.zeros(len(Fs), bool)
    eq = np.all(Fs[1:] == Fs[:-1], axis=1)
    dup[1:] |= eq
    dup[:-1] |= eq
    keep = order[~dup]
    idx = _sorted_rows_index(F[keep], np.sort(tris, axis=1))
    if (idx < 0).any():
        raise ValueError(f"{int((idx < 0).sum())} граней маркеров не являются гранями единственного тетраэдра")
    o = opp[keep[idx]]
    n, A = _tri_normals(X, tris)
    cen = (X[tris[:, 0]] + X[tris[:, 1]] + X[tris[:, 2]]) / 3.0
    s = np.sign(np.einsum("ij,ij->i", X[o] - cen, n))
    return n * s[:, None], A


# ----------------------------------------------------------------------------- раздувание
def bl_thickness(h1, g, n):
    return h1 * (g ** n - 1) / (g - 1) if g != 1 else h1 * n


def inflate(X, T, markers, walls, h1, g, n, angle_deg, beta=0.8, beta_w=0.3, hops=4, n_smooth=200,
            sj_tet=0.1, sj_prism=0.1, fmax=1.5, dmax=2.0, delta_c=0.25, max_fix=15, c_floor=0.05, n_dsmooth=10,
            cap_mult=1.0, log=print):
    """X (N,3), T (Nt,4) тетраэдры, markers {имя: (m,3) треугольники}. Возвращает словарь с новой сеткой и отчётом."""
    t0 = time.time()
    N = len(X)
    R = _rot(angle_deg)
    nonwall = [k for k in markers if k not in walls]
    for w in walls:
        if w not in markers:
            raise ValueError(f"нет маркера стенки {w}")
    # нормали всех граней границы внутрь
    nrm, area, ang = {}, {}, {}
    for k, tr in markers.items():
        nrm[k], area[k] = inward_normals(X, T, tr)
        ang[k] = _tri_angles(X, tr)
    Wt = np.vstack([markers[w] for w in walls])
    Wn = np.vstack([nrm[w] for w in walls])
    Wang = np.hstack([ang[w] for w in walls])
    is_wall = np.zeros(N, bool)
    is_wall[Wt.ravel()] = True
    wall_nodes = np.flatnonzero(is_wall)
    Nw = len(wall_nodes)
    widx = np.full(N, -1, np.int64)
    widx[wall_nodes] = np.arange(Nw)

    # периодические пары (по всем узлам маркеров), periodic_2 = R periodic_1
    p1n = np.unique(markers["periodic_1"].ravel())
    p2n = np.unique(markers["periodic_2"].ravel())
    dist, j = cKDTree(X[p2n]).query(X[p1n] @ R.T)
    if len(p1n) != len(p2n) or dist.max() > 1e-9 or len(np.unique(j)) != len(j):
        raise ValueError(f"периодические узлы не совпадают поворотом: {len(p1n)}/{len(p2n)}, max {dist.max():.2e}")
    p1, p2 = p1n, p2n[j]
    per_shift_in = float(dist.max())

    # ограничения: нормали граней без слоя в узлах
    nc = np.zeros(N, np.int8)
    m1 = np.zeros((N, 3))
    m2 = np.zeros((N, 3))
    for k in nonwall:
        tr = markers[k]
        S = np.zeros((N, 3))
        for c in range(3):
            S[:, c] = np.bincount(tr.ravel(), weights=np.repeat(nrm[k][:, c] * area[k], 3), minlength=N)
        on = np.linalg.norm(S, axis=1) > 0
        S[on] /= np.linalg.norm(S[on], axis=1)[:, None]
        first = on & (nc == 0)
        second = on & (nc == 1)
        m1[first] = S[first]
        m2[second] = S[second]
        nc[on] += 1
    tline = np.cross(m1, m2)
    tl = np.linalg.norm(tline, axis=1)
    par = (nc == 2) & (tl < 0.1)  # две грани почти касательны - одно ограничение
    nc[par] = 1
    two = nc == 2
    tline[two] /= tl[two][:, None]

    def project(v, idx):
        out = v.copy()
        k1 = nc[idx] == 1
        mm = m1[idx[k1]]
        out[k1] -= np.einsum("ij,ij->i", out[k1], mm)[:, None] * mm
        k2 = nc[idx] == 2
        tt = tline[idx[k2]]
        out[k2] = np.einsum("ij,ij->i", out[k2], tt)[:, None] * tt
        out[nc[idx] >= 3] = 0.0
        return out

    # направление стопки: сумма нормалей стенок с весом-углом при вершине; у периодической пары - с обеих сторон
    S = np.zeros((N, 3))
    for c in range(3):
        S[:, c] = np.bincount(Wt.ravel(), weights=(Wang.T * Wn[:, c][:, None]).ravel(), minlength=N)
    wp = is_wall[p1] & is_wall[p2]
    if (is_wall[p1] != is_wall[p2]).any():
        raise ValueError("узел стенки на periodic_1 без пары-стенки на periodic_2")
    q1, q2 = p1[wp], p2[wp]
    s1 = S[q1] + S[q2] @ R
    S[q1], S[q2] = s1, s1 @ R.T
    d0 = np.zeros((N, 3))
    d0[wall_nodes] = S[wall_nodes] / np.linalg.norm(S[wall_nodes], axis=1)[:, None]

    def min_dot(d):
        md = np.full(N, np.inf)
        for cc in range(3):
            np.minimum.at(md, Wt[:, cc], np.einsum("ij,ij->i", d[Wt[:, cc]], Wn))
        m_ = np.minimum(md[q1], md[q2])
        md[q1] = md[q2] = m_
        return md

    # сглаживание направлений по графу стенки: у острых кромок и в углах поворот стопки распределяется на
    # несколько соседей (иначе боковые грани призм у кромки скошены); видимость - d·n не ниже min(0,7; 0,9 исходной)
    vis0 = min_dot(d0)
    vis_min = np.minimum(0.7, 0.9 * vis0)
    WE0 = np.vstack([Wt[:, [0, 1]], Wt[:, [1, 2]], Wt[:, [0, 2]]])
    Aw = sparse.csr_matrix((np.ones(2 * len(WE0)), (np.r_[WE0[:, 0], WE0[:, 1]], np.r_[WE0[:, 1], WE0[:, 0]])),
                           shape=(N, N))
    Aw.data[:] = 1.0  # повторы рёбер (у двух треугольников) - вес 1
    degw = np.maximum(np.asarray(Aw.sum(1)).ravel(), 1.0)
    n_dsm_rejected = 0
    for _ in range(n_dsmooth):
        avg = (Aw @ d0) / degw[:, None]
        dn = d0.copy()
        dn[wall_nodes] = d0[wall_nodes] + avg[wall_nodes]
        dn[wall_nodes] /= np.linalg.norm(dn[wall_nodes], axis=1)[:, None]
        s1 = dn[q1] + dn[q2] @ R
        s1 /= np.linalg.norm(s1, axis=1)[:, None]
        dn[q1], dn[q2] = s1, s1 @ R.T
        ok = min_dot(dn) >= vis_min
        rej = is_wall & ~ok
        n_dsm_rejected = int(rej.sum())
        dn[rej] = d0[rej]
        d0 = dn
    # наименьший косинус к нормалям примыкающих граней -> множитель толщины в углах (до fmax)
    mind = min_dot(d0)
    mind[~is_wall] = 1.0
    n_sharp = int((mind[wall_nodes] < 0.2).sum())
    f = 1.0 / np.clip(mind, 1.0 / fmax, 1.0)
    v = project(d0[wall_nodes], wall_nodes)
    pv = np.einsum("ij,ij->i", v, v)
    D = np.zeros((N, 3))
    with np.errstate(divide="ignore", invalid="ignore"):
        Dw = f[wall_nodes][:, None] * v / pv[:, None]
    mag = np.linalg.norm(Dw, axis=1)
    bad = ~np.isfinite(mag) | (pv < 1e-6)
    if bad.any():
        raise ValueError(f"{int(bad.sum())} узлов стенки без допустимого направления (зажаты ограничениями)")
    capped = mag > dmax
    Dw[capped] *= (dmax / mag[capped])[:, None]
    D[wall_nodes] = Dw
    D[q2] = D[q1] @ R.T
    Dn = np.zeros((N, 3))
    Dn[wall_nodes] = D[wall_nodes] / np.linalg.norm(D[wall_nodes], axis=1)[:, None]

    H = bl_thickness(h1, g, n)
    s_k = np.array([bl_thickness(h1, g, k) for k in range(n + 1)])  # s_0 = 0 ... s_n = H

    # рёбра сетки (граф) и смежность стенок
    E = np.vstack([T[:, [a, b]] for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))])
    E.sort(axis=1)
    E = np.unique(E[:, 0] * N + E[:, 1])
    E = np.column_stack([E // N, E % N])
    A = sparse.csr_matrix((np.ones(2 * len(E)), (np.r_[E[:, 0], E[:, 1]], np.r_[E[:, 1], E[:, 0]])), shape=(N, N))
    deg = np.asarray(A.sum(1)).ravel()
    WE = np.vstack([Wt[:, [0, 1]], Wt[:, [1, 2]], Wt[:, [0, 2]]])
    WE.sort(axis=1)
    WEk, WEc = np.unique(WE[:, 0] * N + WE[:, 1], return_counts=True)
    wedges = np.column_stack([WEk // N, WEk % N])
    surf_nb = set(WEk.tolist()) if Nw < 2_000_000 else None

    # 1) предварительный c по высоте узлов «впереди» стопки
    c = np.ones(N)
    i_, j_ = np.r_[E[:, 0], E[:, 1]], np.r_[E[:, 1], E[:, 0]]
    sel = is_wall[i_]
    i_, j_ = i_[sel], j_[sel]
    dv = X[j_] - X[i_]
    L = np.linalg.norm(dv, axis=1)
    proj = np.einsum("ij,ij->i", dv, Dn[i_])
    keyij = np.minimum(i_, j_) * N + np.maximum(i_, j_)
    on_surface = np.isin(keyij, WEk)  # соседи по треугольнику стенки - не препятствие
    front = (proj > 0.5 * L) & ~on_surface
    # сосед, который сам не может уйти вдоль стопки (стенка или узел грани, чья касательная её не пропускает), -
    # «жёсткое» препятствие: стопке достаётся beta_w его высоты (две стенки зазора делят его пополам с запасом)
    hard = is_wall[j_] | (nc[j_] > 0)  # узлы граней без слоя сдвигаются только вдоль своей грани от края стенки
    # cap_mult > 1: узлы «впереди» сами уходят на долю стопки (гармоническое смещение на hops рёбер), поэтому
    # мягкий предел можно ослабить; жёсткие препятствия (стенки, грани без слоя) - всегда beta_w
    lim = np.where(hard, beta_w, beta * cap_mult) * proj
    mag_i = np.linalg.norm(D[i_], axis=1)
    cap = np.full(N, np.inf)
    np.minimum.at(cap, i_[front], lim[front] / (H * mag_i[front]))
    c = np.minimum(1.0, cap)
    c[~is_wall] = 0.0

    def smooth_c(c):
        c = c.copy()
        for _ in range(60):
            old = c.copy()
            np.minimum.at(c, wedges[:, 0], c[wedges[:, 1]] + delta_c)
            np.minimum.at(c, wedges[:, 1], c[wedges[:, 0]] + delta_c)
            m = np.minimum(c[q1], c[q2])
            c[q1] = c[q2] = m
            if np.array_equal(c, old):
                break
        return c

    # число рёбер до стенки; свободные узлы - 1..hops
    hop = np.full(N, 10 ** 6)
    hop[is_wall] = 0
    front_m = is_wall.astype(float)
    for h in range(1, hops + 1):
        reach = (A @ front_m) > 0
        new = reach & (hop > h)
        hop[new] = h
        front_m = (hop <= h).astype(float)
    hp = np.minimum(hop[p1], hop[p2])
    hop[p1] = hop[p2] = hp
    free = (hop >= 1) & (hop <= hops)
    free_idx = np.flatnonzero(free)
    cons_free = free_idx[nc[free_idx] > 0]
    int_free = free_idx[nc[free_idx] == 0]
    # граф рёбер граней без слоя: узел такой грани усредняется только по соседям на ней (и по узлам края стенки)
    BE = np.vstack([markers[k][:, [a, b]] for k in nonwall for a, b in ((0, 1), (1, 2), (0, 2))])
    BE.sort(axis=1)
    BE = np.unique(BE[:, 0] * N + BE[:, 1])
    BE = np.column_stack([BE // N, BE % N])
    As = sparse.csr_matrix((np.ones(2 * len(BE)), (np.r_[BE[:, 0], BE[:, 1]], np.r_[BE[:, 1], BE[:, 0]])), shape=(N, N))
    deg_s = np.maximum(np.asarray(As.sum(1)).ravel(), 1.0)
    pf = free[p1]
    f1, f2 = p1[pf], p2[pf]

    hist = []
    _, sj0 = tet_quality(X, T)
    best = None
    for it in range(max_fix + 1):
        c = smooth_c(c)
        # 2) поле смещений: на стенке - верх стопки, дальше hops рёбер - 0
        u = np.zeros((N, 3))
        u[wall_nodes] = (c[wall_nodes] * H)[:, None] * D[wall_nodes]
        uw = u[wall_nodes].copy()
        for _ in range(n_smooth):
            un = (A @ u) / deg[:, None]
            us = (As @ u) / deg_s[:, None]
            u[int_free] = un[int_free]
            u[cons_free] = project(us[cons_free], cons_free)
            a1 = 0.5 * (u[f1] + u[f2] @ R)
            u[f1], u[f2] = a1, a1 @ R.T
            u[wall_nodes] = uw
        # 3) новая сетка
        Xn = X + u
        Xn[wall_nodes] = X[wall_nodes]
        lay = [X[wall_nodes] + (c[wall_nodes] * s_k[k])[:, None] * D[wall_nodes] for k in range(1, n + 1)]
        Xall = np.vstack([Xn] + lay)
        top = np.arange(N, dtype=np.int64)
        top[wall_nodes] = N + (n - 1) * Nw + np.arange(Nw)
        Tn = top[T]
        V, sj = tet_quality(Xall, Tn)
        # призмы: основание ориентировано от слоя (нормаль внутрь области развёрнута)
        base = Wt.copy()
        nb_, _ = _tri_normals(X, base)
        flip = np.einsum("ij,ij->i", nb_, Wn) > 0  # (b-a)x(c-a) смотрит в область -> переставить
        base[flip] = base[flip][:, [0, 2, 1]]
        lid = lambda k, nodes: nodes if k == 0 else N + (k - 1) * Nw + widx[nodes]  # noqa: E731
        Pr = np.vstack([np.column_stack([lid(k, base[:, 0]), lid(k, base[:, 1]), lid(k, base[:, 2]),
                                         lid(k + 1, base[:, 0]), lid(k + 1, base[:, 1]), lid(k + 1, base[:, 2])])
                        for k in range(n)])
        Vp, sjp = prism_quality(Xall, Pr)
        bad_t = (V <= 0) | (sj < np.minimum(sj_tet, 0.5 * sj0))  # порог - не хуже половины исходного
        bad_p = (Vp <= 0) | (sjp < sj_prism)
        rec = dict(iter=it, tets_bad=int(bad_t.sum()), tets_neg=int((V <= 0).sum()), prisms_bad=int(bad_p.sum()),
                   prisms_neg=int((Vp <= 0).sum()), sj_tet_min=float(sj.min()), sj_prism_min=float(sjp.min()),
                   c_min=float(c[wall_nodes].min()), c_p01=float(np.percentile(c[wall_nodes], 1)),
                   c_median=float(np.median(c[wall_nodes])), n_c_below_1=int((c[wall_nodes] < 0.999).sum()))
        hist.append(rec)
        log(f"  проход {it}: тетраэдры плохих {rec['tets_bad']} (с объёмом <= 0: {rec['tets_neg']}), призмы плохих "
            f"{rec['prisms_bad']} (<= 0: {rec['prisms_neg']}); sJ min тетр./призм {rec['sj_tet_min']:.3f}/"
            f"{rec['sj_prism_min']:.3f}; c min/1%/медиана {rec['c_min']:.3f}/{rec['c_p01']:.3f}/{rec['c_median']:.3f}")
        if not bad_t.any() and not bad_p.any():
            break
        nb = int(bad_t.sum() + bad_p.sum())
        if best is None or nb < best[0]:
            best = (nb, it)
        if it == max_fix or it - best[1] >= 3 or (c[wall_nodes] <= c_floor + 1e-12).all():
            break
        # уменьшить c у узлов стенки плохих ячеек (тетраэдр - через исходные номера)
        red = np.zeros(N, bool)
        mark = np.zeros(N)
        mark[T[bad_t].ravel()] = 1.0
        for _ in range(2):  # смещение узлов плохого тетраэдра задают стенки на 1-2 ребра вокруг
            mark = np.maximum(mark, (A @ mark > 0).astype(float))
        red |= (mark > 0) & is_wall

        pbn = np.where(Pr[bad_p] < N, Pr[bad_p], wall_nodes[(Pr[bad_p] - N) % Nw])
        red[pbn.ravel()] = True

        rq = red[q1] | red[q2]
        red[q1] |= rq
        red[q2] |= rq
        rw = red & is_wall
        c[rw] = np.maximum(c[rw] * 0.7, np.minimum(c[rw], c_floor))
    t_inf = time.time() - t0

    # 4) маркеры: стенки - основание (исходные узлы); без слоя - треугольники с заменой узлов + боковые четырёхугольники
    free_edges = wedges[WEc == 1]
    fe_key = free_edges[:, 0] * N + free_edges[:, 1]
    out_markers = {}
    quads_total = 0
    for k in markers:
        tr = markers[k]
        if k in walls:
            out_markers[k] = [(5, tr)]
            continue
        trn = top[tr]
        # рёбра этого маркера, совпадающие со свободными рёбрами стенки
        parts = [(5, trn)]
        qs = []
        for a, b in ((0, 1), (1, 2), (2, 0)):
            ea, eb = tr[:, a], tr[:, b]
            key = np.minimum(ea, eb) * N + np.maximum(ea, eb)
            hit = np.isin(key, fe_key)
            if not hit.any():
                continue
            ia, ib = ea[hit], eb[hit]  # треугольник обходит ребро ia -> ib; полоса обходит его в обратную сторону
            for kk in range(n):
                qs.append(np.column_stack([lid(kk, ia), lid(kk, ib), lid(kk + 1, ib), lid(kk + 1, ia)]))
        if qs:
            q = np.vstack(qs)
            parts.append((9, q))
            quads_total += len(q)
        out_markers[k] = parts
    n_free_edges = len(free_edges)
    if quads_total != n * n_free_edges:
        raise ValueError(f"боковых граней {quads_total}, ожидалось {n} x {n_free_edges} свободных рёбер стенки")

    first = np.einsum("ij,ij->i", lay[0] - X[wall_nodes], d0[wall_nodes])
    info = dict(walls=list(walls), h1=h1, growth=g, layers=n, thickness_nominal_m=H,
                last_layer_nominal_m=h1 * g ** (n - 1) if n else 0.0, wall_nodes=Nw, wall_triangles=len(Wt),
                free_edges=n_free_edges, lateral_quads=quads_total, prisms=len(Pr), tets=len(Tn),
                nodes=len(Xall), passes=hist, sharp_nodes_mind_below_0_2=n_sharp, d_capped=int(capped.sum()),
                first_layer_normal_m=dict(min=float(first.min()), p01=float(np.percentile(first, 1)),
                                          median=float(np.median(first)), max=float(first.max())),
                c_quantiles={q: float(np.percentile(c[wall_nodes], q)) for q in (0, 1, 5, 25, 50)},
                c_by_wall={w: {q: float(np.percentile(c[np.unique(markers[w])], q)) for q in (0, 5, 50, 95)}
                           for w in walls},
                thickness_by_wall_m={w: {q: float(np.percentile(c[np.unique(markers[w])] * H, q)) for q in (0, 5, 50, 95)}
                                     for w in walls},
                residual_bad=dict(tets=int(bad_t.sum()), prisms=int(bad_p.sum())),
                u_max_m=float(np.linalg.norm(u, axis=1).max()), hops=hops, beta=beta, beta_w=beta_w, cap_mult=cap_mult,
                sj_thresholds=dict(tet=sj_tet, prism=sj_prism), periodic_input_max_m=per_shift_in,
                direction_smoothing=dict(iterations=n_dsmooth, rejected_last=n_dsm_rejected,
                                         visibility_min=float(min_dot(d0)[wall_nodes].min())),
                t_s=round(t_inf, 1))
    return dict(X=Xall, tets=Tn, prisms=Pr, markers=out_markers, info=info, c=c, wall_nodes=wall_nodes)


# ----------------------------------------------------------------------------- проверка записанной сетки
def check_mesh(m, angle_deg, walls, log=print):
    """независимая проверка (по файлу): типы, объёмы, якобианы, скошенность, замкнутость, периодичность, маркеры"""
    X = m["X"]
    N = len(X)
    el = m["elems"]
    out = dict(nodes=N, cells={NAME.get(t, t): int(len(c)) for t, c in el.items()}, markers={})
    for k, parts in m["markers"].items():
        out["markers"][k] = {NAME.get(t, t): int(len(c)) for t, c in parts.items()}
    out["marker_names_ok"] = sorted(m["markers"]) == sorted(MARKERS)
    q = {}
    if 10 in el:
        V, sj = tet_quality(X, el[10])
        sk = equiangle_skew(X, el[10], TET_FACES)
        q["tet"] = dict(n=int(len(V)), vol_min=float(V.min()), n_vol_le0=int((V <= 0).sum()), sj_min=float(sj.min()),
                        sj_p001=float(np.percentile(sj, 0.1)), n_sj_lt_0_1=int((sj < 0.1).sum()),
                        skew_max=float(sk.max()), skew_p999=float(np.percentile(sk, 99.9)),
                        n_skew_gt_0_9=int((sk > 0.9).sum()), n_skew_gt_0_95=int((sk > 0.95).sum()))
    if 13 in el:
        Vp, sjp = prism_quality(X, el[13])
        skp = equiangle_skew(X, el[13], PRISM_FACES)
        P = el[13]
        hgt = np.linalg.norm(X[P[:, 3]] - X[P[:, 0]], axis=1)
        lat = np.linalg.norm(X[P[:, 1]] - X[P[:, 0]], axis=1)
        q["prism"] = dict(n=int(len(Vp)), vol_min=float(Vp.min()), n_vol_le0=int((Vp <= 0).sum()),
                          sj_min=float(sjp.min()), sj_p001=float(np.percentile(sjp, 0.1)),
                          n_sj_lt_0_1=int((sjp < 0.1).sum()), skew_max=float(skp.max()),
                          skew_p999=float(np.percentile(skp, 99.9)), n_skew_gt_0_9=int((skp > 0.9).sum()),
                          n_skew_gt_0_95=int((skp > 0.95).sum()),
                          aspect_max=float((lat / hgt).max()), aspect_median=float(np.median(lat / hgt)))
    out["quality"] = q
    # замкнутость: каждая грань - у 1 или 2 ячеек; грани с одной ячейкой = грани маркеров, без повторов
    tri_f, quad_f = [], []
    if 10 in el:
        tri_f += [el[10][:, list(f)] for f in TET_FACES]
    if 13 in el:
        tri_f += [el[13][:, [0, 1, 2]], el[13][:, [3, 4, 5]]]
        quad_f += [el[13][:, list(f)] for f in PRISM_FACES[2:]]

    def single(faces):
        F = np.sort(np.vstack(faces), axis=1)
        order = np.lexsort(F.T[::-1])
        Fs = F[order]
        eq = np.all(Fs[1:] == Fs[:-1], axis=1)
        run = np.zeros(len(Fs), np.int64)
        # число повторов каждой грани
        starts = np.r_[True, ~eq]
        gid = np.cumsum(starts) - 1
        cnt = np.bincount(gid)
        return Fs[starts][cnt == 1], int(cnt.max()), run

    closed = True
    for kind, faces, t in (("tri", tri_f, 5), ("quad", quad_f, 9)):
        if not faces:
            continue
        bnd, cmax, _ = single(faces)
        tagged = [np.sort(parts[t], axis=1) for parts in m["markers"].values() if t in parts]
        tagged = np.vstack(tagged) if tagged else np.zeros((0, bnd.shape[1]), np.int64)
        tg = tagged[np.lexsort(tagged.T[::-1])]
        dup = int(np.all(tg[1:] == tg[:-1], axis=1).sum()) if len(tg) > 1 else 0
        same = len(tg) == len(bnd) and dup == 0 and np.array_equal(tg, bnd)
        out[f"boundary_{kind}"] = dict(faces_with_one_cell=int(len(bnd)), tagged=int(len(tg)), max_cells_per_face=cmax,
                                      tagged_duplicates=dup, match=bool(same))
        closed &= bool(same and cmax <= 2)
    out["boundary_closed_and_tagged"] = closed
    # периодичность: узлы periodic_1, повёрнутые на +angle, совпадают с узлами periodic_2 взаимно однозначно
    R = _rot(angle_deg)
    n1 = np.unique(np.concatenate([c.ravel() for c in m["markers"]["periodic_1"].values()]))
    n2 = np.unique(np.concatenate([c.ravel() for c in m["markers"]["periodic_2"].values()]))
    dist, j = cKDTree(X[n2]).query(X[n1] @ R.T)
    out["periodic"] = dict(n1=int(len(n1)), n2=int(len(n2)), max_dist_m=float(dist.max()),
                           bijective=bool(len(n1) == len(n2) and len(np.unique(j)) == len(j)))
    # пристенный шаг: расстояние от узла стенки до ближайшего соседа не на стенке
    wn = np.unique(np.concatenate([c.ravel() for w in walls for c in m["markers"][w].values()]))
    out["wall_nodes"] = int(len(wn))
    log(f"  проверка: узлов {N}, ячеек {out['cells']}, замкнута {closed}, периодичность {out['periodic']}")
    return out


# ----------------------------------------------------------------------------- оценка y+
def sutherland(T):
    return 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)


def y_plus_estimate(d1, gamma=1.4, Rg=287.058):
    """y (м) при y+ = 1 по корреляции трения плоской пластины Шлихтинга Cf = (2 lg Re_x - 0,65)^-2,3 в двух точках:
    выход колеса (относительная скорость W2 = sqrt(Cm2^2 + (U2 - Ctheta2)^2), Cm2 = phi2 U2, Ctheta2 = psi U2,
    плотность rho2 узла, x = b2 и x = Lz) и периферия входа (W1s, статика входа, x = 0,25 Lz). Оценка, не расчёт."""
    cp = gamma * Rg / (gamma - 1)
    U2, psi, phi2 = d1["U2"], d1["psi"], d1.get("phi2", 0.28)
    Cm2, Ct2 = phi2 * U2, psi * U2
    W2 = math.hypot(Cm2, U2 - Ct2)
    C2 = math.hypot(Cm2, Ct2)
    T02 = d1.get("T2", d1["T01"] + d1["w"] / cp)
    T2 = T02 - C2 ** 2 / (2 * cp)
    rho2 = d1["rho2"]
    pts = {}
    for name, rho, W, T, x in (("exit_x_b2", rho2, W2, T2, d1["b2"]), ("exit_x_Lz", rho2, W2, T2, d1["Lz"]),
                               ("inlet_tip_x_0.25Lz", d1["p1"] / (Rg * d1["T1"]), d1["W1s"], d1["T1"], 0.25 * d1["Lz"])):
        mu = sutherland(T)
        Re = rho * W * x / mu
        Cf = (2 * math.log10(Re) - 0.65) ** -2.3
        tau = 0.5 * Cf * rho * W ** 2
        ut = math.sqrt(tau / rho)
        pts[name] = dict(rho=rho, W=W, T=T, x=x, Re=Re, Cf=Cf, tau_w=tau, u_tau=ut, y_at_yplus1_m=mu / rho / ut)
    ymin = min(p["y_at_yplus1_m"] for p in pts.values())
    return dict(points=pts, y_at_yplus1_min_m=ymin,
                note="оценка трения по пластине, не расчёт; y+ узла = расстояние / y(y+=1)")


# ----------------------------------------------------------------------------- верхний уровень
def run(su2_in, json_in, su2_out, walls=("blade", "hub"), h1=None, growth=None, layers=None, level="coarse",
        check=True, fmt_x="%.15g", log=print, **kw):
    t0 = time.time()
    mj = json.load(open(json_in, encoding="utf-8"))
    angle = mj["su2"]["periodic"]["angle_deg"]
    p = dict(LEVEL_BL[level])
    for k, v in (("h1", h1), ("growth", growth), ("layers", layers)):
        if v is not None:
            p[k] = v
    log(f"чтение {su2_in}")
    m = read_su2(su2_in)
    if set(m["elems"]) != {10}:
        raise ValueError(f"ожидались только тетраэдры, есть {sorted(m['elems'])}")
    tris = {k: v[5] for k, v in m["markers"].items()}
    t_read = time.time() - t0
    log(f"  узлов {len(m['X'])}, тетраэдров {len(m['elems'][10])}, маркеры {[(k, len(v)) for k, v in tris.items()]}")
    r = inflate(m["X"], m["elems"][10], tris, list(walls), p["h1"], p["growth"], p["layers"], angle, log=log, **kw)
    info = r["info"]
    yp = y_plus_estimate(mj["d1"])
    info["y_plus"] = dict(estimate=yp, first_layer_nominal_yplus=p["h1"] / yp["y_at_yplus1_min_m"],
                          first_layer_median_yplus=info["first_layer_normal_m"]["median"] / yp["y_at_yplus1_min_m"])
    t1 = time.time()
    write_su2(su2_out, r["X"], [(10, r["tets"]), (13, r["prisms"])], r["markers"], m["marker_order"], fmt_x)
    info["t_write_s"] = round(time.time() - t1, 1)
    info["file"] = dict(path=su2_out, bytes=os.path.getsize(su2_out))
    info["t_read_s"] = round(t_read, 1)
    log(f"  записано {su2_out}: {info['file']['bytes'] / 1e6:.0f} МБ за {info['t_write_s']} с")
    if check:
        t2 = time.time()
        mm = read_su2(su2_out)
        info["check"] = check_mesh(mm, angle, walls, log=log)
        info["check"]["t_s"] = round(time.time() - t2, 1)
    info["input"] = dict(su2=su2_in, json=json_in, case=mj.get("case"), angle_deg=angle, level_bl=level)
    info["t_total_s"] = round(time.time() - t0, 1)
    return info


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--su2", required=True, help="тетраэдрическая сетка канала (impeller.py / frame3_geom.py)")
    ap.add_argument("--json", required=True, help="JSON сетки (impeller_<case>_<level>.json): угол периодичности, d1")
    ap.add_argument("--out", required=True, help="новая сетка .su2 (или .su2.gz)")
    ap.add_argument("--walls", default="blade,hub", help="маркеры со слоем через запятую (blade,hub[,shroud])")
    ap.add_argument("--level", default="coarse", choices=sorted(LEVEL_BL), help="параметры слоя по уровню")
    ap.add_argument("--h1", type=float, default=None, help="первый шаг, м")
    ap.add_argument("--growth", type=float, default=None)
    ap.add_argument("--layers", type=int, default=None)
    ap.add_argument("--hops", type=int, default=4, help="на сколько рёбер от стенки гасится смещение тетраэдров")
    ap.add_argument("--no-check", action="store_true")
    ap.add_argument("--report", default=None, help="JSON отчёта (по умолчанию <out>.json)")
    a = ap.parse_args(argv)
    info = run(a.su2, a.json, a.out, tuple(a.walls.split(",")), a.h1, a.growth, a.layers, a.level,
               check=not a.no_check, hops=a.hops)
    rp = a.report or (a.out[:-3] if a.out.endswith(".gz") else a.out).rsplit(".", 1)[0] + "_bl.json"
    json.dump(info, open(rp, "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
    print(f"отчёт: {rp}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
