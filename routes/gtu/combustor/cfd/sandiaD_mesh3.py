#!/usr/bin/env python3
"""Сетки пробы 3 калибровки v3 Sandia D (README камеры, «Калибровка v3», «Проба 3») поверх cfd/sandiaD_mesh.py.

m3t - сетка m3g без хвоста: ряды z 0-293 (294 ячейки по оси), длина - сумма первых 294 ячеек m3g (498,694 мм), уклон
z - тот же рост ячейки; радиальная сетка, входные грани и ячейки при z <= 0,4987 м - те же, что у m3g. Выход - там,
где кончалась область fdab (0,5 м): mapFields с записи 5000 fdab заполняет все ячейки, хвоста со значениями 0.orig
(T 300 K, U (0 0 0,9), k 30, ε 3e4) нет - вариант R3 пробы 3 (гипотеза шва дальнего поля, H2 разбора A).

Почему отдельный файл: cfd/sandiaD_mesh.py закреплён sha256 в файлах задач L1 (make_jobs_l123.L1_PINNED_CODE ->
jobs_l1_probe.json, jobs_l1.json; первая строка container_setup сверяет суммы с клоном ветки) - правка его байтов
остановила бы пакеты L1 до пересборки (так же сделан cfd/sandiaD_pope.py над sandiaD_inlet.py).

Проба 4 (README камеры, «Проба 4», H4 - ось клина; 19.12.2026):
m3a - H4 (грань): m3g с осью конечного радиуса r0 = 0,02 мм вместо схлопнутой оси. Первая ячейка струи - кольцо
      r0 ... r1 (r1 = 0,311092 мм - край первой ячейки m3g), остальные 15 ячеек струи - те же, что ячейки 2-16 m3g
      (отношение крайних 0,5^(14/15)); патч axis - symmetryPlane (плоскость x = r0, вырожденных призм нет; поля 0.orig
      получают запись axis - add_axis_bc, calib_sandiaD.sh); объём первого ряда - 0,996 объёма призмы m3g, отношение
      наибольшего объёма к наименьшему - то же порядка (spec: volume_ratio). Ячеек столько же, сколько у m3g.
m3v - H4 (объём): m3g, у которой две первые ячейки струи слиты в одну (0 ... r2, r2 = 0,608 мм; ось схлопнута, как у
      m3g), остальные 14 - те же, что ячейки 3-16 m3g (отношение крайних 0,5^(13/15)); объём осевого ряда - ×3,82 к m3g,
      отношение объёмов - /3,82 (spec: volume_ratio, axis_row_volume_vs_m3g). Ячеек - на 320 меньше, чем у m3g.
Вход обеих - как у m3g (sandiaD_inlet.py --mesh m3g): профили входа - fixedProfile по радиусу (от сетки не зависят), а
средние по граням в readback - по граням m3g (у m3a и m3v - оценка: первая грань струи другая).

  python3 sandiaD_mesh3.py --mesh m3t --out <кейс>/system/blockMeshDict [--json]
  python3 sandiaD_mesh3.py --axis-bc <кейс>/0.orig     # m3a: запись axis { type symmetryPlane; } во все поля
Сетки m2p, m3g, m4g - без изменений из sandiaD_mesh.py (тот же вывод байт в байт).
"""
from __future__ import annotations

import argparse
import contextlib
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sandiaD_mesh as M  # noqa: E402

M3T_ROWS = 294                       # ряды z 0-293 m3g: последний целиком внутри области fdab (z <= 0,4987 м)
FDAB_L_MM = 500.0                    # длина области fdab (m1 учебника, z от 0 до 0,5 м)
EXTRA = ("m3t", "m3a", "m3v")
MESHES = M.MESHES + EXTRA
BASE = {"m3t": "m3g", "m3a": "m3g", "m3v": "m3g"}   # вход (sandiaD_inlet.py --mesh) и уклоны z - как у базы
R0_M3A = 0.02                        # мм: радиус оси m3a (README камеры, H4 в пробе 4, круг 5)
AXIS_MESHES = ("m3a", "m3v")         # проба 4: сетки H4 - радиальное деление струи у оси другое
AXIS_BC = "symmetryPlane"            # патч axis m3a (у m3g, m3v - empty, вырожденные грани)
_SPEC0 = M.spec


def base_mesh(mesh: str) -> str:
    """сетка, чьи входные грани (sandiaD_inlet.py --mesh) и радиальное деление у mesh те же"""
    return BASE.get(mesh, mesh)


def _m3g_z_edges() -> list:
    """размеры ячеек m3g по оси (мм) - как в sandiaD_mesh.spec"""
    qz = M._solve_q(0.3, 320, M.L_V3)
    return M._edges(M.L_V3, 320, qz ** 319)


def _m3g_jet() -> list:
    """размеры ячеек струи m3g по радиусу (мм): 16, отношение крайних 0,5 - как sandiaD_mesh.spec"""
    return M._edges(M.R_JET, 16, 0.5)


def jet_blocks(mesh: str) -> list:
    """блоки струи по радиусу [(r_in, r_out, ячеек, уклон)] (мм); m3g - один блок 0 ... 3,6 мм"""
    e = _m3g_jet()
    if mesh == "m3a":
        return [(R0_M3A, e[0], 1, "1"), (e[0], M.R_JET, 15, f"{0.5 ** (14.0 / 15.0):.10g}")]
    if mesh == "m3v":
        return [(0.0, e[0] + e[1], 1, "1"), (e[0] + e[1], M.R_JET, 14, f"{0.5 ** (13.0 / 15.0):.10g}")]
    return [(0.0, M.R_JET, 16, "0.5")]


def radial_cells(mesh: str) -> list:
    """радиальные ячейки (r_in, r_out) мм по порядку от оси - для объёмов (струя, кромка, пилот, спутный поток)"""
    b = _SPEC0("m3g")
    out = []
    for r_in, r_out, n, g in jet_blocks(mesh):
        r = r_in
        for d in M._edges(r_out - r_in, n, float(g)):
            out.append((r, r + d))
            r += d
    for r_in, sizes in ((M.R_JET, M._edges(M.R_LIP - M.R_JET, 2, 1.0)),
                        (M.R_LIP, M._multi_edges(M.R_PILOT - M.R_LIP, 14)),
                        (M.R_PILOT, M._edges(M.R_OUT - M.R_PILOT, 48, float(b["grading_r"]["coflow"])))):
        r = r_in
        for d in sizes:
            out.append((r, r + d))
            r += d
    return out


def volumes(mesh: str) -> dict:
    """объёмы ячеек клина (м3): площадь сечения (r2² - r1²) tg 2,5° на шаг z; наименьший - у входа, наибольший - у
    выхода (шаг z растёт); осевой ряд - первая радиальная ячейка"""
    t = math.tan(math.radians(M.HALF_ANGLE_DEG))
    z = _m3g_z_edges()
    a = [(r2 * r2 - r1 * r1) * t for r1, r2 in radial_cells(mesh)]
    mn, mx = min(a) * z[0] * 1e-9, max(a) * z[-1] * 1e-9
    return dict(min_m3=float(f"{mn:.6g}"), max_m3=float(f"{mx:.6g}"), ratio=float(f"{mx / mn:.6g}"),
                axis_row_first_m3=float(f"{a[0] * z[0] * 1e-9:.6g}"))


def spec(mesh: str) -> dict:
    """спецификация сетки: m2p/m3g/m4g - sandiaD_mesh.spec; m3t - m3g, обрезанная до рядов 0-293; m3a, m3v - m3g с другим
    делением струи у оси (проба 4, H4)"""
    if mesh in M.MESHES:
        return _SPEC0(mesh)
    if mesh not in EXTRA:
        raise ValueError(f"сетка {mesh!r}: нужна одна из {MESHES}")
    if mesh in AXIS_MESHES:
        return _axis_spec(mesh)
    s = dict(_SPEC0("m3g"))
    z_e = _m3g_z_edges()[:M3T_ROWS]
    length = float(f"{sum(z_e):g}")                 # blockMeshDict пишет длину форматом :g (6 значащих)
    nr = sum(s["n_r"].values())
    s.update(mesh=mesh, n_z=M3T_ROWS, cells=nr * M3T_ROWS, grading_z=f"{z_e[-1] / z_e[0]:.10g}", length_mm=length,
             dz_first_last_mm=[round(z_e[0], 6), round(z_e[-1], 6)], base_mesh="m3g", rows_of_base=[0, M3T_ROWS - 1],
             note=f"m3g без хвоста: ряды z 0-{M3T_ROWS - 1}, выход при z = {length:g} мм <= {FDAB_L_MM:g} мм (fdab)")
    return s


def _axis_spec(mesh: str) -> dict:
    s = dict(_SPEC0("m3g"))
    jb = jet_blocks(mesh)
    n = dict(s["n_r"], jet=sum(b[2] for b in jb))
    nr = sum(n.values())
    v, v0 = volumes(mesh), volumes("m3g")
    rc = radial_cells(mesh)
    s.update(mesh=mesh, n_r=n, cells=nr * s["n_z"], base_mesh="m3g",
             jet_blocks=[dict(r_in_mm=round(a, 6), r_out_mm=round(b, 6), cells=c, grading=g) for a, b, c, g in jb],
             axis=dict(r0_mm=R0_M3A, patch=AXIS_BC) if mesh == "m3a" else dict(r0_mm=0.0, patch="empty (схлопнута)"),
             dr_mm=dict(s["dr_mm"], jet_axis_edge=[round(rc[0][1] - rc[0][0], 6), round(rc[n["jet"] - 1][1] -
                                                                                     rc[n["jet"] - 1][0], 6)]),
             cells_across_jet_radius=n["jet"], volume=v,
             axis_row_volume_vs_m3g=float(f"{v['axis_row_first_m3'] / v0['axis_row_first_m3']:.6g}"),
             volume_ratio_vs_m3g=float(f"{v['ratio'] / v0['ratio']:.6g}"),
             note=("H4 (грань): ось r0 0,02 мм, патч axis symmetryPlane; ячейки струи 2-16 - как у m3g" if mesh == "m3a"
                   else "H4 (объём): две первые ячейки струи m3g слиты (0-0,608 мм), ось схлопнута; ячейки 3-16 - как у m3g"))
    return s


def face_centres_r(mesh: str) -> dict:
    return M.face_centres_r(base_mesh(mesh))


def _ring_dict(mesh: str) -> str:
    """blockMeshDict сеток с другим делением струи (m3a, m3v): кольца вершин по радиусу, по блоку на промежуток"""
    s = spec(mesh)
    jb = jet_blocks(mesh)
    g = s["grading_r"]
    radii = [jb[0][0]] + [b[1] for b in jb] + [M.R_LIP, M.R_PILOT, M.R_OUT]
    blk = [(b[2], b[3]) for b in jb] + [(s["n_r"]["lip"], g["lip"]), (s["n_r"]["pilot"], g["pilot"]),
                                        (s["n_r"]["coflow"], g["coflow"])]
    L, nz, gz = s["length_mm"], s["n_z"], s["grading_z"]
    collapsed = radii[0] == 0.0

    def v(r, sign, z):
        return f"({r:g} {sign * r * M.TAN:.15g} {z:g})"
    rows, ring = [], []                       # ring[k] - (neg, pos) индексы кольца k на z = 0 (верх - + nv)
    for z in (0.0, L):
        for k, r in enumerate(radii):
            if k == 0 and collapsed:
                rows.append(f"({0:g} 0 {z:g})")
                if z == 0.0:
                    ring.append((0, 0))
            else:
                if z == 0.0:
                    ring.append((len(rows), len(rows) + 1))
                rows += [v(r, -1, z), v(r, 1, z)]
    nv = len(rows) // 2
    verts = "\n".join(f"    {p}   // {i}" for i, p in enumerate(rows))

    def q(k):                                 # (ni, no, po, pi) низа блока k
        return ring[k][0], ring[k + 1][0], ring[k + 1][1], ring[k][1]
    blocks, inlet, outlet, pos, neg = [], [], [], [], []
    for k, (n, gr) in enumerate(blk):
        ni, no, po, pi = q(k)
        blocks.append(f"    hex ({ni:2d} {no:2d} {po:2d} {pi:2d} {ni + nv:2d} {no + nv:2d} {po + nv:2d} {pi + nv:2d}) "
                      f"({n} 1 {nz}) simpleGrading ({gr} 1 {gz})")
        outlet.append(f"({ni + nv} {no + nv} {po + nv} {pi + nv})")
        pos.append(f"({po} {pi} {pi + nv} {po + nv})")
        neg.append(f"({ni} {no} {no + nv} {ni + nv})")
        inlet.append(f"({no} {ni} {pi} {po})")
    nj = len(jb)
    lip = q(nj)
    axis_f = f"({ring[0][0]} {ring[0][0] + nv} {ring[0][1] + nv} {ring[0][1]})"
    ri = len(radii) - 1                       # наружное кольцо
    wall_out = f"({ring[ri][0]} {ring[ri][1]} {ring[ri][1] + nv} {ring[ri][0] + nv})"
    axis_type = "empty" if collapsed else AXIS_BC
    merge = "mergeType points;   // клин: точки на оси совпадают\n\n" if collapsed else ""
    return f"""/*--------------------------------*- C++ -*----------------------------------*\\
  Sandia D, калибровка v3: сетка {mesh}, {s['cells']} ячеек (routes/gtu/combustor/cfd/sandiaD_mesh3.py: {s.get('note', mesh)})
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      blockMeshDict;
}}

{merge}scale   0.001;

vertices
(
{verts}
);

blocks
(
{chr(10).join(blocks)}
);

boundary
(
    inletCH4
    {{
        type patch;
        faces ({' '.join(inlet[:nj])});
    }}
    wallTube
    {{
        type wall;
        faces (({lip[1]} {lip[2]} {lip[3]} {lip[0]}));
    }}
    inletPilot
    {{
        type patch;
        faces ({inlet[nj + 1]});
    }}
    inletAir
    {{
        type patch;
        faces ({inlet[nj + 2]});
    }}
    wallOutside
    {{
        type wall;
        faces ({wall_out});
    }}
    outlet
    {{
        type patch;
        faces ({' '.join(outlet)});
    }}
    axis
    {{
        type {axis_type};
        faces ({axis_f});
    }}
    frontAndBack_pos
    {{
        type wedge;
        faces ({' '.join(pos)});
    }}
    frontAndBack_neg
    {{
        type wedge;
        faces ({' '.join(neg)});
    }}
);
"""


RE_BF = re.compile(r"(?m)^boundaryField\s*\n\{\s*\n")
AXIS_ENTRY = "    axis\n    {\n        type            " + AXIS_BC + ";\n    }\n\n"


def add_axis_bc(dir0) -> dict:
    """m3a: запись axis {{ type symmetryPlane; }} в boundaryField каждого поля каталога (0.orig) без неё -> что сделано"""
    done, had, skipped = [], [], []
    for f in sorted(Path(dir0).iterdir()):
        if not f.is_file():
            continue
        t = f.read_text(encoding="utf-8", errors="replace")
        m = RE_BF.search(t)
        if not m:
            skipped.append(f.name)
            continue
        body = t[m.end():]
        if re.search(r"(?m)^\s*\"?axis\"?\s*(\n\s*)?\{", body):
            had.append(f.name)
            continue
        f.write_text(t[:m.end()] + AXIS_ENTRY + body, encoding="utf-8")
        done.append(f.name)
    return dict(added=done, already=had, skipped=skipped)


@contextlib.contextmanager
def _patched():
    """sandiaD_mesh.block_mesh_dict зовёт spec по имени модуля - на время вызова она отсюда"""
    M.spec = spec
    try:
        yield
    finally:
        M.spec = _SPEC0


def block_mesh_dict(mesh: str) -> str:
    if mesh in M.MESHES:
        return M.block_mesh_dict(mesh)
    if mesh in AXIS_MESHES:
        return _ring_dict(mesh)
    spec(mesh)                                       # неизвестная сетка - ValueError до подмены
    with _patched():
        t = M.block_mesh_dict(mesh)
    return t.replace("(routes/gtu/combustor/cfd/sandiaD_mesh.py)",
                     f"(routes/gtu/combustor/cfd/sandiaD_mesh3.py: m3g, ряды z 0-{M3T_ROWS - 1})")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--mesh", choices=MESHES)
    ap.add_argument("--out", help="куда писать blockMeshDict (без ключа - только число ячеек)")
    ap.add_argument("--json", action="store_true", help="печатать спецификацию сетки JSON")
    ap.add_argument("--axis-bc", metavar="DIR", help="m3a: запись axis symmetryPlane во все поля каталога DIR (0.orig)")
    a = ap.parse_args(argv)
    if a.axis_bc:
        r = add_axis_bc(a.axis_bc)
        print(json.dumps(r, ensure_ascii=False))
        return 0 if r["added"] or r["already"] else 3
    if not a.mesh:
        ap.error("нужен --mesh (или --axis-bc)")
    if a.out:
        with open(a.out, "w", encoding="utf-8") as f:
            f.write(block_mesh_dict(a.mesh))
    s = spec(a.mesh)
    print(json.dumps(s, ensure_ascii=False) if a.json else s["cells"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
