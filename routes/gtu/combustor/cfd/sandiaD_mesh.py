#!/usr/bin/env python3
"""blockMeshDict калибровки v3 Sandia D (README камеры, «Калибровка v3»): клин 5° без трубы топлива и канала пилота -
вход на срезе z = 0 (профили TUD, cfd/sandiaD_inlet.py), область до z = 650 мм (x/d 90,3: станции z/D 75 и ось до x/d
90 внутри). Радиусы и имена патчей - как у учебника SandiaD_LTS v2512 (D = 7,2 мм, кромка 3,6-3,85 мм, пилот до 9,1 мм,
спутный поток до 150 мм), поэтому sandiaD_check.py читает D и потоки тем же путём.

Сетки (числа ячеек по радиусу: струя, кромка, пилот, спутный поток; по оси):
  m3g - 16, 2, 14, 48; 320 по оси, первая ячейка 0,3 мм у среза; 25 600 ячеек. Уплотнение к слоям сдвига: струя -
        мельче к кромке (отношение крайних 0,5), пилот - к обоим краям, спутный поток - от края пилота (первая ячейка
        равна крайней ячейке пилота);
  m4g - ×√2 по обоим направлениям (числа округлены), те же отношения крайних ячеек; 51 642 ячейки;
  m2p - разрешение m2 калибровки v2 при z > 0 (10, 2, 10, 120; 140 по оси до 500 мм, уклоны учебника) и удлинение до
        650 мм с тем же ростом ячейки по оси.
Число ячеек считается здесь и пишется в _variant.json (mesh.cells_expected): проверщик не держит жёстких чисел.

  python3 sandiaD_mesh.py --mesh m3g --out <кейс>/system/blockMeshDict [--json]
Печатает число ячеек (или JSON со спецификацией при --json). Код 2 - неверный ключ.
"""
from __future__ import annotations

import argparse
import json
import math
import sys

R_JET, R_LIP, R_PILOT, R_OUT = 3.6, 3.85, 9.1, 150.0     # мм, учебник SandiaD_LTS v2512
L_V3 = 650.0                                             # мм: z/D 75 = 540 мм и ось до x/d 90 = 648 мм - внутри
HALF_ANGLE_DEG = 2.5                                     # клин учебника ±2,5°
TAN = math.tan(math.radians(HALF_ANGLE_DEG))
SQRT2 = math.sqrt(2.0)
MESHES = ("m2p", "m3g", "m4g")


def _sum_geom(a: float, q: float, n: int) -> float:
    return a * n if abs(q - 1.0) < 1e-15 else a * (q ** n - 1.0) / (q - 1.0)


def _solve_q(a: float, n: int, length: float) -> float:
    """рост ячейки q: n ячеек от первой a дают длину length (бисекция; q > 1)"""
    lo, hi = 1.0 + 1e-12, 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if _sum_geom(a, mid, n) > length:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def _edges(length: float, n: int, ratio: float) -> list:
    """размеры ячеек отрезка с отношением последней к первой ratio (simpleGrading blockMesh)"""
    q = ratio ** (1.0 / (n - 1)) if n > 1 else 1.0
    a = length / _sum_geom(1.0, q, n)
    return [a * q ** i for i in range(n)]


def _multi_edges(length: float, n: int) -> list:
    """пилот: половина длины и половина ячеек с ростом 2 от внутреннего края, вторая половина - с убыванием 2 к
    наружному (multi-grading ((0.5 0.5 2) (0.5 0.5 0.5)))"""
    n1 = n // 2
    return _edges(0.5 * length, n1, 2.0) + _edges(0.5 * length, n - n1, 0.5)


def spec(mesh: str) -> dict:
    """числа ячеек и уклоны блоков сетки mesh -> словарь (ячейки, уклоны, длина, крайние ячейки)"""
    if mesh not in MESHES:
        raise ValueError(f"сетка {mesh!r}: нужна одна из {MESHES}")
    if mesh == "m2p":
        n = dict(jet=10, lip=2, pilot=10, coflow=120)
        grade = dict(jet="1", lip="1", pilot="1", coflow="3")
        q = 2.0 ** (1.0 / 139.0)                           # m2 v2: 140 ячеек по оси до 500 мм, отношение крайних 2
        a = 500.0 / _sum_geom(1.0, q, 140)
        nz = math.ceil(math.log(1.0 + L_V3 * (q - 1.0) / a) / math.log(q))
        z_ratio = q ** (nz - 1)
        jet_e, pil_e = _edges(R_JET, n["jet"], 1.0), _edges(R_PILOT - R_LIP, n["pilot"], 1.0)
        co_e = _edges(R_OUT - R_PILOT, n["coflow"], 3.0)
        z_e = _edges(L_V3, nz, z_ratio)
    else:
        k = 1.0 if mesh == "m3g" else SQRT2
        n = {key: int(round(v * k)) for key, v in dict(jet=16, lip=2, pilot=14, coflow=48).items()}
        nz = int(round(320 * k))
        jet_e = _edges(R_JET, n["jet"], 0.5)
        pil_e = _multi_edges(R_PILOT - R_LIP, n["pilot"])
        # спутный поток: на m3g первая ячейка = крайней ячейке пилота, отношение крайних - отсюда; m4g - то же отношение
        n3, pil3 = 48, _multi_edges(R_PILOT - R_LIP, 14)
        q3 = _solve_q(pil3[-1], n3, R_OUT - R_PILOT)
        co_ratio = q3 ** (n3 - 1)
        co_e = _edges(R_OUT - R_PILOT, n["coflow"], co_ratio)
        qz = _solve_q(0.3, 320, L_V3)                      # m3g: первая ячейка по оси 0,3 мм, 320 ячеек до 650 мм
        z_ratio = qz ** 319
        z_e = _edges(L_V3, nz, z_ratio)
        grade = dict(jet="0.5", lip="1", pilot="((0.5 0.5 2) (0.5 0.5 0.5))", coflow=f"{co_ratio:.10g}")
    nr = sum(n.values())
    return dict(mesh=mesh, n_r=n, n_z=nz, cells=nr * nz, grading_r=grade, grading_z=f"{z_ratio:.10g}",
                length_mm=L_V3, radii_mm=dict(jet=R_JET, lip=R_LIP, pilot=R_PILOT, outer=R_OUT),
                dz_first_last_mm=[round(z_e[0], 6), round(z_e[-1], 6)],
                dr_mm=dict(jet_axis_edge=[round(jet_e[0], 6), round(jet_e[-1], 6)],
                           pilot_edges=[round(pil_e[0], 6), round(pil_e[-1], 6)],
                           coflow_first_last=[round(co_e[0], 6), round(co_e[-1], 6)]),
                cells_across_jet_radius=n["jet"], half_angle_deg=HALF_ANGLE_DEG)


def face_centres_r(mesh: str) -> dict:
    """радиусы центров граней входных патчей (мм, средняя плоскость клина) - для интегралов профилей входа"""
    s = spec(mesh)
    n = s["n_r"]
    if mesh == "m2p":
        jet, pil = _edges(R_JET, n["jet"], 1.0), _edges(R_PILOT - R_LIP, n["pilot"], 1.0)
    else:
        jet, pil = _edges(R_JET, n["jet"], 0.5), _multi_edges(R_PILOT - R_LIP, n["pilot"])

    def centres(r0, sizes):
        out, r = [], r0
        for d in sizes:
            out.append((r, r + d))
            r += d
        return out
    return dict(inletCH4=centres(0.0, jet), inletPilot=centres(R_LIP, pil))


def block_mesh_dict(mesh: str) -> str:
    s = spec(mesh)
    n, g, L = s["n_r"], s["grading_r"], s["length_mm"]

    def v(r, sign, z):
        return f"({r:g} {sign * r * TAN:.15g} {z:g})"
    rows = []
    for z in (0.0, L):
        rows.append(f"({0:g} 0 {z:g})")
        for r in (R_JET, R_LIP, R_PILOT, R_OUT):
            rows += [v(r, -1, z), v(r, 1, z)]
    verts = "\n".join(f"    {p}   // {i}" for i, p in enumerate(rows))
    gz = s["grading_z"]
    nz = s["n_z"]
    blocks = (f"    hex ( 0  1  2  0  9 10 11  9) ({n['jet']} 1 {nz}) simpleGrading ({g['jet']} 1 {gz})\n"
              f"    hex ( 1  3  4  2 10 12 13 11) ({n['lip']} 1 {nz}) simpleGrading ({g['lip']} 1 {gz})\n"
              f"    hex ( 3  5  6  4 12 14 15 13) ({n['pilot']} 1 {nz}) simpleGrading ({g['pilot']} 1 {gz})\n"
              f"    hex ( 5  7  8  6 14 16 17 15) ({n['coflow']} 1 {nz}) simpleGrading ({g['coflow']} 1 {gz})\n")
    return f"""/*--------------------------------*- C++ -*----------------------------------*\\
  Sandia D, калибровка v3: сетка {mesh}, {s['cells']} ячеек (routes/gtu/combustor/cfd/sandiaD_mesh.py)
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      blockMeshDict;
}}

mergeType points;   // клин: точки на оси совпадают

scale   0.001;

vertices
(
{verts}
);

blocks
(
{blocks});

boundary
(
    inletCH4
    {{
        type patch;
        faces ((1 0 0 2));
    }}
    wallTube
    {{
        type wall;
        faces ((3 4 2 1));
    }}
    inletPilot
    {{
        type patch;
        faces ((5 3 4 6));
    }}
    inletAir
    {{
        type patch;
        faces ((7 5 6 8));
    }}
    wallOutside
    {{
        type wall;
        faces ((7 8 17 16));
    }}
    outlet
    {{
        type patch;
        faces ((9 10 11 9) (10 12 13 11) (12 14 15 13) (14 15 17 16));
    }}
    axis
    {{
        type empty;
        faces ((0 9 9 0));
    }}
    frontAndBack_pos
    {{
        type wedge;
        faces ((2 0 9 11) (4 2 11 13) (6 4 13 15) (8 6 15 17));
    }}
    frontAndBack_neg
    {{
        type wedge;
        faces ((0 1 10 9) (1 3 12 10) (3 5 14 12) (5 7 16 14));
    }}
);
"""


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--mesh", required=True, choices=MESHES)
    ap.add_argument("--out", help="куда писать blockMeshDict (без ключа - только число ячеек)")
    ap.add_argument("--json", action="store_true", help="печатать спецификацию сетки JSON")
    a = ap.parse_args(argv)
    if a.out:
        with open(a.out, "w", encoding="utf-8") as f:
            f.write(block_mesh_dict(a.mesh))
    s = spec(a.mesh)
    print(json.dumps(s, ensure_ascii=False) if a.json else s["cells"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
