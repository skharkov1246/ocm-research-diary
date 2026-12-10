#!/usr/bin/env python3
"""Сетки пробы 3 калибровки v3 Sandia D (README камеры, «Калибровка v3», «Проба 3») поверх cfd/sandiaD_mesh.py.

m3t - сетка m3g без хвоста: ряды z 0-293 (294 ячейки по оси), длина - сумма первых 294 ячеек m3g (498,694 мм), уклон
z - тот же рост ячейки; радиальная сетка, входные грани и ячейки при z <= 0,4987 м - те же, что у m3g. Выход - там,
где кончалась область fdab (0,5 м): mapFields с записи 5000 fdab заполняет все ячейки, хвоста со значениями 0.orig
(T 300 K, U (0 0 0,9), k 30, ε 3e4) нет - вариант R3 пробы 3 (гипотеза шва дальнего поля, H2 разбора A).

Почему отдельный файл: cfd/sandiaD_mesh.py закреплён sha256 в файлах задач L1 (make_jobs_l123.L1_PINNED_CODE ->
jobs_l1_probe.json, jobs_l1.json; первая строка container_setup сверяет суммы с клоном ветки) - правка его байтов
остановила бы пакеты L1 до пересборки (так же сделан cfd/sandiaD_pope.py над sandiaD_inlet.py).

  python3 sandiaD_mesh3.py --mesh m3t --out <кейс>/system/blockMeshDict [--json]
Сетки m2p, m3g, m4g - без изменений из sandiaD_mesh.py (тот же вывод байт в байт).
"""
from __future__ import annotations

import argparse
import contextlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sandiaD_mesh as M  # noqa: E402

M3T_ROWS = 294                       # ряды z 0-293 m3g: последний целиком внутри области fdab (z <= 0,4987 м)
FDAB_L_MM = 500.0                    # длина области fdab (m1 учебника, z от 0 до 0,5 м)
EXTRA = ("m3t",)
MESHES = M.MESHES + EXTRA
BASE = {"m3t": "m3g"}                # радиальная сетка, входные грани и уклоны r - как у базы
_SPEC0 = M.spec


def base_mesh(mesh: str) -> str:
    """сетка, чьи входные грани (sandiaD_inlet.py --mesh) и радиальное деление у mesh те же"""
    return BASE.get(mesh, mesh)


def _m3g_z_edges() -> list:
    """размеры ячеек m3g по оси (мм) - как в sandiaD_mesh.spec"""
    qz = M._solve_q(0.3, 320, M.L_V3)
    return M._edges(M.L_V3, 320, qz ** 319)


def spec(mesh: str) -> dict:
    """спецификация сетки: m2p/m3g/m4g - sandiaD_mesh.spec; m3t - m3g, обрезанная до рядов 0-293"""
    if mesh in M.MESHES:
        return _SPEC0(mesh)
    if mesh not in EXTRA:
        raise ValueError(f"сетка {mesh!r}: нужна одна из {MESHES}")
    s = dict(_SPEC0("m3g"))
    z_e = _m3g_z_edges()[:M3T_ROWS]
    length = float(f"{sum(z_e):g}")                 # blockMeshDict пишет длину форматом :g (6 значащих)
    nr = sum(s["n_r"].values())
    s.update(mesh=mesh, n_z=M3T_ROWS, cells=nr * M3T_ROWS, grading_z=f"{z_e[-1] / z_e[0]:.10g}", length_mm=length,
             dz_first_last_mm=[round(z_e[0], 6), round(z_e[-1], 6)], base_mesh="m3g", rows_of_base=[0, M3T_ROWS - 1],
             note=f"m3g без хвоста: ряды z 0-{M3T_ROWS - 1}, выход при z = {length:g} мм <= {FDAB_L_MM:g} мм (fdab)")
    return s


def face_centres_r(mesh: str) -> dict:
    return M.face_centres_r(base_mesh(mesh))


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
    spec(mesh)                                       # неизвестная сетка - ValueError до подмены
    with _patched():
        t = M.block_mesh_dict(mesh)
    return t.replace("(routes/gtu/combustor/cfd/sandiaD_mesh.py)",
                     f"(routes/gtu/combustor/cfd/sandiaD_mesh3.py: m3g, ряды z 0-{M3T_ROWS - 1})")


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
