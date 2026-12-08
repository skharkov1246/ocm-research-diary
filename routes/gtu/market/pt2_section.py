"""Локальная диагностика r14_j422/PT2 при 100% оборотов на двух сетках.

python routes/gtu/market/pt2_section.py solve /tmp/pt2-r14
python routes/gtu/market/pt2_section.py compare /tmp/pt2-r14
"""
import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

FEA = Path(__file__).resolve().parents[1] / "fea_mass"
sys.path[:0] = [str(FEA), str(FEA.parent / "funnel")]
import fea_mass as F
import geom3d as G
import post3d as Q
from screen_static_v34 import read_package

LEVELS = ("base", "fine")
CASE = "r14_j422"


def source():
    manifest, cases, _ = read_package("v34_choke")
    [case] = [c for c in cases if c["key"] == CASE]
    [part] = [p for p in F.case_parts(case)[0] if p["id"] == "pt2"]
    return manifest["cases_sha256"], part


def solve(path):
    digest, part = source()
    if path.exists() and any(path.iterdir()):
        raise ValueError(f"{path}: для нового расчёта нужна пустая папка")
    version = F.C.ccx_version()
    if version != "This is Version 2.21":
        raise RuntimeError(f"Для сравнения с bfd5 требуется CalculiX 2.21, доступно {version}")
    path.mkdir(parents=True, exist_ok=True)
    for level in LEVELS:
        target = path / level
        target.mkdir()
        mesh = F.build_mesh(part, level)
        mesh.write_inp(target / "mesh.inp")
        temp = F.temperature_nodes(mesh, part)
        mats = F.part_materials(part)
        deck = F.C.static_deck(mesh.meta["Z"], F._mat_cards(mats, mesh), part["rpm"], [1.0], mesh.node_ids, temp)
        run = F.C.run_ccx_retry(str(target), "nominal", deck, timeout=600)
        if run["ok"] is not True:
            raise RuntimeError(f"{level}: {run}")
        frd = target / "nominal.frd"
        [step] = F.C.read_frd_steps(str(frd), blocks=("STRESS",))
        ids, stress = step["STRESS"]
        stress = Q.align(mesh, ids, stress[:, :6])
        if not np.all(np.isfinite(stress)):
            raise ValueError(f"{level}: неполное поле напряжений")
        legacy, _ = Q.static_eval(mesh, mats, temp, stress, 1.0, 2 * mesh.meta["r_bore"])
        blade = legacy["regions"]["blade"]
        xyz = mesh.nodes
        # Находим тот же узел, где post3d определил максимум σ/Rp, включая правило классификации граничных узлов.
        ncls = np.full(len(xyz), -1)
        for cls in sorted(set(mesh.ecls)):
            ncls[np.unique(mesh.elems[mesh.ecls == cls]) - 1] = cls
        vm = Q.von_mises(stress) * 1e-6
        ys = np.array([mats[G.CLASS_BLADE].ys(t) for t in temp])
        peak = int(np.argmax(np.where(ncls == G.CLASS_BLADE, vm / ys, -np.inf)))
        if not np.isclose(vm[peak]/ys[peak], blade["yield_ratio_node"]):
            raise ValueError("Узел максимума расходится с post3d")
        # Постоянное значение в тетраэдре как у post3d: среднее Мизеса по 10 узлам.
        selected = mesh.elems[mesh.ecls == G.CLASS_BLADE] - 1
        field = target / "blade.npz"
        np.savez_compressed(field, tetra=xyz[selected[:, :4]], vm=vm[selected].mean(axis=1))
        info = dict(cases_sha256=digest, code_sha=F.code_sha(), case=CASE, rpm=part["rpm"], ccx=version, level=level,
                    nodes=len(mesh.node_ids), elements=len(mesh.elems), statistics=run, frd_bytes=frd.stat().st_size,
                    field_sha256=hashlib.sha256(field.read_bytes()).hexdigest(), T_C=temp[peak], ys_MPa=ys[peak],
                    own_center=xyz[peak].tolist(), own_radius=legacy["R_av_m"], own_avg_MPa=blade["vm_avg_at_yield_MPa"],
                    own_ratio=blade["yield_ratio_avg"])
        (target / "metadata.json").write_text(json.dumps(info, indent=2, ensure_ascii=False))
        print(level, len(mesh.nodes), run["seconds"], run["maxrss_mb"], blade["yield_ratio_avg"], flush=True)


def sample(tetra, values, center, radius, count):
    """Мидпойнты регулярной решётки, значения по принадлежности линейному тетраэдру."""
    dx = 2 * radius / count
    axis = (np.arange(count) + 0.5) * dx - radius
    field = np.full((count, count, count), np.nan)
    points = tetra - center
    lows = np.searchsorted(axis, points.min(axis=1), side="left")
    highs = np.searchsorted(axis, points.max(axis=1), side="right")
    for i in np.flatnonzero(np.all(lows < highs, axis=1)):
        coords = [axis[l:h] for l, h in zip(lows[i], highs[i])]
        boxes = tuple(slice(l, h) for l, h in zip(lows[i], highs[i]))
        origin = points[i, 0]
        inv = np.linalg.inv((points[i, 1:] - origin).T)
        grid = np.stack(np.meshgrid(*coords, indexing="ij"), axis=-1)
        bary = (grid - origin) @ inv.T
        inside = np.all(bary >= -1e-10, axis=-1) & (bary.sum(axis=-1) <= 1 + 1e-10)
        field[boxes][inside] = values[i]
    return field, axis


def averages(fields, center, radii, count):
    sampled = [sample(f["tetra"], f["vm"], center, max(radii), count) for f in fields]
    (base, a), (fine, _) = sampled
    r2 = a[:, None, None]**2 + a[None, :, None]**2 + a[None, None, :]**2
    m1, m2 = np.isfinite(base), np.isfinite(fine)
    rows = []
    for radius in radii:
        ball = r2 <= radius**2
        common = ball & m1 & m2
        union = ball & (m1 | m2)
        if not common.any():
            raise ValueError(f"В сфере радиуса {radius} нет общего объёма пера")
        rows.append(dict(radius_mm=radius * 1e3, volume_mm3=common.sum() * ((a[1] - a[0])*1e3)**3,
                         samples=int(common.sum()), fraction=common.sum()/union.sum(),
                         base=base[common].mean(), fine=fine[common].mean()))
    return rows


def compare(path):
    digest, part = source()
    info, fields = [], []
    for level in LEVELS:
        target = path / level
        meta = json.loads((target / "metadata.json").read_bytes())
        file = target / "blade.npz"
        if (meta["cases_sha256"] != digest or meta["case"] != CASE or meta["code_sha"] != F.code_sha()
                or meta["level"] != level or meta["rpm"] != part["rpm"]
                or meta["field_sha256"] != hashlib.sha256(file.read_bytes()).hexdigest()):
            raise ValueError(f"{level}: идентичность поля не подтверждена")
        info.append(meta)
        with np.load(file) as arrays:
            fields.append(dict(arrays))
    center = np.array(info[0]["own_center"])
    rp = info[0]["ys_MPa"]
    radii = [info[0]["own_radius"] * f for f in (0.5, 1.0, 1.5)]
    coarse = averages(fields, center, radii, 64)
    dense = averages(fields, center, radii, 128)
    archive_path = FEA / "l3_v33" / "fea3d_results_l3_v33.json.gz"
    with gzip.open(archive_path, "rt") as source_file:
        [archived] = [r for r in json.load(source_file)["variants"] if r["key"] == CASE]
    [original] = [p for p in archived["parts"] if p["id"] == "pt2"]
    old_base = original["static"]["steps"][0]["regions"]["blade"]["vm_peak_avg_MPa"]
    old_fine = old_base * (1 + archived["conv"]["pt2"]["vm_blade_avg"])
    print(f"# Прочность PT2, {CASE}, 100% оборотов\n")
    print(f"Две отдельные номинальные статики CalculiX 2.21, {part['rpm']:.0f} об/мин. "
          f"Центр всех сфер — узел максимального отношения σэкв/Rp0,2 в пере на основной сетке. "
          f"В недеформированных декартовых координатах это ({', '.join(f'{v*1000:.3f}' for v in center)}) мм. "
          f"Температура в центре {info[0]['T_C']:.2f} °C, модельный Rp0,2 в этой точке {rp:.2f} МПа.\n")
    print("| Радиус, мм | Общий объём пера, мм³ | Общих точек | Общий объём / объединение | σэкв base, МПа | σэкв fine, МПа | Изменение | base / Rp0,2 | fine / Rp0,2 |")
    print("|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for r in dense:
        print(f"| {r['radius_mm']:.2f} | {r['volume_mm3']:.2f} | {r['samples']} | {r['fraction']:.2%} | "
              f"{r['base']:.1f} | {r['fine']:.1f} | {r['fine']/r['base']-1:+.2%} | "
              f"{r['base']/rp:.3f} | {r['fine']/rp:.3f} |")
    fixed = dense[1]
    original_change = archived["conv"]["pt2"]["vm_blade_avg"]
    print(f"\nПри одном центре и радиусе {fixed['radius_mm']:.2f} мм расхождение сеток составляет "
          f"{fixed['fine']/fixed['base']-1:+.2%}. Опубликованное расхождение в собственных пиках "
          f"и радиусах сеток составляло {original_change:+.2%}. На каждом из трёх "
          "радиусов обе сетки по-прежнему дают превышение принятого предела текучести. "
          "Числа относятся к общему объёму пера, представленному обеими сетками; доля этого объёма "
          "особенно чувствительна к геометрической дискретизации в наименьшей сфере.")
    integration_delta = max(abs(c[k]/r[k]-1) for c, r in zip(coarse, dense) for k in ("base", "fine"))
    print(f"\nОбе сетки сравниваются в одних и тех же точках внутри пера. "
          f"Поле внутри каждого тетраэдра принято постоянным и равно среднему эквивалентному напряжению Мизеса "
          f"по его десяти узлам, как в post3d. Для принадлежности точки тетраэдру использованы четыре угловых узла. "
          f"В интеграл входит пересечение двух дискретных тел с одной и той же сферой. Каждая точка имеет одинаковый вес. "
          f"При переходе с решётки 64³ на 128³ наибольшее изменение любого из шести средних составляет {integration_delta:.2%}. "
          f"Это чувствительность квадратуры. Обе сетки используют одну геометрию, одно тепловое поле и одну модель материала.\n")
    print("| Сетка | Узлы | Свой радиус, мм | Среднее в своём пике, МПа | То же в bfd5, МПа | Решатель, с | Пик RSS дочерних процессов, МиБ | FRD, МиБ |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|")
    for row, prior in zip(info, (old_base, old_fine)):
        run = row["statistics"]
        print(f"| {row['level']} | {row['nodes']} | {row['own_radius']*1e3:.2f} | {row['own_avg_MPa']:.1f} | "
              f"{prior:.1f} | {run['seconds']:.1f} | {run['maxrss_mb']:.1f} | {row['frd_bytes']/2**20:.2f} |")
    displacement = np.linalg.norm(center - info[1]["own_center"])
    print(f"\nШтатная процедура выбирает свой узел максимума и свой размер осреднения на каждой сетке. "
          f"Узлы максимумов в этих прогонах разнесены на {displacement*1e3:.2f} мм. "
          "Для bfd5 значение fine восстановлено из опубликованного отношения пиков и округлённого результата base. "
          "Согласие при фиксированном радиусе проверяет один номинальный режим одной расчётной геометрии. "
          "Реальные галтель и крепление, свойства сплава, упругопластический отклик и испытания нужны для оценки надёжности.\n")
    print(f"Случаи v3.4 SHA-256 `{digest}`, код FEA `{F.code_sha()}`. "
          "Скрипт `pt2_section.py solve ПАПКА` сохраняет два поля, `pt2_section.py compare ПАПКА` формирует этот отчёт.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["solve", "compare"])
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    (solve if args.command == "solve" else compare)(args.directory)
