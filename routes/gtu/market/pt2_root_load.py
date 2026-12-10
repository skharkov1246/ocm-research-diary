"""PT2: центробежное растяжение сечений пера и сопоставление со статикой bfd5.

python routes/gtu/market/pt2_root_load.py > routes/gtu/market/pt2_root_load.md
Нужны зависимости штатной геометрии, включая Gmsh. CalculiX не запускается.
"""
import gzip
import hashlib
import json
import math
import sys
import tempfile
from pathlib import Path

GTU = Path(__file__).resolve().parents[1]
FEA = GTU / "fea_mass"
sys.path[:0] = [str(FEA), str(GTU / "funnel")]

import gmsh
import fea_mass as F
import geom3d as G
from screen_static_v34 import read_package


def section(occ, solid, x, tip):
    """Масса/первый момент объёма снаружи плоскости и площадь сечения в м²."""
    box = occ.addBox(x, -tip, -tip, 2 * tip, 2 * tip, 2 * tip)
    caps, _ = occ.intersect([solid], [(3, box)], removeObject=False)
    occ.synchronize()
    if len(caps) != 1 or caps[0][0] != 3:
        raise ValueError("Сечение не выделило единственное тело")
    cap = caps[0]
    faces = gmsh.model.getBoundary([cap], oriented=False)
    cut = [face for face in faces if gmsh.model.getType(*face) == "Plane"
           and math.isclose(occ.getCenterOfMass(*face)[0], x, abs_tol=1e-8)]
    if len(cut) != 1:
        raise ValueError("Не определена плоская грань сечения пера")
    area = occ.getMass(*cut[0])
    volume = occ.getMass(*cap)
    center_x = occ.getCenterOfMass(*cap)[0]
    if not (x < center_x < tip and area > 0 and volume > 0):
        raise ValueError("Недопустимая геометрия отсечённой части пера")
    occ.remove([cap], recursive=True)
    return area, volume, center_x


def loads(part, brep):
    meta = G.axial_sector(part["geom"], level="base", keep_step=str(brep)).meta
    r0, tip = meta["r_root"], meta["r_tip"]
    material = F.part_materials(part)[G.CLASS_BLADE]
    if not math.isclose(material.rho, part["geom"]["rho_blade"]):
        raise ValueError("Плотности в постановке и геометрии расходятся")
    G._init(gmsh)
    try:
        occ = gmsh.model.occ
        [solid] = occ.importShapes(str(brep))
        if solid[0] != 3 or not math.isclose(occ.getMass(*solid), meta["volume"]["V_sector_occ"], rel_tol=1e-5):
            raise ValueError("Потеряно тело сектора при переносе геометрии")
        # Оси сечения совпадают с осями пера; поворот вокруг оси ротора не меняет нагрузку.
        occ.rotate([solid], 0, 0, 0, 0, 0, 1, -meta["foil_rot_rad"])
        omega = math.tau * part["rpm"] / 60
        cuts = []
        for span in (0.01, 0.05):
            x = r0 + span * (tip - r0)
            area, vol, xc = section(occ, solid, x, tip)
            force = material.rho * omega**2 * vol * xc
            cuts.append(dict(area=area, vol=vol, force=force, sigma=force / area / 1e6))
        if not cuts[1]["vol"] < cuts[0]["vol"] < meta["volume"]["V_airfoil"]:
            raise ValueError("Объёмы за сечениями не согласуются с геометрией пера")
    finally:
        gmsh.logger.stop()
        gmsh.finalize()
    return meta, cuts, material


def main():
    manifest, cases, manifest_sha = read_package("v34_choke")
    screen = json.loads((FEA / "fea3d_static_screen_v34.json").read_bytes())
    raw = (FEA / "l3_v33" / "fea3d_results_l3_v33.json.gz").read_bytes()
    archive_sha = hashlib.sha256(raw).hexdigest()
    if screen["archive_sha256"] != archive_sha or screen["target_manifest_sha256"] != manifest_sha:
        raise ValueError("Архив и таблица соответствия v3.4 расходятся")
    archive = {row["j"]: row for row in json.loads(gzip.decompress(raw))["variants"]}
    calculation, peaks, stress_fractions = [], [], []
    with tempfile.TemporaryDirectory() as tmp:
        for case, match in zip(cases, screen["variants"], strict=True):
            if (case["j"], case["idx"]) != (match["j"], match["idx"]):
                raise ValueError("Нарушена идентичность вариантов")
            [part] = [p for p in F.case_parts(case)[0] if p["id"] == "pt2"]
            mesh, cuts, mat = loads(part, Path(tmp) / "pt2.brep")
            a, b = cuts
            rpm = part["rpm"]
            temperature = part["T_spec"]["T_blade"]
            ys = mat.ys(temperature)
            stress_fractions.append(a["sigma"] / ys)
            calculation.append(f"| {case['key']} | {part['alloy']} | {rpm:.0f} | {temperature:.1f} | {a['area']*1e6:.1f} | "
                               f"{a['force']/1e3:.1f} | {a['sigma']:.1f} | {b['sigma']:.1f} | {ys:.1f} |")
            if "pt2" not in match["matched_static"]:
                continue
            row = archive[case["j"]]
            [p] = [p for p in row["parts"] if p["id"] == "pt2"]
            [nominal] = [s for s in p["static"]["steps"] if s["rpm_frac"] == 1]
            region = nominal["regions"]["blade"]
            ratio = region["yield_ratio_avg"]
            conv = row["conv"]["pt2"]
            for measured, expected in ((p["rpm"], rpm), (region["yield_at"]["T_C"], temperature),
                                       (region["ys_MPa_at"], ys), (p["mesh"]["volume"]["V_airfoil"], mesh["volume"]["V_airfoil"]),
                                       (nominal["yield_ratio_avg_max"], ratio),
                                       (region["vm_avg_at_yield_MPa"] / region["ys_MPa_at"], ratio)):
                if not math.isclose(measured, expected, rel_tol=2e-4):
                    raise ValueError(f"{case['key']}: расходятся расчёт и архив")
            if conv["fine"]["ccx_static"]["ok"] is not True or region["at"] != region["yield_at"]:
                raise ValueError("Недостаточно данных двух сеток для сопоставления")
            dr = (region["yield_at"]["r"] - p["mesh"]["r_root"]) * 1000
            peaks.append(f"| {case['key']} | {dr:.2f} | {nominal['R_av_m']*1000:.2f} | {region['vm_avg_at_yield_MPa']:.1f} | "
                         f"{ratio:.3f} | {region['vm_avg_at_yield_MPa']/mat.ys(20):.3f} | {conv['vm_blade_avg']*100:+.2f}% |")
    print("# Вторая ступень силовой турбины (PT2), номинальный режим v3.4 choke\n")
    print("**Среднее растяжение пера от собственной массы.** В геометрии каждого сектора отсечена часть пера "
          "выше плоскости на 1% и 5% высоты от корня. Для каждого сечения A получены объём V оставшейся части "
          "и координата её центра объёма xс от оси ротора. Нормальная к сечению компонента центробежной силы "
          "F = ρ·ω²·V·xс, средняя нормальная тяга F/A. Расчёт относится к недеформированной геометрии при "
          "номинальной частоте вращения. Изгиб, местная концентрация напряжений, термонапряжения и газовые силы "
          "в F/A не входят. Для сопоставления приведён модельный предел текучести при заданной температуре пера.\n")
    print("| Вариант | Сплав пера | об/мин | T пера, °C | A₁%, мм² | F₁%, кН | F/A₁%, МПа | F/A₅%, МПа | Rp0,2(T), МПа |")
    print("|---|---|---:|---:|---:|---:|---:|---:|---:|")
    print("\n".join(calculation))
    print(f"\nНа 1% высоты уже одно центробежное растяжение сечения составляет "
          f"{min(stress_fractions):.1%}–{max(stress_fractions):.1%} принятого Rp0,2(T). "
          "Это масштаб номинальной нагрузки. По нему нельзя определить локальную текучесть у корня трёх новых вариантов.")
    print("\n**Локальный максимум на основной сетке.** Для совпавших входов взят сохранённый результат "
          "bfd5 при 100% оборотов. Δr — высота точки максимума σэкв/Rp0,2 над корнем пера по радиусу. "
          "R — радиус объёмного осреднения. Столбец с Rp0,2(20 °C) показывает чувствительность только "
          "к выбору предела в знаменателе при том же рассчитанном поле напряжений. Для K418 и CM247LC "
          "в этой постановке используется одна оценочная зависимость на основе IN-713C.\n")
    print("| Вариант | Δr, мм | R, мм | σэкв оср., МПа | σэкв / Rp0,2(T) | σэкв / Rp0,2(20 °C) | Изменение осреднённого пика пера на мелкой сетке |")
    print("|---|---:|---:|---:|---:|---:|---:|")
    print("\n".join(peaks))
    fine_fraction = G.A["levels"]["fine"]["k_blade"] / G.A["levels"]["base"]["k_blade"]
    print(f"\nРадиус R равен {F.Q.R_AV_H:g} расчётного размера элемента пера и на мелкой сетке составляет {fine_fraction:.0%} базового. "
          "Последний столбец сравнивает два зарегистрированных осреднённых пика напряжения в пере. "
          "Для проверки сходимости следует сопоставить поля при одном физическом радиусе осреднения. "
          "Для инженерного решения отдельно нужны геометрия сопряжения пера и экспериментальные значения Rp0,2(T) "
          "для заданных сплава и термообработки. Упругая модель с геометрической нелинейностью не рассчитывает "
          "пластическое перераспределение или вероятность отказа. "
          "Для вариантов, отсутствующих во второй таблице, в архиве нет соответствующего 3D-поля напряжений.\n")
    print(f"Архив bfd5 SHA-256 `{archive_sha}`. Файл случаев v3.4 SHA-256 `{manifest['cases_sha256']}`. "
          f"Геометрия Gmsh {gmsh.__version__}. Воспроизведение — `python routes/gtu/market/pt2_root_load.py`.")


if __name__ == "__main__":
    main()
