"""Связь UID экономического отбора a63a с механикой ступеней.

python routes/gtu/market/geometry_link.py > routes/gtu/market/geometry_link.md
"""
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

GTU = Path(__file__).resolve().parents[1]
PROC = GTU / "process"
FEA = GTU / "fea_mass"
sys.path[:0] = [str(PROC), str(FEA), str(GTU / "funnel")]
import process_eval as PE
import process_space as PS
import recup_lane
import strength_l1 as strength
import fea_mass as F
from screen_static_v34 import read_package


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def mechanics(row, cases):
    g, uid = row["g"], row["uid"]
    record = PE.evaluate(g, recup_lane.KV, detail=True, uid=uid)
    if not (row["reproduced"] and row["feasible"] and record["feasible"] and record["uid"] == uid
            and record["eff_el"] == row["eff_el"] and record["mass_t"] == row["mass_t"]
            and record["life_hot_min_x2_h"] == row["life_x2_h"] and record["label"] == row["label"]):
        raise ValueError(f"{uid}: опубликованные выходы не воспроизведены")
    b = record["blocks"]
    concept = b["concept"]
    shaft = b["blocks"]["shaft"]
    turb = b["sizing"]["engine"]["turbine"]
    rpm = shaft["n_engine_rpm"]
    if not (concept["rotors"] == 1 and record["nt"] == turb["nt"] == 2 and record["npt"] == 0
            and b["sizing"]["engine"]["power_turbine"] is None and rpm == row["dropin"]["n_rpm"]):
        raise ValueError(f"{uid}: изменилась схема ротора")
    [stage] = [s for s in b["life_hot"]["stages"] if s["turbine"] == "ГГ" and s["stage"] == 2]
    if stage["mat"] != turb["mat"] or stage["cooled"] or not b["life_hot"]["chain"]:
        raise ValueError(f"{uid}: изменилась постановка второй ступени")
    topology = (concept["rotors"], record["nt"], record["npt"])
    matches = [c["key"] for c in cases if (c["concept"]["rotors"], c["concept"]["nt"], c["concept"]["npt"]) == topology]
    # AN² и h_last берутся из разных расчётов одной сборки; проверяем их независимо.
    area = stage["AN2"] / rpm**2
    h_life = area / (math.pi * turb["D"])
    if abs(turb["D"] + turb["h_last"] - turb["Dtip"]) > 0.0002:
        raise ValueError(f"{uid}: размеры эскиза расходятся")
    stress_from_an2 = strength.blade_root(turb["rho"], stage["AN2"])
    if abs(stress_from_an2 - stage["sigma_MPa"]) > 0.051:
        raise ValueError(f"{uid}: не воспроизведено напряжение оценки AN²")
    geometric_an2 = math.pi * turb["D"] * turb["h_last"] * rpm**2
    if (len(g), rpm, shaft["n_package_rpm"], concept["turbine"]["zt"], concept["turbine"]["zn"]) != (53, 15110, 14950, 60, 40):
        raise ValueError(f"{uid}: изменилась длина генотипа, скорость или набор венцов")
    return dict(uid=uid, g_sha256=sha(json.dumps(g, separators=(",", ":"), allow_nan=False).encode()),
                mat=stage["mat"], T=stage["T_metal_C"], A=area, D=turb["D"], h_life=h_life, h_envelope=turb["h_last"],
                sigma=stage["sigma_MPa"], sigma_envelope=strength.blade_root(turb["rho"], geometric_an2),
                joint=b["rotor_joint"]["used"], same_topology=matches)


def main():
    selection = FEA.parent / "market" / "fit_screen.csv"
    with selection.open(encoding="utf-8") as file:
        selected = {r["uid"] for r in csv.DictReader(file) if r["fuel_WH_heat90_pass"] == "1"}
    input_bytes = (PROC / "recup_dropin_KV-3_a63a.json").read_bytes()
    rows = [r for r in json.loads(input_bytes)["rows"] if r["uid"] in selected]
    if len(rows) != len(selected) or {r["uid"] for r in rows} != selected:
        raise ValueError("Отбор market не совпал с опубликованными генотипами")
    merged = json.loads((PROC / "process_aws_v23e_recup_k1_KV-3.json").read_bytes())
    with recup_lane._state():
        profile_hash = PS.space_hash()
        if profile_hash != merged["config"]["space"] or merged["config"]["profile"] != recup_lane.PROFILE:
            raise ValueError("Происхождение пространства a63a не подтверждено")
        manifest, cases, _ = read_package("v34_choke")
        data = [mechanics(r, cases) for r in rows]
    print("# Механическая постановка для трёх коммерческих кандидатов KV-3\n")
    print("Три UID — одновальные машины с двумя осевыми ступенями и без отдельной силовой турбины. "
          "Штатная модель указывает 15 110 об/мин на валу двигателя, 14 950 об/мин на исходном интерфейсе редуктора. "
          "Предмет проверки — вторая ступень общей турбины (`turb2`). Во всех восьми случаях v3.4 choke "
          "два ротора, две ступени газогенератора и две отдельной силовой турбины. Полю `pt2` в коммерческих UID "
          "не соответствует ни одна физическая ступень по этой роли.\n")
    print("| UID | Сплав | T металла 2-й ступени, °C | Dср, мм | A по AN², м² | H по AN², мм | H эскиза, мм | Разность H | σ по AN², МПа | σ при H эскиза, МПа | Стык ротора |")
    print("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    for r in data:
        if r["same_topology"]:
            raise ValueError(f"{r['uid']}: появился вариант той же топологии, нужно полное сравнение")
        print(f"| {r['uid']} | {r['mat']} | {r['T']:.1f} | {r['D']*1000:.1f} | {r['A']:.5f} | "
              f"{r['h_life']*1000:.1f} | {r['h_envelope']*1000:.1f} | {r['h_life']/r['h_envelope']-1:+.1%} | "
              f"{r['sigma']:.1f} | {r['sigma_envelope']:.1f} | {r['joint']} |")
    print("\nВ `blocks/turbine.life_hot` последняя ступень неохлаждаемая. У неё восстановлены площадь кольца "
          "A = AN²/n² и высота H = A/(πDср). Для сравнения взята высота из `sizing.engine.turbine.h_last`, "
          "которую `evaluator` получает из эскиза `derive`. Столбцы σ рассчитаны одной функцией "
          "`strength_l1.blade_root` при тех же плотности и оборотах. Первый воспроизводит результат цепочки; "
          "второй показывает чувствительность к выбору проходного сечения. Коэффициент сужения взят из модели "
          "лопатки Frame 3. Оба значения — одномерная оценка центробежного растяжения, без концентрации в галтели.\n")
    print("**Вход в 3D.** Для этих UID `process` публикует эскиз турбины и постадийные AN²/температуры/ресурс. "
          "Конструктор `parts3d.axial_parts` ожидает согласованные `meanline.turbine.stages` "
          "(`Dm`, `H3`, `phi`, `alpha2_deg`, `chord_R`, `bx_R`, `T_rel_in`) и `strength.turb.disc.sigma_d_MPa`. "
          "Готовой записи с такими полями для коммерческих UID нет. 60 рабочих лопаток и 40 сопловых — умолчания "
          "блочной модели; в `blocks/concept.py` число рабочих лопаток введено для счёта деталей. "
          "Перед выпуском постановки нужно согласовать проходное сечение по массовому расходу и AN² "
          "ступени, рассчитать профиль и хорду выбранного венца, задать корневое сопряжение и диск со стыком "
          "конкретного UID. Для первой охлаждаемой и второй неохлаждаемой ступеней надо передавать отдельные "
          "температуры: `parts3d.axial_parts` наследует один признак охлаждения газогенератора для всех ступеней.\n")
    print("**Сверка происхождения.** Из опубликованного g (53 числа, округлены до шести знаков) воспроизведены "
          "допустимость, метка конфигурации, электрический КПД, масса и `life_hot_min_x2_h` каждой строки. "
          "SHA-256 ниже идентифицирует именно опубликованный список чисел (JSON в UTF-8 без пробелов). "
          "Для полной идентичности 3D-постановок нужен отдельный отпечаток целого входа механической модели.\n")
    for r in data:
        print(f"- `{r['uid']}` — `{r['g_sha256']}`")
    print(f"\nSHA-256 файла a63a `{sha(input_bytes)}`. Пространство `{profile_hash}`. "
          f"SHA-256 файла случаев v3.4 `{manifest['cases_sha256']}`.\n")
    print("| v3.4 | Газогенератор, об/мин | Силовая турбина, об/мин | Сплав turb2 | Сплав pt2 |")
    print("|---|---:|---:|---|---|")
    for c in cases:
        parts = {p["id"]: p for p in F.case_parts(c)[0]}
        t, pt = parts["turb2"], parts["pt2"]
        print(f"| {c['key']} | {t['rpm']:.0f} | {pt['rpm']:.0f} | {t['alloy']} | {pt['alloy']} |")
    print("\nВоспроизведение — `python routes/gtu/market/geometry_link.py`.")


if __name__ == "__main__":
    main()
