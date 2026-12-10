"""Use the existing unrestricted design space to isolate cooling of the second GG stage on two 014 derivatives."""
import copy
import json
import math
from unittest.mock import patch

import stage_alternative_014 as dual
import archive_steam as steam

alt = dual.alt


def row_pair(row):
    ps = alt.ps
    expected = ps.decode(row["g"], "KV-3")
    expected["turbine"]["nt"] = 2
    if expected["turbine"]["cool"] != "K" or expected["turbine"]["n_cool"] != 1 or expected["hx"]["reheat"]:
        raise ValueError("Expected the archived cast K1 machine without reheat")
    restricted = list(row["g"])
    restricted[ps.GI["nt"]] = ps.encode(expected)[ps.GI["nt"]]
    restricted[ps.GI["ncool"]] = 0.99
    if ps.decode(restricted, "KV-3") != expected:
        raise ValueError("The profile no longer clamps cooling to stage 1")
    control = dual.analyze(row, 2, restricted)
    profile = expected.pop("_profile")
    # Preserve the categorical design request prior to the original decoder's alloy/rotor compatibility repair.
    original_join = ps._pick(ps.PROFILES[profile]["join"], row["g"][ps.GI["join"]])
    with patch.object(ps, "PROFILE", ""):
        if ps.OBJECTIVE != "eff" or ps.MIN_TRL != 5:
            raise ValueError("The archive objective or minimum TRL differs")
        genome = ps.encode(expected)
        genome[ps.GI["xrh"]] = row["g"][ps.GI["xrh"]]
        genome[ps.GI["join"]] = ps._cat_x("join", original_join, "")
        if ps.decode(genome, "KV-3") != expected:
            raise ValueError("Control does not reproduce every decoded setting and its repair history")
        full_k1 = dual.analyze(row, 2, genome)
        for key in ("eff", "life", "fuel_kg_s", "gg_mix_kg_s", "limiting", "size", "failed", "rules", "gg", "pt"):
            if full_k1[key] != control[key]:
                raise ValueError(f"Unrestricted K1 differs from its profile control in {key}")
        cooled = copy.deepcopy(expected)
        cooled["turbine"]["n_cool"] = 2
        genome[ps.GI["ncool"]] = ps.encode(cooled)[ps.GI["ncool"]]
        if ps.decode(genome, "KV-3") != cooled:
            raise ValueError("K2 changed additional decoded settings")
        full_k2 = dual.analyze(row, 2, genome)
    for data, prescribed in ((control, [.055]), (full_k2, [.110, .055])):
        if len(prescribed) != len(data["gg_mix_kg_s"]) or not all(
            math.isclose(x*data["air"], actual, rel_tol=1.e-7) for x, actual in zip(prescribed, data["gg_mix_kg_s"])
        ):
            raise ValueError("Mass injected after each rotor differs from the prescribed cooling model")
        if data["cooling_flags"] != [(True, True), (len(prescribed) == 2, len(prescribed) == 2)]:
            raise ValueError("Either stator or rotor cooling did not switch")
    return control, full_k2


def station(case, ref, steam_props, pinch=15, boiler_eff=None):
    """Steam from exhaust (t/h) and station fuel saving at 8 t/h (USD/y); pinch in K, backup boiler LHV efficiency
    (default archive_steam.BOILER_EFF)."""
    kw = ref["power_kW"]
    if not math.isclose(case["terminal_kw"], kw, abs_tol=.5) or case["water_t_h"]:
        raise ValueError("Different electricity boundary or steam injection")
    turbine = kw/1000*360/case["eff"]
    base = kw/1000*ref["heat_rate_kJ_kWh"]/1000
    if not math.isclose(case["fuel_kg_s"], turbine*1e9/3600/steam.hr.LHV_CH4, rel_tol=.0002):
        raise ValueError("Fuel flow does not reproduce the turbine heat rate")
    cap, _ = steam.capacity(case["exhaust"], case["egt"], turbine, steam_props, pinch)
    gs_cap, _ = steam.capacity(ref["exh_flow_kg_s"], ref["exh_temp_C"], base, steam_props, pinch)
    boiler = steam_props[1]/1.e6/(steam.BOILER_EFF if boiler_eff is None else boiler_eff)
    saved = (base + max(0, 8-gs_cap)*boiler) - (turbine + max(0, 8-cap)*boiler)
    return cap, saved*steam.HOURS*steam.PRICE


def run():
    rows = {r["uid"]:r for r in json.loads(alt.model.ARCHIVE.read_bytes())["rows"]}
    [ref] = [r for r in json.loads(steam.FLEET.read_bytes())["records"] if r["variant"] == "GS"]
    props = steam.steam_properties(steam.PRESSURE_BAR, 105, 5)
    with alt.model.recup_lane._state():
        pairs = [row_pair(rows[uid]) for uid in dual.UIDS]
    for pair in pairs:
        for c in pair:
            c["steam_t_h"], c["saving_usd_y"] = station(c, ref, props)
    return pairs


def main():
    pairs = run()
    print("# Две охлаждаемые ступени газогенератора в полном пространстве проекта\n")
    print("Класс K2 улучшает ресурс второй рабочей лопатки. Минимальный расчётный ресурс всей горячей части "
          "теперь задаёт первая лопатка ГГ. Ни одна из двух машин не достигает 25 000 ч.\n")
    print("Во всех строках две осевые ступени ГГ и две ступени свободной СТ. Штатный профиль "
          "`recup_k1` ограничивает охлаждение первой ступенью даже при максимальном значении гена `ncool`. "
          "Альтернатива K2 посчитана отдельно в существующем полном пространстве проекта (пустой профиль, "
          "исходная цель КПД, минимальный TRL 5). При обратном кодировании сохранены выбор соединения ротора до "
          "автокоррекции и координата отключённого подогрева. Контрольный K1 совпадает с ограниченным профилем "
          "по всем декодированным параметрам, журналу автокоррекции и результатам венцов. "
          "У K2 изменён единственный физический параметр `turbine.n_cool`.\n")
    print("| UID | Ступени с охлаждением | Расход воздуха, кг/с | Подмес за ГГ1 / ГГ2, кг/с | Металл ГГ1 / ГГ2, °C | Ресурс ГГ1 / ГГ2, ч | Общий КПД, % | Боковой W×H, м |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|")
    for pair in pairs:
        for n, c in enumerate(pair, 1):
            s1, s2 = c["gg_life"]
            air = c["gg_mix_kg_s"] + [0]
            print(f"| {c['uid']} | {n} | {c['air']:.3f} | {air[0]:.3f} / {air[1]:.3f} | {s1['T_metal_C']:.1f} / {s2['T_metal_C']:.1f} | "
                  f"{s1['life_min_x2_h']:.1f} / {s2['life_min_x2_h']:.1f} | {c['eff']:.3f} | "
                  f"{c['size']['side_W_m']:.3f}×{c['size']['H_m']:.3f} |")
    print("\nВ классе K второй сопловой аппарат и рабочая лопатка охлаждаются при `n_cool=2`. На СА1 "
          "по модели выделяется 5,5% расхода воздуха в обоих вариантах. Для K1 за ротором 1 добавляется 5,5%. "
          "Для K2 в этом же сечении добавляется 11% (ротор 1 и СА2), за ротором 2 ещё 5,5%. "
          "U и C не охлаждают эти лопатки, N охлаждает СА1, P допускает только одну охлаждаемую ступень "
          "при печатном колесе. В проектной кривой ресурса высокие значения второй лопатки являются экстраполяцией "
          "или корреляционной оценкой, их нельзя принимать за подтверждённую наработку.\n")
    print("| UID | Охлаждаемых ступеней | Блокирующие критерии процесса | Нарушенные правила L1 | p₀ вых. СТ, кПа | Отклонение от 106,97 кПа | Пар без котла, т/ч | Годовая экономия топлива против GS, $ |")
    print("|---|---:|---|---|---:|---:|---:|---:|")
    for pair in pairs:
        for n, c in enumerate(pair, 1):
            p = c["pt"][-1]["pout"]
            print(f"| {c['uid']} | {n} | {', '.join(r['code'] for r in c['failed'])} | "
                  f"{', '.join(r['code'] for r in c['rules'] if not r['ok']) or 'пройдены'} | "
                  f"{p/1000:.2f} | {p/c['target_pt']-1:+.2%} | {c['steam_t_h']:.3f} | {c['saving_usd_y']:+,.0f} |")
    print("\nДля расхода газа и выпуска пара приняты равная электрическая мощность GS, пар 8 т/ч, "
          "11,31325 бар абс., питательная вода 105 °C, пинч 15 К, КПД резервного котла 90%, "
          "6000 ч/год и 6 $/ГДж. Это сравнение топливных расходов при заданном режиме; влияние ресурса, "
          "ремонтов и CAPEX в нём отсутствует. Давление получено отдельным последовательным L1 "
          "по всем ступеням при фиксированных расходах и работах штатного цикла.\n")
    print("Воспроизведение — `python routes/gtu/market/stage_alternative_cooling.py`.")


if __name__ == "__main__":
    main()
