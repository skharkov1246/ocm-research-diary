"""Recalculate the archived 014 pair with one extra gas-generator stage and the original free power turbine."""
import json
import math

import stage_alternative as alt

UIDS = ("KV-3:014:00987079", "KV-3:014:00909203")


def evaluate(row, nt):
    g = list(row["g"])
    decoded = alt.ps.decode(g, "KV-3")
    if decoded["shaft"]["drive"] != "свободная СТ" or decoded["turbine"]["nt"] != 1 or decoded["hx"]["reheat"] or nt not in (1, 2):
        raise ValueError("Expected the two-shaft 014 case without reheat")
    if nt == 2:
        decoded["turbine"]["nt"] = 2
        i = alt.ps.GI["nt"]
        g[i] = alt.ps.encode(decoded)[i]
    if decoded != alt.ps.decode(g, "KV-3"):
        raise ValueError("Additional design parameters changed")
    return analyze(row, nt, g)


def analyze(row, nt, g, expected_npt=2):
    rec, fc, geom, ch, air, inputs = alt.capture_cycle(g, row["uid"] if nt == 1 else row["uid"]+"-nt2")
    if not ch["ok"] or (fc["rotors"], fc["nt"], fc["npt"]) != (2, nt, expected_npt):
        raise ValueError("Incomplete physical cycle")
    if nt == 1 and not (rec["feasible"] and rec["eff_el"] == row["eff_el"] and rec["mass_t"] == row["mass_t"]
                        and rec["life_hot_min_x2_h"] == row["life_x2_h"]):
        raise ValueError("Source archive record did not reproduce")
    (gg, ref_gg), (pt, ref_pt) = inputs
    if (ref_gg[0]["section"], ref_pt[0]["section"]) != ("турбина газогенератора", "силовая турбина"):
        raise ValueError("Physical sections did not match")
    if not (math.isclose(gg["n"], geom["n"]) and
            math.isclose(pt["n"], 60*geom["pt"]["U"]/(math.pi*geom["pt"]["D"]))):
        raise ValueError("Different shaft speed")
    wheels_gg = alt.meanline(gg, ref_gg, fc)
    # No reheat in either genotype. Verify the outlet composition, mass and total enthalpy after coolant mixing.
    gas = alt.model.track.FS()._E()
    mix = gg["mix"] or []
    mu = 1 + sum(x for x, _ in mix)
    b = gg["b"]/mu
    hmix = gas.h(gg["T0in"], gg["b"]) - gg["w_tot"] + sum(x*gas.h(t, 0) for x, t in mix)
    t_mixed = gas.T_h(hmix/mu, b)
    if not (math.isclose(gg["m"]*mu, pt["m"]) and math.isclose(b, pt["b"])
            and math.isclose(t_mixed, pt["T0in"], abs_tol=0.005)):
        raise ValueError(f"GG outlet energy, composition or mass disagrees with PT inlet: {t_mixed} vs {pt['T0in']}")
    recovery = pt["p0in"]/gg["p_exit"]
    if not 0 < recovery <= 1:
        raise ValueError("Inconsistent duct pressure recovery")
    pt_coupled = dict(pt, p0in=wheels_gg[-1]["pout"]*recovery)
    wheels_pt = alt.meanline(pt_coupled, ref_pt, fc)
    ccs = alt.compressor(fc, geom, ch, air)
    rules = alt.model.level1.ml_rules(fc, dict(ccs=ccs, tm=dict(stages=wheels_gg), pm=dict(stages=wheels_pt)))
    fail = [r for r in rec["blocks"]["rules"] if r.get("hard") and not r["ok"]]
    if {r["code"] for r in fail} != set(rec["reject"]):
        raise ValueError("Can't reconcile the list of hard cycle failures")
    dropin = alt.model.recup_lane.dropin_fields(rec)
    bl = rec["blocks"]
    return dict(uid=row["uid"], nt=nt, gg=wheels_gg, pt=wheels_pt, rpm_gg=gg["n"], rpm_pt=pt["n"],
                rules=rules, failed=fail, cycle=rec["feasible"], life=rec["life_hot_min_x2_h"],
                limiting=min(rec["blocks"]["life_hot"]["stages"], key=lambda s:s["life_min_x2_h"]),
                eff=rec["eff_el"], size=dropin["pkg_fit"], recovery=recovery, target_gg=gg["p_exit"], target_pt=pt["p_exit"],
                cooling_flags=[(s["ngv_cooled"], s["cooled"]) for s in ref_gg],
                air=air, gg_mix_kg_s=[gg["m"]*x for x, _ in mix], gg_life=bl["life_hot"]["stages"][:nt],
                heat=dropin["exh_heat_above_120C_x"], exhaust=dropin["W_exh"], egt=dropin["EGT_C"],
                terminal_kw=bl["P_el_kW"], fuel_kg_s=bl["fuel_kg_s"], water_t_h=bl["water_t_h"],
                t_mixing_error=t_mixed-pt["T0in"], gene=g[alt.ps.GI["nt"]])


def run():
    rows = {r["uid"]:r for r in json.loads(alt.model.ARCHIVE.read_bytes())["rows"]}
    with alt.model.recup_lane._state():
        return [evaluate(rows[uid], n) for uid in UIDS for n in (1, 2)]


def main():
    cases = run()
    print("# Два вала, дополнительная ступень газогенератора\n")
    print("Добавление второй ступени ГГ устраняет нарушения по числу Маха и реактивности у втулки "
          "в обеих машинах. Неохлаждаемая рабочая лопатка новой ступени ограничивает расчётный ресурс "
          "примерно 42 часами. Оба варианта отклонены. Профиль `recup_k1` разрешает охлаждение только "
          "первой ступени класса K. Охлаждение второй ступени изменило бы и профиль, и баланс отбора воздуха.\n")
    print("Для двух исходных вариантов 014 изменён только ген `nt` газогенератора (ГГ). На отдельном валу сохранены обе "
          "ступени силовой турбины (СТ). Воспроизведены КПД, масса и расчётный ресурс обеих архивных точек. "
          "Для производных машин заново выполнен штатный цикл `process_eval.evaluate` в профиле `recup_k1`.\n")
    print("| UID | ГГ+СТ | Обороты ГГ/СТ | КПД, % | Мин. расч. ресурс, ч | Ограничивающая лопатка | Боковой W×H, м | Допуск цикла |")
    print("|---|---:|---:|---:|---:|---|---|---|")
    for c in cases:
        s, size = c["limiting"], c["size"]
        print(f"| {c['uid']} | {c['nt']}+2 | {c['rpm_gg']:.0f}/{c['rpm_pt']:.0f} | {c['eff']:.3f} | "
              f"{c['life']:.1f} | {s['turbine']}{s['stage']}, {s['T_metal_C']:.1f} °C, {s['sigma_MPa']:.1f} МПа | "
              f"{size['side_W_m']:.3f}×{size['H_m']:.3f} | {', '.join(r['code'] for r in c['failed']) or 'пройден'} |")
    print("\nПредельные габариты боковой модели по ширине и высоте 2,6×3,2 м. Расчётный КПД показывает результат "
          "теплового баланса. У производных машин горячая часть не проходит критерий 25 000 ч. Дополнительно газ "
          "перед неохлаждаемым СА второй ступени ГГ превышает предел:\n")
    for c in cases:
        if c["nt"] == 2:
            [r] = [r for r in c["failed"] if r["code"] == "ngv_T2"]
            print(f"- {c['uid']} — {r['val']:.1f} °C при пределе {r['lim']:.1f} °C.")
    print("\n**Средняя линия на расходе и работе пересчитанного цикла.** Внутри обеих секций полное давление "
          "передаётся от венца к венцу. После охлаждающего подмеса проверены расход, состав и энтальпия на стыке валов. "
          f"Принят коэффициент сохранения полного давления перехода {cases[0]['recovery']:.3f}, полученный из "
          "границ штатного цикла. Деление давления ниже показывает рассчитанное и заданное значения в кПа.\n")
    print("| UID | ГГ+СТ | p₀ за ГГ, расч./цель | p₀ за СТ, расч./цель | Отклонение выхода СТ | Нарушенные правила L1 |")
    print("|---|---:|---:|---:|---:|---|")
    for c in cases:
        pg, pp = c["gg"][-1]["pout"], c["pt"][-1]["pout"]
        print(f"| {c['uid']} | {c['nt']}+2 | {pg/1000:.2f} / {c['target_gg']/1000:.2f} | "
              f"{pp/1000:.2f} / {c['target_pt']/1000:.2f} | {pp/c['target_pt']-1:+.2%} | "
              f"{', '.join(r['code'] for r in c['rules'] if not r['ok']) or 'пройдены'} |")
    print("\n| UID | ГГ+СТ | Венец | ṁ, кг/с | T₀ входа, К | p₀ входа, кПа | Δh, кДж/кг | H₃, мм | М₂ у втулки | R у втулки |")
    print("|---|---:|---|---:|---:|---:|---:|---:|---:|---:|")
    for c in cases:
        for role, name in (("gg", "ГГ"), ("pt", "СТ")):
            for s in c[role]:
                print(f"| {c['uid']} | {c['nt']}+2 | {name}{s['stage']} | {s['m']:.3f} | {s['T01']:.2f} "
                      f"| {s['p01']/1000:.2f} | {s['work']/1000:.2f} | {s['H3']*1000:.2f} | "
                      f"{s['M2_hub']:.3f} | {s['reaction_hub']:.3f} |")
    print("\nПравила `funnel_l1.ml_rules` применены ко всем турбинным ступеням и центробежным колёсам. "
          "Осевые компрессорные ступени учитываются в штатном процессе. Полное давление за последним ротором "
          "получено на фиксированных расходах и работах. Для согласованного цикла с потерями L1 нужна обратная "
          "связь по давлению. Ресурс в таблице следует из принятой проектом кривой длительной прочности.\n")
    print("Воспроизведение — `python routes/gtu/market/stage_alternative_014.py`.")


if __name__ == "__main__":
    main()
