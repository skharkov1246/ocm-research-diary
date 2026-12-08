"""Один изменённый ген nt кандидата 001: цикл профиля recup_k1 и поэлементные аэродинамические правила L1."""
import copy
import hashlib
import inspect
import json
import math
from unittest.mock import patch

import turb2_meanline as model
import process_space as ps
from blocks import turbine


def genotype(row, nt):
    source = row["g"]
    expected = copy.deepcopy(ps.decode(source, "KV-3"))
    changed = list(source)
    if expected["turbine"]["nt"] != 2 or nt not in (2, 3):
        raise ValueError("Нужен исходный кандидат 001 с двумя осевыми ступенями")
    if nt == 3:
        expected["turbine"]["nt"] = nt
        i = ps.GI["nt"]
        changed[i] = ps.encode(expected)[i]
    if expected != ps.decode(changed, "KV-3"):
        raise ValueError("Изменилось что-то кроме числа ступеней")
    return changed


def compressor(fc, geom, chain, full_flow):
    fs = model.track.FS()
    types, mats, mus = fs.stage_types(fc), fs._stage_mats(fc), fs.stage_mus(fc)
    ccs = []
    for k, (t, mat, mu, row) in enumerate(zip(types, mats, mus, chain["stages"], strict=True)):
        if t == "О":   # funnel_l1.solve_l1 использует для осевой ступени eta_comp; отдельной модели cc_stage нет.
            ccs.append(None)
            continue
        double = k == 0 and fc["inlet"] == "двух"
        m = full_flow / fc["cores"] / (2 if double else 1)
        cc = model.ml.cc_stage(row["T1"], row["p1"], m, row["pi"], geom["n"], mu, fc["kcm"], fc["zc"],
                               double, fc["kD_case"], eta0=row["eta"],
                               d_pen=model.level1.stage_pen(t, mat, k, fc["inlet"]), typ=t)
        if not cc["ok"]:
            raise ValueError(f"Компрессор, ступень {k+1}: {cc['why']}")
        ccs.append(cc)
    return ccs


def meanline(params, stage_ref, fc):
    gas = model.track.FS()._E()
    t, p, b = params["T0in"], params["p0in"], params["b"]
    m0, m = params["m"], params["m"]
    mix = params["mix"] or []
    output = []
    for i, reference in enumerate(stage_ref):
        if not math.isclose(t, reference["T01"]) or not math.isclose(m/m0, reference["mu"]):
            raise ValueError("Межступенчатые расход или энтальпия разошлись с моделью процесса")
        # Равная мощность ступеней при смешении: удельную работу делим на реальный расход данного венца.
        work = params["w_tot"] / params["nst"] / (m/m0)
        result = model.ml.ax_turbine(t, p, b, m, params["U"], params["n"], work, 1, params["phi"], fc["zn"], fc["zt"])
        [s] = result["stages"]
        p3 = p / result["ER"]
        output.append(dict(s, stage=i+1, m=m, T01=t, p01=p, pout=p3, work=work))
        p, t = p3, s["T03"]
        if i < len(mix):
            x, t_air = mix[i]
            if x:
                added = m0 * x
                new_b = b*m/(m+added)
                t = gas.T_h((m*gas.h(t, b) + added*gas.h(t_air, 0))/(m+added), new_b)
                m, b = m+added, new_b
    if not math.isclose(sum(s["m"]*s["work"] for s in output), m0*params["w_tot"]):
        raise ValueError("Не замкнулся баланс работы на всех ступенях")
    return output


def capture_cycle(g, uid):
    fs = model.track.FS()
    actual_chain, actual_axial = turbine.chain_stages, fs.axial_stages
    cases, inputs = [], []

    def trace_axial(*args, **kwargs):
        result = actual_axial(*args, **kwargs)
        inputs.append((inspect.signature(actual_axial).bind(*args, **kwargs).arguments, result))
        return result

    def trace_chain(concept, fc, perf, geom, ch, flow):
        cases.append((fc, geom, ch, flow))
        with patch.object(fs, "axial_stages", trace_axial):
            return actual_chain(concept, fc, perf, geom, ch, flow)

    with patch.object(turbine, "chain_stages", trace_chain):
        record = model.pe.evaluate(g, "KV-3", detail=True, uid=uid)
    [(fc, geom, ch, flow)] = cases
    return record, fc, geom, ch, flow, inputs


def calculate(row, nt):
    g = genotype(row, nt)
    record, fc, geom, ch, flow, inputs = capture_cycle(g, row["uid"] if nt == 2 else "diagnostic-001-nt3")
    [(params, reference)] = inputs
    if not ch["ok"] or params["nst"] != nt or fc["rotors"] != 1 or len(reference) != nt:
        raise ValueError("Отсутствует полный цикл или исходные границы всех ступеней")
    if nt == 2 and not all((record["feasible"], record["eff_el"] == row["eff_el"],
                            record["mass_t"] == row["mass_t"], record["life_hot_min_x2_h"] == row["life_x2_h"])):
        raise ValueError("Исходный 001 не воспроизводится")
    ccs = compressor(fc, geom, ch, flow)
    wheels = meanline(params, reference, fc)
    rules = model.level1.ml_rules(fc, dict(ccs=ccs, tm=dict(stages=wheels), pm=None))
    bl = record["blocks"]
    hard = [r for r in bl["rules"] if r["code"] in record["reject"] and not r["ok"]]
    if {r["code"] for r in hard} != set(record["reject"]):
        raise ValueError("Причины блокировки не совпали с таблицей критериев")
    return dict(nt=nt, changed_g=g[ps.GI["nt"]], g_hash=hashlib.sha256(json.dumps(g, separators=(",", ":")).encode()).hexdigest(),
                process_ok=record["feasible"], efficiency=record["eff_el"], air=flow, rpm=geom["n"], U=params["U"],
                cooling=bl["life_hot"]["stages"], life=record["life_hot_min_x2_h"], process_failed=hard,
                compressor_stages=len(ccs), ccs=ccs, wheels=wheels, rules=rules, target=params["p_exit"],
                pressure_delta=wheels[-1]["pout"]/params["p_exit"]-1)


def run():
    raw = model.ARCHIVE.read_bytes()
    [row] = [r for r in json.loads(raw)["rows"] if r["uid"] == model.UID]
    with model.recup_lane._state():
        return [calculate(row, n) for n in (2, 3)]


def main():
    cases = run()
    print("# Модификация KV-3:001:00937349: третья ступень общей турбины\n")
    print("Сравнены исходный 53-параметрический генотип и производный вариант с заменой одного гена "
          "`nt`. Использована штатная кодировка профиля `recup_k1`. После декодирования изменяется только "
          "число осевых ступеней. Для каждого варианта заново выполнен `process_eval.evaluate` с моделью цепочки "
          "и проверками проекта. Число ступеней меняет размер турбины и скорость на среднем радиусе.\n")
    print("| Ступеней | Расход воздуха, кг/с | U, м/с | Обороты, об/мин | КПД цикла, % | Мин. ресурс горячей части ×½, ч | Допуск процесса | Остаток полного p по L1 |")
    print("|---:|---:|---:|---:|---:|---:|---|---:|")
    for c in cases:
        print(f"| {c['nt']} | {c['air']:.3f} | {c['U']:.2f} | {c['rpm']:.0f} | {c['efficiency']:.3f} | "
              f"{c['life']:.1f} | {'пройден' if c['process_ok'] else 'отказ'} | {c['pressure_delta']:+.2%} |")
    print("\n**Критерии процесса для трёхступенчатой машины**\n")
    for rule in cases[1]["process_failed"]:
        print(f"- `{rule['code']}` — {rule['val']:g} при пределе {rule['lim']:g}. {rule['text']}")
    old, new = (c["cooling"][1] for c in cases)
    print(f"\nОграничивает ресурс в обоих вариантах вторая рабочая лопатка из {new['mat']}. "
          f"Расчётная температура металла растёт с {old['T_metal_C']:.1f} до {new['T_metal_C']:.1f} °C, "
          f"напряжение снижается с {old['sigma_MPa']:.1f} до {new['sigma_MPa']:.1f} МПа. "
          f"Входной газ второго неохлаждаемого соплового аппарата достигает {new['T_gas_C']:.1f} °C.")
    print("\n**Аэродинамика уровня 1.** Каждую осевую ступень посчитали методом среднего радиуса "
          "`ax_turbine` с Kacker–Okapuu. Полное давление за предыдущим ротором передано в следующий венец. "
          "Подмес воздуха после ротора задан теми же расходом и энтальпией, что в цикле. "
          "Проверены расход смешения, температуры на входе и суммарная работа. "
          "В таблице все отказы штатных правил `funnel_l1.ml_rules` для каждой турбинной ступени. "
          f"Давления на входе и выходе полные. Целевое давление на выходе {cases[0]['target']/1000:.2f} кПа.\n")
    print("| Ступеней | Венец | ṁ, кг/с | T₀ входа, K | p₀ вх. → вых., кПа | Δh, кДж/кг | H₃, мм | М₂ втулки | R втулки | Нарушенные правила L1 |")
    print("|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    for c in cases:
        for s in c["wheels"]:
            bad = [r["code"] for r in c["rules"] if r["code"].startswith("t") and
                   r["code"].endswith("_"+str(s["stage"])) and not r["ok"]]
            print(f"| {c['nt']} | {s['stage']} | {s['m']:.3f} | {s['T01']:.2f} | {s['p01']/1e3:.2f} → {s['pout']/1e3:.2f} | "
                  f"{s['work']/1e3:.2f} | {s['H3']*1e3:.2f} | {s['M2_hub']:.3f} | {s['reaction_hub']:.3f} | {', '.join(bad) or 'пройдены'} |")
    print("\n**Компрессор.** В обоих циклах три осевые ступени и одно центробежное колесо. "
          "Для осевых ступеней использованы штатные КПД и проверки процесса; `ml_rules` отдельных "
          "венцовых критериев для осевого компрессора не задаёт. Для центробежного колеса пересчитан "
          "`cc_stage` на T₀, p₀, расходе и степени повышения давления этой ступени из соответствующего цикла.\n")
    print("| Ступеней турбины | M₁t | W₂/W₁t | D₁t/D₂ | α₂, ° | β₂ лопатки, ° | Нарушенные критерии компрессора |")
    print("|---:|---:|---:|---:|---:|---:|---|")
    for c in cases:
        [cc] = [s for s in c["ccs"] if s]
        bad = [r["code"] for r in c["rules"] if not r["code"].startswith("t") and not r["ok"]]
        print(f"| {c['nt']} | {cc['M1t']:.3f} | {cc['W2_W1t']:.3f} | {cc['D1t_D2']:.3f} | {cc['alpha2_deg']:.2f} | "
              f"{cc['beta2b_deg']:.2f} | {', '.join(bad) or 'пройдены'} |")
    print("\nКПД остановленного варианта — выход термодинамической модели до применения критериев допуска. "
          "Корреляции потерь L1 являются отдельной проверкой на границах процесса: обновлённые потери не "
          "подавались обратно в оптимизацию цикла. Эта проверка не заменяет расчёт обтекания лопаток или прочности.\n")
    for c in cases:
        print(f"- `nt={c['nt']}`, значение гена {c['changed_g']}, SHA-256 генотипа `{c['g_hash']}`")
    print("\nВоспроизведение — `python routes/gtu/market/stage_alternative.py`.")


if __name__ == "__main__":
    main()
