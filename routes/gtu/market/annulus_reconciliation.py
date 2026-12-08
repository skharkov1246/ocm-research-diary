"""Выход второй ступени коммерческих UID: проследить оба вычисления H до расхода и плотности.

python routes/gtu/market/annulus_reconciliation.py > routes/gtu/market/annulus_reconciliation.md
"""
import csv
import hashlib
import inspect
import json
import math
import sys
from pathlib import Path
from unittest.mock import patch

from scipy.optimize import brentq

GTU = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(GTU / "process"))
import recup_lane
import process_eval as PE
import process_space as PS
from blocks import turbine


def close(a, b):
    if not math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-12):
        raise ValueError(f"Расходное уравнение не замкнулось: {a} / {b}")


def exit_state(gas, s, states):
    last = states[-1]
    b = s["b"] / last["mu"]
    rg = gas.Rg(b)
    t03 = gas.T_h(gas.h(last["T01"], b) - s["w_tot"] / len(states) / last["mu"], b)
    p03 = last["p01"] * math.exp((gas.s0(t03, b) - gas.s0(last["T01"], b)) / (s["eta_p"] * rg))
    return b, rg, t03, p03


def reconcile(row):
    fs = turbine.T.FS()
    gas = fs._E()
    # Наблюдаем только вызовы штатных функций на настоящих входах recup_k1.
    # Вложенный вызов axial_stages относится именно к chain_stages, а не к промежуточному поиску оборотов.
    run_chain, run_axial = turbine.chain_stages, fs.axial_stages
    traces, stages = [], []

    def trace_axial(*args, **kwargs):
        inputs = inspect.signature(run_axial).bind(*args, **kwargs).arguments
        result = run_axial(*args, **kwargs)
        stages.append((inputs, result))
        return result

    def trace_chain(concept, fc, perf, geom, chain, flow):
        traces.append((concept, fc, perf, geom, chain, flow))
        with patch.object(fs, "axial_stages", trace_axial):
            return run_chain(concept, fc, perf, geom, chain, flow)

    with patch.object(turbine, "chain_stages", trace_chain):
        rec = PE.evaluate(row["g"], recup_lane.KV, detail=True, uid=row["uid"])
    if not (rec["feasible"] and rec["label"] == row["label"] and rec["eff_el"] == row["eff_el"]
            and rec["life_hot_min_x2_h"] == row["life_x2_h"] and rec["npt"] == 0):
        raise ValueError(f"{row['uid']}: точка не воспроизведена")
    [(concept, fc, perf, geom, chain, flow)] = traces
    [(s, states)] = stages
    assert len(states) == 2 and concept["rotors"] == fc["cores"] == 1
    old = perf["r"]["t"]
    mass0 = old["m"] * flow / fc["cores"]
    rho0 = old["p_out"] / (gas.Rg(old["b"]) * old["T_out"])
    ca, dm = fc["phit"] * geom["tg"]["U"], geom["tg"]["D"]
    h0 = geom["tg"]["h"]
    close(mass0 / (rho0 * ca * math.pi * dm), h0)
    close(ca, s["U"] * s["phi"])
    close(dm, 60 * s["U"] / (math.pi * s["n"]))

    # Что в действительности пришло из 1-й ступени. В этой конфигурации
    # диск продувается за турбину, на выходе 2-й ступени нового подмеса нет.
    [(x, _)] = s["mix"]
    last = states[-1]
    close(last["mu"], 1 + x)
    close(s["m"], mass0)
    close(x * mass0, flow * chain["xr"])
    if not chain["purge"]["lost"]:
        raise ValueError("Изменилась схема выхода воздуха продувки")
    mass = s["m"] * last["mu"]
    b, rg, t03, p03 = exit_state(gas, s, states)
    t3 = gas.T_h(gas.h(t03, b) - 0.5 * ca**2, b)
    p3 = p03 * math.exp((gas.s0(t3, b) - gas.s0(t03, b)) / rg)
    rho03, rho3 = p03 / (rg * t03), p3 / (rg * t3)
    h = last["h3"]
    close(h, mass / (rho3 * ca * math.pi * dm))
    close(h, last["AN2"] / (math.pi * dm * geom["n"]**2))
    ratios = (mass / mass0, rho0 / rho03, rho03 / rho3)
    close(math.prod(ratios), h / h0)

    # Равные условия: подставляем ровно ту же массу, состав и статические
    # p,T в штатный derive, на отдельной копии словарей. Это проверка формулы.
    target = turbine.T.package_target(concept["kv"], n_out=geom["n"])
    close(fs.derive(fc, target, perf)["tg"]["h"], h0)
    same = dict(perf, r=dict(perf["r"], t=dict(old, m=mass / flow * fc["cores"], b=b, T_out=t3, p_out=p3)))
    common_h = fs.derive(fc, target, same)["tg"]["h"]
    close(common_h, h)

    # В секционном цикле роторный воздух смешивается только ПОСЛЕ вычисления работы.
    # Отложив это же смешение, проверяем отдельно причину невязки полных p,T.
    unmixed = dict(s, mix=None)
    _, _, unmixed_t, unmixed_p = exit_state(gas, unmixed, run_axial(**unmixed))
    close(unmixed_t, old["T_out"])
    close(unmixed_p, old["p_out"])

    # Сохраняем реальный постадийный подмес, входные параметры, D, ca, ηпол
    # и давление выхода секции. Освобождаем только суммарную удельную работу.
    def pressure_residual(work):
        trial = dict(s, w_tot=work)
        return exit_state(gas, trial, run_axial(**trial))[-1] - old["p_out"]
    work = brentq(pressure_residual, 0.9*s["w_tot"], 1.1*s["w_tot"])
    closed = dict(s, w_tot=work)
    closed_stages = run_axial(**closed)
    _, _, closed_t, closed_p = exit_state(gas, closed, closed_stages)
    close(closed_p, old["p_out"])
    if any(v["M2"] is None for v in closed_stages):
        raise ValueError("Пробная постановка не даёт действительного числа Маха за сопловым аппаратом")
    return dict(uid=row["uid"], dm=dm, ca=ca, mass0=mass0, mass=mass, h0=h0, h=h, rho0=rho0, rho3=rho3,
                p0=old["p_out"], t0=old["T_out"], p03=p03, t03=t03, p3=p3, t3=t3, ratios=ratios,
                closure=abs(common_h-h), closed_h=closed_stages[-1]["h3"], closed_t=closed_t,
                work0=s["w_tot"], work=work)


def main():
    with (GTU / "market/fit_screen.csv").open(encoding="utf-8") as file:
        selected = {r["uid"] for r in csv.DictReader(file) if r["fuel_WH_heat90_pass"] == "1"}
    raw = (GTU / "process/recup_dropin_KV-3_a63a.json").read_bytes()
    rows = [r for r in json.loads(raw)["rows"] if r["uid"] in selected]
    if len(rows) != len(selected) or {r["uid"] for r in rows} != selected:
        raise ValueError("Не все отобранные UID однозначно восстановлены")
    with recup_lane._state():
        profile = PS.space_hash()
        data = [reconcile(r) for r in rows]
    print("# Выходное сечение второй ступени, три одновальных варианта KV-3\n")
    print("Обе модели используют A = ṁ/(ρ·ca), H = A/(π·Dср). Для каждого UID обороты, Dср и осевая "
          "скорость ca совпадают. Разницу дают массовый расход и плотность на выходе. Эскиз "
          "(`funnel_space.derive` после `blocks.evaluator._patched_perf`) берёт расход секции при входе в турбину, "
          "p и T выхода секции без преобразования в статические величины и состав из быстрого цикла. "
          "Постадийный путь (`blocks.turbine.chain_stages → funnel_space.axial_stages`) возвращает "
          "охлаждающий воздух первого ротора перед второй ступенью, разбавляет газ и вычисляет собственные "
          "полные и статические параметры газа за последним ротором. Дисковая продувка этих вариантов "
          "уходит за последнюю турбину и не входит в расход через второй ротор.\n")
    print("| UID | Dср, мм | ca, м/с | ṁ эскиз → ступень, кг/с | ρ эскиз → ступень, кг/м³ | A эскиз → ступень, м² | H эскиз → ступень, мм |")
    print("|---|---:|---:|---:|---:|---:|---:|")
    for r in data:
        print(f"| {r['uid']} | {1000*r['dm']:.2f} | {r['ca']:.2f} | {r['mass0']:.3f} → {r['mass']:.3f} | "
              f"{r['rho0']:.5f} → {r['rho3']:.5f} | {r['mass0']/r['rho0']/r['ca']:.5f} → {r['mass']/r['rho3']/r['ca']:.5f} | "
              f"{1000*r['h0']:.2f} → {1000*r['h']:.2f} |")
    print("\n| UID | p секции, кПа | p₀₃ ступени, кПа | p₃ стат., кПа | T секции, K | T₀₃ ступени, K | T₃ стат., K |")
    print("|---|---:|---:|---:|---:|---:|---:|")
    for r in data:
        print(f"| {r['uid']} | {r['p0']/1e3:.2f} | {r['p03']/1e3:.2f} | {r['p3']/1e3:.2f} | "
              f"{r['t0']:.2f} | {r['t03']:.2f} | {r['t3']:.2f} |")
    print("\nОтношение высот — произведение трёх множителей. Для краткости в таблице множители приведены "
          "как изменения в процентах. Второй учитывает различие выходных полных p, T и состава. Третий "
          "учитывает переход от полных параметров к статическим при той же осевой скорости в модели ступени.\n")
    print("| UID | ṁ₂/ṁ₁ | ρ эскиза / ρ полн. ступени | ρ полн. / ρ стат. ступени | Итог H₂/H₁ |")
    print("|---|---:|---:|---:|---:|")
    for r in data:
        m, state, kinetic = r["ratios"]
        print(f"| {r['uid']} | {m-1:+.2%} | {state-1:+.2%} | {kinetic-1:+.2%} | "
              f"{r['h']/r['h0']-1:+.2%} |")
    print("\nВо всех трёх случаях штатный `derive` при подстановке расхода, состава и статических p₃,T₃ "
          f"второй ступени воспроизводит `axial_stages.h3`; остаток меньше {max(1e-9, max(r['closure']*1e3 for r in data)*1.01):.0e} мм. "
          "Отключение межступенчатого подмеса в отдельном проверочном расчёте при исходной работе и КПД "
          "воспроизводит также полные p,T секции. В секции охлаждающий воздух смешивается после определения "
          "работы всей турбины, а в постадийном расчёте — уже перед второй ступенью.\n")
    print("**Проба с одинаковым давлением выхода.** В постадийной модели сохранены входные параметры, "
          "осевая скорость и охлаждение. Изменена только суммарная удельная работа двух ступеней на единицу массы "
          "входного газа, пока полное давление на выходе не совпало с заданным давлением выхода секции.\n")
    print("| UID | Исходная → согласованная работа, кДж/кг | Изменение работы | Полная T за турбиной, K | Полученная H, мм |")
    print("|---|---:|---:|---:|---:|")
    for r in data:
        print(f"| {r['uid']} | {r['work0']/1e3:.2f} → {r['work']/1e3:.2f} | {r['work']/r['work0']-1:+.2%} | "
              f"{r['closed_t']:.2f} | {r['closed_h']*1000:.2f} |")
    print("\nЭта проверка меняет баланс работы на валу; полученную высоту нельзя совместить с прежним "
          "КПД, мощностью и ресурсом без повторного согласования полного цикла.\n")
    print("Для воспроизведения опубликованного AN² и оценки ресурса следует использовать высоту постадийной "
          "модели. Для окончательной геометрии венца нужно одновременно согласовать выходные полные p,T ступени "
          "с расчётом секции и подтвердить реальный расход охлаждения, распределение скорости по высоте и "
          "загромождение проходного сечения лопатками. При подстановке эскизной высоты ресурс и проходное сечение "
          "окажутся рассчитаны на разные состояния.\n")
    print(f"Исходные UID a63a SHA-256 `{hashlib.sha256(raw).hexdigest()}`, профиль `{profile}`. "
          "Воспроизведение — `python routes/gtu/market/annulus_reconciliation.py`.")


if __name__ == "__main__":
    main()
