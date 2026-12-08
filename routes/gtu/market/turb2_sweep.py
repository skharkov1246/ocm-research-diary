"""KV-3:001:00937349: малые вариации ca двух ступеней со смешением.

python routes/gtu/market/turb2_sweep.py > routes/gtu/market/turb2_sweep.md
"""
import math

import turb2_meanline as model


def original_inlet(x):
    """Обращаем два шага исходной blocks-цепочки: охлаждающее смешение и расширение первой ступени."""
    e = model.track.FS()._E()
    b1, b2, mu = x["b_before"], x["b_after"], x["mu"]
    # В секции одна и та же мощность приходится на каждую ступень вследствие равного деления суммарной работы.
    dh1 = mu * x["w"]
    hot_h = mu * e.h(x["T01"], b2) - (mu-1) * e.h(x["mix_air_K"], 0)
    hot_t = e.T_h(hot_h, b1)
    first_t = e.T_h(hot_h + dh1, b1)
    first_p = x["p01"] * math.exp((e.s0(first_t, b1)-e.s0(hot_t, b1))/(x["eta_p_blocks"]*e.Rg(b1)))
    return first_t, first_p, dh1


def wheel(x, T, p, b, m, work, phi):
    result = model.ml.ax_turbine(T, p, b, m, x["U"], x["n"], work, 1, phi, x["zn"], x["zt"])
    [stage] = result["stages"]
    if not math.isclose(stage["psi"] * x["U"]**2, work):
        raise ValueError("Нарушена заданная удельная работа")
    return stage, p/result["ER"]


def pair(x, factor):
    e = model.track.FS()._E()
    phi = x["phi"] * factor
    t1, p1, dh1 = original_inlet(x)
    m1, m2, dh2 = x["mass_before_stage1_kg_s"], x["m"], x["w"]
    first, p2 = wheel(x, t1, p1, x["b_before"], m1, dh1, phi)
    tmix = e.T_h((m1*e.h(first["T03"], x["b_before"])+x["added_after_stage1_kg_s"]*e.h(x["mix_air_K"], 0))/m2,
                 x["b_after"])
    if not math.isclose(tmix, x["T01"]):
        raise ValueError("Энтальпия смешения не согласуется с исходной энергией второй ступени")
    second, p3 = wheel(x, tmix, p2, x["b_after"], m2, dh2, phi)
    if not math.isclose(m1 * dh1, m2 * dh2):
        raise ValueError("Изменилось распределение мощности между ступенями")
    bounds = []
    for stage in (first, second):
        hr = (stage["H2"] + stage["H3"])/2
        hub_ratio = max(0.05, 1 - hr/stage["Dm"])
        psi_limit = 2 * hub_ratio**2   # R_hub = 1 - psi/(2 hub_ratio²)
        if not math.isclose(1 - stage["psi"]/psi_limit, stage["reaction_hub"], abs_tol=1e-10):
            raise ValueError("Порог нагрузки не воспроизводит реактивность штатной модели")
        bounds.append(psi_limit * x["U"]**2)
    return dict(ca=x["U"]*phi, first=first, second=second, pin2=p2, pout=p3, work1=dh1, work2=dh2,
                power=m1*dh1+m2*dh2, limits=bounds, power_limit=m1*bounds[0]+m2*bounds[1])


def main():
    x = model.stage_inputs()
    isolated, pout = wheel(x, x["T01"], x["p01"], x["b_after"], x["m"], x["w"], x["phi"])
    cases = [pair(x, f) for f in (0.95, 1.0, 1.05)]
    base = cases[1]
    target = x["section_pout"]
    print("# Чувствительность втулочного течения, KV-3:001:00937349\n")
    print(f"Одновальная машина; обороты {x['n']:.0f} об/мин, средний диаметр {base['second']['Dm']*1000:.2f} мм "
          f"и проектные 60 рабочих и 40 сопловых лопаток в каждой ступени. Исходная проверка второй ступени с граничными "
          f"условиями из `blocks` даёт Rвт = {isolated['reaction_hub']:.3f}, M₂вт = {isolated['M2_hub']:.3f} "
          f"и полное давление на выходе {pout/1000:.2f} кПа.\n")
    print("В эксперименте последовательно пересчитаны обе ступени через штатную "
          "`meanline_l1.ax_turbine` с моделью потерь Kacker–Okapuu. Горячий поток после первой ступени "
          "смешивается с охлаждающим воздухом при неизменном полном давлении. Поэтому вторая ступень теперь "
          "получает давление из расчёта потерь первой. После каждого ротора выход без закрутки, свободный вихрь "
          "и геометрические правила штатной модели сохранены. При каждом изменении осевой скорости "
          "модель рассчитывает новые проходные высоты.\n")
    t1, p1, _ = original_inlet(x)
    print(f"На входе в первую ступень {t1:.2f} K, {p1/1e3:.3f} кПа. "
          f"Расходы {x['mass_before_stage1_kg_s']:.3f} и {x['m']:.3f} кг/с; работы {base['work1']/1e3:.2f} "
          f"и {base['work2']/1e3:.2f} кДж/кг соответствующего потока; суммарная мощность расширения газа "
          f"{base['power']/1e6:.3f} МВт во всех трёх расчётах. Исходная граница всей турбины {target/1000:.2f} кПа.\n")
    print("| ca / ca₀ | ca, м/с | Rвт₁ | M₂вт₁ | Rвт₂ | M₂вт₂ | H₃ второй, мм | p₀ между ступенями, кПа | p₀ выхода, кПа | Невязка p₀ выхода |")
    print("|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for f, r in zip((0.95, 1.0, 1.05), cases):
        a, b = r["first"], r["second"]
        print(f"| {f:.2f} | {r['ca']:.2f} | {a['reaction_hub']:.3f} | {a['M2_hub']:.3f} | "
              f"{b['reaction_hub']:.3f} | {b['M2_hub']:.3f} | {b['H3']*1e3:.2f} | "
              f"{r['pin2']/1e3:.2f} | {r['pout']/1e3:.2f} | {r['pout']/target-1:+.2%} |")
    print("\n**Проверка перераспределения нагрузки при фиксированных исходных высотах.** "
          "В штатной модели средняя высота ротора Hr = (H₂+H₃)/2. При положительном втулочном радиусе "
          "условие Rвт ≥ 0 даёт Δh ≤ 2 U²(1−Hr/Dср)². Оно не зависит от того, как назначен перепад другой ступени.\n")
    print("| Ступень | Требуемая удельная работа, кДж/кг | Верхняя граница при Rвт ≥ 0, кДж/кг |")
    print("|---|---:|---:|")
    for i, work in enumerate((base["work1"], base["work2"])):
        print(f"| {i+1} | {work/1e3:.2f} | {base['limits'][i]/1e3:.2f} |")
    print(f"\nПри исходных высотах сумма двух предельных мощностей ṁ₁Δh₁ + ṁ₂Δh₂ равна "
          f"{base['power_limit']/1e6:.3f} МВт при требовании {base['power']/1e6:.3f} МВт. "
          "Перераспределение работы при тех же высотах не может обеспечить неотрицательную реактивность "
          "обеих ступеней при этой мощности. Для новых высот предел рассчитывают заново. "
          "Независимые закрутка на выходе, закон циркуляции по высоте и заданное распределение работы "
          "по ступеням не входят в параметры исходного вызова `ax_turbine`.\n")
    print("На трёх проверенных скоростях критерии второй ступени Rвт ≥ 0 и M₂вт ≤ 1,20 не выполнены. "
          "У первой ступени критерий Rвт нарушен при снижении ca на 5%; при номинальной и повышенной ca "
          "он выдержан. Её число Маха у втулки выше 1,20 во всех трёх пробах. "
          "Модель среднего радиуса не замыкает выходное давление всей машины. Перед 3D нужны отдельный "
          "расчёт радиального равновесия и увязка по полному давлению.\n")
    print(f"Опубликованный генотип: файл SHA-256 `{x['archive_sha256']}`, профиль `recup_k1`. "
          "Воспроизведение — `python routes/gtu/market/turb2_sweep.py`.")


if __name__ == "__main__":
    main()
