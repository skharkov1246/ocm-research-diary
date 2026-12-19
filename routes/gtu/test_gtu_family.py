"""gtu_family.best_for: сравнение расхода топлива с паспортом (L07, 19.12.2026).

Два дефекта прежнего кода:
  (а) fuel_pct считался по КПД точки сетки ДО штрафа за несовпадение частоты одновального вала (rpm_fit), а поле eta - после;
  (б) fuel_pct = КПД паспорта / КПД модели - 1, где у генераторного исполнения КПД паспорта - на клеммах, а КПД модели - на валу:
      перевод вал -> клеммы (генератор с редуктором, тот же eta_gen, которым мощность клемм переведена на вал) не применялся.
Верно: топливо модели / топливо паспорта при одной мощности на стыке пакета = eta0 / (eta_вал · eta_gen) - 1,
eta_gen - у генератора паспортная пара GS/MD или допущение 0,972·0,985 (поле слота eta_gen), у привода 1.

Запуск из корня репозитория: python3 -m pytest -q routes/gtu/test_gtu_family.py
"""
import json
import math
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gtu_family as F  # noqa: E402

PR, G = 6.0, 20.0           # точка сетки и расход - придуманные (FIXTURE), только для проверки арифметики best_for


def _rpm():
    return F.E.comp_stage(F.E.T0, F.E.P0, PR, G, "ti")["rpm"]


def _slot(variant, rpm0, eta_gen):
    return dict(model="FIXTURE", variant=variant, P_kW=5000.0 * eta_gen, P_shaft_kW=5000.0, G_air=G, EGT0=520.0, eta0=27.0,
                rpm0=rpm0, pkg=(10.0, 3.0, 3.0), eta_gen=eta_gen)


def _pts(arch):
    return [dict(arch=arch, cool="U", PR=PR, T41=950, w=250.0, eta=28.0, EGT=500.0)]


def test_fuel_after_rpm_penalty():
    """(а) штраф частоты одновального вала снижает КПД - и обязан увеличить расход топлива на ту же долю"""
    n = _rpm()
    r0 = F.best_for(_slot("генератор", n, 0.957), _pts("1В-1Ц"), "1В-1Ц", "U", 0.0)
    r1 = F.best_for(_slot("генератор", n * 1.10, 0.957), _pts("1В-1Ц"), "1В-1Ц", "U", 0.0)
    assert r0["rpm_k"] == 1.0 and r1["rpm_k"] == 1.1
    pen = 1.5 * math.log(1.10) / math.log(1.14)
    assert r1["eta"] == round(28.0 - pen, 1) < r0["eta"] == 28.0            # штраф в КПД был и раньше
    # топливо: (27 / ((28 - pen)·0,957) - 1)·100 против (27 / (28·0,957) - 1)·100 - разница около 4 п.
    assert r1["fuel_pct"] - r0["fuel_pct"] >= 3


def test_fuel_shaft_to_terminal_basis():
    """(б) генераторное исполнение: КПД паспорта - на клеммах, модель - на валу; перевод через тот же eta_gen, что и мощность"""
    gen = F.best_for(_slot("генератор", 9500.0, 0.957), _pts("2В-1Ц"), "2В-1Ц", "U", 0.0)
    drv = F.best_for(_slot("привод", 9500.0, 1.0), _pts("2В-1Ц"), "2В-1Ц", "U", 0.0)
    assert gen["fuel_pct"] == round((27.0 / (28.0 * 0.957) - 1) * 100) == 1     # прежний код: round((27/28 - 1)·100) = -4
    assert drv["fuel_pct"] == round((27.0 / 28.0 - 1) * 100) == -4
    assert gen["eta_pkg"] == round(28.0 * 0.957, 1) and drv["eta_pkg"] == 28.0


def test_fuel_without_passport_switch_uses_eta_gen_assumption():
    """переключатель ETA_GEN_PASSPORT выключен: в слоте нет eta_gen, генераторное исполнение - допущение ETA_GEN"""
    s = _slot("генератор", 9500.0, 0.957)
    s.pop("eta_gen")
    r = F.best_for(s, _pts("2В-1Ц"), "2В-1Ц", "U", 0.0)
    assert r["fuel_pct"] == round((27.0 / (28.0 * F.ETA_GEN) - 1) * 100)


def test_results_fuel_consistent_with_eta_and_eta_gen():
    """вторая проверка, по файлу итога: fuel_pct каждого решения = eta0 / (eta · eta_gen слота) - 1 (eta в файле округлён
    до 0,1 п. - допуск 1 п. топлива); на прежнем файле не проходит (Saturn 20 генераторный: -18 вместо -14)"""
    fam = json.load(open(os.path.join(HERE, "gtu_family_results.json"), encoding="utf-8"))
    n = 0
    for s in fam["slots"]:
        eg = s.get("eta_gen") or (F.ETA_GEN if s["variant"] == "генератор" else 1.0)
        for k in list(fam["scenarios"]) + ["без_ограничения_выхлопа"]:
            c = s.get(k)
            if not c or c.get("fuel_pct") is None:
                continue
            assert abs(c["fuel_pct"] - (s["eta0"] / (c["eta"] * eg) - 1) * 100) <= 1.0, (s["model"], s["variant"], k)
            n += 1
    assert n > 50
