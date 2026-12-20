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


def test_fuel_after_rpm_penalty_double_inlet():
    """(а) ветка «двусторонний вход колеса» (k около 1,41): штраф 0,5 + 1,5·|ln(k/1,414)|/ln 1,14 входит в расход топлива -
    по этой ветке идут базовое и мягкое решения Taurus 60 GS (rpm_k 1,24 и 1,20)"""
    n = _rpm()
    k = 1.414 * 1.10
    r = F.best_for(_slot("генератор", n * k, 0.957), _pts("1В-1Ц"), "1В-1Ц", "U", 0.0)
    assert r["rpm_fit"] == "двусторонний вход колеса" and r["wheel"] == "двусторонний вход"
    eta_sh = 28.0 - 0.5 - 1.5 * abs(math.log(k / 1.414)) / math.log(1.14)
    assert r["eta"] == round(eta_sh, 1)
    assert r["fuel_pct"] == round((27.0 / (eta_sh * 0.957) - 1) * 100) == 7      # до штрафа было бы round((27/(28·0,957) - 1)·100) = 1
    assert r["eta_pkg"] == round(eta_sh * 0.957, 1)


def test_slot_eta_gen_from_slot_not_assumption():
    """(б) КПД генератора с редуктором берётся из слота (паспортная пара), а не допущение ETA_GEN: значение слота 0,90 (FIXTURE)
    далеко от 0,957 - подмена видна в целых процентах топлива"""
    s = _slot("генератор", 9500.0, 0.90)
    assert F.slot_eta_gen(s) == 0.90
    r = F.best_for(s, _pts("2В-1Ц"), "2В-1Ц", "U", 0.0)
    assert r["fuel_pct"] == round((27.0 / (28.0 * 0.90) - 1) * 100) == 7 and r["eta_pkg"] == 25.2


def test_drive_without_eta_gen_is_shaft_basis():
    """привод без поля eta_gen (переключатель выключен): паспорт на валу - КПД генератора 1,0, а не ETA_GEN"""
    s = _slot("привод", 9500.0, 1.0)
    s.pop("eta_gen")
    assert F.slot_eta_gen(s) == 1.0
    r = F.best_for(s, _pts("2В-1Ц"), "2В-1Ц", "U", 0.0)
    assert r["fuel_pct"] == round((27.0 / 28.0 - 1) * 100) == -4 and r["eta_pkg"] == 28.0


def test_results_taurus60_reproduced_by_code():
    """файл итога против кода, а не только против своей арифметики: решения Taurus 60 (генератор и привод) пересчитываются
    best_for из той же точки сетки (gtu_family._run) - fuel_pct, eta, eta_pkg, rpm_k, EGT совпадают с файлом. Базовое и мягкое
    решения генератора идут по ветке «двусторонний вход колеса» - штраф в топливе проверяется на заголовочных числах"""
    fam = json.load(open(os.path.join(HERE, "gtu_family_results.json"), encoding="utf-8"))
    sl = {(s["model"], s["variant"]): s for s in F.slots([os.path.join(HERE, "fleet", "gtu_fleet_taurus60.json")])}
    scen = dict(F.SCEN, без_ограничения_выхлопа=dict(alpha=0.10, dT=None))
    n = 0
    for s in fam["slots"]:
        if s["model"] != "Taurus 60":
            continue
        slot = sl[(s["model"], s["variant"])]
        assert slot["eta_gen"] == s["eta_gen"] and slot["P_shaft_kW"] == s["P_shaft_kW"]
        for k, sc in scen.items():
            c = s[k]
            p = F._run((c["arch"], c["cool"], c["PR"], c["T41"]))
            r = F.best_for(slot, [p], c["arch"], c["cool"], sc["alpha"], sc["dT"])
            for f in ("fuel_pct", "eta", "eta_pkg", "rpm_k", "rpm_fit", "EGT", "dEGT", "G", "wheel"):
                assert r.get(f) == c.get(f), (s["variant"], k, f, r.get(f), c.get(f))
            n += 1
    assert n == 8
    gen = next(s for s in fam["slots"] if s["model"] == "Taurus 60" and s["variant"] == "генератор")
    assert gen["базовый"]["rpm_fit"] == "двусторонний вход колеса" and gen["базовый"]["fuel_pct"] == 13
