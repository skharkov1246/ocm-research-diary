#!/usr/bin/env python3
"""Сверка эталона Sandia Flame D (RANS, reactingFoam) с данными TNF — ворота уровня L1 камеры KV-3.

Критерии — строго criteria.sandiaD.pass_if из jobs_calib.json (записаны до прогона). Числа критериев
(допуски, станции, множители) читаются из текста критериев; в коде их нет. Если текст критериев
изменился так, что разбор не узнаёт все четыре критерия, скрипт падает, а не считает «по памяти».

Что делает:
  1. Данные TNF: члены pmCDEFarchives/pmD.stat/*.Yfav прямо из pmCDEF.zip (sha256 сверяется с SOURCE.md).
     Средние по Фавру (.Yfav) — RANS-средние reactingFoam тоже фавровские. CO — по LIF (YCOLIF), как велит
     документация архива (SandiaPilotDoc21.pdf).
  2. Расчёт: последнее время кейса. Если есть postProcessing/<функция>/<время>/*.xy (setFormat raw,
     axis distance — формат sampleDict учебника), профили берутся оттуда; если нет — выборка по полям
     последнего времени: сетка polyMesh (двоичная), центры ячеек как в OpenFOAM, линейная интерполяция
     по центрам ячеек в плоскости (r, z) с зеркалом через ось. Проверка тем же путём — значение ячейки,
     содержащей точку (схема «cell»).
  3. Доля смешения по Бильгеру из элементных долей всех видов поля; потоки (топливо, воздух) — из граничных
     условий 0.orig кейса. Проверки: F топлива = 1, воздуха = 0 по составу; F в ячейках трубы топлива и
     дальнего спутного потока; F пилота против документации (0,27 — справочно).
  4. Каждое сравнение — на точках эксперимента (расчёт интерполируется на них). D — по blockMeshDict.
  5. Здравый смысл: баланс массы по phi на границах, невязка непрерывности (uniform/cumulativeContErr),
     изменение полей между последними записями, граничные T как в постановке, сумма долей, хвосты журналов.

  6. Несколько кейсов (калибровка v2): кейсы ищутся во всех задачах calib-sandiaD* каждого --run-dir (и --case
     поштучно); вариант кейса — из _variant.json (calib_sandiaD.sh: запрошено и прочитано обратно), иначе из имени
     SandiaD_C1_<C1>[_<сетка>_<химия>_<горение>]. Заявленный вариант сверяется с действующими словарями и журналом
     (C1 из printCoeffs, модель горения, допуск ISAT и initialSet, число ячеек): не совпал — «проходит» не ставится.
     Вердикт — по каждому кейсу и по пакету (L1 разрешён, если хоть один кейс проходит все критерии и здоров), плюс
     сводка по уровням факторов, пары сеток m1/m2 одной модели и полнота против плана (--plan jobs_calib_v2.json).

Запуск (из корня репозитория):
  python3 routes/gtu/combustor/sandiaD_check.py
  python3 routes/gtu/combustor/sandiaD_check.py --run-dir <каталог прогона> [--run-dir <ещё>] [--case <кейс>] \
      [--plan routes/gtu/combustor/jobs_calib_v2.json] --out <json>
Выход по умолчанию: <первый --run-dir>/sandiaD_check_results.json (без ключей — прогон fdab).
"""
from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import math
import re
import sys
import zipfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
JOBS_DEFAULT = HERE / "jobs_calib.json"
RUN_DEFAULT = HERE / "calib_aws" / "20261203T221510Z-fdab"
JOB_NAME = "calib-sandiaD"            # задача v1; v2 — calib-sandiaD-v2-pNN (все задачи с префиксом JOB_NAME)
CASE_PREFIX = "SandiaD_C1_"
CASE_NAME_RE = re.compile(r"^SandiaD_C1_(?P<C1>\d+(?:\.\d+)?)"
                          r"(?:_(?P<mesh>m\d)_(?P<chem>[a-z]+)_(?P<comb>EDC|PaSR)(?:_(?P<tag>[a-z0-9]+))?)?$")
FACTORS = ("C1", "mesh", "chem", "comb")
# ячейки сетки по уровню (calib_sandiaD.sh: m1 — blockMeshDict учебника, m2 — ×2 по r и z)
MESH_CELLS = {"m1": 5170, "m2": 20680}
# химия по уровню (calib_sandiaD.sh): допуск ISAT и виды, которые обязаны быть в initialSet DAC
CHEM_LEVELS = {"tdac": {"tolerance": 0.003, "initialSet_has": []},
               "tight": {"tolerance": 1e-4, "initialSet_has": ["NO", "NO2", "N2O", "HCN"]}}
TNF_DIR_DEFAULT = HERE / "calib_aws" / "tnf_data"
TNF_ZIP_NAME = "pmCDEF.zip"
TNF_MEMBER_DIR = "pmCDEFarchives/pmD.stat/"

VERDICT_PASS = "проходит"
VERDICT_FAIL = "не проходит"
VERDICT_NODATA_MODEL = "нет данных расчёта"
VERDICT_UNDEF = "не определён"

# Пороги здравого смысла этого скрипта (НЕ критерии проекта) — флаги здоровья решателя: чистый расход через границы
# от входящего, скорость изменения T между двумя последними записями (K на 500 итераций: max|ΔT| · 500 / число итераций
# между записями — сравнимо при записи каждые 100 (fdab), 250 (tight), 500 (tdac) и у внеплановой записи writeNow по
# сроку), дрейф отклонения критерия между последними записями в долях порога критерия, начальная невязка последней
# итерации (если log.reactingFoam собран). Критерии проекта не меняют: они только не дают поставить «проходит»
# несошедшемуся расчёту (ворота gate_verdict, правило ниже).
DT_RATE_ITERS = 500
HEALTH_LIMITS = {"net_mass_over_inflow": 0.01, "max_abs_dT_K_per_500_iterations": 5.0,
                 "criteria_drift_of_threshold": 0.05, "max_initial_residual_last_iter": 1e-3}
# журналы не решателя: их конец не входит в normal_end_all_logs (выборка sample — профили считаются и по полям)
NON_SOLVER_LOGS = ("log.sample",)
# «проходит» ставится, только если все эти флаги True (residuals_ok — только когда журнал решателя собран);
# «не проходит» — если набор проваленных критериев тот же на последних записях и журналы без аварий.
PASS_REQUIRES = ("normal_end_all_logs", "chemistry_iterations_complete", "mass_balanced", "fields_steady",
                 "boundary_T_as_setup", "species_sum_1", "inlet_flow_matches_setup", "no_fatal_in_logs",
                 "verdict_stable_last_writes")
# флаги, которые входят в PASS_REQUIRES, только если их можно проверить: residuals_ok — есть log.reactingFoam;
# setup_as_declared — есть _variant.json (заявленный вариант совпал с действующими словарями и журналом);
# run_complete — есть _variant.json: блок run записан, счёт не остановлен по сроку и последняя запись — times.end
OPTIONAL_PASS_FLAGS = ("residuals_ok", "setup_as_declared", "run_complete")
FAIL_REQUIRES = ("normal_end_all_logs", "no_fatal_in_logs", "verdict_same_last_writes")
WORST_EXCEEDANCE_DEF = ("наибольшее по пунктам отклонение в долях порога, меры разные: радиальные СКО — СКО/порог; "
                        "ось — |отклонение|/допуск; CO и NO — |ln(отношение)|/ln(множитель). Нужно только для "
                        "выбора C1 между проходящими кейсами; >1 — пункт не проходит")

# Стандартные атомные массы (ИЮПАК, условные значения); сверяются с molWeight механизма ниже.
ATOMIC_W = {"C": 12.011, "H": 1.008, "O": 15.999, "N": 14.007, "Ar": 39.948}
R_UNIV = 8314.462618  # Дж/(кмоль·К)


class CriteriaError(ValueError):
    """Текст критериев не разобран однозначно — считать нельзя."""


# ======================================================================================= критерии
def _num(s: str) -> float:
    return float(s.strip().replace(",", "."))


def _station_list(s: str) -> list:
    """'7,5; 15; 30' (точка с запятой, десятичная запятая) или '15, 30, 45' (запятая с пробелом)."""
    s = s.strip().rstrip(":").strip()
    parts = s.split(";") if ";" in s else re.split(r",\s+", s)
    out = [_num(p) for p in parts if p.strip()]
    if not out:
        raise CriteriaError(f"нет станций в «{s}»")
    return out


_NUM = r"(\d+(?:[.,]\d+)?)"


def parse_criteria(crit: dict) -> dict:
    """criteria.sandiaD -> допуски. Каждое число берётся из текста pass_if/stations."""
    pass_if = crit.get("pass_if")
    if not isinstance(pass_if, list) or not pass_if:
        raise CriteriaError("criteria.sandiaD.pass_if пуст или не список")
    out = {"texts": list(pass_if)}
    m = re.search(r"z/D\s*=\s*([\d.,;\s]+)", crit.get("stations", ""))
    if not m:
        raise CriteriaError("criteria.sandiaD.stations: нет списка z/D")
    out["stations"] = _station_list(m.group(1))
    seen = set()
    for t in pass_if:
        low = t.lower()
        if low.startswith("t на оси"):
            mp = re.search(r"положение максимума[^±]*±\s*" + _NUM + r"\s*%", t)
            mt = re.search(r"величина максимума[^±]*±\s*" + _NUM + r"\s*K", t)
            if not (mp and mt):
                raise CriteriaError(f"не разобран критерий оси: {t}")
            out["axis_T"] = {"text": t, "pos_tol_rel": _num(mp.group(1)) / 100.0, "T_tol_K": _num(mt.group(1))}
            seen.add("axis_T")
        elif low.startswith("радиальные профили t и доли смешения"):
            ms = re.search(r"z/D\s*=\s*([\d.,;\s]+?):", t)
            mr = re.search(r"СКО отклонения\s*≤\s*" + _NUM + r"\s*%\s*максимума профиля", t)
            if not (ms and mr):
                raise CriteriaError(f"не разобран радиальный критерий: {t}")
            out["radial_TF"] = {"text": t, "stations": _station_list(ms.group(1)),
                                "rms_tol_rel": _num(mr.group(1)) / 100.0}
            seen.add("radial_TF")
        elif low.startswith("co:"):
            mf = re.search(r"максимум профиля в пределах множителя\s*" + _NUM, t)
            if not mf:
                raise CriteriaError(f"не разобран критерий CO: {t}")
            out["CO_max"] = {"text": t, "factor": _num(mf.group(1))}
            seen.add("CO_max")
        elif low.startswith("no на"):
            mz = re.search(r"z/D\s*=\s*" + _NUM + r"\s*[-–—]\s*" + _NUM, t)
            mf = re.search(r"в пределах множителя\s*" + _NUM, t)
            if not (mz and mf):
                raise CriteriaError(f"не разобран критерий NO: {t}")
            out["NO"] = {"text": t, "zD_range": [_num(mz.group(1)), _num(mz.group(2))], "factor": _num(mf.group(1))}
            seen.add("NO")
        else:
            raise CriteriaError(f"неизвестный критерий (разбор не умеет): {t}")
    missing = {"axis_T", "radial_TF", "CO_max", "NO"} - seen
    if missing or len(pass_if) != 4:
        raise CriteriaError(f"ожидались 4 критерия, не найдены: {sorted(missing)}")
    for z in out["radial_TF"]["stations"]:
        if z not in out["stations"]:
            raise CriteriaError(f"станция z/D {z} радиального критерия не входит в stations")
    return out


INTERPRETATION = {
    "average": "RANS-средние reactingFoam (T, Y) фавровские — сравниваются с .Yfav TNF",
    "CO": "CO по LIF (столбец YCOLIF): документация архива велит сравнивать модели с ним",
    "grid": "все сравнения — в точках эксперимента; расчёт интерполируется на них; точки за концом расчётной "
            "области (cases.*.geometry.domain_x_d_max) не сравниваются и считаются отдельно",
    "radial_r": "точки r < 0 (другая сторона оси) берутся по |r| — расчёт осесимметричный; повторные точки "
                "оставлены как измеренные; чувствительность — только r ≥ 0 с усреднением повторов",
    "axis_T": "положение и величина максимума — по точкам оси эксперимента x/d = 5, 10, …; чувствительность — "
              "непрерывный максимум расчёта против параболы через три точки эксперимента у максимума",
    "radial_TF": "СКО = корень из среднего квадрата (расчёт − эксперимент) по точкам станции; «максимум "
                 "профиля» — максимум профиля эксперимента на этой станции",
    "CO_max": "отношение максимумов профиля расчёт/эксперимент на каждом профиле из criteria.stations (ось и "
              "радиальные z/D); проходит, если все сравнимые профили в пределах множителя (строгое чтение)",
    "NO": "отношение максимумов профиля на радиальных станциях из criteria.stations в диапазоне z/D и на оси "
          "в окне x/d того же диапазона",
    "CO_reading": "текст «CO: максимум профиля…» в единственном числе; принято строгое чтение (все профили). Чтение "
                  "«только ось» — в sensitivity.CO_reading_axis_only, с ответом, меняет ли оно вердикт кейса",
    "verdict_gate": "вердикт кейса = критерии + ворота здоровья решателя (PASS_REQUIRES / FAIL_REQUIRES): критерии "
                    "прошли, а решение не сошлось — «не определён», а не «проходит»; не прошли — «не проходит», только "
                    "если набор проваленных критериев тот же на трёх последних записях счёта с химией (начальная "
                    "запись кейса — копия чужих полей — не в счёт). Критерии проекта не меняются",
    "L1_eligibility": "L1 разрешает только кейс «проходит», у которого ни один пункт критериев не попал в допуск "
                      "таблицы химии ISAT (chemistry_sensitivity: «не различим»): при допуске ISAT 0,003 доля NO "
                      "(около 1e-4) не различима, такой кейс в L1 не ведёт; выбранный вариант сверяется с тем, что "
                      "L1 считает на деле (comb_cfd.py: C1, горение, химия) — package.L1_changes_needed",
    "ranges": "у каждого пункта deviation_range_variants — разброс отклонения по схемам выборки (линейная, «cell», "
              "билинейная по тензорной сетке центров), по точкам (только r ≥ 0), по непрерывному максимуму оси и по "
              "предыдущим записям; robust = pass одинаков во всех вариантах. Числа — 6 значащих цифр основной схемы",
}


# ======================================================================================= данные TNF
def tnf_member(station) -> str:
    """Станция -> имя члена архива: 'axis' -> DCL.Yfav, 7.5 -> D075.Yfav, 15 -> D15.Yfav."""
    if station == "axis":
        return "DCL.Yfav"
    x = float(station)
    tag = f"{int(x):02d}" if x == int(x) else f"{x:.1f}".replace(".", "").zfill(3)
    return f"D{tag}.Yfav"


def parse_tnf_table(text: str) -> dict:
    """Файл *.Yfav/*.Yave TNF -> {столбец: массив}. Второй YCOrms (после YCOLIF) -> YCOLIFrms."""
    lines = [ln.rstrip() for ln in text.replace("\r", "").split("\n")]
    hdr_i = next((i for i, ln in enumerate(lines[:10]) if ln.split()[:1] == ["r/d"]), None)
    if hdr_i is None:
        raise ValueError("нет строки заголовка с r/d")
    names, seen = [], set()
    for i, nm in enumerate(lines[hdr_i].split()):
        if nm in seen and nm == "YCOrms" and i > 0 and names[i - 1] == "YCOLIF":
            nm = "YCOLIFrms"
        if nm in seen:
            raise ValueError(f"повтор столбца {nm}")
        seen.add(nm)
        names.append(nm)
    rows = []
    for ln in lines[hdr_i + 1:]:
        if not ln.strip():
            continue
        vals = [float(v) for v in ln.split()]
        if len(vals) != len(names):
            raise ValueError(f"в строке {len(vals)} чисел, столбцов {len(names)}: {ln[:60]}")
        rows.append(vals)
    arr = np.array(rows, float)
    out = {nm: arr[:, j] for j, nm in enumerate(names)}
    out["_kind"] = " ".join(lines[:hdr_i])
    return out


def _sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def _sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _source_md_row(tnf_dir: Path, name: str) -> tuple:
    """Строка таблицы SOURCE.md для файла name -> (url, sha256) или (None, None)."""
    url = sha_exp = None
    src = tnf_dir / "SOURCE.md"
    if src.exists():
        for ln in src.read_text(encoding="utf-8").splitlines():
            if ln.startswith("|") and name in ln:
                cells = [c.strip() for c in ln.strip("|").split("|")]
                url = next((c for c in cells if c.startswith("http")), None)
                sha_exp = next((c for c in cells if re.fullmatch(r"[0-9a-f]{64}", c)), None)
    return url, sha_exp


LDV_ZIP_NAME = "TUD_LDV_DEF.zip"
LDV_AXIAL_MEMBER = "TUD_LDV_D.axial"


def load_ldv_axial(tnf_dir: Path) -> dict:
    """Осевая скорость LDV (TU Darmstadt) пламени D из TUD_LDV_DEF.zip; sha256 сверяется с SOURCE.md."""
    z = tnf_dir / LDV_ZIP_NAME
    res = {"ok": False, "file": _rel(z)}
    if not z.exists():
        res["reason"] = f"нет {_rel(z)}"
        return res
    url, sha_exp = _source_md_row(tnf_dir, LDV_ZIP_NAME)
    sha = _sha256_file(z)
    res.update({"url": url, "sha256": sha, "sha256_in_SOURCE_md": sha_exp})
    if sha_exp is None or sha != sha_exp:
        res["reason"] = "sha256 архива LDV не совпадает с SOURCE.md или SOURCE.md без строки архива"
        return res
    with zipfile.ZipFile(z) as zf:
        try:
            txt = zf.read(LDV_AXIAL_MEMBER).decode("ascii")
        except KeyError:
            res["reason"] = f"в архиве нет {LDV_AXIAL_MEMBER}"
            return res
    rows, hdr = [], None
    for ln in txt.replace("\r", "").split("\n"):
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        if hdr is None and s.upper().startswith("X/D"):
            hdr = s.split()
            continue
        if hdr is not None:
            rows.append([float(v) for v in s.split()])
    if hdr is None or not rows:
        res["reason"] = f"{LDV_AXIAL_MEMBER}: нет заголовка X/D или строк"
        return res
    a = np.array(rows, float)
    ju = next(i for i, h in enumerate(hdr) if h.startswith("<U>"))
    res.update({"ok": True, "member": LDV_AXIAL_MEMBER, "x_d": a[:, 0], "U": a[:, ju]})
    return res


def load_tnf(tnf_dir: Path, stations: list) -> dict:
    """Члены pmD.stat/*.Yfav из pmCDEF.zip; сверка sha256 с SOURCE.md. Нет файла/несовпадение -> ok False."""
    z = tnf_dir / TNF_ZIP_NAME
    res = {"ok": False, "file": _rel(z)}
    if not z.exists():
        res["reason"] = f"нет {_rel(z)}"
        return res
    url, sha_exp = _source_md_row(tnf_dir, TNF_ZIP_NAME)
    sha = _sha256_file(z)
    res.update({"url": url, "sha256": sha, "sha256_in_SOURCE_md": sha_exp, "bytes": z.stat().st_size})
    if sha_exp is None or sha != sha_exp:
        res["reason"] = "sha256 архива не совпадает с SOURCE.md или SOURCE.md без строки архива"
        return res
    members, tables = {}, {}
    with zipfile.ZipFile(z) as zf:
        for st in ["axis"] + list(stations):
            name = TNF_MEMBER_DIR + tnf_member(st)
            try:
                raw = zf.read(name)
            except KeyError:
                res["reason"] = f"в архиве нет {name}"
                return res
            members[name] = _sha256_bytes(raw)
            t = parse_tnf_table(raw.decode("ascii"))
            if "Favre" not in t["_kind"]:
                res["reason"] = f"{name}: не фавровские средние ({t['_kind']})"
                return res
            if st == "axis":                       # первый столбец оси подписан r/d, по документации это x/d
                t["x/d"] = t.pop("r/d")
            tables[st] = t
    res.update({"ok": True, "members_sha256": members, "tables": tables})
    return res


# ======================================================================================= чтение OpenFOAM
_WS = b" \t\r\n\f\v"
_PUNCT = b"{}();[]"
_ELEM = {"scalar": 1, "vector": 3, "symmTensor": 6, "tensor": 9, "sphericalTensor": 1}


class FoamParseError(ValueError):
    pass


class _Foam:
    """Мини-разборщик файлов OpenFOAM (ascii и binary; двоичные блоки List<T> N(...))."""

    def __init__(self, data: bytes):
        self.d = data
        self.p = 0
        self.header = {}
        self.binary = False
        self.lsz, self.ssz = 4, 8
        self._read_header()

    # -- лексер
    def skip(self):
        d, n = self.d, len(self.d)
        while self.p < n:
            c = d[self.p:self.p + 1]
            if c and c in _WS:
                self.p += 1
            elif d.startswith(b"//", self.p):
                e = d.find(b"\n", self.p)
                self.p = n if e < 0 else e + 1
            elif d.startswith(b"/*", self.p):
                e = d.find(b"*/", self.p + 2)
                self.p = n if e < 0 else e + 2
            else:
                break

    def peek(self) -> bytes:
        self.skip()
        return self.d[self.p:self.p + 1]

    def token(self):
        self.skip()
        if self.p >= len(self.d):
            raise FoamParseError("неожиданный конец файла")
        c = self.d[self.p:self.p + 1]
        if c in _PUNCT:
            self.p += 1
            return c.decode()
        if c == b'"':
            e = self.d.find(b'"', self.p + 1)
            s = self.d[self.p + 1:e].decode()
            self.p = e + 1
            return ('"', s)
        s, n, depth = self.p, len(self.d), 0
        while self.p < n:                       # слово со скобками внутри: CH2(S) (как readWordToken OpenFOAM)
            c = self.d[self.p:self.p + 1]
            if c == b"(" and self.p > s and not re.fullmatch(rb"[-+0-9.eE]+", self.d[s:self.p]):
                depth += 1
            elif c == b")" and depth > 0:
                depth -= 1
            elif c in _WS or c in _PUNCT:
                break
            self.p += 1
        return self.d[s:self.p].decode("latin-1")

    def expect(self, ch: str):
        t = self.token()
        if t != ch:
            raise FoamParseError(f"ожидалось «{ch}», получено «{t}» на {self.p}")

    # -- заголовок
    def _read_header(self):
        i = self.d.find(b"FoamFile")
        if i < 0:
            return                                   # файл без заголовка (как reactionsGRI)
        self.p = i + len(b"FoamFile")
        self.expect("{")
        self.header = self._dict_body()
        self.binary = str(self.header.get("format", "ascii")) == "binary"
        arch = str(self.header.get("arch", ""))
        m1, m2 = re.search(r"label=(\d+)", arch), re.search(r"scalar=(\d+)", arch)
        if m1:
            self.lsz = int(m1.group(1)) // 8
        if m2:
            self.ssz = int(m2.group(1)) // 8

    # -- значения
    def _raw_block(self, n: int, kind: str):
        """После '(' — n элементов вида kind (двоичных или ascii), затем ')'."""
        ncomp = _ELEM.get(kind)
        is_label = kind == "label"
        if self.binary:
            if self.d[self.p:self.p + 1] != b"(":
                self.skip()
            if self.d[self.p:self.p + 1] != b"(":
                raise FoamParseError(f"нет '(' двоичного блока на {self.p}")
            self.p += 1
            if is_label:
                dt, cnt = (np.int32 if self.lsz == 4 else np.int64), n
            else:
                dt, cnt = (np.float64 if self.ssz == 8 else np.float32), n * ncomp
            nb = cnt * np.dtype(dt).itemsize
            arr = np.frombuffer(self.d, dtype=dt, count=cnt, offset=self.p).copy()
            self.p += nb
            self.expect(")")
        else:
            self.expect("(")
            vals = []
            while True:
                t = self.token()
                if t == ")":
                    break
                if t == "(":
                    continue
                vals.append(float(t))
            arr = np.array(vals, float)
            if is_label:
                arr = arr.astype(np.int64)
        if ncomp and ncomp > 1:
            arr = arr.reshape(n, ncomp)
        return arr

    def _uniform_block(self, n: int, kind: str):
        """N{value} — однородный список (OpenFOAM пишет его текстом и в двоичных файлах)."""
        self.expect("{")
        vals = []
        while True:
            t = self.token()
            if t == "}":
                break
            if t in ("(", ")"):
                continue
            vals.append(float(t))
        v = np.array(vals, float)
        return np.tile(v, (n, 1)) if v.size > 1 else np.full(n, v[0] if v.size else 0.0)

    def _value(self):
        """Значение записи до ';' -> список элементов (слова, числа, массивы, вложенные списки)."""
        items = []
        while True:
            t = self.token()
            if t == ";":
                return items
            if t == "}":
                self.p -= 1
                return items
            if isinstance(t, tuple):                    # строка в кавычках
                items.append(t[1])
                continue
            if isinstance(t, str) and t.startswith("List<") and t.endswith(">"):
                kind = t[5:-1]
                n = int(self.token())
                nxt = self.peek()
                arr = self._uniform_block(n, kind) if nxt == b"{" else self._raw_block(n, kind)
                items.append(arr)
                continue
            if t == "(":
                items.append(self._paren())
                continue
            if t == "[":
                dims = []
                while (u := self.token()) != "]":
                    dims.append(u)
                items.append(("dims", dims))
                continue
            if t == "{":
                items.append(self._dict_body())
                continue
            items.append(t)

    def _paren(self):
        out = []
        while True:
            t = self.token()
            if t == ")":
                return out
            if t == "(":
                out.append(self._paren())
            else:
                out.append(t)

    def _dict_body(self) -> dict:
        out = {}
        while True:
            t = self.token()
            if t == "}":
                return out
            if isinstance(t, tuple):
                t = t[1]
            if self.peek() == b"{":
                self.token()
                out[t] = self._dict_body()
            else:
                v = self._value()
                out[t] = v[0] if len(v) == 1 else v

    def entries(self) -> dict:
        """Записи верхнего уровня после заголовка."""
        out = {}
        while self.peek():
            t = self.token()
            if isinstance(t, tuple):
                t = t[1]
            if self.peek() == b"{":
                self.token()
                out[t] = self._dict_body()
            else:
                v = self._value()
                out[t] = v[0] if len(v) == 1 else v
        return out

    def bare_lists(self, kinds: list) -> list:
        """Файлы сетки: подряд N ( ... ) без ключевых слов."""
        out = []
        for kind in kinds:
            n = int(self.token())
            out.append(self._raw_block(n, kind))
        return out


def _field_value(v, n: int):
    """Значение поля ('uniform', x) / ('nonuniform', массив) -> массив длины n."""
    if isinstance(v, list) and v and v[0] == "uniform":
        x = v[1]
        if isinstance(x, list):
            return np.tile(np.array([float(c) for c in x]), (n, 1))
        return np.full(n, float(x))
    if isinstance(v, list) and v and v[0] == "nonuniform":
        arr = v[1]
        if n == 0:                           # пустой патч: reconstructPar 1912 пишет «value nonuniform 0;»
            return np.zeros((0,) + tuple(np.shape(arr)[1:])) if hasattr(arr, "shape") else np.zeros(0)
        if len(arr) != n:
            raise FoamParseError(f"длина поля {len(arr)} != {n}")
        return arr
    raise FoamParseError(f"не понято значение поля: {str(v)[:80]}")


def read_field(path: Path, n_internal: int, patch_sizes: dict | None = None) -> dict:
    """vol/surfaceScalarField (или Vector) -> {'internal': массив, 'patches': {имя: {...,'value': массив?}}}."""
    f = _Foam(Path(path).read_bytes())
    e = f.entries()
    out = {"class": f.header.get("class"), "internal": _field_value(e["internalField"], n_internal), "patches": {}}
    for name, pd in (e.get("boundaryField") or {}).items():
        rec = {"type": pd.get("type")}
        if "value" in pd and patch_sizes and name in patch_sizes:
            rec["value"] = _field_value(pd["value"], patch_sizes[name])
        out["patches"][name] = rec
    return out


def read_mesh(poly: Path) -> dict:
    pts = _Foam((poly / "points").read_bytes()).bare_lists(["vector"])[0]
    ff = _Foam((poly / "faces").read_bytes())
    if ff.header.get("class") == "faceCompactList":
        offs, labs = ff.bare_lists(["label", "label"])
    else:
        raise FoamParseError("faces: ожидался faceCompactList")
    own = _Foam((poly / "owner").read_bytes()).bare_lists(["label"])[0]
    nei = _Foam((poly / "neighbour").read_bytes()).bare_lists(["label"])[0]
    bf = _Foam((poly / "boundary").read_bytes())
    n = int(bf.token())
    bf.expect("(")
    patches = {}
    for _ in range(n):
        name = bf.token()
        bf.expect("{")
        d = bf._dict_body()
        patches[name] = {"type": d.get("type"), "nFaces": int(d["nFaces"]), "startFace": int(d["startFace"])}
    return {"points": pts, "offsets": offs.astype(np.int64), "labels": labs.astype(np.int64),
            "owner": own.astype(np.int64), "neighbour": nei.astype(np.int64), "patches": patches,
            "nCells": int(max(own.max(), nei.max() if nei.size else 0)) + 1}


def mesh_geometry(m: dict) -> dict:
    """Центры и площади граней, центры и объёмы ячеек — алгоритм primitiveMesh OpenFOAM."""
    P, offs, labs = m["points"], m["offsets"], m["labels"]
    nf = len(offs) - 1
    fc = np.zeros((nf, 3))
    fa = np.zeros((nf, 3))
    for i in range(nf):
        p = P[labs[offs[i]:offs[i + 1]]]
        if len(p) == 3:
            fc[i] = p.mean(0)
            fa[i] = 0.5 * np.cross(p[1] - p[0], p[2] - p[0])
            continue
        est = p.mean(0)
        q = np.roll(p, -1, axis=0)
        c = p + q + est
        nvec = np.cross(q - p, est - p)
        a = np.linalg.norm(nvec, axis=1)
        sa = a.sum()
        fc[i] = (a[:, None] * c).sum(0) / (3.0 * sa) if sa > 1e-300 else est
        fa[i] = 0.5 * nvec.sum(0)
    own, nei, nc = m["owner"], m["neighbour"], m["nCells"]
    cnt = np.bincount(own, minlength=nc) + np.bincount(nei, minlength=nc)
    cest = np.zeros((nc, 3))
    np.add.at(cest, own, fc)
    np.add.at(cest, nei, fc[: len(nei)])
    cest /= cnt[:, None]
    vol = np.zeros(nc)
    cc = np.zeros((nc, 3))
    v_o = np.einsum("ij,ij->i", fa, fc - cest[own])
    np.add.at(vol, own, v_o)
    np.add.at(cc, own, v_o[:, None] * (0.75 * fc + 0.25 * cest[own]))
    ni = len(nei)
    v_n = np.einsum("ij,ij->i", fa[:ni], cest[nei] - fc[:ni])
    np.add.at(vol, nei, v_n)
    np.add.at(cc, nei, v_n[:, None] * (0.75 * fc[:ni] + 0.25 * cest[nei]))
    cc /= vol[:, None]
    return {"face_centres": fc, "face_areas": fa, "cell_centres": cc, "cell_volumes": vol / 3.0}


def cell_boxes_rz(m: dict) -> np.ndarray:
    """Границы ячеек в плоскости (r, z): [rmin, rmax, zmin, zmax]; для блочной сетки клина это сами ячейки."""
    P, offs, labs = m["points"], m["offsets"], m["labels"]
    nc = m["nCells"]
    box = np.empty((nc, 4))
    box[:, [0, 2]] = np.inf
    box[:, [1, 3]] = -np.inf
    rP = np.abs(P[:, 0])                         # радиус в средней плоскости клина (см. blockmesh_D)
    zP = P[:, 2]
    for fi in range(len(offs) - 1):
        ids = labs[offs[fi]:offs[fi + 1]]
        r, z = rP[ids], zP[ids]
        cells = [m["owner"][fi]] + ([m["neighbour"][fi]] if fi < len(m["neighbour"]) else [])
        for c in cells:
            box[c, 0] = min(box[c, 0], r.min())
            box[c, 1] = max(box[c, 1], r.max())
            box[c, 2] = min(box[c, 2], z.min())
            box[c, 3] = max(box[c, 3], z.max())
    return box


def wedge_angle(points: np.ndarray) -> dict:
    """Угол клина по точкам сетки: грани клина при y = ±x·tg(α/2); расходы через границы — на этот клин."""
    x, y = np.abs(points[:, 0]), np.abs(points[:, 1])
    sel = x > 1e-9 * max(1.0, float(x.max()))
    half = math.degrees(math.atan(float(np.max(y[sel] / x[sel])))) if sel.any() else float("nan")
    frac = 2.0 * half / 360.0
    return {"angle_deg": _r6(2.0 * half), "half_angle_deg": _r6(half), "fraction_of_full_burner": _r6(frac),
            "full_burner_per_wedge": _r6(1.0 / frac) if frac > 0 else None,
            "note": f"клин {2.0 * half:.4g}° (±{half:.4g}°); расходы через границы (phi) — на клин, "
                    f"на всю горелку — ×{1.0 / frac:.4g}" if frac > 0 else "угол не определён"}


def mesh_resolution(rz: np.ndarray, boxes: np.ndarray, D: float, stations: list, z_lim: tuple) -> dict:
    """Разрешение сетки за срезом сопла (z > 0): тензорная ли сетка центров, ячеек на радиус струи, шаг по z в D."""
    up = rz[:, 1] > 0
    rs = np.unique(np.round(rz[up, 0], 9))
    zs = np.unique(np.round(rz[up, 1], 9))
    dz = boxes[up, 3] - boxes[up, 2]
    dr = boxes[up, 1] - boxes[up, 0]
    out = {"cells_z_gt_0": int(up.sum()), "n_r_centres": int(len(rs)), "n_z_centres": int(len(zs)),
           "tensor_grid": bool(len(rs) * len(zs) == int(up.sum())),
           "first_r_centre_m": _r6(rs[0]) if len(rs) else None,
           "cells_across_jet_radius": int((rs < D / 2.0).sum()),
           "dr_at_jet_edge_m": _r6(float(np.min(dr[np.abs(rz[up, 0] - D / 2.0) <= dr / 2.0 + 1e-12])))
           if up.any() else None,
           "dz_range_m": [_r6(dz.min()), _r6(dz.max())] if up.any() else None, "dz_over_D_at_station": {}}
    for zD in stations:
        zz = zD * D
        if not (z_lim[0] <= zz <= z_lim[1]) or not up.any():
            continue
        k = int(np.argmin(np.abs(rz[up, 1] - zz)))
        out["dz_over_D_at_station"][f"{zD:g}"] = _r6(dz[k] / D)
    return out


# ======================================================================================= постановка кейса
def _strip_comments(s: str) -> str:
    s = re.sub(r"/\*.*?\*/", " ", s, flags=re.S)
    return re.sub(r"//[^\n]*", " ", s)


def blockmesh_D(case: Path) -> dict:
    """D = 2 · наибольший радиус вершин грани inletCH4 · scale (blockMeshDict кейса).

    Радиус в клине — координата x (расстояние в средней плоскости y = 0, по которой идут линии sampleDict);
    вершины клина лежат при y = ±x·tg(2,5°), и hypot(x, y) завысил бы D на 0,1 %."""
    s = _strip_comments((case / "system" / "blockMeshDict").read_text())
    scale = float(re.search(r"\b(?:scale|convertToMeters)\s+([\d.eE+-]+)\s*;", s).group(1))
    vb = re.search(r"\bvertices\s*\((.*?)\)\s*;", s, flags=re.S).group(1)
    verts = [tuple(float(x) for x in g.split()) for g in re.findall(r"\(([^()]*)\)", vb)]
    m = re.search(r"\binletCH4\s*\{[^{}]*?faces\s*\(((?:\s*\([^()]*\))+)\s*\)", s, flags=re.S)
    ids = sorted({int(x) for g in re.findall(r"\(([^()]*)\)", m.group(1)) for x in g.split()})
    rmax = max(abs(verts[i][0]) for i in ids)
    zface = sorted({verts[i][2] * scale for i in ids})
    return {"D_m": 2.0 * rmax * scale, "scale": scale, "inletCH4_vertices": ids, "inletCH4_z_m": zface,
            "z_max_m": max(v[2] for v in verts) * scale, "z_min_m": min(v[2] for v in verts) * scale}


def sampledict_sets(case: Path) -> dict:
    """Наборы sampleDict: имя -> start, end, nPoints, type, axis; плюс setFormat и interpolationScheme."""
    s = _strip_comments((case / "system" / "sampleDict").read_text())
    out = {"setFormat": None, "interpolationScheme": None, "fields": [], "sets": {}}
    for k in ("setFormat", "interpolationScheme"):
        m = re.search(rf"\b{k}\s+(\w+)\s*;", s)
        out[k] = m.group(1) if m else None
    mf = re.search(r"\bfields\s*\((.*?)\)\s*;", s, flags=re.S)
    out["fields"] = mf.group(1).split() if mf else []
    out["function_object"] = bool(re.search(r"\bfunctions\s*\{", s)) and bool(re.search(r"\btype\s+sets\s*;", s))
    body = ""
    msets = re.search(r"\bsets\s*\{", s)
    if msets:                               # блок sets по парным скобкам: и словарь утилиты sample, и functions {}
        depth, i0 = 1, msets.end()
        for i in range(i0, len(s)):
            depth += {"{": 1, "}": -1}.get(s[i], 0)
            if depth == 0:
                body = s[i0:i]
                break
    for name, blk in re.findall(r"(\w+)\s*\{([^{}]*)\}", body):
        rec = {}
        for k in ("start", "end"):
            mm = re.search(rf"\b{k}\s*\(([^()]*)\)\s*;", blk)
            rec[k] = [float(x) for x in mm.group(1).split()] if mm else None
        for k in ("type", "axis", "nPoints"):
            mm = re.search(rf"\b{k}\s+([\w.]+)\s*;", blk)
            rec[k] = mm.group(1) if mm else None
        out["sets"][name] = rec
    return out


def read_streams(case: Path, species: list) -> dict:
    """Составы потоков из граничных условий 0.orig: inletCH4 (топливо), inletAir (окислитель), inletPilot."""
    ydef = _patch_uniforms(case / "0.orig" / "Ydefault")
    streams = {"fuel": {}, "air": {}, "pilot": {}}
    pmap = {"fuel": "inletCH4", "air": "inletAir", "pilot": "inletPilot"}
    for sp in species:
        f = case / "0.orig" / sp
        vals = _patch_uniforms(f) if f.exists() else ydef
        for k, patch in pmap.items():
            v = vals.get(patch)
            if v is None:
                raise FoamParseError(f"{sp}: нет фиксированного значения на {patch}")
            if v != 0.0:
                streams[k][sp] = v
    for k, patch in pmap.items():
        streams[k + "_T_K"] = _patch_uniforms(case / "0.orig" / "T")[patch]
    return streams


def _patch_uniforms(path: Path) -> dict:
    """{патч: значение} для fixedValue uniform скаляра в ascii-файле 0.orig."""
    f = _Foam(path.read_bytes())
    e = f.entries()
    out = {}
    for name, pd in (e.get("boundaryField") or {}).items():
        v = pd.get("value")
        if pd.get("type") == "fixedValue" and isinstance(v, list) and v and v[0] == "uniform":
            x = v[1]
            out[name] = float(x) if not isinstance(x, list) else [float(c) for c in x]
    return out


def read_thermo_species(case: Path) -> dict:
    """Виды механизма: молярная масса и элементный состав из constant/thermo.compressibleGasGRI."""
    tp = _Foam((case / "constant" / "thermophysicalProperties").read_bytes()).entries()
    tfile = str(tp.get("foamChemistryThermoFile", "")).strip('"').replace("<constant>/", "")
    rfile = str(tp.get("foamChemistryFile", "")).strip('"').replace("<constant>/", "")
    thermo = _Foam((case / "constant" / tfile).read_bytes()).entries()
    rx = _Foam((case / "constant" / rfile).read_bytes()).entries()
    sp_list = rx["species"]
    if isinstance(sp_list, list) and len(sp_list) == 2 and isinstance(sp_list[1], list):   # «53 ( … )»
        sp_list = sp_list[1]
    out = {}
    for sp in sp_list:
        d = thermo[sp]
        out[sp] = {"W": float(d["specie"]["molWeight"]),
                   "elements": {k: float(v) for k, v in (d.get("elements") or {}).items()}}
    return {"species": out, "thermo_file": tfile, "reactions_file": rfile, "inert": tp.get("inertSpecie")}


def check_atomic_weights(spdb: dict) -> dict:
    """Сверка стандартных атомных масс с molWeight механизма (наибольшее отклонение, г/моль)."""
    worst, who = 0.0, None
    for sp, d in spdb.items():
        w = sum(n * ATOMIC_W[e] for e, n in d["elements"].items())
        if abs(w - d["W"]) > worst:
            worst, who = abs(w - d["W"]), sp
    return {"max_abs_dW_g_mol": round(worst, 4), "species": who, "ok": worst < 0.02}


def element_fractions(Y: dict, spdb: dict) -> dict:
    """Массовые доли элементов C, H, O из долей видов (недостающие виды = 0)."""
    Z = {}
    for el in ("C", "H", "O"):
        acc = 0.0
        for sp, y in Y.items():
            n = spdb[sp]["elements"].get(el, 0.0)
            if n:
                acc = acc + np.asarray(y, float) * (n * ATOMIC_W[el] / spdb[sp]["W"])
        Z[el] = acc
    return Z


def bilger_beta(Z: dict, with_O: bool = True):
    b = 2.0 * Z["C"] / ATOMIC_W["C"] + 0.5 * Z["H"] / ATOMIC_W["H"]
    if with_O:
        b = b - Z["O"] / ATOMIC_W["O"]
    return b


class Bilger:
    """F = (β − β_ox)/(β_fu − β_ox); with_O=False — вариант TNF (только C и H)."""

    def __init__(self, fuel: dict, oxid: dict, spdb: dict, with_O: bool = True):
        self.spdb, self.with_O = spdb, with_O
        self.b_fu = float(bilger_beta(element_fractions(fuel, spdb), with_O))
        self.b_ox = float(bilger_beta(element_fractions(oxid, spdb), with_O))
        if abs(self.b_fu - self.b_ox) < 1e-12:
            raise ValueError("β топлива и окислителя совпадают")

    def __call__(self, Y: dict):
        return (bilger_beta(element_fractions(Y, self.spdb), self.with_O) - self.b_ox) / (self.b_fu - self.b_ox)


# ======================================================================================= профили расчёта
def ydefault_uniform(case: Path):
    """internalField uniform X поля Ydefault (0/, иначе 0.orig/) — значение видов, которых нет в записи; не uniform или
    нет файла — None."""
    for d in ("0", "0.orig"):
        p = case / d / "Ydefault"
        if p.exists():
            m = re.search(rb"internalField\s+uniform\s+([-+0-9.eE]+)\s*;", p.read_bytes())
            return float(m.group(1)) if m else None
    return None


def latest_time_dir(case: Path):
    best = None
    for p in case.iterdir():
        if p.is_dir() and re.fullmatch(r"\d+(?:\.\d+)?(?:e[+-]?\d+)?", p.name) and (p / "T").exists():
            if float(p.name) > 0 and (best is None or float(p.name) > float(best.name)):
                best = p
    return best


def time_dirs(case: Path) -> list:
    out = [p for p in case.iterdir() if p.is_dir() and re.fullmatch(r"\d+(?:\.\d+)?", p.name) and (p / "T").exists()]
    return sorted(out, key=lambda p: float(p.name))


def find_postprocessing(case: Path, time: float | None = None):
    """postProcessing/<функция>/<время>/*.xy последнего времени (или заданного time) -> (каталог, файлы) или None."""
    pp = case / "postProcessing"
    if not pp.is_dir():
        return None
    cands = []
    for d in pp.rglob("*"):
        if d.is_dir() and re.fullmatch(r"\d+(?:\.\d+)?", d.name) and list(d.glob("*.xy")):
            cands.append(d)
    if time is not None:
        cands = [d for d in cands if abs(float(d.name) - time) < 1e-9]
    if not cands:
        return None
    best = max(cands, key=lambda d: float(d.name))
    return best, sorted(best.glob("*.xy"))


def postprocessing_times(case: Path) -> list:
    """Времена, для которых есть выборка postProcessing/<функция>/<время>/*.xy."""
    pp = case / "postProcessing"
    if not pp.is_dir():
        return []
    return sorted({float(d.name) for d in pp.rglob("*")
                   if d.is_dir() and re.fullmatch(r"\d+(?:\.\d+)?", d.name) and list(d.glob("*.xy"))})


def read_raw_set(path: Path, set_names: list) -> tuple:
    """Файл setFormat raw: '<набор>_<поле1>_<поле2>....xy', первый столбец — distance. -> (набор, {поле: массив})."""
    stem = path.name[:-3]
    sname = next((s for s in sorted(set_names, key=len, reverse=True) if stem.startswith(s + "_")), None)
    if sname is None:
        raise ValueError(f"{path.name}: набор не из sampleDict")
    fields = stem[len(sname) + 1:].split("_")
    rows, hdr = [], None
    for ln in path.read_text().splitlines():
        if ln.startswith("#"):
            hdr = ln[1:].split()
            continue
        if ln.strip():
            rows.append([float(x) for x in ln.split()])
    a = np.array(rows, float)
    if a.size == 0:                                   # набор вне сетки: sample пишет пустой файл или не пишет
        return sname, {}
    names = hdr if hdr and len(hdr) == a.shape[1] else ["distance"] + fields
    if len(names) != a.shape[1]:
        raise ValueError(f"{path.name}: столбцов {a.shape[1]}, имён {len(names)}")
    return sname, {nm: a[:, j] for j, nm in enumerate(names)}


class FieldSampler:
    """Выборка по полям последнего времени: линейная по центрам ячеек (r, z) с зеркалом через ось, и «cell»."""

    def __init__(self, centres_rz: np.ndarray, boxes: np.ndarray, values: dict, z_lim: tuple):
        from scipy.interpolate import LinearNDInterpolator
        from scipy.spatial import Delaunay
        self.names = list(values)
        V = np.column_stack([values[k] for k in self.names])
        pts = np.vstack([centres_rz, centres_rz * np.array([-1.0, 1.0])])
        self._tri = Delaunay(pts)
        self._lin = LinearNDInterpolator(self._tri, np.vstack([V, V]))
        self._V, self._boxes, self.z_lim = V, boxes, z_lim

    def inside(self, r, z):
        r, z = np.asarray(r, float), np.asarray(z, float)
        return (z >= self.z_lim[0]) & (z <= self.z_lim[1])

    def linear(self, name: str, r, z):
        r, z = np.abs(np.asarray(r, float)), np.asarray(z, float)
        out = self._lin(np.column_stack([r, z]))[:, self.names.index(name)]
        out[~self.inside(r, z)] = np.nan
        return out

    def cell(self, name: str, r, z):
        r, z = np.abs(np.asarray(r, float)), np.asarray(z, float)
        b, j = self._boxes, self.names.index(name)
        out = np.full(r.shape, np.nan)
        for i, (ri, zi) in enumerate(zip(r, z, strict=True)):
            hit = np.nonzero((b[:, 0] <= ri) & (ri <= b[:, 1]) & (b[:, 2] <= zi) & (zi <= b[:, 3]))[0]
            if hit.size:
                out[i] = self._V[hit, j].mean()
        return out


class TensorSampler:
    """Третья схема для разброса: билинейная по тензорной сетке центров ячеек за срезом сопла (z > 0), зеркало
    через ось. Если центры z > 0 не образуют тензорную сетку — схема недоступна (ok = False)."""

    def __init__(self, centres_rz: np.ndarray, values: dict, z_lim: tuple):
        from scipy.interpolate import RegularGridInterpolator
        up = centres_rz[:, 1] > 0
        rq, zq = np.round(centres_rz[up, 0], 9), np.round(centres_rz[up, 1], 9)
        rs, zs = np.unique(rq), np.unique(zq)
        self.ok = bool(up.any() and len(rs) * len(zs) == int(up.sum()))
        self.z_lim, self._f = z_lim, {}
        if not self.ok:
            return
        ir, iz = np.searchsorted(rs, rq), np.searchsorted(zs, zq)
        rr = np.concatenate([-rs[::-1], rs])
        for k, v in values.items():
            G = np.full((len(rs), len(zs)), np.nan)
            G[ir, iz] = np.asarray(v, float)[up]
            self._f[k] = RegularGridInterpolator((rr, zs), np.vstack([G[::-1], G]), bounds_error=False,
                                                 fill_value=np.nan)

    def linear(self, name: str, r, z):
        r, z = np.abs(np.asarray(r, float)), np.asarray(z, float)
        out = self._f[name](np.column_stack([r, z]))
        out[(z < self.z_lim[0]) | (z > self.z_lim[1])] = np.nan
        return out


class HybridSampler:
    """Профили postProcessing для T, CO, NO и т. п., а доля смешения F — по полям (все виды механизма): в выборке
    sampleDict только часть видов, и F по ней смещена (на сетке Sandia D — до 0,04)."""

    def __init__(self, prim, fields_sampler, from_fields=("F",)):
        self.prim, self.fs, self.from_fields = prim, fields_sampler, set(from_fields)

    def linear(self, name, r, z):
        return (self.fs.linear if name in self.from_fields else self.prim.linear)(name, r, z)


class ProfileSampler:
    """Профили из postProcessing (raw): радиальные наборы — по r, ось — по z; интерполяция np.interp."""

    def __init__(self, sets: dict, set_z: dict, axis_set: str, z_lim: tuple):
        self.sets, self.set_z, self.axis_set, self.z_lim = sets, set_z, axis_set, z_lim

    def linear(self, name, r, z):
        r, z = np.abs(np.asarray(r, float)), np.asarray(z, float)
        out = np.full(r.shape, np.nan)
        for i, (ri, zi) in enumerate(zip(r, z, strict=True)):
            if not (self.z_lim[0] <= zi <= self.z_lim[1]):
                continue
            if ri < 1e-4 and self.axis_set in self.sets:
                s = self.sets[self.axis_set]
                out[i] = np.interp(zi, s["distance"] + self.set_z[self.axis_set][0], s[name], left=np.nan, right=np.nan)
                continue
            for sname, (z0, _z1) in self.set_z.items():
                if sname != self.axis_set and abs(z0 - zi) < 1e-9 and sname in self.sets:
                    s = self.sets[sname]
                    out[i] = np.interp(ri, s["distance"], s[name], left=np.nan, right=np.nan)
        return out

    cell = linear


# ======================================================================================= критерии: расчёт
def _r6(x):
    if x is None:
        return None
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    x = float(x)
    if not math.isfinite(x):
        return None
    return float(f"{x:.6g}")


EXP_COL = {"T": "T(K)", "F": "F", "CO": "YCOLIF", "NO": "YNO"}


def _station_points(exp: dict, station, D: float, fold: bool = True):
    """Точки эксперимента станции -> (координата/d, r_m, z_m, таблица)."""
    t = exp[station]
    if station == "axis":
        xd = t["x/d"]
        return xd, np.zeros_like(xd), xd * D, t
    rd = t["r/d"]
    rr = np.abs(rd) if fold else rd
    return rd, rr * D, np.full_like(rd, float(station) * D), t


def _model_on(sample, var, r, z):
    return sample(var, r, z)


def eval_axis_T(cfg, exp, sample, D):
    xd, r, z, t = _station_points(exp, "axis", D)
    Te = t[EXP_COL["T"]]
    Tm = _model_on(sample, "T", r, z)
    ok = np.isfinite(Tm)
    ie = int(np.argmax(Te))
    im = int(np.nanargmax(np.where(ok, Tm, -np.inf)))
    pos_e, pos_m = float(xd[ie]), float(xd[im])
    dpos = abs(pos_m - pos_e) / pos_e
    dT = float(Tm[im] - Te[ie])
    items = [
        {"what": "положение максимума T на оси, x/d", "model": _r6(pos_m), "exp": _r6(pos_e),
         "deviation": _r6(dpos), "deviation_kind": "|Δx/d| / x/d эксп.", "threshold": cfg["pos_tol_rel"],
         "pass": bool(dpos <= cfg["pos_tol_rel"] + 1e-12)},
        {"what": "максимум T на оси, K", "model": _r6(Tm[im]), "exp": _r6(Te[ie]), "deviation": _r6(dT),
         "deviation_kind": "T расч. − T эксп., K", "threshold": cfg["T_tol_K"],
         "pass": bool(abs(dT) <= cfg["T_tol_K"] + 1e-9)},
    ]
    return {"id": "axis_T", "text": cfg["text"], "items": items, "pass": all(i["pass"] for i in items),
            "points_compared": int(ok.sum()), "points_outside_domain": int((~ok).sum())}


def axis_T_continuous(sample, D, z_lim, exp, cfg):
    """Чувствительность: непрерывный максимум расчёта против параболы через три точки эксперимента у максимума.
    Шаг точек оси эксперимента у максимума (5 при x/d 45 — 11 %) больше допуска положения, поэтому на сетке точек
    пункт проходит только при совпадении узла; здесь — то же сравнение без сетки (сам критерий не меняется)."""
    z = np.linspace(max(z_lim[0], 0.0), z_lim[1], 2001)
    T = sample("T", np.zeros_like(z), z)
    i = int(np.nanargmax(T))
    t = exp["axis"]
    xd, Te = t["x/d"], t[EXP_COL["T"]]
    j = int(np.argmax(Te))
    pe, Tpe = float(xd[j]), float(Te[j])
    if 0 < j < len(xd) - 1:
        y0, y1, y2 = Te[j - 1], Te[j], Te[j + 1]
        h = xd[j] - xd[j - 1]
        den = y0 - 2 * y1 + y2
        if den != 0:
            s = 0.5 * (y0 - y2) / den                 # смещение вершины в шагах сетки
            pe = float(xd[j] + h * s)
            Tpe = float(y1 - 0.25 * (y0 - y2) * s)
    pm, Tm = float(z[i] / D), float(T[i])
    dpos = abs(pm - pe) / pe
    dT = Tm - Tpe
    p_pos = bool(dpos <= cfg["pos_tol_rel"] + 1e-12)
    p_T = bool(abs(dT) <= cfg["T_tol_K"] + 1e-9)
    return {"model_peak_x_d": _r6(pm), "model_peak_T_K": _r6(Tm), "exp_peak_x_d_parabola": _r6(pe),
            "exp_peak_T_K_parabola": _r6(Tpe),
            "exp_grid_step_at_peak_rel": _r6((xd[j] - xd[j - 1]) / xd[j]) if j > 0 else None,
            "deviation_pos": _r6(dpos), "pos_tol_rel": cfg["pos_tol_rel"], "pass_pos": p_pos,
            "dT_K": _r6(dT), "T_tol_K": cfg["T_tol_K"], "pass_T": p_T, "pass": p_pos and p_T}


def eval_radial(cfg, exp, sample, D, fold=True, dedup=False):
    items = []
    for st in cfg["stations"]:
        rd, r, z, t = _station_points(exp, st, D, fold=fold)
        sel = np.ones_like(rd, bool) if fold else (rd >= 0)
        for var in ("T", "F"):
            e = t[EXP_COL[var]][sel]
            rr, zz, rdd = r[sel], z[sel], rd[sel]
            if dedup:
                u, inv = np.unique(rdd, return_inverse=True)
                e = np.array([e[inv == k].mean() for k in range(len(u))])
                rr = u * D
                zz = np.full_like(rr, float(st) * D)
            m = sample(var, rr, zz)
            ok = np.isfinite(m)
            dev = m[ok] - e[ok]
            rms = float(np.sqrt(np.mean(dev ** 2))) if ok.any() else float("nan")
            emax = float(np.max(e))
            thr = cfg["rms_tol_rel"] * emax
            items.append({"what": f"z/D {st:g}: {'T' if var == 'T' else 'F'} — СКО отклонения",
                          "station_zD": st, "var": var, "model_max": _r6(np.nanmax(m)), "exp_max": _r6(emax),
                          "deviation": _r6(rms), "deviation_rel": _r6(rms / emax), "threshold": _r6(thr),
                          "threshold_rel": cfg["rms_tol_rel"], "pass": bool(ok.any() and rms <= thr + 1e-12),
                          "points": int(ok.sum()), "points_outside_domain": int((~ok).sum()),
                          "mean_bias": _r6(np.mean(dev)) if ok.any() else None})
    return {"id": "radial_TF", "text": cfg["text"], "items": items, "pass": all(i["pass"] for i in items)}


def _ratio_item(what, m, e, factor):
    if not (np.isfinite(m) and e > 0):
        return {"what": what, "model": _r6(m), "exp": _r6(e), "deviation": None, "threshold": factor,
                "pass": None, "comparable": False}
    ratio = m / e
    ok = (1.0 / factor - 1e-12) <= ratio <= (factor + 1e-12)
    return {"what": what, "model": _r6(m), "exp": _r6(e), "deviation": _r6(ratio),
            "deviation_kind": "отношение расч./эксп.", "threshold": factor,
            "allowed": [_r6(1.0 / factor), _r6(factor)], "pass": bool(ok), "comparable": True}


def _profile_max(exp, st, var, sample, D, xd_window=None):
    xd, r, z, t = _station_points(exp, st, D)
    e = t[EXP_COL[var]]
    m = sample(var, r, z)
    sel = np.ones_like(e, bool)
    if xd_window is not None:
        sel = (xd >= xd_window[0] - 1e-9) & (xd <= xd_window[1] + 1e-9)
    ok = sel & np.isfinite(m)
    if not ok.any():
        return float("nan"), float(np.max(e[sel])) if sel.any() else float("nan"), 0
    return float(np.max(m[ok])), float(np.max(e[ok])), int(ok.sum())


def eval_CO(cfg, stations, exp, sample, D):
    items = []
    for st in ["axis"] + list(stations):
        m, e, n = _profile_max(exp, st, "CO", sample, D)
        it = _ratio_item(f"CO max, {'ось' if st == 'axis' else 'z/D ' + format(st, 'g')}", m, e, cfg["factor"])
        it.update({"station_zD": st, "points": n})
        items.append(it)
    comp = [i for i in items if i["comparable"]]
    return {"id": "CO_max", "text": cfg["text"], "items": items,
            "pass": bool(comp) and all(i["pass"] for i in comp),
            "not_comparable": [i["station_zD"] for i in items if not i["comparable"]]}


def eval_NO(cfg, stations, exp, sample, D):
    lo, hi = cfg["zD_range"]
    items = []
    m, e, n = _profile_max(exp, "axis", "NO", sample, D, xd_window=(lo, hi))
    it = _ratio_item(f"NO max на оси, x/d {lo:g}–{hi:g}", m, e, cfg["factor"])
    it.update({"station_zD": "axis", "points": n})
    items.append(it)
    for st in stations:
        if lo - 1e-9 <= st <= hi + 1e-9:
            m, e, n = _profile_max(exp, st, "NO", sample, D)
            it = _ratio_item(f"NO max, z/D {st:g}", m, e, cfg["factor"])
            it.update({"station_zD": st, "points": n})
            items.append(it)
    comp = [i for i in items if i["comparable"]]
    return {"id": "NO", "text": cfg["text"], "items": items,
            "pass": bool(comp) and all(i["pass"] for i in comp),
            "not_comparable": [i["station_zD"] for i in items if not i["comparable"]]}


def evaluate(crit: dict, exp: dict, sample, D: float) -> dict:
    """Четыре критерия на точках эксперимента. sample(var, r_m, z_m) -> массив (NaN вне области)."""
    res = [eval_axis_T(crit["axis_T"], exp, sample, D),
           eval_radial(crit["radial_TF"], exp, sample, D),
           eval_CO(crit["CO_max"], crit["stations"], exp, sample, D),
           eval_NO(crit["NO"], crit["stations"], exp, sample, D)]
    allpass = all(r["pass"] for r in res)
    worst = 0.0
    for r in res:
        for it in r["items"]:
            if it.get("pass") is None:
                continue
            if r["id"] == "radial_TF":
                worst = max(worst, (it["deviation"] or 0) / it["threshold"])
            elif r["id"] == "axis_T":
                worst = max(worst, abs(it["deviation"] or 0) / it["threshold"])
            elif it.get("deviation"):
                worst = max(worst, abs(math.log(it["deviation"])) / math.log(it["threshold"]))
    return {"criteria": res, "verdict": VERDICT_PASS if allpass else VERDICT_FAIL,
            "failed": [r["id"] for r in res if not r["pass"]], "worst_exceedance": _r6(worst),
            "worst_exceedance_definition": WORST_EXCEEDANCE_DEF}


def isat_undecided(c: dict) -> list:
    """Пункты критериев кейса, которые допуск таблицы химии ISAT не позволяет различить (chemistry_sensitivity)."""
    chs = c.get("chemistry_sensitivity") or {}
    if not chs.get("applies"):
        return []
    return [k for k, v in (chs.get("items") or {}).items() if v.get("decided") == UNDECIDED]


COMB_CFD = HERE / "comb_cfd.py"


def l1_template(path: Path = COMB_CFD) -> dict:
    """Что считает L1 на деле: словари, которые comb_cfd.py пишет в каждый кейс (тела foam_file — строковые константы
    исходника; разбор ast + _Foam, без импорта): C1 k-epsilon, модель горения, допуск ISAT, initialSet DAC."""
    import ast
    if not path.exists():
        return {"source": None, "note": f"нет {path.name}"}
    bodies = {}
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, ast.Call) and getattr(node.func, "id", None) == "foam_file" and len(node.args) >= 4:
            obj, body = node.args[2], node.args[3]
            if isinstance(obj, ast.Constant) and isinstance(body, ast.Constant) and isinstance(body.value, str):
                bodies.setdefault(obj.value, body.value)
    need = ("turbulenceProperties", "combustionProperties", "chemistryProperties")
    if any(k not in bodies for k in need):
        return {"source": _rel(path), "note": "словари L1 не найдены строковыми константами: "
                + ", ".join(k for k in need if k not in bodies)}
    tp, cp, ch = (_Foam(bodies[k].encode()).entries() for k in need)
    ras = tp.get("RAS") or {}
    model = ras.get("RASModel")
    co = ras.get(f"{model}Coeffs") or {}
    tb, rd = ch.get("tabulation") or {}, ch.get("reduction") or {}
    tol = float(tb["tolerance"]) if tb.get("tolerance") is not None else None
    level = next((k for k, lv in CHEM_LEVELS.items() if tol is not None and abs(tol - lv["tolerance"]) <= 1e-9 * tol), None)
    comb = cp.get("combustionModel")
    return {"source": _rel(path), "RASModel": model,
            "C1": float(co["C1"]) if "C1" in co else (1.44 if model == "kEpsilon" else None),
            "C1_source": f"{model}Coeffs.C1" if "C1" in co else f"не задан — по умолчанию модели {model}",
            "comb": comb, "comb_coeffs": cp.get(f"{comb}Coeffs"), "tabulation_active": tb.get("active"),
            "tabulation_tolerance": tol, "chem": level, "initialSet": sorted((rd.get("initialSet") or {}).keys())}


def l1_changes(variant: dict, tpl: dict) -> list:
    """Чем вариант кейса для L1 отличается от того, что L1 считает на деле (l1_template) -> список правок."""
    if not tpl.get("source") or tpl.get("note"):
        return [f"настройки L1 не прочитаны ({tpl.get('note')}) — сверить вручную"]
    out = []
    if variant.get("C1") is not None and tpl.get("C1") is not None and abs(float(variant["C1"]) - tpl["C1"]) > 1e-9:
        out.append(f"C1: калибровка {variant['C1']:g}, L1 — {tpl['C1']:g} ({tpl['C1_source']})")
    if variant.get("comb") and variant["comb"] != tpl.get("comb"):
        out.append(f"горение: калибровка {variant['comb']}, L1 — {tpl.get('comb')}")
    if variant.get("chem") and variant["chem"] != tpl.get("chem"):
        out.append(f"химия: калибровка {variant['chem']} (допуск ISAT {CHEM_LEVELS[variant['chem']]['tolerance']:g}), "
                   f"L1 — {tpl.get('chem') or 'другой уровень'} (допуск {tpl.get('tabulation_tolerance')})")
    return out


def package_verdict(cases: dict) -> dict:
    """L1 разрешён, если хотя бы один кейс проходит все критерии и ворота здоровья и ни один его пункт не попал в
    допуск таблицы химии (isat_undecided пуст: при ISAT 0,003 доля NO не различима — такой кейс L1 не разрешает); C1 —
    того кейса (при нескольких — с наименьшим наибольшим превышением отклонения над порогом)."""
    passing = [(k, v) for k, v in cases.items() if v.get("verdict") == VERDICT_PASS]
    eligible = [(k, v) for k, v in passing if not isat_undecided(v)]
    not_eligible = {k: isat_undecided(v) for k, v in passing if isat_undecided(v)}
    defined = [v for v in cases.values() if v.get("verdict") in (VERDICT_PASS, VERDICT_FAIL)]
    if eligible:
        k, v = min(eligible, key=lambda kv: kv[1].get("worst_exceedance") or 0.0)
        return {"verdict": "L1 разрешён", "L1_allowed": True, "case_for_L1": k, "C1_for_L1": v.get("C1"),
                "passing_cases": [p[0] for p in passing], "passing_not_eligible_isat": not_eligible}
    if passing:
        return {"verdict": VERDICT_UNDEF, "L1_allowed": False, "case_for_L1": None, "C1_for_L1": None,
                "passing_cases": [p[0] for p in passing], "passing_not_eligible_isat": not_eligible,
                "reason": ("критерии и ворота здоровья проходят, но пункты в пределах допуска таблицы химии ISAT (не "
                           "различимы) — L1 не разрешается; нужен кейс с химией tight (или без табуляции)")}
    if not defined:
        return {"verdict": VERDICT_UNDEF, "L1_allowed": False, "case_for_L1": None, "C1_for_L1": None,
                "passing_cases": []}
    pending = [k for k, v in cases.items() if v.get("verdict") not in (VERDICT_PASS, VERDICT_FAIL)]
    return {"verdict": "L1 не разрешён", "L1_allowed": False, "case_for_L1": None, "C1_for_L1": None,
            "passing_cases": [], "cases_without_data": pending}


def case_row(key: str, c: dict) -> dict:
    """Строка сводной таблицы пакета: вариант, вердикт, провалы, наибольшее превышение, здоровье решателя."""
    v = c.get("variant") or {}
    sh = c.get("solver_health") or {}
    fl = sh.get("flags") or {}
    healthy = (not [k for k in sh.get("pass_requires", []) if fl.get(k) is not True]) if sh else None
    return {"case": key, **{f: v.get(f) for f in FACTORS}, "init": v.get("init"), "init_case": v.get("init_case"),
            "variant_source": v.get("source"), "status": c.get("status"), "verdict": c.get("verdict"),
            "verdict_criteria": c.get("verdict_criteria"), "failed": c.get("failed"),
            "worst_exceedance": c.get("worst_exceedance"), "healthy": healthy, "health_not_ok": sh.get("not_ok"),
            "setup_as_declared": (c.get("variant_check") or {}).get("ok"),
            "run_exit_code": (c.get("run_status") or {}).get("exit_code"), "latest_time": c.get("latest_time"),
            "stopped_early": ((v.get("run") or {}).get("stopped_early")), "run_complete": fl.get("run_complete"),
            "isat_undecided": isat_undecided(c) or None}


def _criteria_pass(c: dict) -> dict:
    return {cr["id"]: bool(cr["pass"]) for cr in c.get("criteria", [])}


def package_summary(cases: dict, plan_cases: list | None = None) -> dict:
    """Сводка пакета из нескольких кейсов (калибровка v2): таблица кейсов, уровни факторов (сколько кейсов уровня
    проходят каждый критерий и в целом), пары сеток m1/m2 одной модели и полнота против плана."""
    rows = [case_row(k, c) for k, c in cases.items()]
    by_factor = {}
    for f in FACTORS:
        lv = {}
        for r, (k, c) in zip(rows, cases.items(), strict=True):
            if r[f] is None:
                continue
            e = lv.setdefault(str(r[f]), {"cases": 0, "with_results": 0, "verdicts": {}, "criteria_pass": {},
                                          "worst_exceedance": []})
            e["cases"] += 1
            e["verdicts"][r["verdict"]] = e["verdicts"].get(r["verdict"], 0) + 1
            if c.get("status") == "есть результаты":
                e["with_results"] += 1
            for cid, ok in _criteria_pass(c).items():
                e["criteria_pass"].setdefault(cid, [0, 0])
                e["criteria_pass"][cid][0] += int(ok)
                e["criteria_pass"][cid][1] += 1
            if r["worst_exceedance"] is not None:
                e["worst_exceedance"].append(r["worst_exceedance"])
        for e in lv.values():
            we = sorted(e.pop("worst_exceedance"))
            e["worst_exceedance_min_median"] = ([_r6(we[0]), _r6(we[len(we) // 2])] if we else None)
            e["criteria_pass"] = {cid: f"{a}/{b}" for cid, (a, b) in e["criteria_pass"].items()}
        by_factor[f] = lv
    pairs = []
    keyed = {}
    for r, (k, c) in zip(rows, cases.items(), strict=True):
        keyed.setdefault((r["C1"], r["chem"], r["comb"], r["init"] if r["init"] == "cold" else "hot"), {})[r["mesh"]] = (k, c)
    for (c1, chem, comb, _), bym in sorted(keyed.items(), key=lambda kv: str(kv[0])):
        if not ("m1" in bym and "m2" in bym):
            continue
        (k1, a), (k2, b) = bym["m1"], bym["m2"]
        da, db = a.get("deviation_of_threshold") or {}, b.get("deviation_of_threshold") or {}
        common = sorted(set(da) & set(db))
        diffs = {i: _r6(db[i] - da[i]) for i in common if da[i] is not None and db[i] is not None}
        big = max(diffs.items(), key=lambda kv: abs(kv[1])) if diffs else None
        pairs.append({"C1": c1, "chem": chem, "comb": comb, "m1": k1, "m2": k2,
                      "verdict_criteria": [a.get("verdict_criteria"), b.get("verdict_criteria")],
                      "failed": [a.get("failed"), b.get("failed")],
                      "same_failed_set": (sorted(a.get("failed") or []) == sorted(b.get("failed") or [])
                                          if a.get("verdict_criteria") and b.get("verdict_criteria") else None),
                      "deviation_of_threshold_m2_minus_m1": diffs,
                      "largest_change": {"item": big[0], "delta": big[1]} if big else None})
    out = {"cases_table": rows, "by_factor": by_factor, "mesh_pairs": pairs,
           "mesh_pairs_note": ("отклонение в долях порога (deviation_of_threshold) m2 минус m1 для одной модели; "
                               "разный набор проваленных критериев — вывод зависит от сетки")}
    if plan_cases is not None:
        names = {r["case"].split("/")[-1]: r for r in rows}
        planned = [p["case"] for p in plan_cases]
        miss = [n for n in planned if n not in names]
        nodata = [n for n in planned if n in names and names[n]["status"] != "есть результаты"]
        mand = [p["case"] for p in plan_cases if p.get("mandatory")]
        out["plan"] = {"planned": len(planned), "present": len(planned) - len(miss),
                       "with_results": len(planned) - len(miss) - len(nodata), "missing": miss,
                       "without_results": nodata, "extra": sorted(set(names) - set(planned)),
                       "mandatory": {n: (names[n]["verdict"] if n in names else "нет в собранных файлах") for n in mand},
                       "complete": not miss and not nodata}
    return out


def gate_verdict(verdict_criteria: str, flags: dict) -> tuple:
    """Вердикт кейса с воротами здоровья решателя. Критерии проекта не меняются: ворота не дают поставить
    «проходит» несошедшемуся расчёту, а «не проходит» — без подтверждения по последним записям.
    -> (вердикт, причина)."""
    need_pass = list(PASS_REQUIRES) + [k for k in OPTIONAL_PASS_FLAGS if k in flags]
    bad_pass = [k for k in need_pass if flags.get(k) is not True]
    if verdict_criteria == VERDICT_PASS:
        if bad_pass:
            return VERDICT_UNDEF, ("критерии проходят, но решение не сошлось или это не проверено (флаги не в норме: "
                                   + ", ".join(bad_pass) + ") — «проходит» не ставится")
        return VERDICT_PASS, "критерии проходят; флаги здоровья решателя в норме"
    if verdict_criteria == VERDICT_FAIL:
        bad_fail = [k for k in FAIL_REQUIRES if flags.get(k) is not True]
        if bad_fail:
            return VERDICT_UNDEF, ("критерии не проходят, но провал не подтверждён по последним записям (флаги не в "
                                   "норме: " + ", ".join(bad_fail) + ")")
        return VERDICT_FAIL, ("критерии не проходят; набор проваленных критериев тот же на последних записях"
                              + (f"; решение при этом не установилось ({', '.join(bad_pass)}) — провал зафиксирован "
                                 "на неустановившемся решении" if bad_pass else ""))
    return verdict_criteria, "критерии не сверялись"


def _find_item(ev: dict, cid: str, what: str):
    for r in ev.get("criteria", []):
        if r["id"] == cid:
            return next((i for i in r["items"] if i["what"] == what), None)
    return None


def item_ranges(ev_main: dict, variants: dict) -> dict:
    """Разброс отклонения каждого пункта по вариантам счёта (схемы выборки, точки, записи). Пишет в пункты основной
    оценки deviation_range_variants и robust; возвращает сводку с пограничными пунктами (pass зависит от варианта)."""
    items = {}
    for r in ev_main["criteria"]:
        for it in r["items"]:
            dev = {"linear": it.get("deviation")}
            ok = {"linear": it.get("pass")}
            for vname, vev in variants.items():
                vi = _find_item(vev, r["id"], it["what"])
                if vi is not None:
                    dev[vname], ok[vname] = vi.get("deviation"), vi.get("pass")
            vals = [v for v in dev.values() if v is not None]
            passes = {v for v in ok.values() if v is not None}
            rng = [_r6(min(vals)), _r6(max(vals))] if vals else None
            it["deviation_range_variants"] = rng
            it["robust"] = len(passes) <= 1
            items[f"{r['id']}: {it['what']}"] = {"deviation_by_variant": dev, "pass_by_variant": ok,
                                                  "deviation_range": rng, "threshold": it.get("threshold"),
                                                  "robust": len(passes) <= 1}
    border = [k for k, v in items.items() if not v["robust"]]
    return {"variants": ["linear"] + list(variants), "items": items, "borderline_items": border,
            "failed_in_all_variants": [k for k, v in items.items()
                                       if any(p is not None for p in v["pass_by_variant"].values())
                                       and all(p is False for p in v["pass_by_variant"].values() if p is not None)]}


def co_axis_only(ev: dict) -> dict:
    """Чтение критерия CO «только ось» (текст в единственном числе): меняет ли оно вердикт кейса по критериям."""
    co = next(r for r in ev["criteria"] if r["id"] == "CO_max")
    ax = next(i for i in co["items"] if i.get("station_zD") == "axis")
    p_ax = bool(ax.get("pass"))
    failed_alt = [f for f in ev["failed"] if f != "CO_max"] + ([] if p_ax else ["CO_max"])
    v_alt = VERDICT_PASS if not failed_alt else VERDICT_FAIL
    return {"ratio": ax.get("deviation"), "pass": p_ax, "failed_if_axis_only": failed_alt,
            "verdict_criteria_if_axis_only": v_alt, "case_verdict_depends_on_CO_reading": v_alt != ev["verdict"]}


# ======================================================================================= здравый смысл
def tails_status(case: Path) -> dict:
    p = case / "_tails.txt"
    out = {"file": p.exists(), "logs": {}}
    if not p.exists():
        return out
    cur = None
    for ln in p.read_text().splitlines():
        m = re.match(r"==> (.*?) <==", ln)
        if m:
            cur = Path(m.group(1)).name
            out["logs"][cur] = []
        elif cur and ln.strip():
            out["logs"][cur].append(ln.strip())
    # «End» — последняя строка; у параллельного счёта после неё «Finalising parallel run» (mpirun, OpenFOAM)
    out["ends_with_End"] = {k: (v[-1:] == ["End"] or v[-2:] == ["End", "Finalising parallel run"])
                            for k, v in out["logs"].items()}
    return out


def log_files(case: Path) -> dict:
    """Журналы кейса: имя без .gz -> путь (log.reactingFoam или сжатый calib_sandiaD.sh log.reactingFoam.gz)."""
    out = {}
    for p in sorted(case.glob("log.*")):
        name = p.name[:-3] if p.name.endswith(".gz") else p.name
        if name not in out or not p.name.endswith(".gz"):
            out[name] = p
    return out


_LOG_CACHE: dict = {}


def read_log(p: Path, limit: int | None = None) -> str:
    """Текст журнала (и сжатого .gz); limit — только начало (символов). Последний целый журнал держится в памяти:
    его читают несколько проверок подряд (предупреждения, невязки)."""
    key = (str(p), p.stat().st_size)
    if key in _LOG_CACHE:
        s = _LOG_CACHE[key]
        return s[:limit] if limit else s
    if p.name.endswith(".gz"):
        import gzip
        with gzip.open(p, "rt", errors="replace") as fh:
            s = fh.read(limit) if limit else fh.read()
    else:
        with p.open(errors="replace") as fh:
            s = fh.read(limit) if limit else fh.read()
    if not limit:
        _LOG_CACHE.clear()
        _LOG_CACHE[key] = s
    return s


def log_warnings(case: Path) -> dict:
    out = {}
    for name, p in log_files(case).items():
        s = read_log(p)
        w = re.findall(r"FOAM Warning", s)
        fat = re.findall(r"FOAM FATAL", s)
        what = sorted(set(re.findall(r'Reading "([^"]+)" at line \d+\s*\n\s*First token could not be read', s)))
        out[name] = {"warnings": len(w), "fatal": len(fat), "header_warnings_files": what}
    return out


def log_clock(case: Path) -> dict:
    """Начала журналов (Date/Time шапки OpenFOAM): решатель шёл между setFields (или mapFields, checkMesh) и sample."""
    out = {}
    for name, p in log_files(case).items():
        s = read_log(p)[:4000]
        md, mt = re.search(r"^Date\s*:\s*(.+)$", s, flags=re.M), re.search(r"^Time\s*:\s*(\d+:\d+:\d+)", s, flags=re.M)
        if md and mt:
            out[name] = _dt.datetime.strptime(f"{md.group(1).strip()} {mt.group(1)}", "%b %d %Y %H:%M:%S")
    res = {k: v.strftime("%Y-%m-%d %H:%M:%S") for k, v in out.items()}
    before = next((k for k in ("log.setFields", "log.mapFields", "log.checkMesh") if k in out), None)
    if before and "log.sample" in out:
        res["solver_wall_s_upper_bound"] = int((out["log.sample"] - out[before]).total_seconds())
    return res


def effective_C1(case: Path) -> dict:
    tp = _Foam((case / "constant" / "turbulenceProperties").read_bytes())
    e = tp.entries()
    ras = e.get("RAS") or e.get("RASProperties") or {}
    model = ras.get("RASModel") or ras.get("model")
    coeffs = ras.get(f"{model}Coeffs") or {}
    if "C1" in coeffs:
        return {"C1": float(coeffs["C1"]), "source": f"turbulenceProperties RAS.{model}Coeffs.C1", "model": model}
    return {"C1": 1.44 if model == "kEpsilon" else None,
            "source": f"в turbulenceProperties нет {model}Coeffs.C1 — значение по умолчанию модели {model}",
            "model": model}


def case_variant(case: Path) -> dict:
    """Вариант кейса: _variant.json (calib_sandiaD.sh: запрошено, прочитано обратно, сетка, начальные поля, итог
    счёта) или имя SandiaD_C1_<C1>[_<сетка>_<химия>_<горение>] (без хвоста — v1: учебник, m1, tdac, EDC, холодный
    старт). -> {source, C1, mesh, chem, comb, init, ...}; source None — вариант не определён."""
    p = case / "_variant.json"
    if p.exists():
        v = json.loads(p.read_text(encoding="utf-8"))
        rq = v.get("requested") or {}
        out = {"source": "_variant.json", **{k: rq.get(k) for k in ("C1", "mesh", "chem", "comb", "init", "init_case")}}
        out.update({k: v.get(k) for k in ("mode", "times", "readback", "init_fields", "run", "openfoam")})
        out["mesh_cells"] = v.get("mesh")
        out["iterations"] = {k: rq.get(k) for k in ("cold_iters", "hot_iters", "write_interval", "keep_writes", "np")}
        return out
    m = CASE_NAME_RE.match(case.name)
    if not m:
        return {"source": None}
    d = m.groupdict()
    v1 = d["mesh"] is None
    return {"source": "имя кейса" + (" (v1: учебник — m1, tdac, EDC, холодный старт)" if v1 else ""),
            "C1": float(d["C1"]), "mesh": d["mesh"] or "m1", "chem": d["chem"] or "tdac", "comb": d["comb"] or "EDC",
            "init": "cold" if v1 or d.get("tag") == "cold" else None}


def effective_setup(case: Path) -> dict:
    """Действующие настройки по словарям и журналу решателя: C1 (turbulenceProperties и printCoeffs в
    log.reactingFoam), модель горения (combustionProperties и «Selecting combustion model» в журнале)."""
    c1 = effective_C1(case)
    out = {"C1": c1["C1"], "C1_source": c1["source"], "C1_log": None, "comb": None, "comb_log": None}
    cp = case / "constant" / "combustionProperties"
    if cp.exists():
        e = _Foam(cp.read_bytes()).entries()
        out["comb"] = e.get("combustionModel")
        out["EDC_version"] = (e.get("EDCCoeffs") or {}).get("version")
        cm = (e.get("PaSRCoeffs") or {}).get("Cmix")
        out["PaSR_Cmix"] = float(cm) if cm is not None else None
    lp = log_files(case).get("log.reactingFoam")
    if lp is not None:
        head = read_log(lp, limit=400_000)                    # коэффициенты печатаются при построении моделей
        m = re.search(r"kEpsilonCoeffs\s*\{[^}]*?\bC1\s+([-\d.eE+]+)\s*;", head)
        out["C1_log"] = float(m.group(1)) if m else None
        mc = re.search(r"Selecting combustion model\s+([A-Za-z]+)", head)
        out["comb_log"] = mc.group(1) if mc else None
    return out


def variant_check(variant: dict, eff: dict, chem: dict, n_cells: int) -> dict:
    """Заявленный вариант против действующих настроек: C1 (словарь и журнал), модель горения (словарь и журнал),
    число ячеек, допуск ISAT и виды initialSet. Несовпадение — флаг setup_as_declared False (если есть _variant.json)."""
    if not variant.get("source"):
        return {"source": None, "ok": None, "mismatches": [], "note": "вариант не определён (нет _variant.json и имя "
                                                                       "не по шаблону)"}
    mm = []
    c1 = variant.get("C1")
    for key, what in (("C1", "turbulenceProperties"), ("C1_log", "printCoeffs в log.reactingFoam")):
        if c1 is not None and eff.get(key) is not None and abs(float(c1) - eff[key]) > 1e-9:
            mm.append(f"C1: заявлено {float(c1):g}, {what} — {eff[key]:g}")
    comb = variant.get("comb")
    for key, what in (("comb", "combustionProperties"), ("comb_log", "журнал решателя")):
        if comb and eff.get(key) and eff[key] != comb:
            mm.append(f"модель горения: заявлено {comb}, {what} — {eff[key]}")
    exp_cells = (variant.get("mesh_cells") or {}).get("cells_expected") or MESH_CELLS.get(variant.get("mesh"))
    if exp_cells and n_cells != exp_cells:
        mm.append(f"сетка {variant.get('mesh')}: ожидалось {exp_cells} ячеек, в polyMesh {n_cells}")
    lvl = CHEM_LEVELS.get(variant.get("chem"))
    if lvl and chem.get("file"):
        tol = (chem.get("tabulation") or {}).get("tolerance")
        if tol is None or abs(tol - lvl["tolerance"]) > 1e-9 * lvl["tolerance"]:
            mm.append(f"химия {variant.get('chem')}: допуск ISAT {tol}, ожидалось {lvl['tolerance']:g}")
        miss = [sp for sp in lvl["initialSet_has"] if sp not in (chem.get("reduction") or {}).get("initialSet", [])]
        if miss:
            mm.append(f"химия {variant.get('chem')}: нет в initialSet DAC {', '.join(miss)}")
    return {"source": variant["source"], "ok": not mm, "mismatches": mm,
            "checked": ["C1 (словарь, журнал)", "модель горения (словарь, журнал)", "число ячеек",
                        "допуск ISAT", "initialSet"]}


def log_residuals(case: Path):
    """Начальные невязки последней итерации log.reactingFoam (первое «Solving for X» в блоке «Time = …»).
    Нет журнала -> None (флаг residuals_ok тогда не ставится)."""
    p = log_files(case).get("log.reactingFoam")
    if p is None:
        return None
    s = read_log(p)
    blocks = re.split(r"^Time = ", s, flags=re.M)[1:]
    for blk in reversed(blocks):
        res = {}
        for m in re.finditer(r"Solving for (\w+), Initial residual = ([-\d.eE+]+)", blk):
            res.setdefault(m.group(1), float(m.group(2)))
        if res:
            t = blk.split(None, 1)[0]
            mx = max(res.values())
            return {"time": t, "initial_residuals": {k: _r6(v) for k, v in res.items()}, "max_initial": _r6(mx),
                    "limit": HEALTH_LIMITS["max_initial_residual_last_iter"],
                    "ok": bool(mx <= HEALTH_LIMITS["max_initial_residual_last_iter"])}
    return {"time": None, "initial_residuals": {}, "max_initial": None, "ok": False,
            "limit": HEALTH_LIMITS["max_initial_residual_last_iter"]}


def _onoff(v) -> bool:
    return str(v).strip().lower() in ("on", "true", "yes", "1")


def tdac_dirs(case: Path) -> list:
    """Каталоги журналов TDAC: case/TDAC (один процесс) или processor*/TDAC (параллельный счёт: у каждого процесса
    своя таблица и свои журналы — TDACChemistryModel::logFile пишет в time().path()/TDAC)."""
    if (case / "TDAC").is_dir():
        return [case / "TDAC"]
    return sorted((p / "TDAC" for p in case.glob("processor*") if (p / "TDAC").is_dir()),
                  key=lambda p: int(re.sub(r"\D", "", p.parent.name) or 0))


def tdac_table(case: Path, name: str, how: str = "sum"):
    """Журнал TDAC [время, значение] по всем процессам: how='sum' — сумма (число ячеек, найденных в таблице, листья,
    секунды ЦП), 'mean' — среднее по процессам (среднее число активных видов); только времена, общие для всех.
    Нет файла — None."""
    arrs = []
    for d in tdac_dirs(case):
        p = d / name
        if not p.exists():
            continue
        a = np.array([[float(x) for x in ln.split()[:2]] for ln in p.read_text().splitlines() if ln.strip()])
        if a.size:
            arrs.append(a)
    if not arrs:
        return None
    if len(arrs) == 1:
        return arrs[0]
    common = sorted(set.intersection(*[set(a[:, 0].tolist()) for a in arrs]))
    if not common:
        return None
    cols = []
    for a in arrs:
        m = dict(zip(a[:, 0].tolist(), a[:, 1].tolist()))
        cols.append([m[t] for t in common])
    v = np.array(cols)
    return np.column_stack([common, v.sum(axis=0) if how == "sum" else v.mean(axis=0)])


def chemistry_setup(case: Path, n_cells: int, latest_time: float, window: int = 1000) -> dict:
    """Химия кейса: метод, табуляция ISAT и редукция DAC (constant/chemistryProperties), статистика TDAC/*.out за
    последние window итераций. Допуск ISAT: область точности задана отклонением компоненты, делённым на
    tolerance·scaleFactor (chemPointISAT, OpenFOAM), то есть доля вида — около tolerance·otherSpecies, T — около
    tolerance·Temperature. Это оценка допуска за шаг химии, не измеренная погрешность поля."""
    f = case / "constant" / "chemistryProperties"
    if not f.exists():
        return {"file": False}
    e = _Foam(f.read_bytes()).entries()
    ct = e.get("chemistryType") or {}
    tab = e.get("tabulation") or {}
    red = e.get("reduction") or {}
    sf = tab.get("scaleFactor") or {}
    out = {"file": True, "method": ct.get("method"), "solver": ct.get("solver"),
           "tabulation": {"active": _onoff(tab.get("active", "off")), "method": tab.get("method"),
                          "tolerance": float(tab["tolerance"]) if "tolerance" in tab else None,
                          "scaleFactor_otherSpecies": float(sf.get("otherSpecies", 1.0)),
                          "scaleFactor_Temperature": float(sf["Temperature"]) if "Temperature" in sf else None},
           "reduction": {"active": _onoff(red.get("active", "off")), "method": red.get("method"),
                         "tolerance": float(red["tolerance"]) if "tolerance" in red else None,
                         "initialSet": sorted((red.get("initialSet") or {}).keys())}}
    tb = out["tabulation"]
    tb["scaleFactor_species"] = {k: float(v) for k, v in sf.items()
                                 if k not in ("otherSpecies", "Temperature", "Pressure", "deltaT")}
    if tb["active"] and tb["tolerance"] is not None:
        tb["species_abs_tol_est"] = _r6(tb["tolerance"] * tb["scaleFactor_otherSpecies"])
        # свой масштаб вида (ISAT.C v2512: scaleFactor.<вид>, иначе otherSpecies) — допуск доли этого вида
        tb["species_abs_tol_est_by_species"] = {
            sp: _r6(tb["tolerance"] * tb["scaleFactor_species"].get(sp, tb["scaleFactor_otherSpecies"]))
            for sp in ("CO", "NO")}
        tb["T_tol_K_est"] = _r6(tb["tolerance"] * tb["scaleFactor_Temperature"]) if tb["scaleFactor_Temperature"] \
            else None
    out["tdac_dirs"] = [_rel(p) for p in tdac_dirs(case)]
    fo, sz = tdac_table(case, "found_isat.out", "sum"), tdac_table(case, "size_isat.out", "sum")
    na = tdac_table(case, "nActiveSpecies.out", "mean")
    if fo is not None:
        sel = fo[:, 0] > latest_time - window
        cs = int(sel.sum()) * n_cells
        found = float(fo[sel, 1].sum())
        out["tdac_last_window"] = {"iterations": [int(fo[sel, 0].min()), int(fo[sel, 0].max())],
                                   "cell_steps": cs, "retrieved_from_table": int(found),
                                   "retrieved_fraction": _r6(found / cs) if cs else None,
                                   "direct_integrations": int(cs - found)}
        if sz is not None:
            out["tdac_last_window"]["table_leaves_last"] = int(sz[-1, 1])
        if na is not None:
            s2 = na[:, 0] > latest_time - window
            if s2.any():
                v = na[s2, 1]
                out["tdac_last_window"]["active_species_min_median_max"] = [_r6(v.min()), _r6(np.median(v)),
                                                                           _r6(v.max())]
    return out


UNDECIDED = "в пределах допуска таблицы — не различим"


def isat_sensitivity(ev: dict, chem: dict) -> dict:
    """Пункты критериев против допуска таблицы химии (оценка): можно ли отнести провал к RANS/EDC или он в пределах
    допуска ISAT. CO, NO: отношение с поправкой ±допуск доли вида; T: отклонение ±допуск T (СКО сдвигается не больше
    чем на наибольший сдвиг точки); F: доля смешения — по элементам, которые табуляция сохраняет; положение — нет."""
    tb = (chem or {}).get("tabulation") or {}
    if not tb.get("active") or tb.get("species_abs_tol_est") is None:
        return {"applies": False, "note": "табуляция химии выключена или допуск не задан"}
    ty, tT = tb["species_abs_tol_est"], tb.get("T_tol_K_est")
    ty_sp = tb.get("species_abs_tol_est_by_species") or {}
    rows = {}
    for r in ev["criteria"]:
        for it in r["items"]:
            key = f"{r['id']}: {it['what']}"
            if it.get("pass") is None:
                continue
            if r["id"] in ("CO_max", "NO"):
                ty = ty_sp.get("CO" if r["id"] == "CO_max" else "NO", tb["species_abs_tol_est"])
                m, e, f = it["model"], it["exp"], it["threshold"]
                lo, hi = max(m - ty, 0.0) / e, (m + ty) / e
                fail_sure = hi < 1.0 / f or lo > f
                pass_sure = lo >= 1.0 / f and hi <= f
                rows[key] = {"ratio_range_with_isat_tol": [_r6(lo), _r6(hi)], "tol_over_exp_max": _r6(ty / e),
                             "decided": "не проходит при любом сдвиге" if fail_sure else
                             ("проходит при любом сдвиге" if pass_sure else UNDECIDED)}
            elif r["id"] == "radial_TF" and it["var"] == "T" and tT:
                d, thr = it["deviation"], it["threshold"]
                rows[key] = {"rms_range_with_isat_tol": [_r6(max(d - tT, 0.0)), _r6(d + tT)],
                             "decided": "не проходит при любом сдвиге" if d - tT > thr else
                             ("проходит при любом сдвиге" if d + tT <= thr else UNDECIDED)}
            elif r["id"] == "radial_TF" and it["var"] == "F":
                rows[key] = {"decided": "не зависит от таблицы напрямую: F по элементам (табуляция их сохраняет), "
                                        "влияние — только через плотность"}
            elif r["id"] == "axis_T" and it["what"].startswith("максимум T") and tT:
                d, thr = abs(it["deviation"]), it["threshold"]
                rows[key] = {"abs_dT_range_with_isat_tol": [_r6(max(d - tT, 0.0)), _r6(d + tT)],
                             "decided": "не проходит при любом сдвиге" if d - tT > thr else
                             ("проходит при любом сдвиге" if d + tT <= thr else UNDECIDED)}
    return {"applies": True, "species_abs_tol_est": tb["species_abs_tol_est"], "species_abs_tol_est_by_species": ty_sp,
            "T_tol_K_est": tT, "items": rows,
            "note": "оценка по определению области точности ISAT за шаг химии; погрешность поля не измерена — "
                    "для измерения нужен прогон без табуляции (tabulation off)"}


def mixing_diagnostics(sample, exp: dict, D: float, z_lim: tuple, bil) -> dict:
    """Поле смешения на оси: стехиометрическая длина пламени L_st (F на оси = F_st) расчёта и эксперимента.
    F_st — из потоков кейса (β = 0 по Бильгеру). Диагностика, в вердикт не входит."""
    f_st = -bil.b_ox / (bil.b_fu - bil.b_ox)
    z = np.linspace(max(z_lim[0], 0.0), z_lim[1], 5001)
    Fm = sample("F", np.zeros_like(z), z)

    def _cross(x, y):
        k = np.nonzero((y[:-1] >= f_st) & (y[1:] < f_st))[0]
        if not k.size:
            return None
        i = int(k[0])
        return float(x[i] + (y[i] - f_st) / (y[i] - y[i + 1]) * (x[i + 1] - x[i]))

    zc = _cross(z, Fm)
    ax = exp["axis"]
    xe, Fe = ax["x/d"], ax[EXP_COL["F"]]
    xc = _cross(xe, Fe)
    Fp = sample("F", np.zeros_like(xe), xe * D)
    ok = np.isfinite(Fp)
    out = {"F_st": _r6(f_st), "L_st_over_D_model": _r6(zc / D) if zc is not None else None,
           "L_st_over_D_exp": _r6(xc), "L_st_rel_diff": _r6((zc / D - xc) / xc) if zc is not None and xc else None,
           "axis_F_points": {"x_d": [_r6(v) for v in xe[ok]], "model": [_r6(v) for v in Fp[ok]],
                             "exp": [_r6(v) for v in Fe[ok]]},
           "axis_F_rms": _r6(np.sqrt(np.mean((Fp[ok] - Fe[ok]) ** 2))) if ok.any() else None,
           "axis_F_mean_bias": _r6(np.mean(Fp[ok] - Fe[ok])) if ok.any() else None,
           "doc_reference": "SandiaPilotDoc21.pdf (tnf_data, sha256 в SOURCE.md): Fstoic = 0,351; Lstoic/d = 47,0 для "
                            "пламени D; совет TNF — подогнать смешение по осевой скорости и L_st, «±5 % (if "
                            "practical)», иначе сравнение скаляров неоднозначно. Справочно: в критериях проекта "
                            "этого нет"}
    if out["L_st_rel_diff"] is not None:
        out["within_doc_5pct"] = bool(abs(out["L_st_rel_diff"]) <= 0.05)
    return out


def velocity_diagnostics(Uz_sample, ldv: dict, D: float, z_lim: tuple) -> dict:
    """Осевая скорость на оси: расчёт (Uz, среднее RANS по Фавру) против LDV (среднее по Рейнольдсу). Диагностика."""
    if not ldv.get("ok"):
        return {"status": "нет данных LDV", "reason": ldv.get("reason")}
    xe, Ue = ldv["x_d"], ldv["U"]
    Um = Uz_sample(np.zeros_like(xe), xe * D)
    ok = np.isfinite(Um)
    out = {"source": {k: ldv[k] for k in ("file", "url", "sha256", "member")}, "points": int(ok.sum()),
           "rms_m_s": _r6(np.sqrt(np.mean((Um[ok] - Ue[ok]) ** 2))) if ok.any() else None,
           "mean_bias_m_s": _r6(np.mean(Um[ok] - Ue[ok])) if ok.any() else None, "at_x_d": {},
           "averaging_note": "LDV — среднее по Рейнольдсу, RANS — по Фавру; у оси разница мала (плотность ровнее)"}
    for xd in (5.0, 15.0, 30.0, 45.0, 60.0):
        if z_lim[0] <= xd * D <= z_lim[1] and xe.min() <= xd <= xe.max():
            ue = float(np.interp(xd, xe, Ue))
            um = float(Uz_sample(np.array([0.0]), np.array([xd * D]))[0])
            out["at_x_d"][f"{xd:g}"] = {"model": _r6(um), "exp": _r6(ue), "ratio": _r6(um / ue) if ue else None}
    return out


def health(case: Path, mesh: dict, geo: dict, last: Path, streams: dict, spdb: dict, fields_last: dict,
           sampler_factory, D: float, t_start: float | None = None) -> dict:
    h = {}
    nc = mesh["nCells"]
    psz = {k: v["nFaces"] for k, v in mesh["patches"].items()}
    # баланс массы по phi
    phi = read_field(last / "phi", len(mesh["neighbour"]), psz)
    per = {}
    for name, pd in mesh["patches"].items():
        v = phi["patches"].get(name, {}).get("value")
        if v is not None and pd["nFaces"]:
            per[name] = float(np.sum(v))
    inflow_faces = 0.0
    for name, pd in mesh["patches"].items():
        v = phi["patches"].get(name, {}).get("value")
        if v is not None and pd["nFaces"]:
            inflow_faces += float(-np.sum(v[v < 0]))
    net = sum(per.values())
    h["mass_balance_phi_kg_s_wedge"] = {k: _r6(v) for k, v in per.items()}
    h["mass_balance"] = {"net_kg_s": _r6(net), "inflow_kg_s": _r6(inflow_faces),
                         "net_over_inflow": _r6(net / inflow_faces) if inflow_faces else None}
    # независимая оценка подачи: ρ U A по постановке
    pfield = read_field(last / "p", nc, psz)["internal"]
    est = {}
    for key, patch in (("fuel", "inletCH4"), ("pilot", "inletPilot"), ("air", "inletAir")):
        pd = mesh["patches"][patch]
        sl = slice(pd["startFace"], pd["startFace"] + pd["nFaces"])
        A = float(np.sum(np.abs(geo["face_areas"][sl, 2])))
        Y = streams[key]
        W = 1.0 / sum(y / spdb[s]["W"] for s, y in Y.items())
        T = streams[key + "_T_K"]
        p = float(np.mean(pfield[mesh["owner"][sl]]))
        U = _patch_uniforms(case / "0.orig" / "U").get(patch)
        Uz = U[2] if isinstance(U, list) else float("nan")
        mdot = p * W / (R_UNIV * T) * Uz * A
        est[patch] = {"rho_U_A_kg_s": _r6(mdot), "phi_kg_s": _r6(-per.get(patch, float("nan"))),
                      "rel_diff": _r6((-per.get(patch, float("nan")) - mdot) / mdot)}
    h["inlet_mass_flow_check"] = est
    # непрерывность (решатель)
    cce = []
    for td in time_dirs(case):
        f = td / "uniform" / "cumulativeContErr"
        if f.exists():
            m = re.search(r"\bvalue\s+([-\d.eE+]+)\s*;", f.read_text())
            if m:
                cce.append((float(td.name), float(m.group(1))))
    h["cumulativeContErr"] = {"first": [cce[0][0], _r6(cce[0][1])] if cce else None,
                              "last": [cce[-1][0], _r6(cce[-1][1])] if cce else None,
                              "max_abs": _r6(max(abs(c[1]) for c in cce)) if cce else None}
    # граничные T как в постановке
    Tf = read_field(last / "T", nc, psz)
    setup = _patch_uniforms(case / "0.orig" / "T")
    bc = {}
    for patch in ("inletCH4", "inletPilot", "inletAir"):
        v = Tf["patches"].get(patch, {}).get("value")
        bc[patch] = {"setup_K": setup.get(patch), "latest_K": _r6(np.mean(v)) if v is not None else None,
                     "equal": bool(v is not None and np.allclose(v, setup.get(patch)))}
    h["boundary_T"] = bc
    T = fields_last["T"]
    h["T_range_K"] = [_r6(T.min()), _r6(T.max())]
    ysum = np.zeros(nc)
    for sp in spdb:
        if sp in fields_last:
            ysum += fields_last[sp]
    h["species_sum"] = {"min": _r6(ysum.min()), "max": _r6(ysum.max())}
    h["species_written"] = sum(1 for sp in spdb if sp in fields_last)
    h["species_in_mechanism"] = len(spdb)
    h["species_not_written"] = [sp for sp in spdb if sp not in fields_last]
    # сходимость: изменение полей и баланс массы по последним записям, величины на оси
    tds = time_dirs(case)
    hist = []
    prev = prev_t = None
    V = geo["cell_volumes"]
    for td in tds[-8:]:
        Tt = read_field(td / "T", nc)["internal"]
        rec = {"time": float(td.name)}
        if t_start is not None and float(td.name) <= t_start:
            rec["initial_fields"] = True                 # начальная запись кейса (копия полей fdab / ступени tdac)
        ph = read_field(td / "phi", len(mesh["neighbour"]), psz) if (td / "phi").exists() else {"patches": {}}
        pv = [pd_["value"] for pd_ in ph["patches"].values() if "value" in pd_]   # нет phi (0 холодного старта) — None
        inn = float(sum(-np.sum(v[v < 0]) for v in pv))
        rec["net_mass_over_inflow"] = _r6(float(sum(np.sum(v) for v in pv)) / inn) if inn else None
        if prev is not None:
            d = np.abs(Tt - prev)
            i = int(np.argmax(d))
            n_it = float(td.name) - prev_t
            rate = DT_RATE_ITERS / n_it if n_it > 0 else None
            rec["max_abs_dT_K_vs_prev"] = _r6(d[i])
            rec["iterations_since_prev"] = _r6(n_it)
            rec["max_abs_dT_K_per_500_iterations"] = _r6(d[i] * rate) if rate else None
            rec["max_abs_dT_at_r_z_m"] = [_r6(abs(geo["cell_centres"][i, 0])), _r6(geo["cell_centres"][i, 2])]
            rec["vol_mean_abs_dT_K"] = _r6(np.sum(d * V) / V.sum())
            rec["cells_abs_dT_gt_limit"] = (int((d * rate > HEALTH_LIMITS["max_abs_dT_K_per_500_iterations"]).sum())
                                            if rate else None)
        prev, prev_t = Tt, float(td.name)
        vals = {"T": Tt}
        for sp in ("CO", "NO"):
            if (td / sp).exists():
                vals[sp] = read_field(td / sp, nc)["internal"]
        s_ = sampler_factory(vals)
        z = np.linspace(0.0, 0.5, 1001)
        Tax = s_.linear("T", np.zeros_like(z), z)
        i = int(np.nanargmax(Tax))
        rec["axis_Tmax_K"] = _r6(Tax[i])
        rec["axis_Tmax_x_d"] = _r6(z[i] / D)
        if "CO" in vals:
            rec["axis_COmax"] = _r6(np.nanmax(s_.linear("CO", np.zeros_like(z), z)))
        if "NO" in vals:
            rec["axis_NOmax"] = _r6(np.nanmax(s_.linear("NO", np.zeros_like(z), z)))
        hist.append(rec)
    h["history_last_writes"] = hist
    # TDAC: число итераций химии
    cs = tdac_table(case, "cpu_solve.out", "sum")            # у параллельного счёта — времена, общие всем процессам
    if cs is not None:
        h["chemistry_iterations"] = {"first": int(cs[0, 0]), "last": int(cs[-1, 0]), "count": len(cs),
                                     "processes": len(tdac_dirs(case)),
                                     "cpu_solve_s_sum_over_processes": _r6(float(cs[:, 1].sum()))}
    fi = tdac_table(case, "found_isat.out", "sum")
    if fi is not None:
        h["isat_retrieved_cells_last"] = int(fi[-1, 1])
    return h


# ======================================================================================= кейс целиком
def _rel(p: Path) -> str:
    try:
        return str(Path(p).resolve().relative_to(REPO))
    except ValueError:
        return str(p)


def analyse_case(case: Path, crit: dict, tnf: dict | None, ldv: dict | None = None) -> dict:
    out = {"case": case.name}
    variant = case_variant(case)
    out["variant"] = variant
    c1 = effective_C1(case)
    out["C1"], out["C1_source"] = c1["C1"], c1["source"]
    m = CASE_NAME_RE.match(case.name)
    out["C1_by_name"] = float(m.group("C1")) if m else None
    if out["C1_by_name"] is not None and out["C1"] is not None and abs(out["C1_by_name"] - out["C1"]) > 1e-9:
        out["C1_mismatch"] = (f"имя кейса говорит C1 = {out['C1_by_name']:g}, а в turbulenceProperties "
                              f"действует {out['C1']:g}")
    st = case / "_status.json"
    if st.exists():
        out["run_status"] = json.loads(st.read_text(encoding="utf-8"))
    last = latest_time_dir(case)
    t_chem0 = ((variant.get("times") or {}).get("chemistry_from")) if variant.get("source") == "_variant.json" else None
    poly = case / "constant" / "polyMesh"
    out["artifacts"] = {"time_dirs": [p.name for p in time_dirs(case)][-3:] if last else [],
                        "polyMesh": poly.is_dir(), "postProcessing": (case / "postProcessing").is_dir(),
                        "postProcessing_times": postprocessing_times(case),
                        "logs": sorted(log_files(case)), "_tails.txt": (case / "_tails.txt").exists(),
                        "_variant.json": (case / "_variant.json").exists()}
    only_init = last is not None and t_chem0 is not None and float(last.name) <= float(t_chem0)
    if last is None or not poly.is_dir() or only_init:
        out["status"] = "нет результатов"
        out["reason"] = (f"есть только начальные поля (последняя запись {last.name} не позже начала счёта с химией "
                         f"{t_chem0:g})" if only_init else
                         "в собранных файлах только постановка (нет времён > 0, polyMesh, журналов и _tails.txt)")
        rs = out.get("run_status")
        if rs and rs.get("exit_code"):
            out["reason"] += f"; calib_sandiaD.sh: фаза {rs.get('phase')}, код {rs.get('exit_code')}"
        out["verdict"] = VERDICT_NODATA_MODEL
        if out.get("C1_mismatch") and "нет" in c1["source"] and not out["artifacts"]["logs"]:
            out["probable_cause"] = (
                f"вывод по признакам (журнал машины _job.log не собран): turbulenceProperties не тронут, хотя "
                f"сценарий должен был записать C1 = {out['C1_by_name']:g}; foamDictionary -entry "
                f"RAS.{c1['model']}Coeffs.C1 -set завершается FatalIOError, если подсловаря {c1['model']}Coeffs "
                f"нет (lookupScopedDict), и set -e в cfd/calib_sandiaD.sh прерывает сценарий до Allrun")
        return out
    out["status"] = "есть результаты"
    out["latest_time"] = float(last.name)
    geo_d = blockmesh_D(case)
    D = geo_d["D_m"]
    sd = sampledict_sets(case)
    mesh = read_mesh(poly)
    geo = mesh_geometry(mesh)
    out["mesh"] = {"cells": mesh["nCells"], "faces": len(mesh["offsets"]) - 1,
                   "min_cell_volume_m3": _r6(geo["cell_volumes"].min()),
                   "total_volume_m3": _r6(geo["cell_volumes"].sum())}
    # D вторым способом — по точкам грани inletCH4 в polyMesh
    pd = mesh["patches"]["inletCH4"]
    ids = mesh["labels"][mesh["offsets"][pd["startFace"]]:mesh["offsets"][pd["startFace"] + pd["nFaces"]]]
    D_poly = 2.0 * float(np.max(np.abs(mesh["points"][ids, 0])))
    st_check = {}
    for name, rec in sd["sets"].items():
        if rec["start"] and rec["end"] and rec["start"][2] == rec["end"][2]:
            st_check[name] = _r6(rec["start"][2] / D)
    out["geometry"] = {"D_m": _r6(D), "D_source": "system/blockMeshDict: 2 · радиус грани inletCH4 · scale",
                       "D_polyMesh_m": _r6(D_poly), "domain_z_m": [geo_d["z_min_m"], geo_d["z_max_m"]],
                       "domain_x_d_max": _r6(geo_d["z_max_m"] / D), "sampleDict_radial_sets_z_over_D": st_check,
                       "sampleDict_setFormat": sd["setFormat"], "sampleDict_interpolation": sd["interpolationScheme"],
                       "sampleDict_fields": sd["fields"]}
    for zD in crit["stations"]:
        if not any(abs(v - zD) < 1e-6 for v in st_check.values()):
            out.setdefault("warnings", []).append(f"станции z/D {zD:g} нет в sampleDict кейса")
    th = read_thermo_species(case)
    spdb = th["species"]
    out["atomic_weights_check"] = check_atomic_weights(spdb)
    streams = read_streams(case, list(spdb))
    nc = mesh["nCells"]
    fields = {}
    for sp in list(spdb) + ["T"]:
        f = last / sp
        if f.exists():
            fields[sp] = read_field(f, nc)["internal"]
    Yd = {sp: fields[sp] for sp in spdb if sp in fields}
    bil = Bilger(streams["fuel"], streams["air"], spdb, with_O=True)
    bil_ch = Bilger(streams["fuel"], streams["air"], spdb, with_O=False)
    F = bil(Yd)
    F_ch = bil_ch(Yd)
    fields["F"] = F
    fields["F_CH"] = F_ch
    cc = geo["cell_centres"]
    rz = np.column_stack([np.abs(cc[:, 0]), cc[:, 2]])
    boxes = cell_boxes_rz(mesh)
    zlim = (geo_d["z_min_m"], geo_d["z_max_m"])
    pipe = (rz[:, 1] < -0.05) & (rz[:, 0] < D / 2)
    far = (rz[:, 1] > 0) & (rz[:, 0] > 0.1)
    ZF = element_fractions(streams["fuel"], spdb)
    out["mixture_fraction"] = {
        "definition": "Бильгер: β = 2·Z_C/W_C + Z_H/(2·W_H) − Z_O/W_O; F = (β − β_воздух)/(β_топливо − β_воздух); "
                      "Z — массовые доли элементов по всем видам поля; потоки — граничные условия 0.orig",
        "fuel_stream": streams["fuel"], "air_stream": streams["air"], "pilot_stream": streams["pilot"],
        "fuel_Z_C_Z_H": [_r6(ZF["C"]), _r6(ZF["H"])],
        "F_pure_fuel": _r6(bil(streams["fuel"])), "F_pure_air": _r6(bil(streams["air"])),
        "F_pilot": _r6(bil(streams["pilot"])), "F_CH_pilot": _r6(bil_ch(streams["pilot"])),
        "F_cells_fuel_pipe_z_lt_-0.05m": [_r6(F[pipe].min()), _r6(F[pipe].max())] if pipe.any() else None,
        "F_cells_coflow_r_gt_0.1m": [_r6(F[far].min()), _r6(F[far].max())] if far.any() else None,
        "max_abs_F_minus_F_CH_cells_z_gt_0": _r6(np.max(np.abs(F - F_ch)[rz[:, 1] > 0])),
    }
    vals = {k: fields[k] for k in ("T", "F", "CO", "NO") if k in fields}
    for sp in ("CO", "NO"):            # вид не записан (так пишет reactingFoam виды, взятые из Ydefault) — значение Ydefault
        if sp not in vals:
            yd = ydefault_uniform(case)
            vals[sp] = np.full(nc, yd if yd is not None else 0.0)
            out.setdefault("warnings", []).append(
                f"{sp} нет в записи {last.name} — взято по 0/Ydefault (uniform {yd if yd is not None else 'не прочитан, 0'})")
    fs = FieldSampler(rz, boxes, vals, zlim)
    ts = TensorSampler(rz, vals, zlim)
    out["geometry"]["wedge"] = wedge_angle(mesh["points"])
    out["mesh"]["resolution"] = mesh_resolution(rz, boxes, D, crit["stations"], zlim)
    pp = find_postprocessing(case, float(last.name))     # выборка того же времени, что и поля
    if pp is None and out["artifacts"]["postProcessing_times"]:
        out.setdefault("warnings", []).append(
            f"postProcessing есть для времён {out['artifacts']['postProcessing_times']}, но не для последней записи "
            f"{last.name} — профили по полям")
    if pp is not None:
        sets = {}
        for f in pp[1]:
            sname, cols = read_raw_set(f, list(sd["sets"]))
            if cols:
                sets.setdefault(sname, {}).update(cols)
        set_z = {n: (r["start"][2], r["end"][2]) for n, r in sd["sets"].items() if r["start"]}
        axis_set = next((n for n, r in sd["sets"].items() if r["start"] and r["start"][2] != r["end"][2]), None)
        sub_dev = []
        for sname, s in sets.items():
            Ys = {sp: s[sp] for sp in spdb if sp in s}
            s["F_subset"] = bil(Ys)                       # F только по видам выборки — для сверки, не для критериев
            z0 = set_z.get(sname, (None, None))[0]
            if z0 is not None and sname != axis_set:
                sub_dev.append(np.nanmax(np.abs(s["F_subset"] - fs.linear("F", s["distance"],
                                                                           np.full_like(s["distance"], z0)))))
        # Вид, которого нет в выборке, — по полям (там подстановка Ydefault выше), а не KeyError в ProfileSampler:
        # sets пишет только зарегистрированные поля, а вид из Ydefault решатель в записи не пишет (контроль с холодного
        # старта, проба 4343: log.sample «Cannot find registered field matching 2(NO NO2)», файлы *_O_O2_OH_T.xy без NO).
        not_sampled = [v for v in ("T", "CO", "NO") if not sets or any(v not in s for s in sets.values())]
        sampled = [v for v in ("T", "CO", "NO") if v not in not_sampled]
        if not_sampled:
            out.setdefault("warnings", []).append(
                f"{', '.join(not_sampled)} нет в выборке postProcessing {pp[0].name} (хотя бы в одном наборе) — "
                f"профили {', '.join(not_sampled)} по полям времени {last.name}")
        prim = HybridSampler(ProfileSampler(sets, set_z, axis_set, zlim), fs, from_fields=("F", *not_sampled))
        out["profiles_source"] = (f"postProcessing ({_rel(pp[0])}) для {', '.join(sampled) or 'ни одного из T, CO, NO'}"
                                  f"; {', '.join(('F', *not_sampled))} — по полям времени {last.name} "
                                  f"(все виды механизма): по видам выборки sampleDict ({', '.join(sd['fields'])}) "
                                  "F смещена" + (f"; {', '.join(not_sampled)} в выборке нет" if not_sampled else ""))
        out["F_subset_vs_fields_max_abs"] = _r6(max(sub_dev)) if sub_dev else None
    else:
        prim = None
        out["profiles_source"] = (f"поля времени {last.name} (postProcessing в собранных файлах нет): линейная "
                                  "интерполяция по центрам ячеек (r, z) с зеркалом через ось; проверка — схемы «cell» "
                                  "и билинейная по тензорной сетке центров")
    lin = prim.linear if prim else fs.linear
    out["model_aggregates"] = model_aggregates(lin, D, zlim, crit["stations"])
    chem = chemistry_setup(case, nc, float(last.name))
    tb_ = chem.get("tabulation") or {}
    if tb_.get("species_abs_tol_est") is not None:
        tsp = tb_.get("species_abs_tol_est_by_species") or {}
        tb_["tol_over_field_max"] = {sp: _r6(tsp.get(sp, tb_["species_abs_tol_est"]) / float(fields[sp].max()))
                                     for sp in ("NO", "CO") if sp in fields and float(fields[sp].max()) > 0}
    if tnf and tnf.get("ok"):
        exp = tnf["tables"]
        ev = evaluate(crit, exp, lin, D)
        out.update(ev)
        out["verdict_criteria"] = ev["verdict"]
        ev_cell = evaluate(crit, exp, fs.cell, D)
        out["check_cell_scheme"] = {"verdict": ev_cell["verdict"], "failed": ev_cell["failed"],
                                    "numbers": _brief(ev_cell)}
        variants = {"cell": ev_cell}
        if ts.ok:
            ev_bl = evaluate(crit, exp, ts.linear, D)
            out["check_bilinear_scheme"] = {"verdict": ev_bl["verdict"], "failed": ev_bl["failed"],
                                            "numbers": _brief(ev_bl)}
            variants["bilinear"] = ev_bl
        if prim is not None:
            ev_f = evaluate(crit, exp, fs.linear, D)
            out["check_fields_linear"] = {"verdict": ev_f["verdict"], "failed": ev_f["failed"], "numbers": _brief(ev_f)}
            variants["fields_linear"] = ev_f
        ev_half = eval_radial(crit["radial_TF"], exp, lin, D, fold=False, dedup=True)
        axc = axis_T_continuous(lin, D, (0.0, zlim[1]), exp, crit["axis_T"])
        out["sensitivity"] = {
            "axis_T_continuous": axc,
            "radial_r_ge_0_dedup": {"pass": ev_half["pass"],
                                    "items": [{k: i[k] for k in ("what", "deviation", "threshold", "pass")}
                                              for i in ev_half["items"]]},
            "CO_reading_axis_only": co_axis_only(ev),
        }
        variants["r_ge_0_dedup"] = {"criteria": [ev_half]}
        ax_items = {i["what"]: i for i in next(r for r in ev["criteria"] if r["id"] == "axis_T")["items"]}
        w_pos, w_T = (next(k for k in ax_items if "положение" in k), next(k for k in ax_items if "максимум" in k))
        variants["axis_continuous"] = {"criteria": [{"id": "axis_T", "items": [
            {"what": w_pos, "deviation": axc["deviation_pos"], "pass": axc["pass_pos"]},
            {"what": w_T, "deviation": axc["dT_K"], "pass": axc["pass_T"]}]}]}
        vs, evs_prev = verdict_stability(case, ev, crit, exp, spdb, bil, rz, boxes, zlim, D, t_min=t_chem0)
        out["verdict_stability"] = vs
        for t_, ev_t in evs_prev:
            variants[f"write_{t_:g}"] = ev_t
        out["robustness"] = item_ranges(ev, variants)
        out["mixing_diagnostics"] = mixing_diagnostics(lin, exp, D, zlim, bil)
        out["chemistry_sensitivity"] = isat_sensitivity(ev, chem)
    else:
        out["verdict"] = VERDICT_UNDEF
        out["verdict_reason"] = "нет данных TNF"
    if (last / "U").exists():
        Uz = read_field(last / "U", nc)["internal"][:, 2]
        fsu = FieldSampler(rz, boxes, {"Uz": Uz}, zlim)
        out["velocity_diagnostics"] = velocity_diagnostics(lambda r, z: fsu.linear("Uz", r, z), ldv or {}, D, zlim)
    out["health"] = health(case, mesh, geo, last, streams, spdb, fields,
                           lambda v: FieldSampler(rz, boxes, v, zlim), D, t_start=t_chem0)
    out["health"]["chemistry"] = chem
    w = out["geometry"]["wedge"]
    out["health"]["mass_balance"]["flows_note"] = w["note"]
    if w.get("full_burner_per_wedge"):
        out["health"]["inlet_mass_flow_full_burner_kg_s"] = {
            k: _r6(-v * w["full_burner_per_wedge"]) for k, v in out["health"]["mass_balance_phi_kg_s_wedge"].items()
            if k.startswith("inlet") and v is not None}
    out["health"]["tails"] = tails_status(case)
    out["health"]["log_warnings"] = log_warnings(case)
    out["health"]["log_clock"] = log_clock(case)
    out["health"]["residuals_last_iteration"] = log_residuals(case)
    out["effective_setup"] = effective_setup(case)
    out["variant_check"] = variant_check(variant, out["effective_setup"], chem, nc)
    if out.get("criteria"):
        out["deviation_of_threshold"] = {k: _r6(v) for k, v in _deviation_vector(out).items()}
    out["solver_health"] = solver_health(out)
    if out.get("verdict_criteria"):
        out["verdict"], out["verdict_reason"] = gate_verdict(out["verdict_criteria"], out["solver_health"]["flags"])
    return out


def _deviation_vector(ev: dict) -> dict:
    """Отклонение каждого пункта в долях порога (для отношений — |ln r| / ln множителя)."""
    out = {}
    for r in ev["criteria"]:
        for it in r["items"]:
            d, t = it.get("deviation"), it.get("threshold")
            if d is None or not t or (r["id"] in ("CO_max", "NO") and d <= 0):
                continue                     # отношение 0 (в расчёте вида нет) — как в evaluate: в вектор не входит
            out[f"{r['id']}: {it['what']}"] = (abs(math.log(d)) / math.log(t) if r["id"] in ("CO_max", "NO")
                                               else abs(d) / t)
    return out


def verdict_stability(case, ev_last, crit, exp, spdb, bil, rz, boxes, zlim, D, t_min=None) -> tuple:
    """Те же критерии по двум предыдущим записям (всего три): меняется ли вердикт и насколько дрейфуют отклонения.
    t_min — начало счёта с химией кейса (_variant.json, times.chemistry_from): записи не позже него — начальные поля
    (копия fdab или последней записи ступени tdac), в устойчивость не входят.
    -> (сводка, [(время, оценка)]); меньше двух предыдущих записей — verdict_same False (не проверено ≠ устойчиво)."""
    tds = [td for td in time_dirs(case) if t_min is None or float(td.name) > float(t_min)]
    if not tds:
        tds = time_dirs(case)[-1:]
    nc = len(rz)
    base = _deviation_vector(ev_last)
    rows, evs = [], []
    per_item = {f"{r['id']}: {it['what']}": [] for r in ev_last["criteria"] for it in r["items"]}
    for td in tds[-3:-1]:
        Y = {sp: read_field(td / sp, nc)["internal"] for sp in spdb if (td / sp).exists()}
        vals = {"T": read_field(td / "T", nc)["internal"], "F": bil(Y)}
        for sp in ("CO", "NO"):
            vals[sp] = Y.get(sp, np.zeros(nc))
        ev = evaluate(crit, exp, FieldSampler(rz, boxes, vals, zlim).linear, D)
        evs.append((float(td.name), ev))
        for r in ev["criteria"]:
            for it in r["items"]:
                per_item[f"{r['id']}: {it['what']}"].append([it.get("deviation"), it.get("pass")])
        dv = _deviation_vector(ev)
        drift = {k: abs(dv[k] - base[k]) for k in base if k in dv}
        kmax = max(drift, key=drift.get) if drift else None
        rows.append({"time": float(td.name), "verdict": ev["verdict"], "failed": ev["failed"],
                     "max_drift_of_threshold": _r6(drift[kmax]) if kmax else None, "max_drift_item": kmax})
    for r in ev_last["criteria"]:
        for it in r["items"]:
            per_item[f"{r['id']}: {it['what']}"].append([it.get("deviation"), it.get("pass")])
    return {"latest_time": float(tds[-1].name), "previous": rows, "excluded_initial_up_to": t_min,
            "items_deviation_pass_by_time": {"times": [float(t.name) for t in tds[-3:]], **per_item},
            "verdict_same": len(rows) == 2 and all(r["verdict"] == ev_last["verdict"]
                                                   and r["failed"] == ev_last["failed"] for r in rows)}, evs


def solver_health(c: dict) -> dict:
    """Флаги здоровья по HEALTH_LIMITS (пороги скрипта, не критерии проекта) и короткая сводка."""
    h = c["health"]
    last = h["history_last_writes"][-1]
    ends = {k: v for k, v in (h["tails"].get("ends_with_End") or {}).items() if k not in NON_SOLVER_LOGS}
    flags = {
        "normal_end_all_logs": bool(ends) and all(ends.values()),
        "chemistry_iterations_complete": (h.get("chemistry_iterations", {}).get("last") == int(c["latest_time"])),
        "mass_balanced": last.get("net_mass_over_inflow") is not None
        and abs(last["net_mass_over_inflow"]) <= HEALTH_LIMITS["net_mass_over_inflow"],
        "fields_steady": last.get("max_abs_dT_K_per_500_iterations") is not None
        and last["max_abs_dT_K_per_500_iterations"] <= HEALTH_LIMITS["max_abs_dT_K_per_500_iterations"],
        "boundary_T_as_setup": all(v["equal"] for v in h["boundary_T"].values()),
        "species_sum_1": abs(h["species_sum"]["min"] - 1) < 1e-6 and abs(h["species_sum"]["max"] - 1) < 1e-6,
        "inlet_flow_matches_setup": all(abs(v["rel_diff"]) < 1e-3 for v in h["inlet_mass_flow_check"].values()),
        "no_fatal_in_logs": all(v["fatal"] == 0 for v in h["log_warnings"].values()),
    }
    vs = c.get("verdict_stability")
    if vs:
        flags["verdict_stable_last_writes"] = bool(vs["verdict_same"]) and all(
            r["max_drift_of_threshold"] is not None
            and r["max_drift_of_threshold"] <= HEALTH_LIMITS["criteria_drift_of_threshold"] for r in vs["previous"])
        flags["verdict_same_last_writes"] = bool(vs["verdict_same"])
    res = h.get("residuals_last_iteration")
    if res is not None:
        flags["residuals_ok"] = bool(res.get("ok"))
    vc = c.get("variant_check") or {}
    if vc.get("source") == "_variant.json":
        flags["setup_as_declared"] = bool(vc.get("ok"))
    v = c.get("variant") or {}
    if v.get("source") == "_variant.json":
        run_, end = v.get("run") or {}, (v.get("times") or {}).get("end")
        flags["run_complete"] = bool(run_) and run_.get("stopped_early") is False and end is not None \
            and run_.get("last_time") is not None and float(run_["last_time"]) == float(end) \
            and c.get("latest_time") is not None and float(c["latest_time"]) == float(end)
    bad = [k for k, v in flags.items() if not v]
    return {"flags": flags, "not_ok": bad, "limits": HEALTH_LIMITS, "pass_requires": list(PASS_REQUIRES)
            + [k for k in OPTIONAL_PASS_FLAGS if k in flags], "fail_requires": list(FAIL_REQUIRES),
            "residuals_from_log": ("по log.reactingFoam" if res is not None else
                                   "нет: log.reactingFoam не попал в собранные файлы (только хвост «End»)"),
            "logs_not_in_normal_end": [k for k in (h["tails"].get("ends_with_End") or {}) if k in NON_SOLVER_LOGS]}


def _brief(ev):
    out = {}
    for r in ev["criteria"]:
        for it in r["items"]:
            out[f"{r['id']}: {it['what']}"] = [it.get("model", it.get("model_max")), it.get("exp", it.get("exp_max")),
                                                it.get("deviation"), it.get("pass")]
    return out


def model_aggregates(sample, D, zlim, stations) -> dict:
    z = np.linspace(0.0, zlim[1], 2001)
    zero = np.zeros_like(z)
    Tax = sample("T", zero, z)
    i = int(np.nanargmax(Tax))
    agg = {"axis_Tmax_K": _r6(Tax[i]), "axis_Tmax_x_d": _r6(z[i] / D), "axis_x_d_range": [0.0, _r6(zlim[1] / D)]}
    for sp in ("CO", "NO"):
        v = sample(sp, zero, z)
        j = int(np.nanargmax(v))
        agg[f"axis_{sp}max"] = _r6(v[j])
        agg[f"axis_{sp}max_x_d"] = _r6(z[j] / D)
    st = {}
    for zD in stations:
        zz = zD * D
        if not (zlim[0] <= zz <= zlim[1]):
            st[f"{zD:g}"] = "вне расчётной области"
            continue
        r = np.linspace(0.0, 12 * D, 601)
        rec = {}
        for var in ("T", "F", "CO", "NO"):
            v = sample(var, r, np.full_like(r, zz))
            j = int(np.nanargmax(v))
            rec[f"{var}max"] = _r6(v[j])
            rec[f"{var}max_r_d"] = _r6(r[j] / D)
        st[f"{zD:g}"] = rec
    agg["radial_stations"] = st
    return agg


def criteria_core_sha256(craw: dict) -> str:
    """sha256 сути критериев (stations, pass_if, then) — для проверки, что их не меняли после прогона."""
    core = {k: craw.get(k) for k in ("stations", "pass_if", "then")}
    return _sha256_bytes(json.dumps(core, ensure_ascii=False, sort_keys=True).encode())


def code_hash() -> str:
    return _sha256_file(Path(__file__).resolve())


def discover_cases(run_dirs: list, extra: list | None = None) -> tuple:
    """Кейсы прогонов: во всех задачах с префиксом JOB_NAME каждого каталога прогона (v1 — calib-sandiaD, v2 —
    calib-sandiaD-v2-pNN), плюс --case поштучно. Имя кейса повторяется — ключ «<прогон>/<задача>/<кейс>».
    -> ([(ключ, путь, задача)], {задача: _DONE.json}, {цепочка: _chain_*.json})."""
    found, markers, chains = [], {}, {}
    for rd in run_dirs:
        jobs = sorted(p for p in rd.iterdir() if p.is_dir() and p.name.startswith(JOB_NAME)) if rd.is_dir() else []
        for jd in jobs:
            mk = f"{rd.name}/{jd.name}"
            done = jd / "_DONE.json"
            if done.exists():
                dj = json.loads(done.read_text())
                if dj.get("t_end") is not None and dj.get("t_cmd") is not None:
                    dj["command_wall_s"] = dj["t_end"] - dj["t_cmd"]
                markers[mk] = dj
            for ch in sorted(jd.glob("_chain_*.json")):
                chains[f"{mk}/{ch.stem[len('_chain_'):]}"] = json.loads(ch.read_text())
            found += [(c.name, c, mk) for c in sorted(jd.iterdir()) if c.is_dir() and c.name.startswith(CASE_PREFIX)]
    found += [(Path(c).resolve().name, Path(c).resolve(), None) for c in (extra or [])]
    names = [f[0] for f in found]
    out = []
    for name, path, mk in found:
        key = name if names.count(name) == 1 else f"{mk or 'case'}/{name}"
        out.append((key, path, mk))
    return out, markers, chains


def load_plan(plan: Path | None):
    """План пакета v2 (jobs_calib_v2.json, блок plan.cases) -> (список кейсов, сведения о файле) или (None, None)."""
    if plan is None:
        return None, None
    pj = json.loads(plan.read_text(encoding="utf-8"))
    cases = (pj.get("plan") or {}).get("cases")
    if not isinstance(cases, list):
        raise SystemExit(f"{plan}: нет plan.cases")
    return cases, {"file": _rel(plan), "sha256": _sha256_file(plan), "cases": len(cases),
                   "mandatory": [c["case"] for c in cases if c.get("mandatory")]}


def run(run_dir, jobs: Path, tnf_dir: Path, out: Path, cases: list | None = None, plan: Path | None = None) -> dict:
    run_dirs = [Path(run_dir)] if isinstance(run_dir, (str, Path)) else [Path(r) for r in run_dir]
    jd = json.loads(jobs.read_text(encoding="utf-8"))
    craw = jd["criteria"]["sandiaD"]
    crit = parse_criteria(craw)
    tnf = load_tnf(tnf_dir, crit["stations"])
    ldv = load_ldv_axial(tnf_dir)
    found, markers, chains = discover_cases(run_dirs, cases)
    plan_cases, plan_info = load_plan(plan)
    job_names = sorted({mk.split("/", 1)[1] for _, _, mk in found if mk} | {mk.split("/", 1)[1] for mk in markers})
    res = {
        "schema": "sandiaD_check/2",
        "run_id": "+".join(rd.name for rd in run_dirs) or "кейсы --case",
        "run_dirs": [_rel(rd) for rd in run_dirs],
        "job": job_names[0] if len(job_names) == 1 else job_names,
        "generated_utc": _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "code": {"path": _rel(Path(__file__)), "sha256": code_hash()},
        "code_hash": code_hash(),
        "criteria": {"source": _rel(jobs), "key": "criteria.sandiaD",
                     "sha256_of_criteria_json": _sha256_bytes(json.dumps(craw, ensure_ascii=False,
                                                                         sort_keys=True).encode()),
                     "sha256_core_stations_pass_if_then": criteria_core_sha256(craw),
                     "before_run": craw.get("before_run"), "pass_if": craw["pass_if"], "then": craw.get("then"),
                     "parsed": {k: {kk: vv for kk, vv in v.items() if kk != "text"} if isinstance(v, dict) else v
                                for k, v in crit.items() if k != "texts"},
                     "interpretation": INTERPRETATION},
        "data_source": ({"status": "есть", **{k: v for k, v in tnf.items() if k not in ("tables", "ok")},
                         "average": "Favre (.Yfav)", "CO_column": "YCOLIF"}
                        if tnf.get("ok") else {"status": "нет данных", **{k: v for k, v in tnf.items() if k != "ok"}}),
        "data_source_velocity": ({"status": "есть", **{k: ldv[k] for k in ("file", "url", "sha256", "member")},
                                  "use": "только диагностика (в критериях проекта скоростей нет)"}
                                 if ldv.get("ok") else {"status": "нет данных", "reason": ldv.get("reason")}),
    }
    if len(markers) == 1:
        res["run_marker"] = next(iter(markers.values()))
    res["run_markers"] = markers
    if chains:
        res["chains"] = chains
    if plan_info:
        res["plan"] = plan_info
    res_cases = {}
    for key, case, mk in found:
        c = analyse_case(case, crit, tnf if tnf.get("ok") else None, ldv)
        c["job"] = mk
        res_cases[key] = c
    res["cases"] = res_cases
    if not tnf.get("ok"):
        res["status"] = "нет данных"
        res["package"] = {"verdict": VERDICT_UNDEF, "L1_allowed": False, "reason": tnf.get("reason")}
    else:
        res["status"] = "сверено"
        res["package"] = package_verdict(res_cases)
        res["package"]["rule"] = ("L1 разрешён, если хотя бы один кейс проходит все критерии и ворота здоровья "
                                  "решателя (verdict «проходит») и ни один его пункт не в пределах допуска таблицы химии "
                                  "ISAT; в L1 — вариант того кейса (C1, горение, химия), сверенный с comb_cfd.py "
                                  "(L1_changes_needed)")
        k = res["package"].get("case_for_L1")
        if k:
            v = res_cases[k].get("variant") or {}
            res["package"]["variant_for_L1"] = {f: v.get(f) for f in (*FACTORS, "init")}
            tpl = l1_template()
            ch = l1_changes(res["package"]["variant_for_L1"], tpl)
            res["package"]["L1_template"] = tpl
            res["package"]["L1_changes_needed"] = ch
            res["package"]["L1_ready_as_configured"] = not ch
        if not res["package"]["L1_allowed"]:
            res["package"]["then"] = craw.get("then")
    if len(res_cases) > 1 or plan_cases is not None:
        res["package"].update(package_summary(res_cases, plan_cases))
    res["issues"] = collect_issues(res)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    return res


def collect_issues(res: dict) -> list:
    iss = []
    for mk, rm in (res.get("run_markers") or {}).items():
        if rm.get("exit_code") == 0 and any(c.get("status") != "есть результаты" for c in res["cases"].values()
                                            if c.get("job") == mk):
            iss.append(("задание завершилось с кодом 0, хотя кейс не посчитан: команда «… & … & wait» без номеров "
                        "фоновых задач не передаёт их коды возврата") + ("" if len(res["run_markers"]) == 1 else
                                                                         f" ({mk})"))
        elif rm.get("exit_code") not in (0, None):
            iss.append(f"{mk}: задание завершилось с кодом {rm.get('exit_code')} (фаза {rm.get('phase')})")
    for ck, ch in (res.get("chains") or {}).items():
        bad = [f"{st['case']}: код {st['exit_code']}" + (f" ({st['skipped']})" if st.get("skipped") else "")
               for st in (ch.get("stage_a"), ch.get("stage_b"))
               if st and st.get("case") and st.get("exit_code") not in (0, None)]
        if bad:
            iss.append(f"цепочка {ck}: " + "; ".join(bad))
    pk = res.get("package") or {}
    for k, items in (pk.get("passing_not_eligible_isat") or {}).items():
        iss.append(f"{k}: «проходит», но L1 не разрешает — пункты в пределах допуска таблицы химии ISAT: "
                   + "; ".join(items))
    if pk.get("L1_changes_needed"):
        iss.append("вариант для L1 не совпадает с тем, что считает L1 (comb_cfd.py): " + "; ".join(pk["L1_changes_needed"])
                   + " — перед L1 передать эти настройки в comb_cfd.py / prepare_l1.py и пересчитать смету L1")
    pl = pk.get("plan")
    if pl:
        if pl["missing"]:
            iss.append(f"по плану {pl['planned']} кейсов, в собранных файлах нет {len(pl['missing'])}: "
                       + ", ".join(pl["missing"]))
        if pl["without_results"]:
            iss.append(f"кейсы плана без результатов ({len(pl['without_results'])}): " + ", ".join(pl["without_results"]))
        for n, vd in pl["mandatory"].items():
            if vd not in (VERDICT_PASS, VERDICT_FAIL):
                iss.append(f"обязательный кейс {n}: {vd}")
    for pr in pk.get("mesh_pairs", []):
        if pr.get("same_failed_set") is False:
            iss.append(f"C1 {pr['C1']}, {pr['chem']}, {pr['comb']}: на сетках m1 и m2 провалены разные критерии "
                       f"({pr['failed'][0]} / {pr['failed'][1]}) — вывод зависит от сетки")
    for k, c in res["cases"].items():
        if c.get("status") != "есть результаты":
            iss.append(f"{k}: {c.get('status')} — {c.get('reason', '')}"
                       + (f"; вероятная причина: {c['probable_cause']}" if c.get("probable_cause") else ""))
            continue
        art = c["artifacts"]
        if not art["postProcessing"]:
            iss.append(f"{k}: нет postProcessing (профили sample) в собранных файлах — профили посчитаны по полям")
        if "log.reactingFoam" not in art["logs"]:
            iss.append(f"{k}: нет log.reactingFoam в собранных файлах — невязки решателя по журналу не проверить "
                       "(хвост в _tails.txt: «End»)")
        if c.get("C1_mismatch"):
            iss.append(f"{k}: {c['C1_mismatch']}")
        vc = c.get("variant_check") or {}
        if vc.get("mismatches"):
            iss.append(f"{k}: заявленный вариант не совпал с действующими настройками — " + "; ".join(vc["mismatches"]))
        rs = c.get("run_status") or {}
        if rs.get("exit_code"):
            iss.append(f"{k}: calib_sandiaD.sh завершился с кодом {rs['exit_code']} в фазе {rs.get('phase')} — "
                       "результаты неполные")
        run_ = (c.get("variant") or {}).get("run") or {}
        if run_.get("stopped_early"):
            iss.append(f"{k}: счёт остановлен по сроку на итерации {run_.get('last_time')} из "
                       f"{run_.get('end_time_requested')} (stopAt writeNow) — «проходит» не ставится (run_complete)")
        if run_.get("sample") == "failed":
            iss.append(f"{k}: выборка sample не удалась (calib_sandiaD.sh, код 32) — профили по полям")
        for cr in c.get("criteria", []):
            for st in cr.get("not_comparable", []):
                iss.append(f"{k}: {cr['id']} — профиль z/D {st} не сравним: станция за концом расчётной области "
                           f"(x/d ≤ {c['geometry']['domain_x_d_max']})")
        cs = c.get("check_cell_scheme")
        if cs and cs["verdict"] != c.get("verdict"):
            iss.append(f"{k}: вердикт зависит от интерполяции (линейная: {c.get('verdict')}, «cell»: {cs['verdict']})")
        sens = c.get("sensitivity", {}).get("radial_r_ge_0_dedup")
        rad = next((cr for cr in c.get("criteria", []) if cr["id"] == "radial_TF"), None)
        if sens and rad and sens["pass"] != rad["pass"]:
            iss.append(f"{k}: радиальный критерий зависит от выбора точек (|r| / только r ≥ 0)")
        if c.get("verdict_reason") and c.get("verdict") != c.get("verdict_criteria"):
            iss.append(f"{k}: по критериям «{c.get('verdict_criteria')}», вердикт «{c.get('verdict')}» — "
                       f"{c['verdict_reason']}")
        elif c.get("solver_health", {}).get("not_ok") and c.get("verdict_criteria"):
            iss.append(f"{k}: {c.get('verdict_reason', '')}")
        rob = c.get("robustness") or {}
        for key in rob.get("borderline_items", []):
            r_ = rob["items"][key]
            iss.append(f"{k}: пограничный пункт «{key}» — отклонение {r_['deviation_range'][0]}…"
                       f"{r_['deviation_range'][1]} при пороге {r_['threshold']}, pass зависит от варианта счёта")
        axc = c.get("sensitivity", {}).get("axis_T_continuous")
        if axc and axc.get("exp_grid_step_at_peak_rel") and axc["exp_grid_step_at_peak_rel"] > axc["pos_tol_rel"]:
            iss.append(f"{k}: шаг точек оси эксперимента у максимума {axc['exp_grid_step_at_peak_rel']} больше допуска "
                       f"положения {axc['pos_tol_rel']} — на сетке точек пункт проходит только при совпадении узла; "
                       f"без сетки отклонение {axc['deviation_pos']} "
                       f"({'проходит' if axc['pass_pos'] else 'не проходит'})")
        co = c.get("sensitivity", {}).get("CO_reading_axis_only")
        if co and co["pass"] != next((cr["pass"] for cr in c.get("criteria", []) if cr["id"] == "CO_max"), None):
            iss.append(f"{k}: CO зависит от чтения критерия (все профили / только ось: отношение {co['ratio']}); "
                       "вердикт кейса от чтения "
                       + ("зависит" if co["case_verdict_depends_on_CO_reading"] else "не зависит"))
        chs = c.get("chemistry_sensitivity") or {}
        if chs.get("applies"):
            und = [key for key, v in chs["items"].items() if "не различим" in v.get("decided", "")]
            if und:
                bysp = chs.get("species_abs_tol_est_by_species") or {}
                spx = "".join(f", {sp} ≈ {v}" for sp, v in bysp.items() if v != chs["species_abs_tol_est"])
                iss.append(f"{k}: допуск таблицы химии ISAT (доля вида ≈ {chs['species_abs_tol_est']}{spx}, T ≈ "
                           f"{chs['T_tol_K_est']} K, оценка) не позволяет различить пункты: {'; '.join(und)} — провал "
                           "по ним нельзя отнести к RANS/EDC; нужен прогон без табуляции")
        mix = c.get("mixing_diagnostics") or {}
        if mix.get("within_doc_5pct") is False:
            iss.append(f"{k}: стехиометрическая длина пламени расчёта L_st/D = {mix['L_st_over_D_model']} против "
                       f"{mix['L_st_over_D_exp']} по данным TNF ({mix['L_st_rel_diff']:+.3g}); документация TNF "
                       "советует сначала подогнать смешение до ±5 % — поле смешения не согласовано, сравнение скаляров "
                       "неоднозначно")
        res_ = (c.get("mesh") or {}).get("resolution") or {}
        if res_.get("cells_across_jet_radius") is not None and res_["cells_across_jet_radius"] < 10:
            dz = "; ".join(f"z/D {a}: {b:.2f}" for a, b in res_.get("dz_over_D_at_station", {}).items())
            iss.append(f"{k}: сетка учебная — {res_['cells_across_jet_radius']} ячеек на радиус струи, шаг по z в D "
                       f"({dz}); эффект C1/PaSR не отделить от сеточного без варианта на измельчённой сетке")
    return iss


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run-dir", type=Path, action="append", default=None,
                    help="каталог прогона (задачи calib-sandiaD*); можно несколько; по умолчанию — прогон fdab")
    ap.add_argument("--case", type=Path, action="append", default=None, help="каталог кейса поштучно; можно несколько")
    ap.add_argument("--plan", type=Path, default=None, help="план пакета (jobs_calib_v2.json, plan.cases) — полнота")
    ap.add_argument("--jobs", type=Path, default=JOBS_DEFAULT, help="файл с criteria.sandiaD (jobs_calib.json)")
    ap.add_argument("--tnf-dir", type=Path, default=TNF_DIR_DEFAULT)
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args(argv)
    run_dirs = a.run_dir if a.run_dir is not None else ([] if a.case else [RUN_DEFAULT])
    if not run_dirs and a.out is None:
        ap.error("--case без --run-dir: задать --out")
    out = a.out or (run_dirs[0] / "sandiaD_check_results.json")
    res = run(run_dirs, a.jobs, a.tnf_dir, out, cases=a.case, plan=a.plan)
    print(summary(res))
    print(f"-> {_rel(out)}")
    return 0


def summary(res: dict) -> str:
    L = [f"Sandia D, прогон {res['run_id']}: данные TNF — {res['data_source']['status']}; "
         f"пакет: {res['package']['verdict']}" + (f" (C1 = {res['package'].get('C1_for_L1')})"
                                                   if res['package'].get('L1_allowed') else "")]
    for k, c in res["cases"].items():
        L.append(f"  {k}: {c.get('verdict')}  [{c.get('status')}]" + (f" — {c['verdict_reason']}"
                                                                     if c.get("verdict_reason") else ""))
        for cr in c.get("criteria", []):
            L.append(f"    {'+' if cr['pass'] else '-'} {cr['id']}")
            for it in cr["items"]:
                mv = it.get("model", it.get("model_max"))
                ev = it.get("exp", it.get("exp_max"))
                flag = {True: "ok", False: "НЕТ", None: "н/с"}[it.get("pass")]
                rng = it.get("deviation_range_variants")
                L.append(f"        {flag:3s} {it['what']}: расч. {mv}, эксп. {ev}, откл. {it.get('deviation')}, "
                         f"порог {it.get('threshold')}" + (f", разброс {rng[0]}…{rng[1]}" if rng else "")
                         + ("" if it.get("robust", True) else "  [пограничный]"))
    pk = res.get("package") or {}
    for f, lv in (pk.get("by_factor") or {}).items():
        L.append(f"  [{f}] " + "; ".join(f"{k}: {e['verdicts']}" for k, e in lv.items()))
    if pk.get("plan"):
        p = pk["plan"]
        L.append(f"  [план] {p['with_results']}/{p['planned']} с результатами; обязательные: {p['mandatory']}")
    for i in res.get("issues", []):
        L.append(f"  ! {i}")
    return "\n".join(L)


if __name__ == "__main__":
    sys.exit(main())
