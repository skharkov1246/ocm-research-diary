#!/usr/bin/env python3
"""Перевердикт сохранённых расчётов SU2 по критериям v3.2 и v3.3 рядом (узел platform/su2 трека ГТУ). Для сессии, у
которой есть папки задач с историями шагов (runner.py collect -> routes/gtu/platform/aws/runs/<run_id>/<job>/): AWS не
вызывается, ключи не нужны. Находит расчёты (папки с sweep_summary.json; попытки _lost пропускает), считает числа по
историям шагов один раз (criteria_v3.run_numbers) и вердикты обеих версий по одним и тем же числам
(criteria_v3.evaluate_run_versions). Пишет агрегаты в JSON: метка прогона -> колесо -> точка -> вердикты v3.2 и v3.3,
ветвь невязки (drop | floor | plateau | none), флаги, условия полки P1–P5 и числа, по которым они решены (падение от
холодного старта — до последней строки и до худшей строки окна полки (опора P1) — и от опорной строки базы с номерами
строк, наклон и размахи за 1000 и за 3000 итераций, дисбаланс, поле). Строк историй в выводе нет.

Второй способ: пересчёт v3.2 сверяется с вердиктом, записанным на машине (l3_point.json verdict_v32; у расчётов перебора —
v3 в fact_record.json criteria_v3), линии частоты колёс L3 пересчитываются по v3.2 и по v3.3 (l3_line.line_summary,
probe_pass). Проверки итога: ни одна точка не стала хуже (v3.3 строго шире v3.2), точки --must-not-success не получили
success ни в одной версии, каждый шаблон --must-not-success совпал хотя бы с одной точкой (опечатка в метке, колесе или
точке иначе прошла бы проверку вхолостую; совпавшие точки — must_not_success_matched), пересчёт совпал с записью.

  python3 reverdict_v33.py --in 6fe6=routes/gtu/platform/aws/runs/20261206T225116Z-6fe6 [0199=... ...] --out FILE \\
      [--criteria v3.2,v3.3] [--must-not-success '6fe6:r14_j422_c2/p120' ...] [--cases [МЕТКА=]ЗАДАНИЯ ...] [--include-lost]

--cases — задания уровня 3, по которым считала проба (расход и π одномерной модели колеса для линии частоты): МЕТКА=ФАЙЛ —
для одного прогона, ФАЙЛ без метки — для остальных; без заданий линия считается без расчётной точки.

Сетка точки. Одна и та же точка колеса может быть посчитана на нескольких сетках одного прогона (grid_medium.py: coarse и
medium под одной меткой factorial_su2, как в 8bd7). Уровень сетки — сначала из записей точки (mesh_of: l3_point.json
mesh_level, grid_point.json level, fact_record.json mesh.build.level, l3_pack_summary.json mesh_info.level папки выше),
и только если там его нет — из пути (слово coarse, medium или fine в имени папки под корнем прогона). У прогона с
несколькими сетками (разные уровни, или точки с уровнем и без) ключ точки — ТОЧКА@СЕТКА (у точки без уровня — ТОЧКА), линия
частоты L3 строится по каждой сетке отдельно (ключ КОЛЕСО@СЕТКА); у прогона одной сетки ключи прежние (ТОЧКА, КОЛЕСО) —
выводы прежних версий сравнимы. Точка одной сетки дважды — проблема (inputs_found false), второй расчёт пропущен.
Шаблон --must-not-success сверяется с 'КОЛЕСО/ТОЧКА' и, если уровень сетки точки известен, с 'КОЛЕСО/ТОЧКА@СЕТКА':
шаблон без '@' (как прежние 'МЕТКА:КОЛЕСО/ТОЧКА') совпадает с точкой на любой сетке, '...@medium' — только на medium.

Коды: 0 — записан, проверки пройдены; 3 — записан, проверка не пройдена (checks: в том числе шаблон --must-not-success без
совпадений); 1 — расчётов не найдено.
"""
from __future__ import annotations

import argparse
import fnmatch
import glob
import hashlib
import json
import math
import os
import re
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
sys.dont_write_bytecode = True

import criteria_v3 as C3  # noqa: E402

REL = "routes/gtu/platform/su2"
# числа точки в выводе (из записи criteria_v3: run_numbers + _run_record); окно 1000 — стационарность v3.2, окно полки — v3.3
VALUE_KEYS = ("rho_zero", "rho_zero_row", "rho_last", "drop_from_zero", "drop_from_zero_plateau", "rho_max_plateau",
              "rho_max_plateau_row", "rho_range_plateau", "base_start_row", "base_ref_row", "rho_base_ref",
              "base_ref_shift_iter", "drop_from_base_ref", "base_iters", "slope_per_100_iter", "eta_range", "pr_range_rel",
              "m_in_range_rel", "m_out_range_rel", "imbalance_mean", "sign_ok", "plateau_window_iter",
              "plateau_window_rows", "slope_per_100_iter_plateau", "eta_range_plateau", "pr_range_rel_plateau",
              "m_in_range_rel_plateau", "m_out_range_rel_plateau", "field_bad_frac", "pr_last", "eta_last", "pr_1d",
              "m_in_last", "m_out_last", "no_nan")
LINE_KEYS = ("pfrac", "label", "p_out_Pa", "m_wheel", "m_frac_1d", "pr_tt", "eta_tt", "imbalance_mean", "iters_total", "d1")
# уровни сетки — ключи impeller.LEVELS (тест сверяет); по пути уровень узнаётся только по этим словам
MESH_LEVELS = ("coarse", "medium", "fine")
MESH_NONE = "unknown"                 # ключ счётчиков по сеткам у точек, уровень сетки которых не определён
_WORD = re.compile(r"[^0-9A-Za-z]+")
MESH_RULE = ("уровень сетки точки — сначала из записей (l3_point.json mesh_level, grid_point.json level и mesh.level, "
             "fact_record.json mesh.build.level, l3_pack_summary.json mesh_info.level папки выше; записи расходятся — "
             "проблема), иначе из пути (слово coarse | medium | fine в имени папки под корнем прогона, самая глубокая); "
             "у прогона с несколькими сетками ключ точки ТОЧКА@СЕТКА и линия L3 по каждой сетке (КОЛЕСО@СЕТКА), у прогона "
             "одной сетки ключи прежние; --must-not-success сверяется с КОЛЕСО/ТОЧКА (любая сетка) и с "
             "КОЛЕСО/ТОЧКА@СЕТКА (если уровень известен)")


def _sha(path: str) -> str:
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def _clean(x):
    """Нечисла (NaN, ±inf) -> None: вывод — строгий JSON."""
    if isinstance(x, float) and not math.isfinite(x):
        return None
    if isinstance(x, dict):
        return {k: _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    return x


def _load(path: str) -> dict | None:
    try:
        return json.load(open(path, encoding="utf-8")) if os.path.isfile(path) else None
    except (OSError, ValueError):
        return None


def parse_inputs(items: list) -> list:
    """['LABEL=DIR' | 'DIR', ...] -> [(метка, папка)]; без метки — имя папки."""
    out = []
    for it in items:
        lab, _, d = it.partition("=") if "=" in it and not os.path.isdir(it) else ("", "", it)
        d = d or lab
        out.append((lab or os.path.basename(os.path.normpath(d)), d))
    labs = [x for x, _ in out]
    if len(set(labs)) != len(labs):
        raise SystemExit(f"метки прогонов повторяются: {labs}")
    return out


def parse_cases(items: list) -> dict:
    """['МЕТКА=ФАЙЛ' | 'ФАЙЛ', ...] -> {метка | '*': файл}; файл без метки — для прогонов без своих заданий."""
    out = {}
    for it in items or []:
        lab, _, f = it.partition("=") if "=" in it and not os.path.isfile(it) else ("*", "", it)
        if lab in out:
            raise SystemExit(f"--cases: задания для {lab!r} указаны дважды")
        out[lab] = f
    return out


def find_runs(root: str, include_lost: bool = False) -> list:
    """Папки расчётов под root: где лежит sweep_summary.json; попытки _lost (прерванные споты) — только по ключу."""
    out = []
    for p in sorted(glob.glob(os.path.join(root, "**", "sweep_summary.json"), recursive=True)):
        d = os.path.dirname(p)
        if not include_lost and "_lost" in os.path.relpath(d, root).split(os.sep):
            continue
        out.append(d)
    return out


def identify(d: str) -> dict:
    """Что за расчёт: точка L3 (l3_point.json: колесо stage, точка label, π одномерной модели d1.PR, записанный вердикт
    v3.2), расчёт перебора (fact_record.json: колесо wheel, точка label, записанный вердикт v3) или неизвестный (колесо —
    папка выше, точка — папка)."""
    lp, fr = _load(os.path.join(d, "l3_point.json")), _load(os.path.join(d, "fact_record.json"))
    if lp:
        pr = (lp.get("d1") or {}).get("PR")
        rec = {k: lp.get(k) for k in ("verdict_v32", "verdict_v31", "verdict_v33", "criteria_version")
               if k in lp}
        return {"kind": "l3", "wheel": lp.get("stage"), "point": lp.get("label") or os.path.basename(d),
                "pr_1d": float(pr) if C3._fin(pr) else None, "recorded": rec,
                "line": {k: lp.get(k) for k in LINE_KEYS}}
    if fr:
        return {"kind": "factorial", "wheel": fr.get("wheel"), "point": fr.get("label") or os.path.basename(d),
                "pr_1d": None, "recorded": {"verdict_v3": (fr.get("criteria_v3") or {}).get("verdict")}, "line": None}
    return {"kind": "unknown", "wheel": os.path.basename(os.path.dirname(d)), "point": os.path.basename(d),
            "pr_1d": None, "recorded": {}, "line": None}


def _dig(x, *keys):
    """x[k1][k2]...; None, если по дороге не словарь или ключа нет."""
    for k in keys:
        if not isinstance(x, dict):
            return None
        x = x.get(k)
    return x


def mesh_from_content(d: str) -> dict:
    """Уровень сетки по записям точки (первый способ): {источник: уровень} в порядке доверия — l3_point.json mesh_level
    (l3_line_medium.py point), grid_point.json level и mesh.level (grid_medium.py one), fact_record.json mesh.build.level
    (построение сетки из mesh_info.json: grid_medium и l3_line_medium пишут уровень, factorial_su2 и l3_line — нет),
    l3_pack_summary.json папки выше mesh_info.level (пакет l3_line_medium)."""
    lp, fr = _load(os.path.join(d, "l3_point.json")), _load(os.path.join(d, "fact_record.json"))
    gp, pk = _load(os.path.join(d, "grid_point.json")), _load(os.path.join(os.path.dirname(d), "l3_pack_summary.json"))
    cand = (("l3_point.json mesh_level", _dig(lp, "mesh_level")), ("grid_point.json level", _dig(gp, "level")),
            ("grid_point.json mesh.level", _dig(gp, "mesh", "level")),
            ("fact_record.json mesh.build.level", _dig(fr, "mesh", "build", "level")),
            ("l3_pack_summary.json mesh_info.level", _dig(pk, "mesh_info", "level")))
    return {src: v.strip().lower() for src, v in cand if isinstance(v, str) and v.strip()}


def mesh_from_path(rel: str) -> tuple:
    """Уровень сетки по пути папки расчёта от корня прогона (второй способ — когда в записях уровня нет): слово из
    MESH_LEVELS в имени папки (слова — между не буквами и не цифрами: kv3_medium, mesh-coarse; su2-med-kv3, medstall,
    midgrid — не уровень); берётся самая глубокая папка с одним уровнем, папка с двумя разными уровнями пропускается.
    -> (уровень | None, папка | None)."""
    for part in reversed([p for p in rel.replace("\\", "/").split("/") if p not in ("", ".", "..")]):
        found = {w.lower() for w in _WORD.split(part) if w.lower() in MESH_LEVELS}
        if len(found) == 1:
            return found.pop(), part
    return None, None


def mesh_of(d: str, root: str) -> dict:
    """Уровень сетки точки: из записей (mesh_from_content, первый по порядку доверия), иначе из пути (mesh_from_path);
    content — все уровни из записей (расходятся — conflict), path — уровень по пути (не совпал с записями —
    path_conflict, предупреждение)."""
    content = mesh_from_content(d)
    ptag, pdir = mesh_from_path(os.path.relpath(d, root))
    vals = set(content.values())
    if content:
        src = next(iter(content))
        tag = content[src]
    elif ptag:
        tag, src = ptag, f"путь: папка {pdir}"
    else:
        tag, src = None, None
    return {"mesh": tag, "source": src, "content": content, "path": ptag, "conflict": len(vals) > 1,
            "path_conflict": bool(content) and ptag is not None and ptag not in vals}


def point_key(point, mesh, mesh_keys: bool) -> str:
    """Ключ точки (и линии колеса) в прогоне: ТОЧКА@СЕТКА у прогона с несколькими сетками и известным уровнем, иначе ТОЧКА."""
    return f"{point}@{mesh}" if mesh_keys and mesh else str(point)


def point_entry(d: str, root: str, versions: tuple, who: dict | None = None, mesh: dict | None = None) -> tuple:
    """Перевердикт одного расчёта: (колесо, точка, запись, строка линии L3 или None). who — identify(d), mesh — mesh_of
    (если уже посчитаны)."""
    who = who or identify(d)
    pr_1d, field = C3.run_inputs(d, who["pr_1d"], None)
    e = {"dir": os.path.relpath(d, root), "kind": who["kind"]}
    if mesh is not None:
        e.update(mesh=mesh["mesh"], mesh_source=mesh["source"])
    e["recorded"] = who["recorded"]
    try:
        recs = C3.evaluate_run_versions(d, pr_1d, field, versions=versions)
    except (OSError, ValueError, KeyError, TypeError, ZeroDivisionError) as ex:
        e["error"] = f"{type(ex).__name__}: {ex}"
        return who["wheel"], who["point"], e, None
    any_rec = next(iter(recs.values()))
    vals = any_rec.get("values") or {}
    for ver, r in recs.items():
        k = ver.replace(".", "")                             # v3.2 -> v32
        e[f"verdict_{k}"] = r["verdict"]
        e[f"residual_branch_{k}"] = r.get("residual_branch")
        e[f"failed_{k}"] = r.get("failed")
        e[f"criteria_{k}"] = r.get("criteria")
        e[f"unchecked_{k}"] = r.get("unchecked")
    if "v3.3" in recs:
        pl = recs["v3.3"].get("plateau") or {}
        e["plateau_v33"] = {k: pl.get(k) for k in ("ok", "conditions", "ranges_ok", "failed", "unchecked")}
    if "v3.2" in recs and "v3.3" in recs:
        a, b = C3.VERDICT_RANK.get(e["verdict_v32"], -1), C3.VERDICT_RANK.get(e["verdict_v33"], -1)
        e["change"] = "same" if a == b else ("better" if b > a else "worse")
    e["v3_verdict"] = any_rec.get("v3_verdict")
    e["values"] = {k: vals.get(k) for k in VALUE_KEYS}
    e["field_source"] = None if field is None else field.get("source", "fact_record.json field")
    rv = who["recorded"]
    if who["kind"] == "l3" and "verdict_v32" in rv and "v3.2" in recs:
        e["recorded_matches"] = rv["verdict_v32"] == e["verdict_v32"]
    elif who["kind"] == "factorial" and rv.get("verdict_v3") is not None:
        e["recorded_matches"] = rv["verdict_v3"] == any_rec.get("v3_verdict")
    else:
        e["recorded_matches"] = None
    line = None
    if who["line"] is not None:
        line = dict(who["line"], criteria_version="v3.2", verdict_v32=e.get("verdict_v32"))
        if "v3.3" in recs:
            line["verdict_v33"] = e["verdict_v33"]
    return who["wheel"], who["point"], e, line


def wheel_lines(pts: list, stage: dict | None, mesh_ok: bool) -> dict:
    """Линия частоты колеса L3 по пересчитанным вердиктам: v3.2 и v3.3 (l3_line.line_summary, probe_pass)."""
    import l3_line as L3
    out = {}
    for ver, key in (("v3.2", None), ("v3.3", "v3.3")):
        if ver == "v3.3" and not all("verdict_v33" in p for p in pts):
            continue
        ln = L3.line_summary(pts, stage, None, version=key)
        pp = L3.probe_pass(ln, mesh_ok, version=ver)
        out[ver] = {"line": {k: ln.get(k) for k in ("points", "success", "longest_success_run", "verdicts",
                                                    "last_stable", "first_failed_above", "monotonic_m_vs_p_violations",
                                                    "m_range_wheel", "m_1d", "design", "surge_margin_lower_bound")},
                    "probe": pp}
    return out


def matches(spec: str, label: str, wheel, point, mesh: str | None = None) -> bool:
    """--must-not-success: 'МЕТКА:КОЛЕСО/ТОЧКА[@СЕТКА]' (шаблоны fnmatch; без метки — любой прогон). Шаблон сверяется с
    'КОЛЕСО/ТОЧКА' (точка — без сетки) и, если уровень сетки точки известен, с 'КОЛЕСО/ТОЧКА@СЕТКА': шаблон без '@'
    совпадает с точкой на любой сетке (прежние шаблоны ловят и coarse, и medium), '...@medium' — только с точкой сетки
    medium, '...@*' — с точкой любой известной сетки. Сверка не зависит от вида ключа в выводе (у прогона одной сетки ключ
    без '@', а '@СЕТКА' в шаблоне всё равно сверяется)."""
    lab, _, rest = spec.rpartition(":")
    if not fnmatch.fnmatchcase(label, lab or "*"):
        return False
    names = [f"{wheel}/{point}"] + ([f"{wheel}/{point}@{mesh}"] if mesh else [])
    return any(fnmatch.fnmatchcase(n, rest) for n in names)


def build(inputs: list, versions: tuple, must_not: list, cases: dict | None, include_lost: bool) -> dict:
    import l3_line as L3
    runs, problems, changed, worse, mns_bad, mismatch, errors = {}, [], [], [], [], [], []
    mns_hit = {spec: [] for spec in must_not}          # шаблон -> совпавшие точки: без совпадений проверка не пройдена
    total, mesh_warn, by_mesh = Counter(), [], {}
    for label, root in inputs:
        if not os.path.isdir(root):
            problems.append(f"{label}: нет папки {root}")
            continue
        # сначала — кто и на какой сетке (дёшево, по записям и пути), потом вид ключей прогона, потом перевердикт
        found = [(d, identify(d), mesh_of(d, root)) for d in find_runs(root, include_lost)]
        mesh_keys = len({ms["mesh"] for _, _, ms in found}) > 1     # несколько сеток (точка без уровня — своя группа)
        wheels, lines_in = {}, {}
        for d, who, ms in found:
            wheel, point, mesh = who["wheel"], who["point"], ms["mesh"]
            key = point_key(point, mesh, mesh_keys)
            ref = f"{label}:{wheel}/{key}"
            if ms["conflict"]:
                problems.append(f"{ref}: уровень сетки в записях расходится {ms['content']} — взят {mesh} ({ms['source']})")
            if ms["path_conflict"]:
                mesh_warn.append(f"{ref}: уровень сетки по записям {mesh} ({ms['source']}), по пути {ms['path']} "
                                 f"({os.path.relpath(d, root)}) — взят по записям")
            w = wheels.setdefault(str(wheel), {})
            if key in w:
                problems.append(f"{label}: {wheel}/{key} дважды ({w[key]['dir']} и {os.path.relpath(d, root)}) — "
                                "второй пропущен")
                continue
            _, _, e, line = point_entry(d, root, versions, who=who, mesh=ms)
            w[key] = e
            if line is not None:
                lines_in.setdefault((str(wheel), mesh), []).append((d, line))
            for spec in must_not:
                if matches(spec, label, wheel, point, mesh):
                    mns_hit[spec].append({"point": ref, "mesh": mesh, "v32": e.get("verdict_v32"),
                                          "v33": e.get("verdict_v33"), "error": "error" in e})
            bm = by_mesh.setdefault(mesh or MESH_NONE, {"points": 0, "errors": 0, "transitions": Counter(),
                                                        "better": 0, "worse": 0})
            bm["points"] += 1
            if "error" in e:
                bm["errors"] += 1
                errors.append(f"{ref}: {e['error']}")
                continue
            tr = f"{e.get('verdict_v32')} -> {e.get('verdict_v33')}"
            total[tr] += 1
            bm["transitions"][tr] += 1
            if e.get("change") in ("better", "worse"):
                bm[e["change"]] += 1
                changed.append({"run": label, "wheel": wheel, "point": key, "mesh": mesh, "v32": e["verdict_v32"],
                                "v33": e["verdict_v33"], "branch_v33": e.get("residual_branch_v33"),
                                "change": e["change"]})
            if e.get("change") == "worse":
                worse.append(ref)
            for spec in must_not:
                if matches(spec, label, wheel, point, mesh) and "success" in (e.get("verdict_v32"), e.get("verdict_v33")):
                    mns_bad.append(f"{ref} ({spec}): v3.2 {e.get('verdict_v32')}, v3.3 {e.get('verdict_v33')}")
            if e.get("recorded_matches") is False:
                mismatch.append(f"{ref}: записано {e['recorded']}, пересчёт v3.2 "
                                f"{e.get('verdict_v32')} (v3 {e.get('v3_verdict')})")
        lines = {}
        for (wheel, mesh), items in lines_in.items():          # линия частоты — по каждой сетке отдельно
            pts = [ln for _, ln in items if ln.get("pfrac") is not None]
            pk = _load(os.path.join(os.path.dirname(items[0][0]), "l3_pack_summary.json"))
            st, cf = None, (cases or {}).get(label, (cases or {}).get("*"))
            if cf:
                try:
                    st = L3.load_stage(cf, wheel)
                except SystemExit as ex:
                    problems.append(f"{label}: {ex}")
            lines[point_key(wheel, mesh, mesh_keys)] = dict(wheel_lines(pts, st, mesh_ok=not (pk or {}).get("error")),
                                                            mesh=mesh)
        ents = [e for w in wheels.values() for e in w.values()]
        cbm = {}
        for e in ents:
            c = cbm.setdefault(e.get("mesh") or MESH_NONE, {"points": 0, "v32": Counter(), "v33": Counter()})
            c["points"] += 1
            if "error" not in e:
                c["v32"][e.get("verdict_v32")] += 1
                c["v33"][e.get("verdict_v33")] += 1
        runs[label] = {"root": root, "points": len(ents), "mesh_keys": mesh_keys,
                       "meshes": dict(sorted(Counter(e.get("mesh") or MESH_NONE for e in ents).items())),
                       "wheels": wheels, "lines_l3": lines,
                       "counts_v32": dict(sorted(Counter(e.get("verdict_v32") for e in ents if "error" not in e).items())),
                       "counts_v33": dict(sorted(Counter(e.get("verdict_v33") for e in ents if "error" not in e).items())),
                       "counts_by_mesh": {m: {"points": c["points"], "v32": dict(sorted(c["v32"].items())),
                                              "v33": dict(sorted(c["v33"].items()))} for m, c in sorted(cbm.items())}}
    n_pts = sum(r["points"] for r in runs.values())
    mns_unmatched = [spec for spec, hit in mns_hit.items() if not hit]
    checks = {"worse_none": not worse, "must_not_success_ok": not mns_bad, "must_not_success_matched": not mns_unmatched,
              "recorded_v32_match": not mismatch, "no_errors": not errors, "inputs_found": bool(n_pts) and not problems}
    return _clean({
        "about": ("Перевердикт сохранённых расчётов SU2 по критериям v3.2 и v3.3 рядом (reverdict_v33.py): числа — по "
                  "историям шагов один раз, вердикты обеих версий — по одним числам; только агрегаты (вердикты, флаги, "
                  "условия полки, числа), строк историй нет; AWS не вызывался"),
        "criteria": {"versions": list(versions), "v32_rule": C3.V32_NOTE, "v33_rule": C3.V33_NOTE,
                     "thresholds_v32": C3.CRIT_V32, "thresholds_v33_plateau": {k: C3.CRIT_V33[k] for k in C3.PLATEAU_KEYS},
                     "v33_decision": C3.V33_PROVENANCE["decision"]},
        "code_sha256": {f"{REL}/{os.path.basename(p)}": _sha(p)
                        for p in (C3.__file__, L3.__file__, os.path.abspath(__file__))},
        "inputs": {lab: d for lab, d in inputs}, "include_lost": include_lost,
        "must_not_success": must_not,
        "cases": {lab: {"file": f, "sha256": _sha(f) if os.path.isfile(f) else None} for lab, f in (cases or {}).items()},
        "points": n_pts, "transitions": dict(sorted(total.items())), "changed": changed,
        "rows_better": sum(1 for c in changed if c["change"] == "better"), "rows_worse": len(worse),
        "counts_by_mesh": {m: dict(c, transitions=dict(sorted(c["transitions"].items())))
                           for m, c in sorted(by_mesh.items())},
        "mesh_rule": MESH_RULE,
        "checks": checks, "passed": all(checks.values()),
        "worse": worse, "must_not_success_violated": mns_bad, "must_not_success_matched": mns_hit,
        "must_not_success_unmatched": mns_unmatched, "recorded_mismatch": mismatch, "errors": errors,
        "problems": problems, "mesh_warnings": mesh_warn, "runs": runs,
        "note": ("v3.3 = v3.2 плюс ветвь невязки «полка» (ИЛИ): хуже не может стать ни одна точка — worse обязан быть "
                 "пуст; must_not_success — заведомо плохие точки, которые не должны получить success ни в одной версии "
                 "(каждый шаблон обязан совпасть хотя бы с одной точкой: must_not_success_matched, без совпадений — "
                 "must_not_success_unmatched, проверка не пройдена); "
                 "recorded_matches — пересчёт v3.2 (у перебора — v3) против записанного на машине"),
    })


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inputs", nargs="+", required=True, help="папки задач: МЕТКА=ПАПКА или ПАПКА")
    ap.add_argument("--out", required=True)
    ap.add_argument("--criteria", default=",".join(C3.CRITERIA_VERSIONS),
                    help="версии через запятую (v3.2,v3.3 — по умолчанию; v3.3 — без v3.2)")
    ap.add_argument("--must-not-success", nargs="*", default=[],
                    help="'МЕТКА:КОЛЕСО/ТОЧКА[@СЕТКА]', шаблоны fnmatch; каждый обязан совпасть хотя бы с одной точкой "
                         "(иначе код 3); без '@' — точка на любой сетке, '@medium' — только на сетке medium")
    ap.add_argument("--cases", nargs="*", default=[],
                    help="задания уровня 3: [МЕТКА=]ФАЙЛ (расход и π одномерной модели колеса для линии частоты)")
    ap.add_argument("--include-lost", action="store_true", help="считать и попытки _lost (прерванные споты)")
    a = ap.parse_args(argv)
    versions = tuple(v.strip() for v in a.criteria.split(",") if v.strip())
    bad = [v for v in versions if v not in C3.FROM_NUMBERS]
    if not versions or bad:
        raise SystemExit(f"--criteria {a.criteria!r}: есть {', '.join(C3.FROM_NUMBERS)}")
    doc = build(parse_inputs(a.inputs), versions, list(a.must_not_success), parse_cases(a.cases), a.include_lost)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, indent=1, allow_nan=False)
        f.write("\n")
    print(f"[reverdict] точек {doc['points']}; переходы {doc['transitions']}; лучше {doc['rows_better']}, хуже "
          f"{doc['rows_worse']}; проверки {doc['checks']}")
    print("[reverdict] по сеткам: " + "; ".join(f"{m}: точек {c['points']}, лучше {c['better']}, хуже {c['worse']}"
                                               for m, c in doc["counts_by_mesh"].items())
          + "; прогоны с ключами ТОЧКА@СЕТКА: "
          + (", ".join(lab for lab, r in doc["runs"].items() if r["mesh_keys"]) or "нет"))
    for p in doc["problems"]:
        print(f"[reverdict] проблема: {p}")
    for p in doc["mesh_warnings"]:
        print(f"[reverdict] сетка: {p}")
    for spec, hit in doc["must_not_success_matched"].items():
        print(f"[reverdict] --must-not-success {spec!r}: совпало точек {len(hit)}"
              + (" — ШАБЛОН БЕЗ СОВПАДЕНИЙ, проверка не пройдена" if not hit else
                 ": " + ", ".join(f"{h['point']} (v3.2 {h['v32']}, v3.3 {h['v33']})" for h in hit)))
    if not doc["points"]:
        return 1
    return 0 if doc["passed"] else 3


if __name__ == "__main__":
    sys.exit(main())
