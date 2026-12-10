#!/usr/bin/env python3
"""Ворота уровня 1 камеры KV-3: вердикт пакета калибровки Sandia D v2 «L1 разрешён» (sandiaD_check.py).

Решение владельца 04.12.2026 (README трека, «Решения 04.12.2026»): калибровка Sandia D v2 - весь план (25 кейсов);
не пройдёт - разбор моделей, L1 не запускать. Ворота те же, что у v1 (README камеры: «Sandia D - ворота L1»), но по
файлу вердикта пакета v2. Порядок проверки:
  1. файлы: --verdict <путь> (можно несколько) или все calib_aws/*/sandiaD_check_results.json, у которых plan.file -
     routes/gtu/combustor/jobs_calib_v2.json (вердикт пакета v2; итог прогона fdab - v1, без плана, в счёт не идёт);
  2. файл годен: схема sandiaD_check/2, статус «сверено»; plan.sha256 = sha256 jobs_calib_v2.json этой копии; суть
     критериев (sha256 stations, pass_if, then) = jobs_calib.json -> criteria.sandiaD = criteria_ref пакета v2
     (критерии записаны до прогона и не менялись); code.sha256 = sha256 sandiaD_check.py этой копии (вердикт посчитан
     тем кодом сверки, что в ветке); вердикт пакета пересчитан вторым способом - sandiaD_check.package_verdict по кейсам
     файла - и совпал с записанным (L1_allowed, case_for_L1); полнота плана (package.plan: planned, with_results,
     complete, mandatory) пересчитана вторым способом по кейсам файла (plan_completeness) и совпала с записанной;
  3. план v2 посчитан весь (решение владельца - весь план): у каждого кейса плана есть результаты и у каждого
     обязательного кейса (plan.mandatory) вердикт «проходит» или «не проходит»; вердикт неполного плана в счёт не идёт
     (с полным рядом - только предупреждение);
  4. вердикт пакета «L1 разрешён» (package.L1_allowed) - и у всех годных файлов полного плана один и тот же кейс для L1;
  5. вариант этого кейса (C1, горение, химия) - тот, что L1 считает на деле: sandiaD_check.l1_changes(
     package.variant_for_L1, sandiaD_check.l1_template()) пуст. Сверка - по comb_cfd.py этой копии, а не по записанному
     в вердикте L1_changes_needed: после правки comb_cfd.py вердикт пересчитывать не нужно, пакет L1 - нужно (сумма
     comb_cfd.py закреплена в заданиях, make_jobs_l123.py).
Коды выхода: 0 - L1 разрешён; 60 - нет вердикта пакета v2; 61 - вердикт «L1 не разрешён» или «не определён»; 62 - L1
разрешён, но шаблон L1 (comb_cfd.py) считает другой вариант - правка comb_cfd.py по L1_changes_needed и пересборка
пакетов L1; 63 - файл вердикта не годен; 64 - годные файлы вердикта противоречат друг другу (задать --verdict);
65 - v2 не досчитан: вердикт посчитан не по всему плану (досчитать v2, L1 не запускать).
Вердикт привязан к sha256 всего файла jobs_calib_v2.json (в нём и plan_check с расходом из ledger, и estimate): после
прогона v2 этот файл не пересобирать (make_jobs_l123.py без --only его переписывает; пересборка отказывает, пока в
calib_aws/ есть вердикт по его нынешним байтам, - ключ --force-calib-v2), смету и пакеты L1 обновлять так:
make_jobs_l123.py --only l1_probe,l1. Код 63 по plan.sha256 говорит, изменился ли сам план (число кейсов, обязательные,
имена посчитанных кейсов) или только байты файла.

Калибровка v3 (README камеры, «Калибровка v3»): реестр планов PLANS - v2 (jobs_calib_v2.json, сверка sandiaD_check.py,
вердикты calib_aws/*/sandiaD_check_results.json) и v3 (jobs_calib_v3b.json - волна B, сверка sandiaD_check3.py поверх
sandiaD_check.py, вердикты calib_aws/*/sandiaD_check3_results.json, схема sandiaD_check/3). Решает самый новый план с
действующим вердиктом (годен и посчитан по всему плану): есть такой вердикт v3 - решает он (коды 0, 61, 62), иначе -
v2 по правилам выше, состояние v3 - в предупреждениях; старые вердикты хранятся. Годность вердикта v3 - как у v2 (схема,
статус, plan.sha256 jobs_calib_v3b.json, суть критериев, полнота плана) плюс суммы обоих кодов сверки (sandiaD_check3.py
и sandiaD_check.py, тот же d6e041bd…, что у вердикта v2) и пересчёт вторым способом: ворота сетки (sandiaD_check3.
mesh_gate) и вердикт пакета (package_verdict3) по кейсам файла. Провал ворот сетки - код 61 с причиной mesh_gate.
Коды 0/60-65 те же. Волна A (jobs_calib_v3a.json) - отбор, L1 не решает.

Запуск (из корня репозитория):
  python3 routes/gtu/combustor/l1_gate.py [--verdict <json> ...] [--out <json>]
На машине - первая строка команды задач jobs_l1_probe.json и jobs_l1.json (make_jobs_l123.py): не прошли ворота -
задача кончается кодом ворот до первого кейса. В сессии - до runner.py run (код 0). AWS не вызывается. Нужны numpy
(импорт sandiaD_check) и Python 3.10+.
"""
from __future__ import annotations

import argparse
import datetime as _dt
import glob
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

SCHEMA = "kv.combustor.l1.gate/1"
PLAN_REL = "routes/gtu/combustor/jobs_calib_v2.json"
CRITERIA_REL = "routes/gtu/combustor/jobs_calib.json"
VERDICT_GLOB = os.path.join(HERE, "calib_aws", "*", "sandiaD_check_results.json")
VERDICT_SCHEMA = "sandiaD_check/2"
L1_ALLOWED = "L1 разрешён"
PLAN_V3_REL = "routes/gtu/combustor/jobs_calib_v3b.json"
VERDICT_GLOB3 = os.path.join(HERE, "calib_aws", "*", "sandiaD_check3_results.json")
VERDICT_SCHEMA3 = "sandiaD_check/3"
CHECKER3_REL = "routes/gtu/combustor/sandiaD_check3.py"
CHECKER_REL = "routes/gtu/combustor/sandiaD_check.py"
# реестр планов: что решает ворота (самый новый план с действующим вердиктом - последний в списке)
PLANS = dict(v2=dict(plan=PLAN_REL, verdict_glob="VERDICT_GLOB", schema=VERDICT_SCHEMA, checkers=(CHECKER_REL,),
                     plan_sha256_at_verdict="4dc1701bad6dad4c3d2aedc26f334505477bf22aa02ab33119a7ed89571728ef",
                     checker_sha256_at_verdict="d6e041bdfcd4a6ddfde7f68b35fa912c2f03a633ac59f5811a52056272228d67",
                     verdict_run="calib_aws/20261204T110130Z-21fe/sandiaD_check_results.json"),
             v3=dict(plan=PLAN_V3_REL, verdict_glob="VERDICT_GLOB3", schema=VERDICT_SCHEMA3,
                     checkers=(CHECKER3_REL, CHECKER_REL)))

OK, NO_VERDICT, NOT_ALLOWED, TEMPLATE, INVALID, CONFLICT, INCOMPLETE = 0, 60, 61, 62, 63, 64, 65
CODES = {OK: "L1 разрешён: вердикт пакета Sandia D v2, вариант совпадает с шаблоном L1 (comb_cfd.py)",
         NO_VERDICT: "нет вердикта пакета Sandia D v2 (sandiaD_check.py --plan jobs_calib_v2.json) - L1 не запускать",
         NOT_ALLOWED: "вердикт пакета Sandia D v2 - L1 не разрешён (решение владельца 04.12.2026: разбор моделей, "
                      "L1 не запускать)",
         TEMPLATE: "L1 разрешён, но шаблон L1 (comb_cfd.py) считает другой вариант: правка comb_cfd.py по "
                   "L1_changes_needed и пересборка пакетов L1 (make_jobs_l123.py --only l1_probe,l1)",
         INVALID: "файл вердикта не годен (план, критерии, код сверки или пересчёт вердикта не сходятся) - разбор",
         CONFLICT: "годные файлы вердикта v2 противоречат друг другу - задать --verdict",
         INCOMPLETE: "v2 не досчитан: вердикт посчитан не по всему плану (не у всех кейсов плана результаты или у "
                     "обязательного кейса нет вердикта «проходит» / «не проходит»; решение владельца 04.12.2026 - весь "
                     "план) - досчитать v2, L1 не запускать"}


def sha256_file(p: str) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rel(p: str) -> str:
    return os.path.relpath(os.path.abspath(p), REPO)


def _S():
    import sandiaD_check as S      # noqa: N806 - модуль сверки (numpy); импорт по месту: --help без numpy
    return S


def expected() -> dict:
    """Что должен подтверждать годный вердикт v2 (по файлам этой копии): план, суть критериев, код сверки."""
    S = _S()
    plan_p = os.path.join(REPO, PLAN_REL)
    pj = json.load(open(plan_p, encoding="utf-8"))
    jc = json.load(open(os.path.join(REPO, CRITERIA_REL), encoding="utf-8"))
    plan = pj.get("plan") or {}
    names = [c["case"] for c in plan.get("cases") or []]
    return dict(plan_file=PLAN_REL, plan_sha256=sha256_file(plan_p), plan_cases=len(names), plan_case_names=names,
                mandatory=list(plan.get("mandatory") or []),
                criteria_file=CRITERIA_REL, criteria_core_sha256=S.criteria_core_sha256(jc["criteria"]["sandiaD"]),
                criteria_ref_sha256=(pj.get("criteria_ref") or {}).get("sha256_core_stations_pass_if_then"),
                checker=rel(S.__file__), checker_sha256=S.code_hash())


def _C3():
    import sandiaD_check3 as C3    # noqa: N806 - сверка v3 (numpy); только когда есть вердикт v3
    return C3


def load_candidates(paths=None) -> tuple:
    """-> (кандидаты [{file, doc|error, explicit}], пропущенные [{file, reason}]). Без --verdict - все файлы
    calib_aws/*/sandiaD_check_results.json с plan.file пакета v2; явный --verdict берётся всегда (не v2 - не годен)."""
    explicit = bool(paths)
    files = [os.path.abspath(p) for p in paths] if explicit else sorted(glob.glob(VERDICT_GLOB))
    cands, ignored = [], []
    for p in files:
        try:
            d = json.load(open(p, encoding="utf-8"))
        except (OSError, ValueError) as ex:
            if explicit:
                cands.append(dict(file=rel(p), error=f"{type(ex).__name__}: {str(ex)[:200]}", explicit=True))
            else:
                ignored.append(dict(file=rel(p), reason=f"не читается: {type(ex).__name__}"))
            continue
        pf = (d.get("plan") or {}).get("file") if isinstance(d, dict) else None
        if pf != PLAN_REL and not explicit:
            ignored.append(dict(file=rel(p), reason=f"не вердикт пакета v2 (plan.file {pf!r})",
                                verdict=((d.get("package") or {}).get("verdict") if isinstance(d, dict) else None)))
            continue
        cands.append(dict(file=rel(p), doc=d, explicit=explicit))
    return cands, ignored


def plan_completeness(doc: dict, exp: dict) -> dict:
    """Полнота плана v2 по кейсам файла вердикта - второй способ к package.plan (sandiaD_check.package_summary): у
    каждого кейса плана результаты (status «есть результаты»), у каждого обязательного - вердикт «проходит» или «не
    проходит». Кейс файла сопоставляется с планом по имени - последней части ключа, как в package_summary."""
    S = _S()
    names = {str(k).split("/")[-1]: c for k, c in (doc.get("cases") or {}).items() if isinstance(c, dict)}
    planned = exp["plan_case_names"]
    without = [n for n in planned if (names.get(n) or {}).get("status") != "есть результаты"]
    mand = {n: (names.get(n) or {}).get("verdict") for n in exp["mandatory"]}
    no_verdict = [n for n, v in mand.items() if v not in (S.VERDICT_PASS, S.VERDICT_FAIL)]
    return dict(planned=len(planned), with_results=len(planned) - len(without), without_results=without,
                mandatory=mand, mandatory_without_verdict=no_verdict, complete=not without and not no_verdict)


def plan_change(doc: dict, exp: dict) -> str:
    """Почему не сошлась plan.sha256: изменился сам план (число кейсов, обязательные, имена посчитанных кейсов) или
    только байты файла (plan_check, estimate - пересборка make_jobs_l123.py после прогона v2)."""
    pl = doc.get("plan") or {}
    names = {str(k).split("/")[-1] for k in (doc.get("cases") or {})}
    extra = sorted(names - set(exp["plan_case_names"]))
    same = (pl.get("cases") == exp["plan_cases"] and sorted(pl.get("mandatory") or []) == sorted(exp["mandatory"])
            and not extra)
    if same:
        return ("число кейсов, обязательные кейсы и имена посчитанных кейсов те же: вероятно, файл пересобран после "
                "прогона v2 (make_jobs_l123.py без --only переписывает plan_check и estimate) - вернуть "
                f"{exp['plan_file']} из коммита, по которому считали v2 (git checkout <коммит> -- {exp['plan_file']}), "
                "или пересчитать вердикт sandiaD_check.py --plan")
    return (f"изменился план: кейсов {pl.get('cases')} -> {exp['plan_cases']}, обязательные {pl.get('mandatory')} -> "
            f"{exp['mandatory']}" + (f", посчитанных кейсов нет в плане: {extra[:5]}" if extra else "")
            + " - вердикт v2 по нынешнему плану нужен заново")


def validate(doc: dict, exp: dict) -> list:
    """Почему файл вердикта не годен (пусто - годен)."""
    S = _S()
    bad = []
    if doc.get("schema") != VERDICT_SCHEMA:
        bad.append(f"схема {doc.get('schema')!r}, нужна {VERDICT_SCHEMA}")
    if doc.get("status") != "сверено":
        bad.append(f"статус {doc.get('status')!r}, нужен «сверено» (данные TNF есть)")
    pl = doc.get("plan") or {}
    if pl.get("file") != exp["plan_file"]:
        bad.append(f"plan.file {pl.get('file')!r} - не пакет v2 ({exp['plan_file']})")
    elif pl.get("sha256") != exp["plan_sha256"]:
        bad.append(f"plan.sha256 {str(pl.get('sha256'))[:12]}... не равна sha256 {exp['plan_file']} этой копии "
                   f"({exp['plan_sha256'][:12]}...): вердикт посчитан по другой версии файла плана - "
                   + plan_change(doc, exp))
    cr = doc.get("criteria") or {}
    if exp["criteria_core_sha256"] != exp["criteria_ref_sha256"]:
        bad.append(f"суть критериев {exp['criteria_file']} ({exp['criteria_core_sha256'][:12]}...) не равна criteria_ref "
                   f"пакета v2 ({str(exp['criteria_ref_sha256'])[:12]}...)")
    if cr.get("sha256_core_stations_pass_if_then") != exp["criteria_core_sha256"]:
        bad.append("суть критериев в вердикте (sha256 stations, pass_if, then) не та, что записана до прогона")
    if cr.get("before_run") is not True:
        bad.append("criteria.before_run не true")
    code = (doc.get("code") or {}).get("sha256") or doc.get("code_hash")
    if code != exp["checker_sha256"]:
        bad.append(f"вердикт посчитан другим кодом сверки (code.sha256 {str(code)[:12]}..., {exp['checker']} этой копии - "
                   f"{exp['checker_sha256'][:12]}...): пересчитать sandiaD_check.py")
    pk = doc.get("package")
    cases = doc.get("cases")
    if not isinstance(pk, dict) or not isinstance(pk.get("L1_allowed"), bool) or not isinstance(cases, dict):
        bad.append("нет package.L1_allowed или cases")
        return bad
    pp = pk.get("plan")
    if not isinstance(pp, dict) or not isinstance(pp.get("complete"), bool):
        bad.append("нет package.plan.complete (полнота плана v2): вердикт посчитан без --plan jobs_calib_v2.json")
    elif (pl.get("file"), pl.get("sha256")) == (exp["plan_file"], exp["plan_sha256"]):  # иначе план уже не годен (выше)
        # второй способ: полнота плана по кейсам файла против записанной sandiaD_check.package_summary
        pc = plan_completeness(doc, exp)
        names = {str(k).split("/")[-1]: c for k, c in cases.items() if isinstance(c, dict)}
        rec_m = {n: (names[n].get("verdict") if n in names else "нет в собранных файлах") for n in exp["mandatory"]}
        got = (pp.get("planned"), pp.get("with_results"), pp.get("complete"), pp.get("mandatory"))
        want = (pc["planned"], pc["with_results"], not pc["without_results"], rec_m)
        if got != want:
            bad.append(f"полнота плана в вердикте (package.plan: кейсов {got[0]}, с результатами {got[1]}, complete "
                       f"{got[2]}, обязательные {got[3]}) не сходится с пересчётом по кейсам файла ({want[0]}, {want[1]}, "
                       f"{want[2]}, {want[3]})")
    again = S.package_verdict(cases)                      # второй способ: вердикт пакета по кейсам файла
    if (again["L1_allowed"], again.get("case_for_L1")) != (pk["L1_allowed"], pk.get("case_for_L1")):
        bad.append(f"пересчёт вердикта по кейсам ({again['verdict']}, {again.get('case_for_L1')}) не совпал с записанным "
                   f"({pk.get('verdict')}, {pk.get('case_for_L1')})")
    if pk["L1_allowed"]:
        if pk.get("verdict") != L1_ALLOWED:
            bad.append(f"L1_allowed true, но вердикт {pk.get('verdict')!r}")
        v = pk.get("variant_for_L1")
        if not isinstance(v, dict) or any(v.get(k) is None for k in ("C1", "comb", "chem")):
            bad.append("нет variant_for_L1 (C1, comb, chem) у разрешающего вердикта")
        c = cases.get(pk.get("case_for_L1")) or {}
        if c.get("verdict") != S.VERDICT_PASS or S.isat_undecided(c):
            bad.append(f"кейс для L1 {pk.get('case_for_L1')!r}: вердикт {c.get('verdict')!r}, пункты в допуске ISAT "
                       f"{S.isat_undecided(c)}")
    return bad


def plan_case_changes(plan_path: str | None = None, comb_cfd: str | None = None) -> dict:
    """Какие кейсы плана v2 L1 считает без правки шаблона: l1_changes(вариант кейса, шаблон comb_cfd.py) по каждому."""
    S = _S()
    from pathlib import Path
    pj = json.load(open(plan_path or os.path.join(REPO, PLAN_REL), encoding="utf-8"))
    tpl = S.l1_template(Path(comb_cfd)) if comb_cfd else S.l1_template()
    rows = []
    for c in (pj.get("plan") or {}).get("cases") or []:
        ch = S.l1_changes(dict(C1=c.get("C1"), comb=c.get("comb"), chem=c.get("chem")), tpl)
        rows.append(dict(case=c["case"], C1=c.get("C1"), mesh=c.get("mesh"), chem=c.get("chem"), comb=c.get("comb"),
                         mandatory=bool(c.get("mandatory")), control=bool(c.get("control")), L1_changes_needed=ch))
    return dict(template={k: tpl.get(k) for k in ("source", "RASModel", "C1", "C1_source", "comb", "chem",
                                                  "tabulation_tolerance", "initialSet")},
                ready_as_configured=[r["case"] for r in rows if not r["L1_changes_needed"]],
                need_changes=sum(1 for r in rows if r["L1_changes_needed"]), cases=rows)


def evaluate_v2(paths=None) -> dict:
    """Ворота L1 по вердикту v2 -> {code, status, reason, verdicts, ignored, template, L1_changes_needed, ...}."""
    S = _S()
    exp = expected()
    cands, ignored = load_candidates(paths)
    out = dict(schema=SCHEMA, generated_utc=_dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
               gate=dict(file=rel(__file__), sha256=sha256_file(os.path.abspath(__file__))), expected=exp,
               search=None if paths else rel(VERDICT_GLOB), ignored=ignored, verdicts=[], warnings=[])

    def done(code, reason=None, **kw):
        out.update(code=code, status=CODES[code], reason=reason, **kw)
        return out
    if not cands:
        return done(NO_VERDICT, "годных и негодных файлов вердикта v2 нет" + (f"; пропущены: {len(ignored)} (не v2)"
                                                                          if ignored else ""))
    good = []
    for c in cands:
        d = c.get("doc")
        probs = [f"не читается: {c['error']}"] if "error" in c else validate(d, exp)
        pk = (d or {}).get("package") or {}
        pp = pk.get("plan") or {}
        row = dict(file=c["file"], problems=probs, verdict=pk.get("verdict"), L1_allowed=pk.get("L1_allowed"),
                   case_for_L1=pk.get("case_for_L1"), variant_for_L1=pk.get("variant_for_L1"),
                   L1_changes_needed_recorded=pk.get("L1_changes_needed"), run_dirs=(d or {}).get("run_dirs"),
                   generated_utc=(d or {}).get("generated_utc"), plan_complete=pp.get("complete"),
                   plan_with_results=pp.get("with_results"), plan_planned=pp.get("planned"),
                   mandatory=pp.get("mandatory"), passing_cases=pk.get("passing_cases"),
                   passing_not_eligible_isat=pk.get("passing_not_eligible_isat"),
                   plan_recount=None if probs else plan_completeness(d, exp))
        out["verdicts"].append(row)
        if not probs:
            good.append(row)
    if len(good) < len(out["verdicts"]):
        bad = [r for r in out["verdicts"] if r["problems"]]
        return done(INVALID, "; ".join(f"{r['file']}: {', '.join(r['problems'])}" for r in bad))

    def short(r):
        pc = r["plan_recount"]
        return (f"{r['file']}: с результатами {pc['with_results']} из {pc['planned']}"
                + (f", без результатов {pc['without_results'][:5]}" + (" …" if len(pc["without_results"]) > 5 else "")
                   if pc["without_results"] else "")
                + (f", обязательные без вердикта: {pc['mandatory_without_verdict']}"
                   if pc["mandatory_without_verdict"] else ""))
    full = [r for r in good if r["plan_recount"]["complete"]]
    for r in good:
        if not r["plan_recount"]["complete"] and full:
            out["warnings"].append(f"не в счёт - план v2 посчитан не весь ({short(r)}); решает вердикт полного плана")
    if not full:
        return done(INCOMPLETE, "; ".join(short(r) for r in good))
    keys = {(r["L1_allowed"], r["case_for_L1"]) for r in full}
    if len(keys) > 1:
        return done(CONFLICT, "разные вердикты: " + "; ".join(f"{r['file']}: {r['verdict']} ({r['case_for_L1']})"
                                                            for r in full))
    r = full[0]
    if not r["L1_allowed"]:
        return done(NOT_ALLOWED, f"{r['file']}: {r['verdict']}")
    tpl = S.l1_template()
    ch = S.l1_changes(r["variant_for_L1"], tpl)
    out["template"] = {k: tpl.get(k) for k in ("source", "RASModel", "C1", "C1_source", "comb", "chem",
                                               "tabulation_tolerance", "initialSet")}
    out["L1_changes_needed"] = ch
    if ch:
        return done(TEMPLATE, f"кейс {r['case_for_L1']}: " + "; ".join(ch))
    return done(OK, f"кейс {r['case_for_L1']}, вариант {r['variant_for_L1']}")


# =========================================================================== план v3 (волна B)
def expected3() -> dict | None:
    """Что должен подтверждать годный вердикт v3 (по файлам этой копии); нет jobs_calib_v3b.json - None."""
    S = _S()
    plan_p = os.path.join(REPO, PLAN_V3_REL)
    if not os.path.exists(plan_p):
        return None
    pj = json.load(open(plan_p, encoding="utf-8"))
    jc = json.load(open(os.path.join(REPO, CRITERIA_REL), encoding="utf-8"))
    plan = pj.get("plan") or {}
    names = [c["case"] for c in plan.get("cases") or []]
    return dict(plan_file=PLAN_V3_REL, plan_sha256=sha256_file(plan_p), plan_cases=len(names), plan_case_names=names,
                mandatory=list(plan.get("mandatory") or []), plan_doc=pj, stage=pj.get("stage"),
                criteria_file=CRITERIA_REL, criteria_core_sha256=S.criteria_core_sha256(jc["criteria"]["sandiaD"]),
                criteria_ref_sha256=(pj.get("criteria_ref") or {}).get("sha256_core_stations_pass_if_then"),
                checker=rel(S.__file__), checker_sha256=S.code_hash(),
                checker3=CHECKER3_REL, checker3_sha256=sha256_file(os.path.join(REPO, CHECKER3_REL)))


def load_candidates3(paths=None) -> tuple:
    """Кандидаты v3: явные файлы схемы sandiaD_check/3 или все calib_aws/*/sandiaD_check3_results.json с plan.file
    jobs_calib_v3b.json (итог волны A - отбор, в счёт не идёт)."""
    explicit = paths is not None
    files = [os.path.abspath(p) for p in paths] if explicit else sorted(glob.glob(VERDICT_GLOB3))
    cands, ignored = [], []
    for p in files:
        try:
            d = json.load(open(p, encoding="utf-8"))
        except (OSError, ValueError) as ex:
            if explicit:
                cands.append(dict(file=rel(p), error=f"{type(ex).__name__}: {str(ex)[:200]}", explicit=True))
            else:
                ignored.append(dict(file=rel(p), reason=f"не читается: {type(ex).__name__}"))
            continue
        pf = (d.get("plan") or {}).get("file") if isinstance(d, dict) else None
        if pf != PLAN_V3_REL and not explicit:
            ignored.append(dict(file=rel(p), reason=f"не вердикт волны B v3 (plan.file {pf!r})"))
            continue
        cands.append(dict(file=rel(p), doc=d, explicit=explicit))
    return cands, ignored


def validate3(doc: dict, exp: dict | None) -> list:
    """Почему файл вердикта v3 не годен (пусто - годен)."""
    S, C3 = _S(), _C3()
    if exp is None:
        return [f"нет {PLAN_V3_REL} в этой копии"]
    bad = []
    if doc.get("schema") != VERDICT_SCHEMA3:
        bad.append(f"схема {doc.get('schema')!r}, нужна {VERDICT_SCHEMA3}")
    if doc.get("status") != "сверено":
        bad.append(f"статус {doc.get('status')!r}, нужен «сверено» (данные TNF есть)")
    if doc.get("stage") != "v3b" or exp.get("stage") != "v3b":
        bad.append(f"стадия {doc.get('stage')!r} (план {exp.get('stage')!r}), нужна v3b")
    pl = doc.get("plan") or {}
    if pl.get("file") != exp["plan_file"]:
        bad.append(f"plan.file {pl.get('file')!r} - не план v3b ({exp['plan_file']})")
    elif pl.get("sha256") != exp["plan_sha256"]:
        bad.append(f"plan.sha256 {str(pl.get('sha256'))[:12]}... не равна sha256 {exp['plan_file']} этой копии "
                   f"({exp['plan_sha256'][:12]}...) - " + plan_change(doc, exp))
    cr = doc.get("criteria") or {}
    if exp["criteria_core_sha256"] != exp["criteria_ref_sha256"]:
        bad.append(f"суть критериев {exp['criteria_file']} не равна criteria_ref плана v3b")
    if cr.get("sha256_core_stations_pass_if_then") != exp["criteria_core_sha256"]:
        bad.append("суть критериев в вердикте (sha256 stations, pass_if, then) не та, что записана до прогона")
    if cr.get("before_run") is not True:
        bad.append("criteria.before_run не true")
    code = (doc.get("code") or {}).get("sha256")
    if code != exp["checker_sha256"] or ((doc.get("checker_v2") or {}).get("sha256") != exp["checker_sha256"]):
        bad.append(f"вердикт посчитан другим sandiaD_check.py (code.sha256 {str(code)[:12]}..., в копии "
                   f"{exp['checker_sha256'][:12]}...)")
    if exp["checker_sha256"] != C3.CHECKER_V2_SHA256:
        bad.append(f"sandiaD_check.py этой копии ({exp['checker_sha256'][:12]}...) не тот, что у вердикта v2 "
                   f"({C3.CHECKER_V2_SHA256[:12]}...)")
    c3 = (doc.get("code3") or {}).get("sha256")
    if c3 != exp["checker3_sha256"]:
        bad.append(f"вердикт посчитан другим sandiaD_check3.py (code3.sha256 {str(c3)[:12]}..., в копии "
                   f"{exp['checker3_sha256'][:12]}...)")
    pk, cases = doc.get("package"), doc.get("cases")
    if not isinstance(pk, dict) or not isinstance(pk.get("L1_allowed"), bool) or not isinstance(cases, dict):
        bad.append("нет package.L1_allowed или cases")
        return bad
    pp = pk.get("plan")
    if not isinstance(pp, dict) or not isinstance(pp.get("complete"), bool):
        bad.append("нет package.plan.complete (полнота плана v3b)")
    elif (pl.get("file"), pl.get("sha256")) == (exp["plan_file"], exp["plan_sha256"]):
        pc = plan_completeness(doc, exp)
        if (pp.get("planned"), pp.get("with_results"), pp.get("complete")) != (pc["planned"], pc["with_results"],
                                                                              not pc["without_results"]):
            bad.append("полнота плана в вердикте не сходится с пересчётом по кейсам файла")
    mg = C3.mesh_gate(cases, exp["plan_doc"])                 # второй способ: ворота сетки и вердикт по кейсам файла
    again = C3.package_verdict3(cases, exp["plan_doc"], mg)
    if (again["L1_allowed"], again.get("case_for_L1"), bool(mg.get("ok"))) != (
            pk["L1_allowed"], pk.get("case_for_L1"), bool((pk.get("mesh_gate") or {}).get("ok"))):
        bad.append(f"пересчёт (ворота сетки {mg.get('ok')}, {again['verdict']}, {again.get('case_for_L1')}) не совпал с "
                   f"записанным ({(pk.get('mesh_gate') or {}).get('ok')}, {pk.get('verdict')}, {pk.get('case_for_L1')})")
    if pk["L1_allowed"]:
        v = pk.get("variant_for_L1")
        if not isinstance(v, dict) or any(v.get(k) is None for k in ("turb", "comb", "chem", "edc")):
            bad.append("нет variant_for_L1 (turb, comb, chem, edc) у разрешающего вердикта")
        c = cases.get(pk.get("case_for_L1")) or {}
        if c.get("verdict") != S.VERDICT_PASS or S.isat_undecided(c):
            bad.append(f"кейс для L1 {pk.get('case_for_L1')!r}: вердикт {c.get('verdict')!r}")
    return bad


def evaluate_v3(paths=None) -> dict | None:
    """Ворота по вердикту v3 -> итог как у evaluate_v2; кандидатов нет - None."""
    cands, ignored = load_candidates3(paths)
    if not cands:
        return None
    exp = expected3()
    out = dict(plan="v3", ignored=ignored, verdicts=[], warnings=[], expected=None if exp is None else {
        k: v for k, v in exp.items() if k != "plan_doc"})

    def done(code, reason=None, **kw):
        out.update(code=code, status=CODES[code].replace("Sandia D v2", "Sandia D v3"), reason=reason, **kw)
        return out
    good = []
    for c in cands:
        d = c.get("doc")
        probs = [f"не читается: {c['error']}"] if "error" in c else validate3(d, exp)
        pk = (d or {}).get("package") or {}
        row = dict(file=c["file"], problems=probs, verdict=pk.get("verdict"), L1_allowed=pk.get("L1_allowed"),
                   case_for_L1=pk.get("case_for_L1"), variant_for_L1=pk.get("variant_for_L1"),
                   mesh_gate=pk.get("mesh_gate"), plan_recount=None if probs else plan_completeness(d, exp))
        out["verdicts"].append(row)
        if not probs:
            good.append(row)
    if len(good) < len(out["verdicts"]):
        return done(INVALID, "; ".join(f"{r['file']}: {', '.join(r['problems'])}" for r in out["verdicts"]
                                       if r["problems"]))
    full = [r for r in good if r["plan_recount"]["complete"]]
    if not full:
        return done(INCOMPLETE, "план v3b посчитан не весь: " + "; ".join(
            f"{r['file']}: без результатов {r['plan_recount']['without_results'][:5]}" for r in good))
    if len({(r["L1_allowed"], r["case_for_L1"]) for r in full}) > 1:
        return done(CONFLICT, "разные вердикты v3: " + "; ".join(f"{r['file']}: {r['verdict']}" for r in full))
    r = full[0]
    if not r["L1_allowed"]:
        mg = r["mesh_gate"] or {}
        return done(NOT_ALLOWED, f"{r['file']}: {r['verdict']}" + ("" if mg.get("ok") else
                                                                    f"; mesh_gate: {mg.get('reason')}"))
    C3 = _C3()
    tpl = C3.l1_template3()
    ch = C3.l1_changes3(r["variant_for_L1"], tpl)
    out["template"] = {k: tpl.get(k) for k in ("source", "RASModel", "C1", "comb", "chem", "EDC_version", "pope")}
    out["L1_changes_needed"] = ch
    if ch:
        return done(TEMPLATE, f"кейс {r['case_for_L1']}: " + "; ".join(ch))
    return done(OK, f"кейс {r['case_for_L1']}, вариант {r['variant_for_L1']}")


def evaluate(paths=None) -> dict:
    """Ворота L1: решает самый новый план с действующим вердиктом (v3, затем v2); итог v2 - прежний."""
    p2 = p3 = None
    if paths:
        p2, p3 = [], []
        for p in paths:
            try:
                sch = json.load(open(p, encoding="utf-8")).get("schema")
            except (OSError, ValueError, AttributeError):
                sch = None
            (p3 if sch == VERDICT_SCHEMA3 else p2).append(p)
    v3 = evaluate_v3(p3) if (p3 or not paths) else None
    if v3 is not None and v3["code"] in (OK, NOT_ALLOWED, TEMPLATE):
        out = dict(schema=SCHEMA, generated_utc=_dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                   gate=dict(file=rel(__file__), sha256=sha256_file(os.path.abspath(__file__))),
                   search=None if paths else rel(VERDICT_GLOB3), **v3)
        return out
    out = evaluate_v2(p2 if paths else None)
    if v3 is not None:
        out["warnings"].append(f"вердикт v3 не действует (код {v3['code']}: {v3.get('reason')}) - решает v2")
        out["v3_state"] = {k: v3.get(k) for k in ("code", "status", "reason", "ignored")}
    out["plan"] = "v2"
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--verdict", action="append", default=None,
                    help="файл вердикта sandiaD_check.py пакета v2 или sandiaD_check3.py волны B v3 (можно несколько); "
                         "по умолчанию - поиск в calib_aws/")
    ap.add_argument("--out", help="JSON итога ворот (на машине - $GTU_OUT/_l1_gate.json)")
    a = ap.parse_args(argv)
    res = evaluate(a.verdict)
    if a.out:
        os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
        with open(a.out, "w", encoding="utf-8") as f:
            json.dump(res, f, ensure_ascii=False, indent=1, default=str)
    print(f"[l1_gate] код {res['code']}: {res['status']}" + (f" - {res['reason']}" if res.get("reason") else ""))
    for w in res["warnings"]:
        print(f"[l1_gate] внимание: {w}")
    return res["code"]


if __name__ == "__main__":
    sys.exit(main())
