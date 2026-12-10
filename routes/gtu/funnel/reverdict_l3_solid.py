"""Вердикт 3D L3 цельных колёс компрессора с поправкой Ламе на ложное отверстие - справочно, сторона воронки (код fea_mass закреплён
sha256 в файлах задач живых прогонов, его post3d.verdict не меняется).

Зачем (проверка L1 v3.5 09.12.2026, l1_calib_3d.json l3_gate): правило текучести ступицы v3.5 калибровано по yr_3D цельных колёс
с поправкой Ламе (calib_l1_from_3d.ARTIFACTS bore_edge), а вердикт 3D L3 (post3d.verdict, CRIT yield_ratio_max = 1) судит сырой
yr - с ложным технологическим отверстием сетки 3D. Цельное колесо на пределе правила v3.5 в 3D даст yr = множитель Ламе (1,058-1,089)
и отказ L3. Этот скрипт - вариант a согласования (l3_gate.options): тот же вердикт post3d по копии детали, в которой пик ступицы у
ложного отверстия поправлен той же таблицей и той же формулой, что калибровка. Решение l3_gate 10.12.2026 - вариант c (принято как
рекомендованное: у цельных колёс правило L1 в базе сырого yr), поэтому вердикт L3 по-прежнему - post3d итога 3D, а этот файл -
справочно (APPLIED_TO_L3 = False; вариант a потребовал бы применять его в отборе L3 - calib_l1_from_3d.l3_gate_problems).

Для каждой детали «колесо компрессора» с bore == core итогов 3D:
  * пометки - calib_l1_from_3d.artifact_flags (та же таблица ARTIFACTS); применяется только поправка bore_edge (Ламе по Мизесу в
    точке наибольшего yield_ratio_avg ступицы): yield_ratio_avg и yield_ratio_node ступицы шага 100 % делятся на множитель;
    поправка на сетку fine не применяется - вердикт, как post3d, по сетке base;
  * yield_ratio_avg_max и yield_ratio_node_max шага 100 % - наибольшее по областям после поправки;
  * вердикт - post3d.verdict (тот же код) по исправленной копии; рядом - post3d.verdict по сырым числам (должен совпасть с
    записанным в итоге, иначе итог посчитан другим кодом - пометка);
  * одна и та же деталь двух итогов (тот же отпечаток входа 3D calib_l1_from_3d.input_fp - как дедупликация калибровки) пишется
    один раз как деталь, у повтора - поле duplicate_of (первая по порядку файлов); счёт деталей (n_distinct, n_changed) - по разным.
Остальные детали (колёса со стяжкой, турбина, диски) не трогаются. Вариант целиком здесь не судится: в нём есть и другие детали.

  python3 routes/gtu/funnel/reverdict_l3_solid.py      # итоги bfd5 и ef60 -> routes/gtu/funnel/reverdict_l3_solid_KV-3.json
"""
import argparse
import copy
import datetime
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(GTU))
for p in (HERE, os.path.join(GTU, "fea_mass")):
    if p not in sys.path:
        sys.path.insert(0, p)
import calib_l1_from_3d as CB    # noqa: E402
import post3d as Q               # noqa: E402  (fea_mass, только чтение)

OUT = "routes/gtu/funnel/reverdict_l3_solid_KV-3.json"
FIX = "bore_edge"                # применяемая поправка таблицы ARTIFACTS
# вердикт L3 цельных колёс с поправкой Ламе применяется в отборе L3 воронки (вариант a решения l3_gate): нет - L3 судит сырой yr
# post3d (решение 10.12.2026 - вариант c); True - только вместе с кодом отбора L3, который берёт вердикт этого скрипта
APPLIED_TO_L3 = False


def corrected_part(part, conv=None):
    """(копия детали с поправкой Ламе пика ступицы шага 100 %, множитель или None). Нет пометки bore_edge - (None, None)"""
    st = CB._step100(part)
    if not st or "hub" not in (st.get("regions") or {}):
        return None, None
    flags = CB.artifact_flags(part.get("mesh") or {}, st["regions"], conv=conv)
    f = next((x for x in flags if x["code"] == FIX), None)
    if f is None:
        return None, None
    k = float(f["factor"])
    q = copy.deepcopy(part)
    s100 = CB._step100(q)
    h = s100["regions"]["hub"]
    for key in ("yield_ratio_avg", "yield_ratio_node"):
        if h.get(key) is not None:
            h[key] = float(h[key]) / k
    for key, rk in (("yield_ratio_avg_max", "yield_ratio_avg"), ("yield_ratio_node_max", "yield_ratio_node")):
        vals = [float(r[rk]) for r in s100["regions"].values() if r.get(rk) is not None]
        if vals:
            s100[key] = max(vals)
    return q, k


def _first_is_100(part):
    """post3d.verdict судит первый шаг статики как 100 % - проверка, что это так"""
    steps = (part.get("static") or {}).get("steps") or []
    return bool(steps) and abs(float(steps[0].get("rpm_frac", 0.0)) - 1.0) < 1e-9


def reverdict(results_paths):
    rows, sources, seen = [], [], {}
    for p in results_paths:
        doc = CB._load(p)
        cf, variants = CB._doc_parts(doc)
        run = CB._run_label(cf) if cf else os.path.basename(p)
        sources.append(dict(file=CB._rel(p), sha256=CB._sha(p), code_sha_fea_mass=doc.get("code_sha"), run=run))
        for v in variants:
            conv = v.get("conv") or {}
            for part in v.get("parts") or []:
                if part.get("role") != "comp" or part.get("kind") != "wheel" or (part.get("mesh") or {}).get("bore") != "core":
                    continue
                if part.get("status", "ok") != "ok" or not _first_is_100(part):
                    continue
                q, k = corrected_part(part, conv.get(part["id"]) or {})
                v_raw, h_raw, s_raw = Q.verdict(part)
                s100 = CB._step100(part)
                fp = CB.input_fp(part, doc.get("code_sha"))         # отпечаток входа 3D - как дедупликация калибровки
                name = f"{run}:{v.get('key')}/{part['id']}"
                row = dict(run=run, key=v.get("key"), j=v.get("j"), part=part["id"], alloy=part.get("alloy"), input_fp=fp,
                           duplicate_of=seen.get(fp),
                           verdict_recorded=part.get("verdict"), verdict_raw_now=v_raw, same_as_recorded=v_raw == part.get("verdict"),
                           yr_hub_raw=s100["regions"]["hub"].get("yield_ratio_avg"), yr_max_raw=s100.get("yield_ratio_avg_max"),
                           hub_at_r_r2=CB._r(float(CB._at(s100["regions"]["hub"], "yield_at")["r"]) / float(part["mesh"]["r2"]), 4),
                           lame_factor=k, reasons_hard_raw=h_raw, reasons_soft_raw=s_raw)
                if q is None:
                    row.update(verdict_corrected=v_raw, note="нет пометки bore_edge - поправки нет")
                else:
                    v_c, h_c, s_c = Q.verdict(q)
                    qs = CB._step100(q)
                    row.update(yr_hub_corrected=CB._r(qs["regions"]["hub"]["yield_ratio_avg"]),
                               yr_max_corrected=CB._r(qs["yield_ratio_avg_max"]), verdict_corrected=v_c, reasons_hard_corrected=h_c,
                               reasons_soft_corrected=s_c, changed=v_c != v_raw)
                seen.setdefault(fp, name)
                rows.append(row)
    return rows, sources


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--results", nargs="*", default=list(CB.DEFAULT_RESULTS), help="итоги 3D (относительно корня репозитория)")
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args(argv)
    paths = [os.path.join(REPO, p) if not os.path.isabs(p) else p for p in a.results]
    rows, sources = reverdict(paths)
    dist = [r for r in rows if not r.get("duplicate_of")]
    ch = [r for r in dist if r.get("changed")]
    doc = dict(title="Вердикт 3D L3 цельных колёс компрессора с поправкой Ламе на ложное отверстие (справочно)",
               date=datetime.date.today().isoformat(),
               status="справочно: вердикт L3 по-прежнему - post3d.verdict итога 3D (сырой yr); решение l3_gate 10.12.2026 - вариант c "
                      "(принято как рекомендованное: у цельных колёс правило L1 в базе сырого yr), этот вердикт - вариант a, в отборе "
                      "L3 не применяется (APPLIED_TO_L3 = False)",
               applied_to_l3=APPLIED_TO_L3,
               method=__doc__.split("\n\n")[2].replace("\n", " "),
               correction=dict(code=FIX, formula=CB.CORRECTIONS["lame_mises"][1],
                               artifact=next(x["text"] for x in CB.ARTIFACTS if x["code"] == FIX)),
               criteria=dict(Q.CRIT), n_parts=len(rows), n_distinct=len(dist), n_duplicates=len(rows) - len(dist),
               duplicates=[dict(part=f"{r['run']}:{r['key']}/{r['part']}", duplicate_of=r["duplicate_of"], input_fp=r["input_fp"])
                           for r in rows if r.get("duplicate_of")],
               n_corrected=sum(1 for r in dist if r.get("lame_factor")),
               n_changed=len(ch), changed=[dict(run=r["run"], key=r["key"], part=r["part"], was=r["verdict_raw_now"],
                                                now=r["verdict_corrected"]) for r in ch],
               n_raw_differs_from_recorded=sum(1 for r in rows if not r["same_as_recorded"]),
               count_note=("n_parts - перечислено деталей (обоих итогов); n_distinct - разных по отпечатку входа 3D (input_fp, как "
                           "калибровка); n_corrected и n_changed - по разным; повтор - поле duplicate_of"),
               parts=rows, sources=sources,
               code=[dict(file=f, sha256=CB._sha(os.path.join(REPO, f))) for f in (
                   "routes/gtu/funnel/reverdict_l3_solid.py", "routes/gtu/funnel/calib_l1_from_3d.py", "routes/gtu/fea_mass/post3d.py")])
    path = os.path.join(REPO, a.out) if not os.path.isabs(a.out) else a.out
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
        fh.write("\n")
    for r in rows:
        print(f"{r['run']}:{r['key']}/{r['part']} {r['alloy']}: yr ступицы {r['yr_hub_raw']} -> {r.get('yr_hub_corrected')} "
              f"(Ламе {r['lame_factor']}), вердикт {r['verdict_raw_now']} -> {r['verdict_corrected']}")
    print(f"деталей {doc['n_parts']} (разных {doc['n_distinct']}), с поправкой {doc['n_corrected']}, вердикт сменился у {doc['n_changed']}; "
          f"сырой вердикт не совпал с записанным у {doc['n_raw_differs_from_recorded']}")
    print("->", CB._rel(path))
    return 0


if __name__ == "__main__":
    sys.exit(main())
