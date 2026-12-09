"""Пакет AWS: плотная сетка промежуточных давлений для колёс r01_j131_c1 и r25_j1018_c1 пробы 6fe6.

Основа - routes/gtu/market/su2_midpoints_jobs.json (две точки p115 и p105 на снимке a6fd3585, 14 из 64 ядер).
Здесь та же постановка (снимок кода, сетка, критерии v3.2, np 7, лимиты времени по колесу), но 9 точек на одной
c7a.16xlarge (63 MPI-процесса из 64): интервалы, где по l3_v3_probe2_flow_bound.json лежит граница успеха
(r01 - pfrac 1,10...1,20, 342,7...373,9 кПа; r25 - 1,00...1,10, 347,9...382,7 кПа), делятся шагом 0,02 и
содержат обе исходные точки. Каждая точка - отдельный процесс pack со своей папкой вывода; итог проверяется
тем же блоком, что в основе.

    python3 routes/gtu/funnel/make_jobs_su2_midgrid.py            # пишет файл задач
    python3 routes/gtu/funnel/make_jobs_su2_midgrid.py --check    # файл совпадает с генерацией
"""
import argparse
import copy
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
BASE = os.path.join(ROOT, "routes", "gtu", "market", "su2_midpoints_jobs.json")
OUT = os.path.join(HERE, "aws", "l3_v3", "jobs_su2_midgrid_6fe6.json")

# колесо -> (число узлов сетки, лимит времени точки, с; давления как доля базового)
WHEELS = {
    "r01_j131_c1": (181814, 7560, (1.12, 1.14, 1.15, 1.16, 1.18)),
    "r25_j1018_c1": (164028, 6900, (1.02, 1.04, 1.05, 1.08)),
}
NP = 7
CASES = "routes/gtu/funnel/aws/l3_v3/l3_cases_KV-3_m3900_choke.json"
CASES_SHA = "b336ff7103a1618fdaa713407d26c7707c205e434838ff83dd218f71b3ca8a44"
SETUP = "routes/gtu/platform/su2/su2_v3_verdict.json"
SETUP_SHA = "bfe2b87ca567c94aacf99dc0be6a21ae3717d2af7bd9bfec3b3a3db122d374b6"


def label(pf):
    return "p%03d" % round(pf * 100)


def command(points):
    head = [
        "set -eu",
        'export PATH="/opt/venv/bin:/opt/su2/bin:$PATH" SU2_RUN=/opt/su2/bin PYTHONDONTWRITEBYTECODE=1',
        "export OMPI_MCA_btl_vader_single_copy_mechanism=none OMPI_MCA_osc=^ucx",
        "export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1",
        "W=/tmp/gtu_midgrid",
        'mkdir -p "$W"',
    ]
    body, waits = [], []
    for i, (st, pf, nodes, tl) in enumerate(points):
        d = f"{st}_{label(pf)}"
        body += [
            f'mkdir -p "$GTU_OUT/{d}"',
            f"python routes/gtu/platform/su2/l3_line.py pack --cases {CASES} --cases-sha {CASES_SHA} --setup {SETUP} "
            f"--setup-sha {SETUP_SHA} --stage {st} --pfracs {pf:.2f} --np {NP} --time-limit {tl} --job-max-min 180 "
            f'--su2-src /opt/SU2-src --work "$W/{d}" --out "$GTU_OUT/{d}" > "$GTU_OUT/{d}"/pack.out 2>&1 &',
            f"pid_{i}=$!",
        ]
        waits.append(f'wait "$pid_{i}" || rc=1')
    spec = ", ".join(f"('{st}_{label(pf)}','{st}','{label(pf)}',{pf:.2f},{nodes})" for st, pf, nodes, _ in points)
    verify = [
        "python - \"$GTU_OUT\" <<'PYVERIFY'",
        "import json, math, sys",
        "from pathlib import Path",
        "root = Path(sys.argv[1])",
        "bad = []",
        f"for d, wheel, label, load, nodes in [{spec}]:",
        "    p = root / d",
        "    try:",
        "        point = json.loads((p / label / 'l3_point.json').read_text())",
        "        pack = json.loads((p / 'l3_pack_summary.json').read_text())",
        "        if pack['mesh_info']['NPOIN'] != nodes or pack['pfracs'] != [load]:",
        "            raise ValueError('unexpected mesh or pressure')",
        "        if point['stage'] != wheel or point['pfrac'] != load or point['criteria_version'] != 'v3.2' or point['verdict_v32'] == 'error':",
        "            raise ValueError('no usable v3.2 point record')",
        "        if not math.isclose(point['imb_tol'], 0.0166, rel_tol=0, abs_tol=1e-12):",
        "            raise ValueError('unexpected imbalance threshold')",
        "        print(d, point['p_out_Pa'], point['m_wheel'], point['verdict_v32'])",
        "    except Exception as e:",
        "        bad.append(f'{d}: {e}')",
        "if bad:",
        "    raise SystemExit('; '.join(bad))",
        "PYVERIFY",
    ]
    # rc копит сбои всех точек: одна упавшая точка не прячет остальные, итог - ненулевой код
    return "\n".join(head + body + ["rc=0"] + waits + verify + ['test "$rc" = 0'])


def build():
    base = json.load(open(BASE, encoding="utf-8"))
    doc = copy.deepcopy(base)
    points = [(st, pf, nodes, tl) for st, (nodes, tl, pfs) in WHEELS.items() for pf in pfs]
    assert len(points) * NP <= 64, "больше 64 MPI-процессов на c7a.16xlarge"
    old = {(p["stage"], p["pfrac"]): p for p in base["input"]["points"]}
    doc["_comment"] = ("Плотная сетка промежуточных давлений для диагностики расхода пробы 6fe6: 9 точек на одной машине "
                       "(63 MPI-процесса). Основа и постановка - routes/gtu/market/su2_midpoints_jobs.json; генератор - "
                       "routes/gtu/funnel/make_jobs_su2_midgrid.py. Автозапуска нет.")
    doc["input"]["base_jobs"] = "routes/gtu/market/su2_midpoints_jobs.json"
    doc["input"]["points"] = []
    for st, pf, nodes, tl in points:
        o = old.get((st, round(pf, 2)))
        doc["input"]["points"].append(dict(stage=st, pfrac=round(pf, 2), np=NP, iter_cap=15000, time_limit_s=tl,
                                           mesh_nodes=nodes, out_dir=f"{st}_{label(pf)}",
                                           **({k: o[k] for k in ("p_base_target_Pa", "strategy_sha256", "mesh_md5")} if o else {})))
    doc["input"]["fingerprints_note"] = ("mesh_md5 и strategy_sha256 - только у двух точек основы (локальная подготовка); "
                                         "у остальных сетка того же колеса, число узлов проверяется блоком итога")
    job = dict(base["jobs"][0])
    job["name"] = "su2-l3-midgrid-6fe6"
    job["command"] = command(points)
    doc["jobs"] = [job]
    for k in ("plan_command", "rights_check_command"):
        doc[k] = base[k].replace("routes/gtu/market/su2_midpoints_jobs.json", os.path.relpath(OUT, ROOT))
    rl = doc["runtime_limits"]
    rl["rationale"] = ("Одна c7a.16xlarge: 9 независимых процессов pack по 7 MPI (63 из 64 ядер), лимиты точки 7560 с (r01) "
                       "и 6900 с (r25), как в основе. Нагрузка на память выше, чем при 14 процессах основы: точка, не "
                       "дошедшая до предела итераций за лимит, получает вердикт по своей истории, а не ошибку.")
    rl.pop("offline_estimate", None)
    return doc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    text = json.dumps(build(), ensure_ascii=False, indent=1) + "\n"
    if a.check:
        ok = os.path.exists(OUT) and open(OUT, encoding="utf-8").read() == text
        print("✓ совпадает" if ok else "✗ файл задач устарел")
        sys.exit(0 if ok else 1)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    open(OUT, "w", encoding="utf-8").write(text)
    print(OUT)


if __name__ == "__main__":
    main()
