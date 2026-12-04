#!/usr/bin/env python3
"""Проверка в CalculiX предела AN² рабочей лопатки 1-й ступени из монокристалла (v2.3, ветка «с запасом», профиль «sc»).

Таблица предела - blocks/turbine.sc_an2_table: AN², при котором напряжение в корне strength_l1.blade_root(ρ SC, AN²) равно длительной
прочности за 25 000 ч по кривой вердикта («минимальная ×2») по кривой IN-713C со сдвигом монокристалла (оценка). blade_root - это
K_T·ρ·AN²·π/1800 с K_T, откалиброванным по одной лопатке frame3 (последняя ступень turb3: отношение втулки к периферии 0,60, сужение
площади 0,40; AN² - по выходному сечению). Лопатка 1-й ступени короче (втулка/периферия 0,75-0,90) и иначе сужается - K_T у неё
другой, поэтому предел таблицы проверяется расчётом: стержень лопатки с плотностью монокристалла 8700 (make_model.MAT['SC']) в
CalculiX - тот же метод, что frame3_fea.blade_bar_ccx (C3D20R, *DLOAD CENTRIF, две сетки и экстраполяция Ричардсона), по сетке
геометрий HUB_TIP × TAPER и опорной геометрии frame3 (REF) на каждой строке таблицы. AN² стержня - по его сечению (постоянная
высота), поэтому сравнивается не K_T модели, а поправка формы K_T(геометрия) / K_T(frame3) при одном определении AN²; разница
определений AN² (выходное сечение против среднего - расширение проточной части) в стержне не видна. Итог случая: σ в корне по
CalculiX и по модели, K_T по CalculiX и модели; после слияния - предел AN² с поправкой формы AN²_lim · K_T(frame3) / K_T(геометрия).
Что не проверяется: полое охлаждаемое перо, анизотропия монокристалла (на среднее напряжение в корне статически определимого
стержня модуль упругости не влияет), концентрация у отверстий охлаждения, замок - нужна трёхмерная модель по чертежу.

Задание AWS собирается командой build ПОСЛЕ коммита кода v2.3 (раннер клонирует ветку; первая строка задачи сверяет отпечаток
таблицы с записанным и выходит с кодом 3 при несовпадении). Расчёт лёгкий (стержни - секунды), задание - по правилу «всё тяжёлое на
AWS» и дробления не меньше 10 частей; локально - run --cases для самопроверки.

  python3 make_jobs_sc_an2.py cases                                    # случаи и отпечаток таблицы (без ccx)
  python3 make_jobs_sc_an2.py build [--parts 10]                      # -> jobs_sc_an2.json (после коммита)
  python3 make_jobs_sc_an2.py run --part K --n-parts N --out DIR      # часть K: стержни в ccx -> DIR/sc_an2_part_K.json
  python3 make_jobs_sc_an2.py run --cases 0,13 --out DIR              # выбранные случаи (самопроверка)
  python3 make_jobs_sc_an2.py merge --in DIR --n-parts N [--write]    # полнота частей -> sc_an2_ccx_results.json
"""
import argparse
import glob
import hashlib
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
GTU = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(GTU))
REL = "routes/gtu/process"
if HERE not in sys.path:
    sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(GTU, "frame3"))
from blocks import _track as T  # noqa: E402
from blocks import turbine as TURB  # noqa: E402

OUT_JOBS = os.path.join(HERE, "jobs_sc_an2.json")
OUT_RES = os.path.join(HERE, "sc_an2_ccx_results.json")
BRANCH = "claude/lucid-allen-yvps5d"
HUB_TIP = (0.75, 0.82, 0.90)    # отношение радиусов втулки и периферии 1-й ступени (оценка: короткая лопатка первой ступени)
TAPER = (0.4, 0.6, 0.8)         # сужение площади сечения от корня к периферии (0,4 - как frame3 turb3; полое перо - больше, оценка)
R_TIP = 0.30                    # м, радиус периферии стержня (на σ в корне при заданном AN² и форме не влияет - только масштаб)
A_ROOT_MM2 = 300.0              # мм², площадь корня (на среднее σ не влияет: нагрузка и площадь линейны по ней)
REF = ("frame3", None, 0.4)     # опорная геометрия: frame3 turb3 (втулка/периферия - из frame3_fea_results.json, сужение 0,40)
NX = 40                         # элементов по высоте (и 2·NX - вторая сетка, Ричардсон: frame3_fea.blade_bar_ccx)
SETUP = ["apt-get update -q",
         "apt-get install -y -q --no-install-recommends calculix-ccx python3 python3-venv python3-pip",
         "python3 -m venv /opt/evo",
         "/opt/evo/bin/pip install -q numpy==2.5.3 scipy==1.18.1"]
DEFAULTS = dict(instance_type="c7a.16xlarge", fallback_types=["c7i.16xlarge"], image="al2023", disk_gb=30)


def table():
    """таблица предела AN² монокристалла (кривая вердикта по переключателю V23['life_x2']) и её отпечаток"""
    tb = TURB.sc_an2_table()
    key = dict(rows=tb["rows"], life_h=tb["life_h"], life_factor=tb["life_factor"], rho=tb["rho"], dT_K=tb["dT_K"],
               K_T=round(T.ST().k_taper()[0], 9))
    h = hashlib.sha256(json.dumps(key, sort_keys=True, ensure_ascii=False).encode("utf-8")).hexdigest()[:16]
    return tb, h


def ref_hub_tip():
    g = T.ST()._data()["f3"]["parts"]["turb3"]["geometry"]
    return round(g["r_hub_m"] / g["r_tip_m"], 4)


def cases():
    """случаи: строка таблицы × (отношение втулка/периферия × сужение + опорная геометрия frame3); номер - порядковый (разбиение
    на части - по номеру)"""
    tb, _ = table()
    geos = [(None, ht, tau) for ht in HUB_TIP for tau in TAPER] + [(REF[0], ref_hub_tip(), REF[2])]
    out = []
    for row in tb["rows"]:
        for ref, ht, tau in geos:
            r_h = R_TIP * ht
            AN2 = row["AN2"]
            N = math.sqrt(AN2 / (math.pi * (R_TIP ** 2 - r_h ** 2)))
            out.append(dict(i=len(out), T_metal_C=row["T_metal_C"], AN2_lim=AN2, sigma_lim_MPa=row["sigma_MPa"],
                            extrapolated=row["extrapolated"], hub_tip=ht, taper=tau, ref=ref, rpm=N,
                            g=dict(r_hub_m=r_h, h_airfoil_m=R_TIP - r_h, taper=tau, A_root_mm2=A_ROOT_MM2)))
    return out


def part_cases(part, n_parts):
    cs = cases()
    if not (1 <= n_parts <= len(cs)) or not 0 <= part < n_parts:
        raise SystemExit(f"часть {part} из {n_parts}: нужно 0 <= часть < частей <= {len(cs)}")
    return cs[part * len(cs) // n_parts:(part + 1) * len(cs) // n_parts]


def run_case(c, wd):
    """стержень лопатки в ccx (frame3_fea.blade_bar_ccx: две сетки, Ричардсон) с плотностью монокристалла"""
    import frame3_fea as F3
    ST, MK = T.ST(), T.MK()
    m = ST._data()["mats"]["in713c"]
    rho = MK.rho("SC", 8700.0)
    mat = dict(density=rho, nu=m["nu"], E_GPa=m["E_GPa"])     # модуль - IN-713C (на среднее σ в корне не влияет)
    r = F3.blade_bar_ccx(c["g"], mat, c["rpm"], wd, nx=NX)
    s_fe = r["sigma_root_fe_richardson_MPa"]
    s_mod = ST.blade_root(rho, c["AN2_lim"])
    unit = rho * c["AN2_lim"] * math.pi / 1800 / 1e6
    return dict({k: v for k, v in c.items() if k != "g"}, geometry=c["g"], rho=rho, sigma_fe_MPa=round(s_fe, 3),
                sigma_formula_MPa=round(r["sigma_root_formula_MPa"], 3), sigma_model_MPa=round(s_mod, 3),
                K_T_fe=round(s_fe / unit, 5), K_T_model=round(s_mod / unit, 5), dev_model=round(s_mod / s_fe - 1.0, 5),
                dev_fe_formula=round(r["dev"], 6), AN2_lim_fe=round(c["AN2_lim"] * s_mod / s_fe, -4),
                meshes=[dict(nx=q["nx"], sigma_root_MPa=round(q["sigma_root_MPa"], 3)) for q in r["meshes"]])


def cmd_run(a):
    tb, h = table()
    sel = [cases()[int(i)] for i in a.cases.split(",")] if a.cases else part_cases(a.part, a.n_parts)
    os.makedirs(a.out, exist_ok=True)
    rows, t0 = [], time.time()
    for c in sel:
        rows.append(run_case(c, os.path.join(a.out, f"ccx_{c['i']:03d}")))
        print(f"[sc_an2] случай {c['i']}: T {c['T_metal_C']:.0f} °C, втулка/периферия {c['hub_tip']}, сужение {c['taper']}: "
              f"K_T ccx {rows[-1]['K_T_fe']}, модели {rows[-1]['K_T_model']}", flush=True)
    doc = dict(kind="sc_an2_part", part=a.part, n_parts=a.n_parts, cases_sel=a.cases or None, table_hash=h, n_cases=len(cases()),
               rows=rows, wall_s=round(time.time() - t0, 1), curve=tb["curve"])
    name = f"sc_an2_part_{a.part:03d}.json" if not a.cases else "sc_an2_cases.json"
    with open(os.path.join(a.out, name), "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, indent=1)
    return 0


def cmd_merge(a):
    tb, h = table()
    files = sorted(glob.glob(os.path.join(a.inp, "**", "sc_an2_part_*.json"), recursive=True))
    parts, rows = {}, {}
    for p in files:
        d = json.load(open(p, encoding="utf-8"))
        if d["table_hash"] != h or d["n_parts"] != a.n_parts:
            raise SystemExit(f"{p}: другая таблица ({d['table_hash']} против {h}) или число частей ({d['n_parts']})")
        if d["part"] in parts:
            raise SystemExit(f"часть {d['part']} дважды: {parts[d['part']]} и {p}")
        parts[d["part"]] = p
        rows.update({r["i"]: r for r in d["rows"]})
    miss = sorted(set(range(a.n_parts)) - set(parts))
    if miss or len(rows) != len(cases()):
        raise SystemExit(f"неполно: нет частей {miss}, случаев {len(rows)} из {len(cases())}")
    R = [rows[i] for i in sorted(rows)]
    kref = [r["K_T_fe"] for r in R if r.get("ref")]
    k_ref = sum(kref) / len(kref)
    by_geo = {}
    for r in R:
        r["shape_factor"] = round(r["K_T_fe"] / k_ref, 5)                     # σ при равном AN² относительно геометрии frame3
        r["AN2_lim_shape"] = round(r["AN2_lim"] / r["shape_factor"], -4)      # предел таблицы с поправкой формы
        by_geo.setdefault(f"{r['hub_tip']}/{r['taper']}" + (" frame3" if r.get("ref") else ""), []).append(r["shape_factor"])
    doc = dict(title="Предел AN² монокристаллической лопатки 1-й ступени: проверка CalculiX (v2.3)", table_hash=h, curve=tb["curve"],
               status="расчёт CalculiX стержня лопатки (оценка формы: полое перо, анизотропия и замок не учтены)",
               basis=tb["basis"], K_T_model=R[0]["K_T_model"], K_T_fe_ref=round(k_ref, 5),
               shape_factor_by_geometry={k: [min(v), max(v)] for k, v in by_geo.items()},
               rows=R, source=f"make_jobs_sc_an2.py merge, части {a.n_parts}" + (f"; {a.where}" if a.where else ""),
               ccx=_ccx_version())
    print(json.dumps({k: doc[k] for k in ("table_hash", "K_T_model", "K_T_fe_ref", "shape_factor_by_geometry")}, ensure_ascii=False, indent=1))
    if a.write:
        with open(OUT_RES, "w", encoding="utf-8") as f:
            json.dump(doc, f, ensure_ascii=False, indent=1)
        print("->", os.path.relpath(OUT_RES, REPO))
    return 0


def _ccx_version():
    try:
        sys.path.insert(0, os.path.join(GTU, "platform", "fea"))
        import disk
        return disk.ccx_version()
    except Exception as e:  # noqa: BLE001 - версия только для записи
        return f"не определена: {type(e).__name__}"


def cmd_build(a):
    tb, h = table()
    n = len(cases())
    if not 10 <= a.parts <= min(50, n):
        raise SystemExit(f"--parts {a.parts}: нужно 10-{min(50, n)} (правило дробления: не меньше 10 частей)")
    guard = (f"/opt/evo/bin/python -c \"import sys; sys.path.insert(0, '{REL}'); import make_jobs_sc_an2 as M; h = M.table()[1]; "
             f"print('[sc_an2] table_hash', h, 'ожидается {h}'); sys.exit(0 if h == '{h}' else 3)\" || "
             "{ echo '[sc_an2] таблица предела AN² ветки не совпала с заданием - пересобрать make_jobs_sc_an2.py build'; exit 3; }")
    jobs = []
    for p in range(a.parts):
        cmd = "\n".join([guard, f"/opt/evo/bin/python -u {REL}/make_jobs_sc_an2.py run --part {p} --n-parts {a.parts} --out \"$GTU_OUT\""])
        jobs.append(dict(name=f"sc-an2-p{p:02d}", container="ubuntu:24.04", container_setup=SETUP, command=cmd, max_min=30))
    doc = dict(
        _comment=(f"Проверка предела AN² монокристаллической лопатки 1-й ступени (v2.3, профиль sc) в CalculiX: {n} случаев "
                  f"(строки blocks/turbine.sc_an2_table × (втулка/периферия {HUB_TIP} × сужение {TAPER} + геометрия frame3)), {a.parts} "
                  "частей. Первая строка "
                  "задачи сверяет отпечаток таблицы и выходит с кодом 3 при несовпадении. Слияние: make_jobs_sc_an2.py merge --in "
                  f"<скачанное> --n-parts {a.parts} --write. Код v2.3 должен быть в ветке {BRANCH} до run. Сгенерировано "
                  "make_jobs_sc_an2.py build; правки - в нём."),
        defaults=dict(DEFAULTS), jobs=jobs, table_hash=h, curve=tb["curve"],
        merge=f"python3 {REL}/make_jobs_sc_an2.py merge --in routes/gtu/platform/aws/runs/<run_id> --n-parts {a.parts} --write",
        run=dict(dryrun=f"python3 routes/gtu/platform/aws/runner.py run {REL}/jobs_sc_an2.json --branch {BRANCH}",
                 note="живой запуск - по решению владельца (траты)"))
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, indent=1)
    print(f"{os.path.relpath(a.out, REPO)}: задач {a.parts}, случаев {n}, отпечаток таблицы {h}")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("cases")
    b = sub.add_parser("build")
    b.add_argument("--parts", type=int, default=10)
    b.add_argument("--out", default=OUT_JOBS)
    r = sub.add_parser("run")
    r.add_argument("--part", type=int, default=0)
    r.add_argument("--n-parts", type=int, default=10)
    r.add_argument("--cases", default="")
    r.add_argument("--out", required=True)
    m = sub.add_parser("merge")
    m.add_argument("--in", dest="inp", required=True)
    m.add_argument("--n-parts", type=int, required=True)
    m.add_argument("--write", action="store_true")
    m.add_argument("--where", default="", help="где считали (в запись: «локально» или прогон AWS)")
    a = ap.parse_args(argv)
    if a.cmd == "cases":
        tb, h = table()
        cs = cases()
        print(json.dumps(dict(table_hash=h, curve=tb["curve"], n_cases=len(cs), rows=tb["rows"],
                              geometry=dict(hub_tip=HUB_TIP, taper=TAPER, r_tip_m=R_TIP, A_root_mm2=A_ROOT_MM2)),
                         ensure_ascii=False, indent=1))
        return 0
    return dict(build=cmd_build, run=cmd_run, merge=cmd_merge)[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
