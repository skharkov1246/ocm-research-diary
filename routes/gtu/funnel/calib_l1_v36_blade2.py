"""Калибровка правила L1 v3.6 «текучесть корня пера ступеней 2+ турбины и СТ» по 3D-прочности L3 v3.3 и v3.4 (предложение 11
ревью 10.12.2026).

Что делает. Для колёс turb2 и pt2 двух прогонов 3D (8 вариантов v3.3 + 8 вариантов v3.4 choke; fea_mass/l3_v33,
fea_mass/l3_v34_choke) берёт yield_ratio_avg_max 3D на 100 % оборотов и считает по формулам L1 v3.5 (strength_l1_3d):
σ корня пера frame3 с сужением τ ступени (blade_root_sigma, taper_at), металл - T_rel_in ступени (вторая ступень не
охлаждается: ни у одного варианта n_cool нет, класс K/P - охлаждается только 1-я), σ0,2(T) - таблицы IN-713C (ys_wheel
«in713c», как 3D для всех никелевых сплавов). Отношение k = yr_3D / (σ_L1/σ0,2) - во сколько раз 3D строже L1.

Одно колесо берётся один раз (поправка 10.12.2026 по ревью): пять концепций (j 131, 53, 428, 422, 1018) посчитаны в обоих
прогонах с той же деталью - тот же отпечаток входа 3D (calib_l1_from_3d.input_fp: сетка, материалы, поле температур, частота,
код fea_mass), те же числа статики 100 %. Повтор (второй по порядку RUNS) - в поле duplicates, в счёт не идёт; различных колёс
11 turb2 и 11 pt2 (и 11 turb1, 11 pt1), а не по 16.

Правило L1 v3.6: K_роль · σ_L1/σ0,2(T) <= 1 у ступеней 2+, K_роль = наибольший k по различным колёсам роли (оценка сверху:
предсказание не ниже 3D у всех). Все различные колёса ступени 2 в 3D не проходят (yr 1,21-3,13), поэтому проходящих колёс для
проверки ложных отказов среди них нет; ложные отказы считаются на ступенях 1 (если бы правило с тем же K применили к ним) -
чтобы показать, почему правило только для ступеней 2+. Альтернативы (AN², окружная скорость) - для сравнения.

Сплав. σ0,2 - IN-713C для всех никелевых сплавов, K - по колёсам из CM247LC и K418 (что было в 3D v3.3 / v3.4). В L1 v3.6 правило
применяется и к ступеням 2 из SC, Haynes 282, IN718 - вне выборки калибровки; пока правило - мягкий флаг, это допустимо, но до
включения отказа (funnel_l1.BLADE2_HARD) нужна калибровка по этим сплавам (поле alloys_out_of_calibration).

comp2 (текучесть ступицы по табличному Ti64) - правило yield_c2 уже есть в v3.5 (strength_l1_3d.wheel_rules, σ0,2 Ti64 -
таблица materials.json); его итог по 3D берётся из l1_calib_3d.json rule_vs_3d (режим HUB_K_MODE).

Запуск: python3 routes/gtu/funnel/calib_l1_v36_blade2.py [--out routes/gtu/funnel/l1_v36_blade2_calib.json] [--check]
"""
import argparse, gzip, json, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_model as MK          # noqa: E402
import strength_l1 as ST         # noqa: E402
import strength_l1_3d as S3      # noqa: E402
from calib_l1_from_3d import input_fp   # noqa: E402  (отпечаток входа 3D: одна деталь - один раз)

FM = os.path.join(HERE, "..", "fea_mass")
RUNS = ("l3_v33", "l3_v34_choke")
OUT = os.path.join(HERE, "l1_v36_blade2_calib.json")


def rows(duplicates=None):
    """колёса турбины и СТ двух прогонов 3D -> строки калибровки; одна деталь (тот же input_fp) - один раз, первая по порядку RUNS;
    повторы - в список duplicates"""
    out, seen = [], {}
    dup = duplicates if duplicates is not None else []
    for tag in RUNS:
        res = json.load(gzip.open(os.path.join(FM, tag, f"fea3d_results_{tag}.json.gz")))
        cases = {(c["j"], c["idx"]): c for c in json.load(open(os.path.join(FM, f"fea3d_cases_{tag}.json"), encoding="utf-8"))["cases"]}
        for v in res["variants"]:
            c = cases[(v["j"], v["idx"])]
            ml, cc = c["meanline"], c["concept"]
            for p in v["parts"]:
                st = next((s for s in p.get("static", {}).get("steps", []) if abs(s["rpm_frac"] - 1.0) < 1e-9), None)
                if st is None or p["role"] not in ("turb", "pt"):
                    continue
                fp = input_fp(p, res.get("code_sha"))
                here = dict(run=tag, j=int(v["j"]), idx=int(v["idx"]), part=p["id"])
                if fp in seen:
                    first = seen[fp]
                    same = first["yr"] == st["yield_ratio_avg_max"] and first["regions"] == st["regions"]
                    dup.append(dict(input_fp=fp, kept={k: first[k] for k in ("run", "j", "idx", "part")}, dropped=here, same_static_100=same,
                                    note=("та же деталь (тот же отпечаток входа 3D): числа статики 100 % совпадают" if same else
                                          "тот же отпечаток входа 3D, но числа статики различаются - взята первая")))
                    continue
                seen[fp] = dict(here, yr=st["yield_ratio_avg_max"], regions=st["regions"])
                sl = (ml["turbine"] if p["role"] == "turb" else ml["power_turbine"])["stages"]
                k = int(p["stage"]) - 1
                sk = sl[k]
                n_cool = 0
                if p["role"] == "turb" and MK.rotor_cooled(cc["cool"], cc["m_tw"]):
                    n_cool = int(cc.get("n_cool") or 1)
                T = float(sk["T_rel_in"]) - 273.15 - (ST.DT_COOL if k < n_cool else 0.0)
                rho = float(MK.MAT.get(p["alloy"], {}).get("rho") or S3.WHEEL_RHO_FALLBACK)
                tau = S3.taper_at(k, len(sl))
                sg = S3.blade_root_sigma(rho, float(sk["AN2"]), float(sk["Dm"]), float(sk["H2"]), float(sk["H3"]), tau)
                ys, _ = S3.ys_wheel("in713c", T)
                yr3 = float(st["yield_ratio_avg_max"])
                reg = max(st["regions"].items(), key=lambda kv: kv[1]["yield_ratio_avg"])[0]
                u_tip = math.pi * float(sk.get("Dtip") or (float(sk["Dm"]) + float(sk["H3"]))) * float(p["rpm"]) / 60.0
                out.append(dict(run=tag, j=int(v["j"]), idx=int(v["idx"]), part=p["id"], role=p["role"], stage=k + 1, nst=len(sl),
                                alloy=p["alloy"], rho=rho, tau=round(tau, 4), T_L1_C=round(T, 2), cooled=k < n_cool,
                                AN2=float(sk["AN2"]), U_tip=round(u_tip, 2), sigma_L1_MPa=round(sg, 2), ys_MPa=round(ys, 2),
                                yr_L1=round(sg / ys, 5), yr_3d=yr3, region_3d=reg, k=round(yr3 / (sg / ys), 5), input_fp=fp))
    return out


def counts(rs, pred_fail):
    fail = [r for r in rs if r["yr_3d"] > 1.0]
    rej = [r for r in rs if pred_fail(r)]
    return dict(n=len(rs), fail_3d=len(fail), rejected=len(rej), rejected_failing=sum(r["yr_3d"] > 1.0 for r in rej),
                false_rejects=sum(r["yr_3d"] <= 1.0 for r in rej), missed=sum(r["yr_3d"] > 1.0 and not pred_fail(r) for r in rs))


def calibrate(rs):
    out = dict(roles={})
    for role, part2, part1 in (("turb", "turb2", "turb1"), ("pt", "pt2", "pt1")):
        s2 = [r for r in rs if r["part"] == part2]
        s1 = [r for r in rs if r["part"] == part1]
        K = max(r["k"] for r in s2)
        k_min = max(1.0 / r["yr_L1"] for r in s2 if r["yr_3d"] > 1.0)        # наименьший K, при котором отказывают все падающие
        an2 = min(r["AN2"] / r["yr_3d"] for r in s2)                          # σ ∝ AN²: предел так, чтобы отказали все различные
        ut = min(r["U_tip"] / math.sqrt(r["yr_3d"]) for r in s2)              # σ ∝ U²
        rule_k = lambda r, K=K: K * r["yr_L1"] > 1.0
        out["roles"][role] = dict(
            K=round(K, 4), K_from=max(s2, key=lambda r: r["k"])["run"] + ":j" + str(max(s2, key=lambda r: r["k"])["j"]),
            k_range=[round(min(r["k"] for r in s2), 4), round(K, 4)], k_min_reject_all=round(k_min, 4),
            yr_3d_range=[min(r["yr_3d"] for r in s2), max(r["yr_3d"] for r in s2)],
            yr_L1_range=[min(r["yr_L1"] for r in s2), max(r["yr_L1"] for r in s2)],
            n_wheels=dict(stage2=len(s2), stage1=len(s1)), alloys_stage2=sorted({r["alloy"] for r in s2}),
            stage2_rule_K=counts(s2, rule_k), stage1_if_rule_K_applied=counts(s1, rule_k),
            alt_AN2=dict(limit=round(an2, 0), stage2=counts(s2, lambda r, a=an2: r["AN2"] > a * (1 + 1e-9)),
                         stage1_if_applied=counts(s1, lambda r, a=an2: r["AN2"] > a * (1 + 1e-9))),
            alt_U_tip=dict(limit_m_s=round(ut, 2), stage2=counts(s2, lambda r, u=ut: r["U_tip"] > u * (1 + 1e-9)),
                           stage1_if_applied=counts(s1, lambda r, u=ut: r["U_tip"] > u * (1 + 1e-9))))
    cal = json.load(open(os.path.join(HERE, "l1_calib_3d.json"), encoding="utf-8"))
    mode = S3.HUB_K_MODE
    ws = [w for w in cal["rule_vs_3d"][mode]["wheels"] if w["wheel"].endswith("/comp2")]
    dup = [d for d in cal.get("duplicates", []) if d["dropped"]["part"] == "comp2"]
    cat = {}
    for w in ws:
        cat[w["category"]] = cat.get(w["category"], 0) + 1
    out["comp2"] = dict(rule="yield_c2 (v3.5, strength_l1_3d.wheel_rules; σ0,2 Ti64 - таблица materials.json, никелевые - IN-713C)",
                        mode=mode, distinct=len(ws), duplicates_of_kept=len(dup), categories=cat,
                        rejected_L1=sum(w["u"] > 1.0 for w in ws), failing_3d=sum(w["yr_3d_raw"] > 1.0 for w in ws),
                        false_rejects=sum(w["u"] > 1.0 and w["yr_3d_raw"] <= 1.0 for w in ws),
                        u_range=[min(w["u"] for w in ws), max(w["u"] for w in ws)],
                        yr_3d_range=[min(w["yr_3d_raw"] for w in ws), max(w["yr_3d_raw"] for w in ws)],
                        groups=sorted({w["group"] for w in ws}))
    return out


def build():
    dups = []
    rs = rows(dups)
    d = dict(title="L1 v3.6: калибровка текучести корня пера ступеней 2+ (turb2, pt2) и проверка comp2 по 3D L3 v3.3 / v3.4",
             date="2026-12-10", status="оценка: калибровка по выборке, где все колёса ступени 2 не проходят - K - оценка сверху; "
                                     "различных колёс 11 turb2 и 11 pt2 (повторы двух прогонов - в duplicates)",
             runs=list(RUNS), rule="K_роль · σ_L1/σ0,2(T_L1) <= 1 у ступеней 2+ (strength_l1_3d.BLADE2_K)",
             formula="σ_L1 - strength_l1_3d.blade_root_sigma (τ - taper_at), σ0,2 - ys_wheel('in713c', T_rel_in − 273,15), "
                     "yr_3D - static 100 % yield_ratio_avg_max", **calibrate(rs),
             alloys_out_of_calibration="σ0,2 - IN-713C для всех никелевых сплавов, K - по колёсам ступени 2 из сплавов alloys_stage2; "
                                       "в L1 v3.6 правило применяется и к SC, Haynes282, IN718 - вне калибровки (до BLADE2_HARD нужна "
                                       "калибровка по ним)",
             wheels=rs, duplicates=dups, code="routes/gtu/funnel/calib_l1_v36_blade2.py")
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--check", action="store_true", help="сверить с файлом, не писать")
    a = ap.parse_args()
    d = build()
    if a.check:
        old = json.load(open(a.out, encoding="utf-8"))
        same = json.dumps(old, sort_keys=True, ensure_ascii=False) == json.dumps(d, sort_keys=True, ensure_ascii=False)
        print("совпадает" if same else "расходится")
        return 0 if same else 1
    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(d, fh, ensure_ascii=False, indent=1)
        fh.write("\n")
    for role, r in d["roles"].items():
        print(role, "K", r["K"], "k", r["k_range"], "k_min", r["k_min_reject_all"], "st2", r["stage2_rule_K"], "st1", r["stage1_if_rule_K_applied"])
        print("   AN2", r["alt_AN2"]["limit"], r["alt_AN2"]["stage2"], r["alt_AN2"]["stage1_if_applied"])
        print("   Utip", r["alt_U_tip"]["limit_m_s"], r["alt_U_tip"]["stage2"], r["alt_U_tip"]["stage1_if_applied"])
    print("comp2", d["comp2"])
    print("повторы", len(d["duplicates"]), "различных колёс", len(d["wheels"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
