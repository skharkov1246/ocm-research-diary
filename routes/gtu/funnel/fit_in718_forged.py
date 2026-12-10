"""Сдвиг кривой длительной прочности уровня 1 для диска из поковки IN718 (L1 v3.6, make_model.MAT['IN718_forged']).

Уровень 1 считает длительную прочность любого сплава кривой IN-713C со сдвигом температуры dT_cap (strength_l1.sigma_allow(T,
dT_cap)). Печатный IN718 сдвинут на -225 K; для поковки сдвиг подбирается здесь под допускаемые напряжения позиции
disc-in718-forged каталога материалов (routes/gtu/materials/materials_catalog.json, extra.allow_MPa и extra.rupture_25kh_MPa,
статус каталога - оценка): по каждой точке (brentq) и МНК по lg σ трёх точек допускаемых. Итог - fit_in718_forged.json.

Запуск: python3 fit_in718_forged.py [--check]  (--check - сравнить с закоммиченным файлом, не переписывая)"""
import argparse, json, math, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import strength_l1 as ST                    # noqa: E402
import make_model as MK                     # noqa: E402
from scipy.optimize import brentq, minimize_scalar   # noqa: E402

CATALOG = os.path.join(os.path.dirname(HERE), "materials", "materials_catalog.json")
OUT = os.path.join(HERE, "fit_in718_forged.json")
POS = "disc-in718-forged"
T_TABLE = (500, 550, 600, 620, 650, 700)
USED_DT = -161.4          # принятый сдвиг (make_model.MAT['IN718_forged'].dT_cap после патча 2026-12-10/0002; тест test_l1_v36 сверяет)


def _num_T(src):
    m = re.search(r"(\d+)\s*°C", str(src))
    if not m:
        raise ValueError(f"нет температуры в {src!r}")
    return int(m.group(1))


def catalog_points():
    pos = next(p for p in json.load(open(CATALOG, encoding="utf-8"))["positions"] if p.get("id") == POS)
    allow = {_num_T(x["source"]): float(x["value"]) for x in pos["extra"]["allow_MPa"]}
    rup = {}
    for x in pos["extra"]["rupture_25kh_MPa"]:
        lo, hi = (float(v) for v in str(x["value"]).replace("–", "-").split("-"))
        rup[_num_T(x["source"])] = (lo, hi)
    return allow, rup, pos


def shift(T, s):
    """сдвиг dT_cap, K, при котором sigma_allow(T, dT_cap) = s"""
    return brentq(lambda d: ST.sigma_allow(T, dT_cap=d)[0] - s, -500.0, 300.0)


def fit():
    allow, rup, pos = catalog_points()
    pp = {T: shift(T, s) for T, s in sorted(allow.items())}
    pr = {T: (shift(T, lo), shift(T, hi)) for T, (lo, hi) in sorted(rup.items())}
    f = lambda d: sum((math.log10(ST.sigma_allow(T, dT_cap=d)[0]) - math.log10(s)) ** 2 for T, s in allow.items())  # noqa: E731
    r = minimize_scalar(f, bounds=(-400.0, 100.0), method="bounded")
    d = round(r.x, 1)
    used = USED_DT
    return dict(
        title="Сдвиг кривой IN-713C (strength_l1.sigma_allow) под допускаемые диска из поковки IN718",
        position=POS, catalog="routes/gtu/materials/materials_catalog.json", catalog_status=pos["extra"]["allow_MPa"][0]["status"],
        allow_MPa={str(T): s for T, s in sorted(allow.items())},
        rupture_25kh_MPa={str(T): list(v) for T, v in sorted(rup.items())},
        per_point_allow_dT={str(T): round(v, 1) for T, v in pp.items()},
        per_point_rupture_dT={str(T): [round(v[0], 1), round(v[1], 1)] for T, v in pr.items()},
        lsq_dT=d, lsq_rms_log10=round(math.sqrt(r.fun / len(allow)), 4),
        lsq_sigma={str(T): round(ST.sigma_allow(T, dT_cap=d)[0], 1) for T in sorted(allow)},
        used_dT=used,
        used_basis=("принято -161,4 K - сдвиг по точке 650 °C (поправка 10.12.2026 по ревью; было -135 K по точке 620 °C). Предел "
                    "обода 650 °C (disc_Trim_t / disc_Trim_pt) допускает обод 620-650 °C; там правит ползучесть (предел по разрыву при "
                    "разгоне - около 445 МПа), и сдвиг по 620 °C давал допускаемое выше каталога: +7 % при 630 °C, +14 % при 640 °C, "
                    "+21,5 % при 650 °C. Со сдвигом по 650 °C модель ниже каталога при 600 и 620 °C (в запас, used_vs_catalog), "
                    "равна при 650 °C. Каталог берёт металл обода 620 °C («в расчёте брать 600») - строже предела правила 650 °C; "
                    "МНК по трём точкам - справочно"),
        used_vs_catalog={str(T): round(ST.sigma_allow(T, dT_cap=used)[0] / s - 1.0, 4) for T, s in sorted(allow.items())},
        prev_dT=-135.0,
        prev_vs_catalog={str(T): round(ST.sigma_allow(T, dT_cap=-135.0)[0] / s - 1.0, 4) for T, s in sorted(allow.items())},
        used_sigma={str(T): round(ST.sigma_allow(T, dT_cap=used)[0], 1) for T in T_TABLE},
        printed_dT=float(MK.MAT["IN718"]["dT_cap"]),
        printed_sigma={str(T): round(ST.sigma_allow(T, dT_cap=MK.MAT["IN718"]["dT_cap"])[0], 1) for T in T_TABLE},
        status="оценка: допускаемые каталога - оценка, кривая - IN-713C со сдвигом (форма кривой IN718 не подогнана)",
        code="routes/gtu/funnel/fit_in718_forged.py")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args(argv)
    doc = fit()
    if a.check:
        old = json.load(open(OUT, encoding="utf-8"))
        same = old == json.loads(json.dumps(doc, ensure_ascii=False))
        print("совпадает" if same else "РАСХОДИТСЯ")
        return 0 if same else 1
    json.dump(doc, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(json.dumps({k: doc[k] for k in ("per_point_allow_dT", "per_point_rupture_dT", "lsq_dT", "lsq_rms_log10", "used_dT")},
                     ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
