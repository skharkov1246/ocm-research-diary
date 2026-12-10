#!/usr/bin/env python3
"""Входы калибровки v3 Sandia D (README камеры, «Калибровка v3», пункты T1-T3): профили U(r) и k(r) струи и пилота на
срезе z = 0 по замеру LDV TU Darmstadt (calib_aws/tnf_data/TUD_LDV_DEF.zip, файл TUD_LDV_D.exit, x/d = 1/7,2), спутный
поток с интенсивностью 1 % и масштабом 5 мм (TNF), NO пилота 4,8e-6.

Профили - fixedProfile v2512 (таблица Function1 по координате x центра грани: direction (1 0 0), origin 0; в клине x -
радиус средней плоскости). U = (0 0 <U>) - радиальная <V> файла (до 0,5 м/с) не берётся; k = (<u'u'> + 2 <v'v'>)/2 -
допущение w'w' = v'v' (оценка). Нулевые строки файла (R/D 0,5 и 1,24) - разделители у стенок: ноль скорости и k ставится
на кромках патчей 3,6 / 3,85 / 9,1 мм (радиусы блоков sandiaD_mesh.py). ε струи и пилота - смешивающая длина 0,504 /
0,735 мм, как в v2 (turbulentMixingLengthDissipationRateInlet учебника не трогается).

Контроль (README, «Калибровка v3»: оценка проектирования - средняя по струе 51,2 м/с, по пилоту 13,6 м/с): средние по
площади - по таблице (непрерывно) и по граням сетки (центры граней sandiaD_mesh.face_centres_r); пишутся в readback.

Там же - остальная постановка v3 в 0.orig и constant (cfd/calib_sandiaD.sh --calib v3 сверяет её foamDictionary):
  T4 - излучение: у O2 и N2 коэффициенты greyMeanAbsorptionEmission 0 (radiationProperties); inletAir, outlet,
       wallOutside - MarshakRadiationFixedTemperature с Trad 291 K (0.orig/G; вход пилота и прочие - Marshak T = T);
  --low-re (LaunderSharmaKE): на стенках wallTube и wallOutside k = ε = 1e-10 (fixedValue; ε = 0 давал деление на ноль
       в nut на стенке - FPE reactingFoam v1912 при старте), nut - nutLowReWallFunction;
  --pope (kEpsilon + поправка Pope к круглой струе): в constant/fvOptions рядом с radiation - coded fvOption источника
       в уравнении ε: +ρ Cε3 χ ε²/k, χ = k³/(4ε³) (∂Uz/∂r - ∂Ur/∂z)² Ur/r, Cε3 0,79; строка «popeCorrection» в журнале.

  python3 sandiaD_inlet.py --case <кейс> --mesh m3g [--pilot tud|bulk] [--coflow tnf|v2] [--low-re] [--pope]
                           [--tnf-dir <каталог>] [--out <json>]
Правит <кейс>/0.orig (U, k, epsilon, NO, G; nut при --low-re) и constant (radiationProperties; fvOptions при --pope);
печатает JSON readback (средние, sha256 файла, записанное). Коды: 0 - готово; 2 - ключи; 3 - нет файла LDV или
sha256 не та; 4 - в словаре нет нужной записи.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sandiaD_mesh as M  # noqa: E402

TNF_DIR = HERE.parent / "calib_aws" / "tnf_data"
LDV_ZIP = "TUD_LDV_DEF.zip"
EXIT_MEMBER = "TUD_LDV_D.exit"
EXIT_SHA256 = "4bb52f849dc24f908bc5970796d8e87606d3c55dbd8f340cbadd20265ae15696"   # член архива; архив - SOURCE.md
D_MM = 7.2                                       # d_nozzle файла (0,0072 м); R/D файла - r/d
PILOT_NO = 4.8e-6                                # T3: NO пилота (README, «Калибровка v3»)
COFLOW = dict(tnf=dict(intensity=0.01, mixingLength=0.005),               # T2: I 1 %, L 5 мм (TNF)
              v2=dict(intensity=0.0471, mixingLength=0.019677))          # учебник SandiaD_LTS (v2)
PILOT_BULK = dict(U=11.4, intensity=0.0628)       # v2: однородный пилот учебника (вариант A11)
DESIGN_MEANS = dict(jet=51.2, pilot=13.6)        # оценка проектирования v3 (README); контроль, не ворота
TRAD_K = 291.0                                   # T4: температура окружения для MarshakRadiationFixedTemperature
TRAD_PATCHES = ("inletAir", "outlet", "wallOutside")
ZERO_ABS_SPECIES = ("O2", "N2")                  # T4: у O2 и N2 поглощения нет
LOW_RE_WALLS = ("wallTube", "wallOutside")
POPE_CEPS3 = 0.79                                # Pope (1978); по выдержке поиска - Hota, Giri


def load_exit(tnf_dir: Path = TNF_DIR) -> dict:
    """строки TUD_LDV_D.exit -> {sha256, rows [(r/d, U, u'u', V, v'v', u'v')]}; sha256 члена архива сверяется"""
    zp = Path(tnf_dir) / LDV_ZIP
    if not zp.exists():
        raise FileNotFoundError(f"нет {zp}")
    raw = zipfile.ZipFile(zp).read(EXIT_MEMBER)
    sha = hashlib.sha256(raw).hexdigest()
    if sha != EXIT_SHA256:
        raise ValueError(f"{EXIT_MEMBER}: sha256 {sha[:12]}..., закреплено {EXIT_SHA256[:12]}...")
    rows = []
    for ln in raw.decode("latin-1").splitlines():
        p = ln.split()
        if len(p) == 6 and re.match(r"^[\d.]+$", p[0]):
            rows.append(tuple(float(x) for x in p))
    return dict(sha256=sha, member=EXIT_MEMBER, zip=LDV_ZIP, rows=rows)


def profiles(ex: dict) -> dict:
    """таблицы (r, м) -> U, k для струи и пилота; ноль на кромках патчей (см. описание)"""
    r_jet, r_lip, r_pil = M.R_JET / 1000.0, M.R_LIP / 1000.0, M.R_PILOT / 1000.0
    jet, pil = [], []
    for rd, U, uu, V, vv, uv in ex["rows"]:
        if U == 0.0 and uu == 0.0 and vv == 0.0:
            continue                                      # разделитель у стенки
        r = rd * D_MM / 1000.0
        k = 0.5 * (uu + 2.0 * vv)
        if r < r_jet:
            jet.append((r, U, k))
        elif r_lip < r < r_pil:
            pil.append((r, U, k))
    jet.append((r_jet, 0.0, 0.0))
    pil = [(r_lip, 0.0, 0.0)] + pil + [(r_pil, 0.0, 0.0)]
    return dict(inletCH4=jet, inletPilot=pil)


def _interp(tab, r, col):
    if r <= tab[0][0]:
        return tab[0][col]
    for a, b in zip(tab, tab[1:]):
        if r <= b[0]:
            t = (r - a[0]) / (b[0] - a[0])
            return a[col] + t * (b[col] - a[col])
    return tab[-1][col]


def means(tab, r0, r1, faces=None) -> dict:
    """средние по площади кольца: непрерывно (трапеции по 20 000 отрезкам) и по граням (центры - центроид трапеции
    грани клина x_c = 2/3 (r2³ - r1³)/(r2² - r1²), вес r2² - r1²)"""
    n = 20000
    num = den = 0.0
    for i in range(n):
        a, b = r0 + (r1 - r0) * i / n, r0 + (r1 - r0) * (i + 1) / n
        w = b * b - a * a
        num += w * _interp(tab, 0.5 * (a + b), 1)
        den += w
    out = dict(U_mean_continuous=num / den)
    if faces:
        num = den = 0.0
        for a, b in faces:
            a, b = a / 1000.0, b / 1000.0
            xc = 2.0 / 3.0 * (b ** 3 - a ** 3) / (b * b - a * a)
            w = b * b - a * a
            num += w * _interp(tab, xc, 1)
            den += w
        out["U_mean_faces"] = num / den
    return out


def profile_entry(tab, col, vector) -> str:
    rows = " ".join((f"({t[0]:.8g} (0 0 {t[col]:.8g}))" if vector else f"({t[0]:.8g} {t[col]:.8g})") for t in tab)
    return ("{ type fixedProfile; profile table (" + rows + "); direction (1 0 0); origin 0; "
            + ("value uniform (0 0 0); }" if vector else "value uniform 0; }"))


def _find_block(text: str, name: str):
    """(начало имени, конец закрывающей скобки) записи name { ... } внутри boundaryField; None - нет"""
    mb = re.search(r"\bboundaryField\s*\{", text)
    if not mb:
        return None
    m = re.compile(r"(?m)^\s*" + re.escape(name) + r"\s*\{").search(text, mb.end())
    if not m:
        return None
    depth, i = 1, m.end()
    while i < len(text) and depth:
        depth += {"{": 1, "}": -1}.get(text[i], 0)
        i += 1
    return (m.start(), i) if depth == 0 else None


def set_patch(text: str, name: str, body: str) -> str:
    """заменить запись патча name в boundaryField на 'name body' (body - '{ ... }'); нет патча - KeyError"""
    span = _find_block(text, name)
    if span is None:
        raise KeyError(name)
    lead = re.match(r"\s*", text[span[0]:]).group(0)
    return text[:span[0]] + f"{lead}{name}\n    {body}" + text[span[1]:]


def get_patch(text: str, name: str) -> str | None:
    span = _find_block(text, name)
    return text[span[0]:span[1]] if span else None


def _no_field(case: Path) -> str:
    """0.orig/NO из Ydefault: тип и значения те же, на inletPilot - fixedValue 4,8e-6"""
    yd = (case / "0.orig" / "Ydefault").read_text(encoding="utf-8")
    t = re.sub(r"(object\s+)Ydefault;", r"\1NO;", yd)
    return set_patch(t, "inletPilot", f"{{ type fixedValue; value uniform {PILOT_NO:g}; }}")


def add_patch(text: str, name: str, body: str) -> str:
    """добавить (или заменить) явную запись патча в boundaryField - перед закрывающей скобкой boundaryField"""
    if _find_block(text, name):
        return set_patch(text, name, body)
    mb = re.search(r"\bboundaryField\s*\{", text)
    if not mb:
        raise KeyError("boundaryField")
    depth, i = 1, mb.end()
    while i < len(text) and depth:
        depth += {"{": 1, "}": -1}.get(text[i], 0)
        i += 1
    j = i - 1
    return text[:j] + f"\n    {name}\n    {body}\n" + text[j:]


def _set_hi_coeffs_zero(text: str, species: str) -> str:
    """greyMeanAbsorptionEmissionCoeffs.<вид>.hiTcoeffs -> (0 0 0 0 0 0)"""
    m = re.search(r"\bgreyMeanAbsorptionEmissionCoeffs\s*\{", text)
    if not m:
        raise KeyError("greyMeanAbsorptionEmissionCoeffs")
    ms = re.compile(r"(?m)^\s*" + re.escape(species) + r"\s*\{").search(text, m.end())
    if not ms:
        raise KeyError(f"greyMeanAbsorptionEmissionCoeffs.{species}")
    mh = re.compile(r"\bhiTcoeffs\s*\(").search(text, ms.end())
    if not mh:
        raise KeyError(f"{species}.hiTcoeffs")
    depth, i = 1, mh.end()
    while depth:
        depth += {"(": 1, ")": -1}.get(text[i], 0)
        i += 1
    return text[:mh.start()] + "hiTcoeffs (0 0 0 0 0 0)" + text[i:]


def setup_radiation(case: Path) -> dict:
    """T4: O2, N2 - без поглощения; Trad 291 K на inletAir, outlet, wallOutside"""
    rp = Path(case) / "constant" / "radiationProperties"
    t = rp.read_text(encoding="utf-8")
    for sp in ZERO_ABS_SPECIES:
        t = _set_hi_coeffs_zero(t, sp)
    rp.write_text(t, encoding="utf-8")
    g = Path(case) / "0.orig" / "G"
    t = g.read_text(encoding="utf-8")
    for patch in TRAD_PATCHES:
        t = add_patch(t, patch, f"{{ type MarshakRadiationFixedTemperature; Trad uniform {TRAD_K:g}; value uniform 0; }}")
    g.write_text(t, encoding="utf-8")
    return dict(zero_absorption=list(ZERO_ABS_SPECIES), Trad_K=TRAD_K, Trad_patches=list(TRAD_PATCHES))


def setup_low_re(case: Path) -> dict:
    """LaunderSharmaKE: стенки без пристеночных функций"""
    o = Path(case) / "0.orig"
    body = dict(k="{ type fixedValue; value uniform 1e-10; }", epsilon="{ type fixedValue; value uniform 1e-10; }",
                nut="{ type nutLowReWallFunction; value uniform 0; }")
    for f, b in body.items():
        t = (o / f).read_text(encoding="utf-8")
        for patch in LOW_RE_WALLS:
            t = set_patch(t, patch, b)
        (o / f).write_text(t, encoding="utf-8")
    return dict(walls=list(LOW_RE_WALLS), k="fixedValue 1e-10", epsilon="fixedValue 1e-10", nut="nutLowReWallFunction")


POPE_ENTRY = """
popeCorrection
{
    type            scalarCodedSource;
    active          yes;
    name            popeCorrection;
    selectionMode   all;
    fields          (epsilon);

    codeInclude
    #{
        #include "fvc.H"
    #};

    codeAddSupRho
    #{
        // поправка Pope к круглой струе (calib v3, cfd/sandiaD_inlet.py): +rho Ceps3 chi eps^2/k в уравнении epsilon;
        // chi = k^3/(4 eps^3) (dUz/dr - dUr/dz)^2 Ur/r; r - координата x (клин), gradU.xz() = dUz/dx, gradU.zx() = dUx/dz
        const scalar Ceps3 = CEPS3;
        const volScalarField& k = mesh_.lookupObject<volScalarField>("k");
        const volScalarField& eps = mesh_.lookupObject<volScalarField>("epsilon");
        const volVectorField& U = mesh_.lookupObject<volVectorField>("U");
        const volTensorField gradU(fvc::grad(U));
        const vectorField& C = mesh_.C();
        const scalarField& V = mesh_.V();
        scalarField S(V.size(), Zero);
        forAll(S, i)
        {
            const scalar r = mag(C[i].x());
            if (r < SMALL) continue;
            const scalar ki = max(k[i], SMALL);
            const scalar ei = max(eps[i], SMALL);
            const scalar w = gradU[i].xz() - gradU[i].zx();
            const scalar chi = 0.25*pow3(ki/ei)*sqr(w)*U[i].x()/r;
            S[i] = rho[i]*Ceps3*chi*sqr(ei)/ki;
        }
        eqn.source() -= S*V;
        Info<< "popeCorrection: Ceps3 " << Ceps3 << " max|S| " << gMax(mag(S)) << endl;
    #};
}
"""


def add_pope(case: Path) -> dict:
    fo = Path(case) / "constant" / "fvOptions"
    t = fo.read_text(encoding="utf-8")
    if "popeCorrection" in t:
        raise ValueError("в constant/fvOptions уже есть popeCorrection")
    entry = POPE_ENTRY.replace("CEPS3", f"{POPE_CEPS3:g}")
    m = re.search(r"\n// \*{10,}", t)
    t = (t[:m.start()] + entry + t[m.start():]) if m else t + entry
    fo.write_text(t, encoding="utf-8")
    return dict(fvOption="popeCorrection", type="scalarCodedSource", Ceps3=POPE_CEPS3,
                source="+rho Ceps3 chi eps^2/k, chi = k^3/(4 eps^3) (dUz/dr - dUr/dz)^2 Ur/r")


def apply(case: Path, mesh: str, pilot: str = "tud", coflow: str = "tnf", tnf_dir: Path = TNF_DIR,
          low_re: bool = False, pope: bool = False) -> dict:
    """постановка v3 в 0.orig и constant кейса -> readback (средние, таблицы, sha256, записанное)"""
    ex = load_exit(tnf_dir)
    pr = profiles(ex)
    fc = M.face_centres_r(mesh)
    o = Path(case) / "0.orig"
    U, k, eps = ((o / f).read_text(encoding="utf-8") for f in ("U", "k", "epsilon"))
    U = set_patch(U, "inletCH4", profile_entry(pr["inletCH4"], 1, True))
    k = set_patch(k, "inletCH4", profile_entry(pr["inletCH4"], 2, False))
    if pilot == "tud":
        U = set_patch(U, "inletPilot", profile_entry(pr["inletPilot"], 1, True))
        k = set_patch(k, "inletPilot", profile_entry(pr["inletPilot"], 2, False))
    else:
        U = set_patch(U, "inletPilot", f"{{ type fixedValue; value uniform (0 0 {PILOT_BULK['U']:g}); }}")
        k = set_patch(k, "inletPilot", "{ type turbulentIntensityKineticEnergyInlet; "
                      f"intensity {PILOT_BULK['intensity']:g}; value uniform 1; }}")
    cf = COFLOW[coflow]
    k = set_patch(k, "inletAir", f"{{ type turbulentIntensityKineticEnergyInlet; intensity {cf['intensity']:g}; "
                                 "value uniform 1; }")
    eps = set_patch(eps, "inletAir", "{ type turbulentMixingLengthDissipationRateInlet; "
                                     f"mixingLength {cf['mixingLength']:g}; value uniform 200; }}")
    for f, t in (("U", U), ("k", k), ("epsilon", eps)):
        (o / f).write_text(t, encoding="utf-8")
    (o / "NO").write_text(_no_field(Path(case)), encoding="utf-8")
    rad = setup_radiation(case)
    lre = setup_low_re(case) if low_re else None
    pp = add_pope(case) if pope else None
    jet = means(pr["inletCH4"], 0.0, M.R_JET / 1000.0, fc["inletCH4"])
    pil = means(pr["inletPilot"], M.R_LIP / 1000.0, M.R_PILOT / 1000.0, fc["inletPilot"])
    if pilot != "tud":
        pil = dict(U_mean_continuous=PILOT_BULK["U"], U_mean_faces=PILOT_BULK["U"])
    return readback(case, mesh) | dict(
        source=dict(zip=f"routes/gtu/combustor/calib_aws/tnf_data/{LDV_ZIP}", member=EXIT_MEMBER, sha256=ex["sha256"],
                    x_over_d="1/7.2"),
        pilot=pilot, coflow=coflow, coflow_values=cf, pilot_NO=PILOT_NO, radiation=rad, low_re_walls=lre, pope=pp,
        means_m_s=dict(jet={kk: round(v, 4) for kk, v in jet.items()}, pilot={kk: round(v, 4) for kk, v in pil.items()},
                       design_estimate=DESIGN_MEANS),
        k_assumption="k = (u'u' + 2 v'v')/2: w'w' = v'v' (оценка)",
        table_points=dict(inletCH4=len(pr["inletCH4"]), inletPilot=len(pr["inletPilot"]) if pilot == "tud" else 0))


def readback(case: Path, mesh: str) -> dict:
    """что записано в 0.orig (второй способ к запрошенному): типы патчей входов, I и L спутного потока, NO пилота"""
    o = Path(case) / "0.orig"
    out = {}
    for f in ("U", "k", "epsilon", "NO"):
        p = o / f
        if not p.exists():
            out[f] = None
            continue
        t = p.read_text(encoding="utf-8")
        out[f] = {}
        for patch in ("inletCH4", "inletPilot", "inletAir"):
            blk = get_patch(t, patch) or ""
            mt = re.search(r"\btype\s+(\w+)\s*;", blk)
            rec = dict(type=mt.group(1) if mt else None)
            for key in ("intensity", "mixingLength"):
                mm = re.search(rf"\b{key}\s+([-\d.eE+]+)\s*;", blk)
                if mm:
                    rec[key] = float(mm.group(1))
            mv = re.search(r"\bvalue\s+uniform\s+([-\d.eE+]+)\s*;", blk)
            if f == "NO" and mv:
                rec["value"] = float(mv.group(1))
            mp = re.search(r"\bprofile\s+table\s*\((.*?)\)\s*;\s*direction", blk, flags=re.S)
            if mp:
                rec["profile_points"] = len(re.findall(r"\(\s*[-\d.eE+]+\s+(?:\(|[-\d.eE+])", mp.group(1)))
            out[f][patch] = rec
    g = (o / "G").read_text(encoding="utf-8") if (o / "G").exists() else ""
    out["G"] = {}
    for patch in TRAD_PATCHES:
        blk = get_patch(g, patch) or ""
        mt, mr = re.search(r"\btype\s+(\w+)\s*;", blk), re.search(r"\bTrad\s+uniform\s+([-\d.eE+]+)\s*;", blk)
        out["G"][patch] = dict(type=mt.group(1) if mt else None, Trad=float(mr.group(1)) if mr else None)
    walls = {}
    for f in ("k", "epsilon", "nut"):
        t = (o / f).read_text(encoding="utf-8") if (o / f).exists() else ""
        for patch in LOW_RE_WALLS:
            blk = get_patch(t, patch) or ""
            mt = re.search(r"\btype\s+(\w+)\s*;", blk)
            walls.setdefault(f, {})[patch] = mt.group(1) if mt else None
    out["walls"] = walls
    rp = Path(case) / "constant" / "radiationProperties"
    rad = {}
    if rp.exists():
        t = re.sub(r"//[^\n]*", " ", rp.read_text(encoding="utf-8"))
        for sp in ("CO2", "H2O", "CH4", *ZERO_ABS_SPECIES):
            m = re.search(r"(?m)^\s*" + re.escape(sp) + r"\s*\{[^{}]*?\bhiTcoeffs\s*\(([^()]*)\)", t)
            rad[sp] = [float(x) for x in m.group(1).split()] if m else None
    out["radiation_hiTcoeffs"] = rad
    fo = Path(case) / "constant" / "fvOptions"
    ft = fo.read_text(encoding="utf-8") if fo.exists() else ""
    mc = re.search(r"const scalar Ceps3 = ([-\d.eE+]+);", ft)
    out["fvOptions"] = dict(popeCorrection="popeCorrection" in ft, Ceps3=float(mc.group(1)) if mc else None)
    out["mesh"] = mesh
    return dict(readback_0orig=out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--case", required=True, type=Path)
    ap.add_argument("--mesh", required=True, choices=M.MESHES)
    ap.add_argument("--pilot", default="tud", choices=("tud", "bulk"))
    ap.add_argument("--coflow", default="tnf", choices=tuple(COFLOW))
    ap.add_argument("--low-re", action="store_true", help="LaunderSharmaKE: стенки без пристеночных функций")
    ap.add_argument("--pope", action="store_true", help="поправка Pope (coded fvOption в constant/fvOptions)")
    ap.add_argument("--tnf-dir", type=Path, default=TNF_DIR)
    ap.add_argument("--out", type=Path, help="JSON readback (иначе - только печать)")
    a = ap.parse_args(argv)
    try:
        res = apply(a.case, a.mesh, a.pilot, a.coflow, a.tnf_dir, a.low_re, a.pope)
    except (FileNotFoundError, ValueError) as ex:
        print(f"[sandiaD_inlet] {ex}", file=sys.stderr)
        return 3
    except KeyError as ex:
        print(f"[sandiaD_inlet] в словаре нет записи {ex}", file=sys.stderr)
        return 4
    if a.out:
        a.out.write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(res, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
