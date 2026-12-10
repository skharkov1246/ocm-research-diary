#!/usr/bin/env python3
"""Поправка Pope калибровки v3 Sandia D по контракту OpenFOAM v2512 (проба 2, правка A; README камеры, «Калибровка v3»).

CodedFvSource.C v2512, CodedSource<Type>::read (l.166-201): записи name, fields, codeCorrect, codeConstrain и codeAddSup
или codeAddSupRho обязательны; codeConstrain читается lookupEntryCompat - без записи FOAM FATAL IO ERROR на старте
(проба c5d5, P4: запись sandiaD_inlet.POPE_ENTRY без codeCorrect и codeConstrain). Здесь - та же запись с пустыми
codeCorrect и codeConstrain до блоков C++ (заглушка foamDictionary тестов не разбирает «;» внутри #{ #}), проверка
записей (pope_missing; нет записи - add_pope отказывает) и чтение обратно (readback: codeCorrect, codeConstrain, missing).

Почему отдельный файл: cfd/sandiaD_inlet.py закреплён sha256 в файлах задач L1 (make_jobs_l123.L1_PINNED_CODE ->
jobs_l1_probe.json, jobs_l1.json; первая строка container_setup сверяет суммы с клоном ветки) - правка его байтов
остановила бы пакеты L1 до пересборки. Остальная постановка v3 - sandiaD_inlet.apply без изменений.

Проба 3 (правка тела C++, README камеры, «Проба 3»): у оси клина центр ячейки - r = 2,07e-4 м (m3g), проверка
«r < SMALL» не срабатывает, и Ur/r усиливает численный шум ряда оси (Ur там не задан ничем, кроме схемы) в ~4,8e3 раз;
отрицательный chi шёл явным источником (eqn.source) и мог увести epsilon в минус. Теперь (POPE_GUARD):
- ячейки с r < POPE_RMIN_FACTOR × r_оси пропускаются (r_оси - наименьший |x| центров по всем рангам; 3 r_оси = 2 dr
  первого ряда призм оси: на m3g - 6,2e-4 м, два ряда у оси без поправки);
- |chi| ограничен POPE_CHI_MAX (1; оценка: в слое смешения круглой струи chi порядка 0,1-0,2 по k S/eps ≈ 3,3);
- chi >= 0 - явный источник eqn.source() -= S V; chi < 0 - неявный сток eqn.diag() += Sp V, Sp = rho Ceps3 chi eps/k
  <= 0 (знак - как у fvm::Sp: член + Sp eps справа, после переноса - + |Sp| V в диагональ, epsilon не уходит в минус);
- строка журнала та же в начале («popeCorrection: Ceps3 ... max|S| ...»), дальше max|Sp|, rMin, skipped, clipped.

  python3 sandiaD_pope.py <те же ключи, что sandiaD_inlet.py> --pope
Коды - как у sandiaD_inlet.py: 0 - готово; 2 - ключи; 3 - нет файла LDV, sha256 не та или в записи Pope нет
обязательной записи (cfd/calib_sandiaD.sh - код 21); 4 - в словаре нет нужной записи.
"""
from __future__ import annotations

import contextlib
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sandiaD_inlet as INL  # noqa: E402

# CodedFvSource.C v2512, CodedSource<Type>::read: fields - l.166, name - l.170, codeCorrect - l.177, codeAddSup |
# codeAddSupRho - l.182-189 (хотя бы одна), codeConstrain - l.192-201 (lookupEntryCompat: без записи - FATAL IO ERROR)
POPE_REQUIRED = ("name", "fields", "codeCorrect", "codeConstrain")
POPE_ONE_OF = ("codeAddSup", "codeAddSupRho")
POPE_CONTRACT = "v2512 CodedFvSource.C: name, fields, codeCorrect, codeConstrain, codeAddSup|codeAddSupRho"

_ANCHOR = "\n    codeInclude\n"
_BLOCKS = """
    codeCorrect
    #{
    #};

    codeConstrain
    #{
    #};
"""
if INL.POPE_ENTRY.count(_ANCHOR) != 1:
    raise RuntimeError("sandiaD_inlet.POPE_ENTRY: нет одной записи codeInclude - место пустых блоков v2512 не найдено")
POPE_ENTRY = INL.POPE_ENTRY.replace(_ANCHOR, _BLOCKS + _ANCHOR)

# проба 3: тело поправки с защитой оси, ограничением chi и неявным стоком (докстрока модуля)
POPE_RMIN_FACTOR = 3.0
POPE_CHI_MAX = 1.0
_BODY_OLD = """        scalarField S(V.size(), Zero);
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
"""
_BODY_NEW = f"""        scalarField S(V.size(), Zero);       // chi >= 0: явный источник
        scalarField Sp(V.size(), Zero);      // chi < 0: неявный сток, коэффициент <= 0 (в диагональ)
        scalar rAxis = GREAT;                // центр ряда оси (m3g: 2.07e-4 м)
        forAll(C, i)
        {{
            rAxis = min(rAxis, mag(C[i].x()));
        }}
        reduce(rAxis, minOp<scalar>());
        const scalar rMin = {POPE_RMIN_FACTOR!r}*rAxis;    // 3 r оси = 2 dr первого ряда: два ряда у оси без поправки
        const scalar chiMax = {POPE_CHI_MAX!r};
        label nSkip = 0;
        label nClip = 0;
        forAll(S, i)
        {{
            const scalar r = mag(C[i].x());
            if (r < rMin)
            {{
                ++nSkip;
                continue;
            }}
            const scalar ki = max(k[i], SMALL);
            const scalar ei = max(eps[i], SMALL);
            const scalar w = gradU[i].xz() - gradU[i].zx();
            scalar chi = 0.25*pow3(ki/ei)*sqr(w)*U[i].x()/r;
            if (mag(chi) > chiMax)
            {{
                chi = sign(chi)*chiMax;
                ++nClip;
            }}
            if (chi >= 0)
            {{
                S[i] = rho[i]*Ceps3*chi*sqr(ei)/ki;
            }}
            else
            {{
                Sp[i] = rho[i]*Ceps3*chi*ei/ki;
            }}
        }}
        eqn.source() -= S*V;
        eqn.diag() += Sp*V;
        reduce(nSkip, sumOp<label>());
        reduce(nClip, sumOp<label>());
        Info<< "popeCorrection: Ceps3 " << Ceps3 << " max|S| " << gMax(mag(S)) << " max|Sp| " << gMax(mag(Sp))
            << " rMin " << rMin << " skipped " << nSkip << " clipped " << nClip << endl;
"""
if POPE_ENTRY.count(_BODY_OLD) != 1:
    raise RuntimeError("sandiaD_inlet.POPE_ENTRY: тело поправки не то - защиту оси некуда поставить")
POPE_ENTRY = POPE_ENTRY.replace(_BODY_OLD, _BODY_NEW)
POPE_GUARD = dict(r_min=f"{POPE_RMIN_FACTOR:g} × r оси (наименьший |x| центров)", chi_max=POPE_CHI_MAX,
                  negative_chi="неявно: eqn.diag() += Sp V, Sp = rho Ceps3 chi eps/k <= 0")
# признаки защиты в тексте записи - второй способ к записанному (readback и тесты)
GUARD_MARKS = dict(r_floor=r"if \(r < rMin\)", chi_clip=r"if \(mag\(chi\) > chiMax\)",
                   implicit_sink=r"eqn\.diag\(\) \+= Sp\*V", no_small_guard=r"if \(r < SMALL\)")


def guard_marks(entry: str) -> dict:
    """признаки защиты оси в записи popeCorrection: r_floor, chi_clip, implicit_sink - есть; no_small_guard - нет
    прежней проверки r < SMALL (True - её нет)"""
    has = {k: bool(re.search(p, entry)) for k, p in GUARD_MARKS.items()}
    has["no_small_guard"] = not has["no_small_guard"]
    return has


def pope_missing(entry: str) -> list[str]:
    """записи coded fvOption, без которых CodedSource::read v2512 падает; пусто - всё на месте. Ключи ищутся в начале
    строки вне блоков #{ ... #} (строка кода C++ ключом не считается); нет ни codeAddSup, ни codeAddSupRho -
    'codeAddSup|codeAddSupRho'"""
    t = re.sub(r"#\{.*?#\}", "#{#}", entry, flags=re.S)
    has = {k: bool(re.search(r"(?m)^\s*" + re.escape(k) + r"\b", t)) for k in (*POPE_REQUIRED, *POPE_ONE_OF)}
    miss = [k for k in POPE_REQUIRED if not has[k]]
    if not any(has[k] for k in POPE_ONE_OF):
        miss.append("|".join(POPE_ONE_OF))
    return miss


def add_pope(case: Path) -> dict:
    """запись popeCorrection в constant/fvOptions (как sandiaD_inlet.add_pope) - после проверки записей v2512"""
    fo = Path(case) / "constant" / "fvOptions"
    t = fo.read_text(encoding="utf-8")
    if "popeCorrection" in t:
        raise ValueError("в constant/fvOptions уже есть popeCorrection")
    entry = POPE_ENTRY.replace("CEPS3", f"{INL.POPE_CEPS3:g}")
    miss = pope_missing(entry)
    if miss:
        raise ValueError(f"popeCorrection: нет записей {', '.join(miss)} ({POPE_CONTRACT}) - решатель упадёт на старте")
    m = re.search(r"\n// \*{10,}", t)
    t = (t[:m.start()] + entry + t[m.start():]) if m else t + entry
    fo.write_text(t, encoding="utf-8")
    return dict(fvOption="popeCorrection", type="scalarCodedSource", Ceps3=INL.POPE_CEPS3,
                source="+rho Ceps3 chi eps^2/k, chi = k^3/(4 eps^3) (dUz/dr - dUr/dz)^2 Ur/r", contract=POPE_CONTRACT,
                guard=POPE_GUARD)


_INL_READBACK = INL.readback


def entry_text(ft: str, start: int) -> str:
    """текст записи словаря от start до её закрывающей «}» (скобки внутри блоков кода #{ ... #} не считаются); нет
    скобок - до конца текста"""
    masked = re.sub(r"#\{.*?#\}", lambda m: " " * len(m.group(0)), ft, flags=re.S)
    i = masked.find("{", start)
    if i < 0:
        return ft[start:]
    depth = 0
    for j in range(i, len(masked)):
        if masked[j] == "{":
            depth += 1
        elif masked[j] == "}":
            depth -= 1
            if depth == 0:
                return ft[start:j + 1]
    return ft[start:]


def readback(case: Path, mesh: str) -> dict:
    """sandiaD_inlet.readback + записи Pope v2512 в fvOptions: codeCorrect, codeConstrain, missing (None - записи нет)"""
    res = _INL_READBACK(case, mesh)
    fo = Path(case) / "constant" / "fvOptions"
    ft = fo.read_text(encoding="utf-8") if fo.exists() else ""
    mp = re.search(r"(?m)^\s*popeCorrection\s*$", ft)
    pe = entry_text(ft, mp.start()) if mp else ""       # только запись popeCorrection, не записи после неё
    res["readback_0orig"]["fvOptions"].update(codeCorrect=bool(re.search(r"\bcodeCorrect\s*#\{", pe)),
                                              codeConstrain=bool(re.search(r"\bcodeConstrain\s*#\{", pe)),
                                              missing=pope_missing(pe) if mp else None,
                                              guard=guard_marks(pe) if mp else None)
    return res


@contextlib.contextmanager
def _v2512():
    """sandiaD_inlet.apply и main зовут add_pope и readback по имени модуля - на время вызова они отсюда"""
    saved = INL.add_pope, INL.readback
    INL.add_pope, INL.readback = add_pope, readback
    try:
        yield
    finally:
        INL.add_pope, INL.readback = saved


def apply(*args, **kw) -> dict:
    with _v2512():
        return INL.apply(*args, **kw)


def main(argv=None) -> int:
    with _v2512():
        return INL.main(argv)


if __name__ == "__main__":
    sys.exit(main())
