#!/usr/bin/env python3
"""Сводка семейства «корпус-оболочка и рама» → evo_shell_results.json (числа — из файлов прогона, ничего не вписывается руками).

  python3 shell_report.py [--run DIR] [--ccx-dir DIR …] [--cases verify_elites.json …] [--ccx f1.json …] [--patch patch_scan.json]
                          [--sdf sdf.json] [--gallery-o g.json] [--gallery-k g.json] [--plan plan.txt] --out evo_shell_results.json
DIR (--run) — папка прогона эволюции (merged_o/k.json, nsga_o/k.json, polish_o/k.json); без неё — только сводка CalculiX.
--ccx-dir — папка пакета CalculiX (ищутся */ccx_result.json на любой глубине; имя папки случая — его метка c###),
--cases — списки случаев пакета (verify_elites.json, verify_ccx_v2*.json; по умолчанию — те, что лежат рядом): метка →
геном, вид случая, роль, схема опор.

Сводка CalculiX (план исправлений 03.12.2026, п. 16; решения владельца 03.12.2026):
- роль случая: elite / system_reference (литые эталоны c021–c023, c045–c047) / element_check (c048 — гладкий цилиндр без
  балок, масс и опор: проверка элемента против Доннелла). С проверкой элемента элиты НЕ сравниваются; базой системы
  служат эталоны — с оговоркой, что схема опор у них та же, и общее для всех системных случаев смещение они не выявят;
- схема опор — у каждого случая (поле результата; у результатов генератора до 04.12.2026 поля нет — там схема
  статически определимая: *BOUNDARY NMA 1–3, NMB 2–3, NMR 2 = determinate);
- тип моды — по долям кинетической энергии и направлению (shell_ccx.mode_kind по подписи моды). У прежнего генератора
  подпись — по месту наибольшего смещения: она сохраняется отдельным полем и механизмом не считается;
- напряжения балок — по наборам STRUT_F, STRUT_R, FINGER; жёсткие связи (ротор, пауки, пятна) — отдельным полем
  «нефизично». У прежнего генератора был один максимум по всем балкам и связям — он в поле «нефизично»;
- прочность стенки — u = p99 ccx по зоне / допускаемое; допускаемое = K_ROUTE(способ)·σ0,2(материал, T зоны INP)/SF_YIELD
  (печать — 0,9·σ0,2(T)/1,5, как в плане 03.12.2026, разд. 2). Быстрая модель берёт наибольшую T профиля в зоне — у
  случаев на границе u ≈ 1 это меняет счёт на единицы; поэтому в сводке есть и число случаев у границы (|u − 1| ≤ 0,05);
- постановка шага 1 (решение владельца 04.12.2026): рабочая — шпонка, подогнанная по горячему (growth = hot_fit);
  запертый рост (growth = locked: rear_lat и both_x без подгонки, в том числе пакет v2, посчитанный генератором до
  решения) — колонка чувствительности: публикуется с подписью, в отбор не идёт; группы сводки разделены по постановке;
  strength_columns — u по случаю колонками «рабочая / rear_lat запертый / both_x запертый» и сколько стало хуже против
  рабочей, итог — по каждой конфигурации (генератор, сетка, вариант и картридж, колодки цапф, массы, преднагружение)
  отдельно. Рабочую колонку дают и случаи determinate того же генератора: шаг 1 у них тот же (STEP1_SAME_NOTE); группы
  сводки разделены и по колодкам цапф (pad_bc: пакет замера, решение владельца 04.12.2026);
- критерий частот — полосы владельца ±15 % вокруг 1× и 2× частоты каждого ротора, 50 и 100 Гц (shell_model.FREQ_BANDS):
  band_check из результата ccx, у прежних результатов — тот же band_check по их freq_Hz (мод там 12: полосы выше
  наибольшей найденной частоты не проверены — статус «неполное покрытие»).
"""
import argparse
import datetime
import glob
import json
import os
import platform
import statistics
import sys

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")   # один поток BLAS: на занятой машине импорт shell_model иначе идёт минутами

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import shell_model as SM  # noqa: E402

KEYS = ("mass_kg", "n_eff", "parts", "fasteners", "pipe_joints", "service", "q", "f_min_sys_Hz", "freq_n_in_band", "freq_worst_f_Hz",
        "freq_worst_band", "freq_worst_kind", "freq_status", "mounts", "k_x_sys", "k_y_sys", "f_min_Hz", "cons_freq_old", "u_wall",
        "u_core", "u_strut_f", "u_strut_r", "u_cage", "lat_frac", "D_env", "printer", "pieces", "overhang", "pore_m", "curv_excess")

ROLE_ELITE, ROLE_REF, ROLE_ELEM = "elite", "system_reference", "element_check"
LEGACY_MOUNTS = "determinate"        # схема генератора до 04.12.2026 (поля mounts в результате нет)
LEGACY_MOUNTS_NOTE = "прежний генератор: *BOUNDARY NMA 1–3, NMB 2–3, NMR 2 — статически определимо (x держит только цапфа A)"
U_NEAR = 0.05                        # «у границы»: |u − 1| ≤ U_NEAR
REF_NOTE = ("база системы — литые эталоны (c021–c023 оболочки, c045–c047 картриджа); схема опор у них та же, что у элит, "
            "поэтому общее для всех системных случаев смещение (схема крепления, податливость пакета) они не выявят")
ELEM_NOTE = ("проверка элемента: гладкий цилиндр без балок, масс и опор против формулы Доннелла — не эталон двигателя; "
             "с элитами не сравнивается")
# постановка шага 1 (решение владельца 04.12.2026: рабочая — шпонка, подогнанная по горячему); подписи — одно место с
# shell_ccx.GROWTH: shell_model.GROWTH_POSTURE
GROWTH_NOTE = SM.GROWTH_POSTURE
STEP1_SAME_NOTE = ("шаг 1 входа ccx у rear_lat с подгонкой по горячему и у determinate совпадает побайтно (те же связи MA xyz, "
                   "MB yz, MR y, те же нагрузки и температура; test_shell_ccx: test_hot_fit_step1_is_determinate), поэтому "
                   "рабочую прочность rear_lat дают и случаи determinate той же сетки и конструкции")
OLD_KIND_NOTE = ("подпись прежнего генератора — по месту наибольшего смещения, без масс и направления: механизм моды она "
                 "не показывает (тип по энергии — у результатов с полем energy)")


def _o(o):
    return {k: (round(float(o[k]), 4) if isinstance(o.get(k), (int, float, np.floating)) and not isinstance(o.get(k), bool) else o.get(k))
            for k in KEYS if k in o}


def _r(x, n=4):
    return None if x is None else round(float(x), n)


# =========================================================================== критерии
def freq_criteria():
    """критерий частот (решение владельца 03.12.2026) и схемы опор — из shell_model (одна точка правды)"""
    u = SM.freq_unc_info()
    bands = SM.freq_bands(unc=1.0)
    return dict(criterion=SM.FREQ_BANDS["source"], half_width=SM.FREQ_BANDS["half_width"],
                centers=[dict(c) for c in SM.FREQ_BANDS["centers"]], f_rotors_Hz=SM.rotor_freqs(),
                bands=[dict(name=b["name"], fc_Hz=_r(b["fc"], 3), lo_Hz=_r(b["lo"], 3), hi_Hz=_r(b["hi"], 3), source=b["source"]) for b in bands],
                cover_Hz=_r(SM.freq_cover_Hz(unc=1.0), 3), model_unc=u,
                mounts_default=SM.MOUNTS_DEFAULT, mount_schemes=SM.MOUNT_SCHEMES,
                mounts_note="rear_lat — решение владельца 03.12.2026 «цапфы + задняя шпонка»: цапфа A держит x, y, z; цапфа B — y, z "
                            "(скользит по x); задняя опора снизу — y и x; determinate и both_x — для чувствительности",
                old=dict(f_margin=SM.F_MARGIN, f_op_Hz=SM.INP["f_op"],
                         note="прежний критерий «все частоты ≥ 1,15·f_op» — заменён полосами 03.12.2026, только для сравнения"))


# =========================================================================== случаи CalculiX
def load_cases(paths):
    """метка → случай из списков пакета (verify_elites.json и др.); повтор метки с другим содержимым — ошибка"""
    out = {}
    for fn in paths:
        with open(fn, encoding="utf-8") as f:
            for c in json.load(f)["cases"]:
                t = c.get("tag")
                if t is None:
                    continue
                if t in out and out[t] != c:
                    raise ValueError(f"метка {t} в списках случаев встречается с разным содержимым ({fn})")
                out[t] = c
    return out


def load_ccx_dir(d):
    """[(метка, результат)] — все ccx_result.json под папкой; метка — имя папки случая"""
    rows = []
    for fn in sorted(glob.glob(os.path.join(d, "**", "ccx_result.json"), recursive=True)):
        with open(fn, encoding="utf-8") as f:
            rows.append((os.path.basename(os.path.dirname(fn)), json.load(f), os.path.relpath(fn, d)))
    return rows


def case_role(res, case=None):
    """роль: из результата, затем из списка случаев (поле role или вид), затем по uid (прежние результаты без роли)"""
    if res.get("role"):
        return res["role"]
    if case:
        if case.get("role"):
            return case["role"]
        return {"canonical": ROLE_ELEM, "reference": ROLE_REF}.get(case.get("kind"), ROLE_ELITE)
    uid = str(res.get("uid") or "")
    if uid == "canonical":
        return ROLE_ELEM
    return ROLE_REF if uid.startswith(("ref-", "ref:")) else ROLE_ELITE


def case_params(case):
    """параметры формы случая (геном или опорная форма); None — если в списке случаев их нет"""
    if not case:
        return None
    if case.get("kind") == "reference" and case.get("reference"):
        return SM.reference_params(case["variant"], case["reference"])
    if case.get("genome") is not None:
        return SM.decode(case["genome"])
    return None


def shell_material(p):
    """материал стенки и коэффициент способа — как в shell_model.evaluate_params"""
    route = p["route"]
    mat = "ti64" if route == "печать" else p["cast_mat"]
    k = SM.K_ROUTE["печать"] if route == "печать" else (SM.K_ROUTE["литьё_ti"] if mat == "ti64" else SM.K_ROUTE["литьё_сталь"])
    return route, mat, k


def zone_allow_Pa(p, zone_name):
    """допускаемое по зоне: K_ROUTE·σ0,2(материал, T зоны INP)/SF_YIELD, Па"""
    _, mat, k = shell_material(p)
    zn = next(z for z in SM.INP["zones"] if z["name"] == zone_name)
    return k * SM.mat_props(mat, float(zn["T"]))["sy"] / SM.SF_YIELD, float(zn["T"])


def strength(ccx, p):
    """u = p99 ccx / допускаемое по каждой зоне стенки; наибольшее и его зона"""
    zs = ccx.get("zones") or {}
    if not zs or p is None:
        return None
    route, mat, k = shell_material(p)
    rows = []
    for name, v in zs.items():
        allow, T = zone_allow_Pa(p, name)
        rows.append(dict(zone=name, p99_MPa=_r(v["vm_p99_MPa"], 2), T_C=_r(T, 1), allow_MPa=_r(allow / 1e6, 2),
                         u=_r(v["vm_p99_MPa"] * 1e6 / allow, 4)))
    w = max(rows, key=lambda r: r["u"])
    out = dict(route=route, material=mat, k_route=k, rows=rows, u_max=w["u"], zone_max=w["zone"],
               p99_max_MPa=max(r["p99_MPa"] for r in rows),
               basis="u = p99 ccx по зоне (без полос у опор и мест крепления балок) / [K_ROUTE·σ0,2(T зоны INP)/SF_YIELD]")
    # постановка шага 1 (решение владельца 04.12.2026): рабочая — шпонка подогнана по горячему (hot_fit); запертый рост
    # (rear_lat, both_x без подгонки: в напряжениях шага 1 — тепловая реакция опор, c000 ≈ 3,5·10⁵ Н по x на MA и MR) —
    # колонка чувствительности: публикуется с подписью, в отбор не идёт; статически определимая схема — рост свободен
    g = growth(ccx)
    out.update(growth=g, posture=GROWTH_NOTE[g], working_step1=(g != "locked"), thermal_lock_step1=ccx.get("thermal_lock_step1") or {})
    if g == "locked":
        out["note"] = ccx.get("strength_step1_note") or "запертый рост: шаг 1 включает тепловую реакцию опор — чувствительность"
    return out


def growth(ccx):
    """постановка шага 1 по результату: locked — связи запирают тепловой рост; hot_fit — запирающие связи сняты в шаге 1;
    free — запирающих связей у схемы нет (determinate; прежний генератор — тоже determinate)"""
    if ccx.get("growth") in GROWTH_NOTE:
        return ccx["growth"]
    if ccx.get("thermal_lock_step1"):
        return "locked"
    return "hot_fit" if ccx.get("hot_fit") else "free"


def mode_rows(ccx):
    """моды: частота и тип по энергии и направлению (shell_ccx.mode_kind); у прежних результатов — только место максимума"""
    out = []
    kind_fn = None
    for m in ccx.get("modes") or []:
        r = dict(f_Hz=m.get("f_Hz"))
        if "energy" in m:
            if kind_fn is None:
                import shell_ccx as SC   # лениво: генератор ccx нужен только для подписи по энергии
                kind_fn = SC.mode_kind
            r.update(kind=kind_fn(m), kind_source="энергия и направление (shell_ccx.mode_kind)",
                     energy=m["energy"], dir=m.get("dir"), rigid=m.get("rigid"), ring=m.get("ring"))
        else:
            r.update(kind=None, kind_source=OLD_KIND_NOTE, kind_max_place=m.get("kind"), max_at_r_z=m.get("max_at_r_z"))
        out.append(r)
    return out


def bands(ccx):
    """проверка полос: из результата ccx; у прежних результатов — band_check по их частотам (покрытие — до наибольшей)"""
    fr = ccx.get("freq_Hz") or []
    if ccx.get("bands"):
        b = ccx["bands"]
        src = "band_check ccx (результат)"
    elif fr:
        import shell_ccx as SC
        b = SC.band_check(fr, cover_Hz=float(max(fr)))
        src = "band_check по freq_Hz результата (пересчёт отчёта; мод столько, сколько посчитано)"
    else:
        return None
    return dict(status=b["status"], ok=b["ok"], n_violations=b["n_violations"], worst=b.get("worst"), cover_Hz=b.get("cover_Hz"),
                uncovered=b.get("uncovered"), half_width=b.get("half_width"), table=b.get("table"), source=src,
                violations=[dict(mode=v["mode"], f_Hz=v["f_Hz"], band=v["band"], margin=v["margin"]) for v in b.get("violations", [])])


def beams(ccx):
    """напряжения балок по наборам; жёсткие связи — отдельно, «нефизично»"""
    if "beam_vm_max_MPa" in ccx:
        return dict(physical_MPa=ccx["beam_vm_max_MPa"], at_r_z=ccx.get("beam_vm_max_at_r_z"),
                    nonphysical_MPa=ccx.get("stiff_vm_max_MPa_nonphysical"), note=ccx.get("stiff_note"))
    if "beam_expanded_vm_max_MPa" in ccx:
        return dict(physical_MPa={"STRUT_F": None, "STRUT_R": None, "FINGER": None},
                    nonphysical_MPa={"все балки и связи (прежний генератор)": _r(ccx["beam_expanded_vm_max_MPa"], 1)},
                    note="прежний генератор: один максимум по всем балкам и жёстким связям (E 2·10¹³ Па) — это связи, "
                         "число нефизично; по наборам STRUT_F, STRUT_R, FINGER — в пакете 1")
    return None


def ccx_row(tag, res, case=None, src=None):
    """одна строка сводки CalculiX"""
    c = res.get("ccx") or {}
    role = case_role(res, case)
    row = dict(tag=tag, uid=res.get("uid"), variant=res.get("variant") or (case or {}).get("variant"), role=role, file=src,
               pack=(case or {}).get("pack"), src_tag=(case or {}).get("src_tag"), pair=(case or {}).get("pair"))
    if case and case.get("uid") is not None and res.get("uid") is not None and case["uid"] != res["uid"]:
        row["error"] = f"метка {tag}: uid результата {res['uid']!r} ≠ uid списка случаев {case['uid']!r}"
        return row
    if res.get("error") or c.get("error"):
        row["error"] = str(res.get("error") or c.get("error"))[:300]
        return row
    has_mounts = "mounts" in c or "mounts" in res     # генератор с 04.12.2026 всегда пишет схему опор
    gen = "с 04.12.2026" if has_mounts else "до 04.12.2026"
    fr = c.get("freq_Hz") or []
    row.update(generator=gen, mesh=c.get("mesh"), seconds=c.get("seconds"), freq_Hz=fr, f1_Hz=(fr[0] if fr else None))
    if role == ROLE_ELEM:
        row.update(donnell_Hz=res.get("donnell_Hz"), ratio_to_donnell=res.get("ratio"), note=ELEM_NOTE)
        return row
    row.update(mounts=c.get("mounts") or res.get("mounts") or LEGACY_MOUNTS,
               mounts_source=("поле результата" if has_mounts else LEGACY_MOUNTS_NOTE),
               cartridge=c.get("cartridge") if "cartridge" in c else ("legacy" if row["variant"] == "картридж" else None),
               extra_masses=bool(c.get("extra_masses", False)), perturbation=bool(c.get("perturbation", False)),
               genome_key=(json.dumps([round(float(x), 12) for x in case["genome"]]) if case and case.get("genome") is not None else None),
               modes=mode_rows(c), bands=bands(c), beams=beams(c), k_x_N_m=c.get("k_x_N_m"), k_y_N_m=c.get("k_y_N_m"),
               k_z_N_m=c.get("k_z_N_m"), E_basis=c.get("E_basis"), pad_bc=c.get("pad_bc"), hot_fit=c.get("hot_fit"),
               thermal_lock_step1=c.get("thermal_lock_step1"), growth=growth(c),
               support_reaction_step1=_support_brief(c.get("support_reaction_step1")), pad_u_step1=c.get("pad_u_step1"),
               mass_check=c.get("mass_check"), shell_vm_max_MPa=c.get("shell_vm_max_MPa"),
               shell_vm_note="наибольшее по стенке без полос у опор и креплений балок — всё ещё особые точки балочной модели",
               strength=strength(c, case_params(case)))
    cmp_ = res.get("compare") or {}
    row["cheap"] = {k: cmp_.get(k) for k in ("cheap_f_beam_Hz", "cheap_f_shell_Hz", "cheap_f_min_sys_Hz", "cheap_f_lat_Hz", "cheap_f_vert_Hz",
                                             "cheap_f_ax_Hz", "cheap_k_x_sys", "cheap_k_y_sys", "cheap_k_z_sys", "cheap_freq_E",
                                             "cheap_u_wall", "cheap_u_cage", "mode_pairs") if k in cmp_}
    return row


def _support_brief(sr):
    """реакции опор шага 1 (только удерживаемые направления): сумма и наибольшая по модулю составляющая по колодкам"""
    if not sr:
        return None
    pads = sr.get("pads_N") or {}
    big = max(((n, ax, v) for n, vec in pads.items() for ax, v in zip("xyz", vec or []) if isinstance(v, (int, float))),
              key=lambda t: abs(t[2]), default=None)
    return dict(sum_N=sr.get("sum_N"), max_pad=(dict(pad=big[0], dir=big[1], N=big[2]) if big else None),
                pads_with_beam_knots=sr.get("pads_with_beam_knots"))


def _rng(xs):
    xs = [x for x in xs if x is not None]
    return [_r(min(xs), 3), _r(max(xs), 3)] if xs else None


def group_key(r):
    """конфигурация группы сводки: генератор, сетка, схема опор, постановка шага 1, массы, преднагружение, колодки цапф
    (pad_bc — последним: пакет замера колодок, решение владельца 04.12.2026, не смешивает clamp и pin)"""
    return (r.get("generator"), r.get("mesh"), r.get("mounts"), r.get("growth"), r.get("extra_masses"), r.get("perturbation"),
            r.get("pad_bc"))


def group_summary(rows):
    """сводка одной конфигурации (генератор, сетка, схема опор, постановка шага 1, массы, преднагружение, колодки цапф) по
    вариантам и конструкции картриджа"""
    out = dict(cases=len(rows), variants={})
    uniq_all = []
    for (v, cart) in sorted({(r["variant"], r.get("cartridge")) for r in rows}, key=str):
        sub = [r for r in rows if r["variant"] == v and r.get("cartridge") == cart]
        refs = [r for r in sub if r["role"] == ROLE_REF]
        el_all = [r for r in sub if r["role"] == ROLE_ELITE]
        seen, el, dup = {}, [], {}
        for r in el_all:                      # уникальные элиты — по геному (повтор генома считается один раз)
            k = r.get("genome_key") or r["tag"]
            if k in seen:
                dup[r["tag"]] = seen[k]
            else:
                seen[k] = r["tag"]
                el.append(r)
        su = [r for r in el if r.get("strength")]
        uniq_all += el
        f_ref = statistics.median([r["f1_Hz"] for r in refs if r.get("f1_Hz")]) if any(r.get("f1_Hz") for r in refs) else None
        first_kind = {ROLE_ELITE: {}, ROLE_REF: {}}
        for r in el + refs:
            k = (r["modes"][0]["kind"] if r.get("modes") else None) or "нет подписи по энергии (прежний генератор)"
            first_kind[r["role"]][k] = first_kind[r["role"]].get(k, 0) + 1
        bs = {}
        for r in el:
            s = (r.get("bands") or {}).get("status", "нет частот")
            bs[s] = bs.get(s, 0) + 1
        cheap_fb = [r["cheap"]["cheap_f_beam_Hz"][0] for r in el if (r.get("cheap") or {}).get("cheap_f_beam_Hz")]
        blk = dict(
            cartridge=cart, elites=len(el_all), elites_unique=len(el), duplicates=dup, references=[r["tag"] for r in refs],
            f1_elites_Hz=_rng([r["f1_Hz"] for r in el]), f1_references_Hz=_rng([r["f1_Hz"] for r in refs]),
            vs_references=dict(f1_ref_median_Hz=_r(f_ref, 3), note=REF_NOTE,
                               ratio_f1_elite_to_ref=_rng([r["f1_Hz"] / f_ref for r in el if r.get("f1_Hz")]) if f_ref else None),
            first_mode_kind_elites=first_kind[ROLE_ELITE], first_mode_kind_references=first_kind[ROLE_REF], bands_status_elites=bs,
            bands_ok_elites=sum(1 for r in el if (r.get("bands") or {}).get("ok")),
            cheap_f_beam0_elites_Hz=_rng(cheap_fb),
            strength=dict(cases=len(su), n_thermal_lock=sum(1 for r in su if r["strength"].get("thermal_lock_step1")),
                          n_u_gt_1=sum(1 for r in su if r["strength"]["u_max"] > 1.0),
                          n_u_near_1=sum(1 for r in su if abs(r["strength"]["u_max"] - 1.0) <= U_NEAR),
                          p99_max_median_MPa=_r(statistics.median([r["strength"]["p99_max_MPa"] for r in su]), 2) if su else None,
                          worst=[dict(tag=r["tag"], u=r["strength"]["u_max"], zone=r["strength"]["zone_max"])
                                 for r in sorted(su, key=lambda r: -r["strength"]["u_max"])[:8]],
                          references=[dict(tag=r["tag"], u=r["strength"]["u_max"], zone=r["strength"]["zone_max"]) for r in refs
                                      if r.get("strength")],
                          basis="уникальные элиты; u = p99 ccx / [K_ROUTE·σ0,2(T зоны INP)/SF_YIELD]", near=U_NEAR),
            beams_physical_max_MPa={g: _rng([((r.get("beams") or {}).get("physical_MPa") or {}).get(g) for r in el + refs])
                                    for g in ("STRUT_F", "STRUT_R", "FINGER")})
        out["variants"][v + (f" ({cart})" if v == "картридж" and cart else "")] = blk
    out["strength_all"] = strength_count(uniq_all)
    return out


def strength_count(elites):
    """прочность по всем уникальным элитам конфигурации: сколько с u > 1, сколько у границы, медиана наибольшего p99"""
    su = [r for r in elites if r.get("strength")]
    return dict(elites_unique=len(elites), cases=len(su), n_u_gt_1=sum(1 for r in su if r["strength"]["u_max"] > 1.0),
                n_u_near_1=sum(1 for r in su if abs(r["strength"]["u_max"] - 1.0) <= U_NEAR), near=U_NEAR,
                p99_max_median_MPa=_r(statistics.median([r["strength"]["p99_max_MPa"] for r in su]), 2) if su else None,
                u_gt_1=sorted(r["tag"] for r in su if r["strength"]["u_max"] > 1.0))


COLS = (("working", "рабочая: rear_lat, шпонка по горячему"), ("rear_lat_locked", "rear_lat, запертый рост"),
        ("both_x_locked", "both_x, запертый рост"))


def _col_of(r):
    """в какую колонку прочности идёт строка: рабочая (rear_lat hot_fit или determinate — тот же шаг 1), запертый рост"""
    m, g = r.get("mounts"), r.get("growth")
    if m == "rear_lat":
        return "working" if g == "hot_fit" else ("rear_lat_locked" if g == "locked" else None)
    if m == "determinate" and g == "free" and r.get("generator") == "с 04.12.2026":     # тот же шаг 1 — только у этого генератора
        return "working_det"
    if m == "both_x" and g == "locked":
        return "both_x_locked"
    return None


# конфигурация итога колонок прочности: прогоны разных конфигураций не сводятся в один итог и не считаются дублями друг друга
# (ревью 04.12.2026: прежде итог был один на все сетки и колодки — прогон того же генома с шарнирными цапфами помечался
# дублем и выпадал, а прогоны на двух сетках давали двойной счёт элит)
CFG_FIELDS = ("generator", "mesh", "variant", "cartridge", "pad_bc", "extra_masses", "perturbation")


def _cfg(r):
    return tuple(r.get(k) for k in CFG_FIELDS)


def strength_columns(rows):
    """прочность стенки колонками по случаю (решение владельца 04.12.2026): рабочая постановка — rear_lat с подгонкой шпонки
    по горячему; если такого прогона нет — determinate той же конфигурации (CFG_FIELDS) и генератора с 04.12.2026 (шаг 1
    тот же — STEP1_SAME_NOTE); запертый рост rear_lat и both_x — колонки чувствительности. Итог — по каждой конфигурации
    отдельно (summary: список): сколько уникальных элит с u > 1, и против рабочей — у скольких u стало больше (хуже) и
    меньше; дубль — повтор генома в той же конфигурации"""
    by = {}
    for r in rows:
        st, col = r.get("strength"), _col_of(r)
        if not st or col is None:
            continue
        key = _cfg(r) + (r.get("src_tag") or r["tag"],)
        ent = by.setdefault(key, dict(role=r["role"], genome_key=r.get("genome_key")))
        ent[col] = dict(tag=r["tag"], u_max=st["u_max"], zone_max=st["zone_max"], p99_max_MPa=st["p99_max_MPa"])
    table, seen = [], set()
    for key in sorted(by, key=str):
        ent, cfg = by[key], key[:-1]
        w = ent.get("working") or ent.get("working_det")
        row = dict(zip(CFG_FIELDS, cfg), case=key[-1], role=ent["role"], working=w,
                   working_source=("rear_lat hot_fit" if ent.get("working") else ("determinate (тот же шаг 1)" if w else None)),
                   rear_lat_locked=ent.get("rear_lat_locked"), both_x_locked=ent.get("both_x_locked"))
        gk = cfg + (ent.get("genome_key") or key[-1],)
        row["duplicate"] = gk in seen
        seen.add(gk)
        table.append(row)
    summary = []
    for cfg in sorted({_cfg(t) for t in table}, key=str):
        sub = [t for t in table if _cfg(t) == cfg]
        blk = dict(zip(CFG_FIELDS, cfg))
        for col, label in COLS:
            el = [t for t in sub if t["role"] == ROLE_ELITE and not t["duplicate"] and t.get(col)]
            s = dict(label=label, elites_unique=len(el), n_u_gt_1=sum(1 for t in el if t[col]["u_max"] > 1.0),
                     n_u_near_1=sum(1 for t in el if abs(t[col]["u_max"] - 1.0) <= U_NEAR))
            if col != "working":
                both = [t for t in el if t.get("working")]
                s.update(vs_working_cases=len(both), worse=sum(1 for t in both if t[col]["u_max"] > t["working"]["u_max"]),
                         better=sum(1 for t in both if t[col]["u_max"] < t["working"]["u_max"]),
                         u_ratio_to_working=_rng([t[col]["u_max"] / t["working"]["u_max"] for t in both if t["working"]["u_max"]]))
            blk[col] = s
        summary.append(blk)
    return dict(rows=table, summary=summary, note=STEP1_SAME_NOTE,
                basis="u = p99 ccx по зоне / [K_ROUTE·σ0,2(T зоны INP)/SF_YIELD]; итог — по конфигурации " + ", ".join(CFG_FIELDS)
                      + "; уникальные элиты — по геному внутри конфигурации")


def mesh_pairs(rows):
    """сходимость сетки (пакет 3): случай с полем pair против своей пары на сетке fine — отношения частот и жёсткостей"""
    by = {r["tag"]: r for r in rows}
    out = []
    for r in rows:
        q = by.get(r.get("pair") or "")
        if not q or not r.get("freq_Hz") or not q.get("freq_Hz"):
            continue
        n = min(6, len(r["freq_Hz"]), len(q["freq_Hz"]))
        kr = {k: (_r(r[k] / q[k], 4) if r.get(k) and q.get(k) else None) for k in ("k_x_N_m", "k_y_N_m")}
        out.append(dict(tag=r["tag"], pair=q["tag"], mesh=r.get("mesh"), mesh_pair=q.get("mesh"), mounts=r.get("mounts"),
                        f_ratio_first=[_r(r["freq_Hz"][i] / q["freq_Hz"][i], 4) for i in range(n)], k_ratio=kr,
                        kinds=[(r["modes"][i]["kind"] if i < len(r.get("modes") or []) else None) for i in range(n)],
                        note="отношение «эта сетка / пара» по порядку мод; при перестановке мод — смотреть типы (kinds)"))
    return out


def ccx_block(rows):
    """сводка CalculiX: проверка элемента отдельно; элиты сравниваются только с эталонами системы своей конфигурации"""
    elem = [dict(tag=r["tag"], uid=r["uid"], mesh=r.get("mesh"), f1_Hz=r.get("f1_Hz"), donnell_Hz=r.get("donnell_Hz"),
                 ratio_to_donnell=r.get("ratio_to_donnell"), note=ELEM_NOTE) for r in rows if r["role"] == ROLE_ELEM]
    sysr = [r for r in rows if r["role"] != ROLE_ELEM and not r.get("error")]
    groups = {}
    for r in sysr:
        groups.setdefault(group_key(r), []).append(r)
    summ = []
    for k in sorted(groups, key=str):
        gen, mesh, mounts, gr, xm, pert, pbc = k
        summ.append(dict(generator=gen, mesh=mesh, mounts=mounts, mounts_source=groups[k][0]["mounts_source"], growth=gr,
                         posture=GROWTH_NOTE.get(gr), extra_masses=xm, perturbation=pert, pad_bc=pbc, **group_summary(groups[k])))
    cols = strength_columns(sysr)
    rows = [{k: v for k, v in r.items() if k != "genome_key"} for r in rows]    # ключ генома — только для уникальности
    return dict(rows=rows, element_check=elem, groups=summ, strength_columns=cols, mesh_pairs=mesh_pairs(sysr),
                errors=[dict(tag=r["tag"], error=r["error"]) for r in rows if r.get("error")],
                notes=dict(references=REF_NOTE, element_check=ELEM_NOTE, mode_kind_old=OLD_KIND_NOTE, legacy_mounts=LEGACY_MOUNTS_NOTE))


def ccx_rows(files=(), dirs=(), case_files=()):
    """строки сводки по отдельным файлам результатов и папкам пакетов; метка случая — имя папки результата"""
    cases = load_cases(case_files)
    rows = []
    for fn in files:
        with open(fn, encoding="utf-8") as f:
            d = json.load(f)
        tag = os.path.basename(os.path.dirname(os.path.abspath(fn)))
        rows.append(ccx_row(tag, d, cases.get(tag), fn))
    for d in dirs:
        for tag, res, src in load_ccx_dir(d):
            rows.append(ccx_row(tag, res, cases.get(tag), os.path.join(os.path.basename(os.path.normpath(d)), src)))
    return rows


def ccx_from_dirs(dirs, case_files):
    return ccx_block(ccx_rows(dirs=dirs, case_files=case_files))


def default_case_files():
    return [p for p in (os.path.join(HERE, n) for n in ("verify_elites.json", "verify_ccx_v2.json", "verify_ccx_v2_mesh.json"))
            if os.path.exists(p)]


# =========================================================================== эволюция
def variant_block(run, tag, variant):
    m = json.load(open(os.path.join(run, f"merged_{tag}.json"), encoding="utf-8"))
    el = m["archive"]["elites"]
    fe = sorted([e for e in el if e["objs"].get("CV", 1) == 0], key=lambda e: (-e["fitness"], e["uid"]))
    ref = SM.reference(variant)
    per = {}
    for j, name in enumerate(SM.DESC_NAMES):
        used = sorted({e["cell"][j] for e in fe})
        per[name] = dict(bins=len(SM.DESC_LABELS[j]), feasible_bins=[SM.DESC_LABELS[j][b] for b in used])
    best = fe[0] if fe else None
    out = dict(variant=variant, merge=dict((k, m["report"][k]) for k in ("status", "expected", "present", "missing", "evals",
                                                                         "merged_filled", "merged_coverage")),
               cells_total=int(np.prod([len(x) for x in SM.DESC_LABELS])), feasible_elites=len(fe), descriptors_feasible=per,
               reference=ref["rows"],
               best=dict(uid=best["uid"], fitness=best["fitness"], cell=[SM.DESC_LABELS[j][c] for j, c in enumerate(best["cell"])],
                         objs=_o(best["objs"]), params={k: SM.decode(best["genome"])[k] for k in
                                                        ("route", "rib_type", "sym_n", "lat_type", "f_n", "f_lean", "f_bow", "r_n", "r_lean",
                                                         "r_bow", "hf_n", "hf_shape", "hf_t", "hf_b", "ring_h", "emb", "cast_mat")}) if best else None,
               top10=[dict(uid=e["uid"], fitness=round(e["fitness"], 4), cell=[SM.DESC_LABELS[j][c] for j, c in enumerate(e["cell"])],
                           objs=_o(e["objs"])) for e in fe[:10]])
    if best:
        b = best["objs"]
        r0 = ref["rows"][0]
        out["vs_reference"] = dict(mass_ratio=b["mass_kg"] / r0["mass_kg"], parts_delta=b["parts"] - r0["parts"],
                                   fasteners_delta=b["fasteners"] - r0["fasteners"], n_eff_ratio=b["n_eff"] / r0["n_eff"],
                                   service_delta=b["service"] - r0["service"])
    fn = os.path.join(run, f"nsga_{tag}.json")
    if os.path.exists(fn):
        n = json.load(open(fn, encoding="utf-8"))
        fr = n["front"]
        F = np.array([r["F"] for r in fr]) if fr else np.zeros((0, 5))
        out["nsga"] = dict(front=len(fr), evals=n["evals"], hv_mc=n["hv_mc"], objectives=n["objectives"],
                           ranges={o: [float(F[:, j].min()), float(F[:, j].max())] for j, o in enumerate(n["objectives"])} if len(F) else {},
                           extremes={nm: dict(objs=_o(min(fr, key=lambda r: r["F"][j])["objs"]),
                                              novelty_oem=min(fr, key=lambda r: r["F"][j])["novelty_oem"])
                                     for j, nm in ((0, "наименьшая масса"), (1, "наименьший N_eff"), (4, "наибольшая новизна"))} if fr else {})
    fn = os.path.join(run, f"polish_{tag}.json")
    if os.path.exists(fn):
        pl = json.load(open(fn, encoding="utf-8"))
        out["polish"] = [dict(uid=r["uid"], before=r["fitness_before"], after=r["fitness_after"], same_cell=r["same_cell"], evals=r["evals"],
                              mass_before=r["objs_before"].get("mass_kg"), mass_after=r["objs_after"].get("mass_kg")) for r in pl["rows"]]
    return out


def _jdefault(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--run"); ap.add_argument("--ccx", nargs="*", default=[]); ap.add_argument("--ccx-dir", nargs="*", default=[])
    ap.add_argument("--cases", nargs="*", default=None, help="списки случаев (по умолчанию verify_elites.json и verify_ccx_v2*.json рядом)")
    ap.add_argument("--patch"); ap.add_argument("--sdf"); ap.add_argument("--gallery-o"); ap.add_argument("--gallery-k"); ap.add_argument("--plan")
    ap.add_argument("--date", default=datetime.date.today().isoformat())
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    res = dict(
        title="KV-3, семейство «корпус-оболочка и рама»: MAP-Elites + NSGA-II + CMA-ES на гладких формах; проверка CalculiX",
        date=a.date,
        status="черновик: числа эволюции — дешёвые модели уровня облика (оценка); частоты быстрой модели не откалиброваны по ccx "
               f"({SM.freq_unc_info()['status']}); ccx — по результатам пакетов из --ccx-dir с отметкой схемы опор",
        software=dict(python=platform.python_version(), numpy=np.__version__, scipy=__import__("scipy").__version__),
        inputs=SM.INP["sources"], zones=[{k: (round(v, 4) if isinstance(v, float) else v) for k, v in z.items()} for z in SM.INP["zones"]],
        masses=dict(rotor_kg=SM.INP["m_rotor"], hot_kg=SM.INP["m_hot"], dr_hot_mm=SM.INP["dr_hot"] * 1e3,
                    basis="ротор и горячая часть — формулы funnel_space.derive (оценка); рассогласование горячей части — print_review"),
        criteria=dict(freq=freq_criteria(), f_op_Hz=SM.INP["f_op"], sf_yield=SM.SF_YIELD, k_route=SM.K_ROUTE, w_fit=SM.W_FIT,
                      note="полосы частот и схема опор — решения владельца 03.12.2026; остальное — принятые для отбора (оценка), не нормы"),
        descriptors=dict(names=SM.DESC_NAMES, edges=SM.DESC_EDGES, labels=SM.DESC_LABELS),
        genes=[dict(name=g["name"], lo=g["lo"], hi=g["hi"], kind=g["kind"], opts=g["opts"]) for g in SM.G],
        variants={})
    if a.run:
        for tag, v in (("o", "оболочка"), ("k", "картридж")):
            if os.path.exists(os.path.join(a.run, f"merged_{tag}.json")):
                res["variants"][v] = variant_block(a.run, tag, v)
    case_files = default_case_files() if a.cases is None else a.cases
    rows = ccx_rows(a.ccx, a.ccx_dir, case_files)
    if rows:
        res["ccx"] = ccx_block(rows)
        res["ccx"]["case_files"] = [os.path.relpath(p, HERE) for p in case_files]
    if a.patch:
        rows_p = json.load(open(a.patch, encoding="utf-8"))
        agree_new = agree_old = 0
        for r in rows_p:
            pr = SM.lattice_pore(r["kind"], r["cell_m"], r["rho"], r["t_core_m"])
            v3, v5 = r["blocked_share"]["3mm"] <= 0.6, r["blocked_share"]["5mm"] <= 0.6
            agree_new += ((pr >= SM.PORE_MIN) == v3) + ((pr >= SM.PORE_LONG) == v5)
            agree_old += ((r["pore_rule_m"] >= SM.PORE_MIN) == v3) + ((r["pore_rule_m"] >= SM.PORE_LONG) == v5)
        res["patch_scan"] = dict(cases=len(rows_p), decisions=2 * len(rows_p), agree_old_rule=agree_old, agree_new_rule=agree_new,
                                 rows=[dict(kind=r["kind"], cell_mm=r["cell_m"] * 1e3, t_core_mm=r["t_core_m"] * 1e3, rho=r["rho"],
                                            blocked_3mm=r["blocked_share"]["3mm"], blocked_5mm=r["blocked_share"]["5mm"]) for r in rows_p])
    if a.sdf and os.path.exists(a.sdf):
        res["sdf_checks"] = json.load(open(a.sdf, encoding="utf-8"))
    for tag, fn in (("o", a.gallery_o), ("k", a.gallery_k)):
        if fn and os.path.exists(fn):
            g = json.load(open(fn, encoding="utf-8"))
            res.setdefault("gallery", {})[tag] = dict(contact=g["contact"], sheets=g["sheets"], px_per_m=g["px_per_m"],
                                                      rows=[dict(n=r["n"], uid=r["uid"], cell=[SM.DESC_LABELS[j][c] for j, c in enumerate(r["cell"])],
                                                                 fitness=round(r["fitness"], 4), novelty_oem=round(r["novelty_oem"], 3),
                                                                 mass_kg=round(r["objs"]["mass_kg"], 1), n_eff=r["objs"]["n_eff"],
                                                                 params=r["params"]) for r in g["rows"]])
    if a.plan and os.path.exists(a.plan):
        res["aws_plan"] = open(a.plan, encoding="utf-8").read().splitlines()[-40:]
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1, default=_jdefault)
    print("->", a.out)
    return res


if __name__ == "__main__":
    main()
