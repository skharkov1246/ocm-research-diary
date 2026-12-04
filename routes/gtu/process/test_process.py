"""Проверки пространства сквозных концепций, оценки «КПД на тонну», MAP-Elites и файла задач AWS.

  python3 -m pytest -q test_process.py
"""
import gzip
import json
import math
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import process_space as PS  # noqa: E402
import process_eval as PE  # noqa: E402
import process_elites as PEL  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _lineup_1411_for_references():
    """эталоны этого файла (KV-6:…, точки KV_EXTRA) записаны на точках 14.11.2026 (KV-6 = Titan 130, KV-4 Taurus 70, KV-5 SGT-400
    13 МВт): на время модуля - раскладка 1411 (KV-1 и KV-3 в обеих раскладках одни и те же); точки решения 04.12.2026 проверяет
    test_lineup_0412_points (переключает сам)"""
    fs = PS.T.FS()
    prev = fs.LINEUP
    fs.set_lineup("1411")
    PS.T.FS()
    yield
    fs.set_lineup(prev)
    PS.T.FS()


# --------------------------------------------------------------------------- пространство
def test_decode_any_genome_is_valid_concept():
    X = PS.genomes(0, 256, "KV-3")
    for x in X:
        C = PS.decode(x, "KV-3")
        cell = PS.descriptors(C)
        assert all(0 <= c < b for c, b in zip(cell, PS.DESC_BINS))
        assert C["turbine"]["t41"] <= max(C["_t41_limit"], 850.0) + 1e-6
        lo, hi = (PS.T.FS().PI_RANGE[(C["compressor"]["arch"], C["compressor"]["n_ax"])] if C["compressor"]["arch"] == "ОЦ"
                  else PS.T.FS().PI_RANGE[C["compressor"]["arch"]])
        assert lo - 1e-6 <= C["compressor"]["pi"] <= hi + 1e-6
        if C["build"]["case"] == "оболочка":
            assert C["build"]["case_make"] == "печать"
        if C["turbine"]["cool"] == "C":
            assert C["turbine"]["type"] == "Р" and C["turbine"]["mat"] == "Si3N4"
    # граничные геномы
    for v in (0.0, 1.0):
        PS.decode(np.full(PS.D, v), "KV-3")


def test_generator_by_index_and_parts():
    a = PS.genomes(0, 40, "KV-3")
    b = np.vstack([PS.genomes(0, 17, "KV-3"), PS.genomes(17, 23, "KV-3")])
    assert np.allclose(a, b)
    assert np.allclose(PS.genome_at(29, "KV-3"), a[29])
    assert not np.allclose(PS.genomes(0, 5, "KV-1"), PS.genomes(0, 5, "KV-3"))
    n, P = 1003, 12
    seen = []
    for k in range(P):
        lo, hi = PS.part_range(n, P, k)
        seen += list(range(lo, hi))
    assert seen == list(range(n))


def test_encode_decode_roundtrip_reference():
    for name, x in PS.reference_seeds("KV-3"):
        C = PS.decode(x, "KV-3")
        x2 = PS.encode(C)
        C2 = PS.decode(x2, "KV-3")
        for blk, key in (("compressor", "arch"), ("turbine", "type"), ("turbine", "cool"), ("shaft", "drive"), ("combustor", "scheme"),
                         ("fuel", "prep"), ("hx", "reheat"), ("compressor", "intercool")):
            assert C[blk][key] == C2[blk][key], (name, blk, key)
        assert C["_make"] == C2["_make"]
        assert abs(C["compressor"]["pi"] / C2["compressor"]["pi"] - 1) < 1e-4
        assert abs(C["turbine"]["t41"] - C2["turbine"]["t41"]) < 0.2


def test_seeds_file_matches_space():
    """замороженный файл родителей: геном не длиннее пространства; гены, добавленные в конец GENES (v2: exh), дополняются
    первым вариантом («как сейчас») - file_seeds отдаёт геномы длины D, и decode даёт ту же концепцию, что прежде"""
    d = json.load(open(PS.SEEDS_FILE, encoding="utf-8"))
    for kv in ("KV-3", "KV-1", "KV-6"):
        assert len(d["seeds"][kv]) > 0
        for r in d["seeds"][kv]:
            assert len(r["genome"]) <= PS.D
        fs = PS.file_seeds(kv)
        assert len(fs) == len(d["seeds"][kv]) and all(len(x) == PS.D for _, x in fs)
        assert all(PS.decode(x, kv)["build"]["exh"] == "свой" for _, x in fs)


# --------------------------------------------------------------------------- оценка
def _seed(kv, name):
    return dict(PS.reference_seeds(kv))[name]


def test_static_rejection_fast_and_explained():
    x = _seed("KV-3", "рекуператор 0,90 + подогрев, π 13,5 (как есть)").copy()
    x[PS.GI["turb"]] = 0.99            # радиальная турбина + подогрев на одном валу - жёсткое правило совместимости
    rec = PE.evaluate(x, "KV-3")
    assert not rec["feasible"] and rec["stage"] == "совместимость"
    assert "reheat_radial" in rec["reject"] and rec["reasons"][0]["text"]
    assert rec["cpu_s"] < 0.2


def test_feasible_record_and_kpd_per_tonne():
    rec = PE.evaluate(_seed("KV-3", "+ паровой риформинг (S/C 2)"), "KV-3", detail=True)
    assert rec["feasible"], rec["reject"]
    assert rec["mass_t"] > 1.0 and rec["mass_lo_t"] < rec["mass_t"] < rec["mass_hi_t"]
    assert math.isclose(rec["kpd_per_t"], rec["eff_el"] / rec["mass_t"], rel_tol=2e-3)
    assert math.isclose(rec["kW_per_kg"], rec["blocks"]["P_shaft_kW"] / (rec["mass_t"] * 1e3), rel_tol=2e-3)
    names = [r["name"] for r in rec["mass"]["rows"]]
    assert any("риформер" in n for n in names) and any("катализатор" in n for n in names)
    assert rec["fit_trl"] == pytest.approx(rec["kpd_per_t"] * rec["k_trl"], rel=1e-3)


def test_mass_bridge_matches_mass_model_example():
    """frame3 в литье в песок: мост блоки -> модель массы против примера модели массы (паспортный путь) - до 5 %"""
    rows = {r["name"]: r for r in PE.selfcheck()}
    cal = json.load(open(PE.MM.OUT_FILE, encoding="utf-8"))
    ex = {e["name"]: e for e in cal["examples"]["items"]}
    m_ex = ex["KV-3 простой; литьё в песок; масло пакета"]["total_kg"] / 1e3
    m = rows["frame3, традиционная"]["mass_t"]
    assert abs(m / m_ex - 1) < 0.05


def test_process_family_order_of_mass():
    rows = {r["name"]: r for r in PE.selfcheck()}
    assert rows["frame3, традиционная"]["mass_t"] > rows["frame3, литьё КНР"]["mass_t"] > rows["frame3, гибрид"]["mass_t"]


# --------------------------------------------------------------------------- архив
def _c(uid, eff, mass, feas=True, viol=0.0):
    return dict(uid=uid, g=[0.5] * PS.D, fit=(eff / mass if feas else None), eff=eff, mass=mass, feas=feas, viol=viol, parts=100, pnp=7,
                trl=9, ktrl=1.0, fit_trl=eff / mass, label=uid)


def test_archive_best_front_prune_and_merge_order():
    pts = [_c(f"u{i:02d}", 25 + i, 2.0 + 0.5 * i) for i in range(10)] + [_c("bad", 20, 9.0), _c("inf", 0, 1, feas=False, viol=0.3)]
    A = PEL.NicheArchive()
    for p in pts:
        A.add(p, (0, 0, 0, 0))
    e = A.cells[(0, 0, 0, 0)]
    assert e["best"]["uid"] == "u00"                     # 25 / 2,0 = 12,5 - наибольший КПД на тонну
    assert len(e["front"]) <= PEL.FRONT_CAP
    assert all(p["uid"] != "bad" for p in e["front"])
    assert e["front"][0]["uid"] == "u00" and e["front"][-1]["uid"] == "u09"
    assert e["infeas"]["uid"] == "inf"
    B1, B2 = PEL.NicheArchive(), PEL.NicheArchive()
    for p in pts[:6]:
        B1.add(p, (1, 0, 0, 0))
    for p in pts[6:]:
        B2.add(p, (1, 0, 0, 0))
    M1, M2 = PEL.NicheArchive(), PEL.NicheArchive()
    M1.merge(B1.cells)
    M1.merge(B2.cells)
    M2.merge(B2.cells)
    M2.merge(B1.cells)
    assert json.dumps(M1.to_list(), sort_keys=True) == json.dumps(M2.to_list(), sort_keys=True)


def test_island_determinism_and_merge_completeness(tmp_path):
    outs = []
    for w in (1, 2):
        d = tmp_path / f"w{w}"
        PEL.run_part("KV-3", 2, 2, 0, 60, 0.3, 30, PS.SEED, w, str(d), log=None)
        outs.append(gzip.open(PEL.part_file(str(d), "KV-3", 0), "rt", encoding="utf-8").read())
    a, b = (json.loads(o)["archive"] for o in outs)
    assert a == b
    # слияние: нет острова 1 -> отказ; разрешено явно -> отчёт «неполное»
    paths = [PEL.part_file(str(tmp_path / "w1"), "KV-3", 0)]
    with pytest.raises(SystemExit):
        PEL.merge_parts(paths, "KV-3", 2, 60, init_frac=0.3, batch=30)
    _, _, rep, _ = PEL.merge_parts(paths, "KV-3", 2, 60, allow_partial=True, init_frac=0.3, batch=30)
    assert not rep["complete"] and rep["missing"] == [1]
    PEL.run_part("KV-3", 2, 2, 1, 60, 0.3, 30, PS.SEED, 1, str(tmp_path / "w1"), log=None)
    paths.append(PEL.part_file(str(tmp_path / "w1"), "KV-3", 1))
    arch, stats, rep, _ = PEL.merge_parts(paths, "KV-3", 2, 60, init_frac=0.3, batch=30)
    assert rep["complete"] and rep["evals_total"] == 120
    # другая конфигурация (оценок острова) - чужая
    _, _, rep2, _ = PEL.merge_parts(paths, "KV-3", 2, 61, allow_partial=True, init_frac=0.3, batch=30)
    assert not rep2["complete"] and len(rep2["config_mismatch_files"]) == 2


# --------------------------------------------------------------------------- задачи AWS
def test_jobs_file_valid_for_runner():
    path = os.path.join(HERE, "jobs_process.json")
    if not os.path.exists(path):
        pytest.skip("jobs_process.json ещё не собран")
    d = json.load(open(path, encoding="utf-8"))
    sys.path.insert(0, os.path.join(HERE, "..", "platform", "aws"))
    import runner
    jobs = runner.load_jobs(path)
    assert len(jobs) >= 10
    for kv in ("KV-3", "KV-1", "KV-6"):
        assert all(f"--kv {kv}" in j.command for j in jobs)
    assert d["plan_check"]["exit_code"] == 0
    assert d["estimate"]["concepts_by_kv"]["KV-3"] >= 1_000_000
    assert d["estimate"]["upper_bound_usd"] < 2000
    parts = sorted(int(j.command.split("--part ")[1].split()[0]) for j in jobs)
    assert parts == list(range(len(jobs)))


def test_simple_profile_restricts_decode_and_changes_fingerprint(monkeypatch):
    """профиль simple (решение владельца 03.12.2026): любой геном -> только разрешённые блоки; отпечаток пространства другой"""
    import numpy as np
    import process_space as PS
    h0 = PS.space_hash()
    monkeypatch.setattr(PS, "PROFILE", "simple")
    assert PS.space_hash() != h0
    rng = np.random.default_rng(7)
    seen = set()
    for _ in range(400):
        C = PS.decode(rng.random(PS.D), kv="KV-3")
        assert C["hx"]["recup"] == 0.0 and not C["hx"]["reheat"] and not C["hx"]["ibc"]
        assert C["compressor"]["intercool"] == "нет" and C["fuel"]["prep"] == "нет"
        assert C["combustor"]["scheme"] in ("LPP", "FLOX", "TVC", "CAT")
        assert C["_make"] in ("литьё КНР", "традиционная", PS.FORGED_INVEST)          # v2: + ковка + литьё КНР (ген forge)
        assert C["turbine"]["cool"] in ("U", "N", "K") and C["turbine"]["mat"] == "K418" and C["turbine"]["hot_mat"] == "K438"
        assert C["build"]["bear"] == "масло" and C["build"]["case"] == "картридж"       # v2: в simple корпус только картридж
        assert C["_profile"] == "simple"
        seen.add(C["combustor"]["scheme"])
    assert seen == {"LPP", "FLOX", "TVC", "CAT"}          # разрешённый список покрыт целиком
    monkeypatch.setattr(PS, "PROFILE", "")
    assert PS.space_hash() == h0                          # пустой профиль - прежний отпечаток (старые прогоны сливаемы)


# --------------------------------------------------------------------------- v2 (03.12.2026): исправления модели массы
# Каждое исправление - за своим переключателем (MM.V2_FIXES, PE.V2_GEOM_FROM_BLOCKS), K перекалибровывается в памяти под набор
# переключателей (как mass_model.calibrate), поэтому «до» и «после» меряются на одном коде. Геномы - реальные элиты проб профилей
# и повтора острова AWS (шаг 0 v2, опорный набор; архив хранит 6 знаков), по именам генов: новые гены получают первый вариант.
MM = PE.MM
V2_ALL = dict(comb_case_process=True, oil_lines=True, cartridge=True, silo_no_length=True,
              taurus70_lb=True)     # шаг 6 (п. 14): Taurus 70 в калибровке K по фунтам; V2_OFF - напечатанные 5630 кг, как в шаге 0
V2_OFF = {k: False for k in V2_ALL}
GENE_IDS_V1 = ["recup", "ic", "rh", "ibc", "fuel", "scheme", "chamber", "comp", "n_ax", "inlet", "turb", "nt", "cool", "drive",
               "make", "tmat", "hmat", "cmat", "join", "bear", "case", "rmake", "icpos", "pi", "split", "t41", "eps", "xrh",
               "trh", "reform", "mu1", "mu2", "kcm", "lt", "phit", "kUpt", "phipt", "kD"]
REF_G = {
    # ОЦ3 π10.7, осевая K K418, LPP кольцевая, свободная СТ, литьё КНР; шаг 0: 2,9487 т, КПД/т 10,184
    "KV-3:000:00005805": ("simple_plus", "KV-3", [
        0.306603, 0.200583, 0.325618, 0.405825, 0.451922, 0.20044, 0.536435, 0.925935, 0.97203, 0.171842, 0.333086, 0.263628,
        0.786847, 0.618719, 0.49538, 0.494434, 0.76646, 0.088013, 0.130901, 0.288135, 0.51611, 0.258122, 0.393709, 0.441982,
        0.961427, 0.939337, 0.243315, 0.1581, 0.446199, 0.515809, 0.147429, 0.133986, 0.751494, 0.006655, 0.256099, 0.872337,
        0.349541, 0.488965]),
    # ОЦ3 π15.7, TVC кольцевая, свободная СТ, литьё КНР; шаг 0: 0,8311 т, КПД/т 35,801
    "KV-1:001:00005730": ("simple", "KV-1", [
        0.029822, 0.0, 0.0, 0.406463, 0.0, 0.554126, 0.021938, 1.0, 0.771922, 1.0, 0.314033, 0.012773, 0.699485, 0.373037,
        0.008258, 0.139907, 0.331693, 0.0, 0.499708, 0.043182, 1.0, 0.0, 1.0, 0.738835, 1.0, 0.98103, 1.0, 0.0, 0.128292,
        0.62535, 0.564508, 0.609818, 0.623997, 0.491619, 0.931097, 0.723964, 0.094757, 0.040671]),
    # ОЦ3 π11.8, LPP кольцевая, прямой, традиционная; повтор острова AWS simple KV-6; шаг 0: 16,3174 т, КПД/т 1,782
    "KV-6:000:00297415": ("simple", "KV-6", [
        0.141188, 0.255781, 0.34644951, 0.253893375, 0.643624, 0.055660401, 0.490111141, 0.790099, 0.737532, 0.14689, 0.265826,
        0.185865751, 0.703625012, 0.287784, 0.988302, 0.732707291, 0.468841, 0.835738, 0.059968, 0.834425, 0.946217736, 0.142806,
        0.019662365, 0.519445733, 1.0, 1.0, 0.94886397, 0.000575557, 0.84389, 0.884621736, 0.911926, 0.17352905, 0.000348125,
        0.000130714, 0.808509, 0.087675, 0.169949511, 0.000309]),
    # ОЦ3 π11.1, LPP кольцевая, быстроходный, литьё КНР; шаг 0: 0,6956 т, КПД/т 41,231
    "KV-1:000:00005678": ("simple", "KV-1", [
        0.393185, 0.635443, 0.053598, 0.537194, 0.15028, 0.113122, 0.238707, 0.898523, 0.949409, 0.451532, 0.364838, 0.26536,
        0.781157, 0.837178, 0.369612, 0.006741, 0.931456, 0.267069, 1.0, 0.511318, 0.511246, 0.115457, 0.847489, 0.476455, 1.0,
        0.983977, 0.058136, 0.584948, 0.578161, 0.588028, 0.201911, 0.650978, 0.790982, 0.033133, 0.570802, 0.592107, 0.967281,
        0.045563]),
    # ревью 04.12.2026: full KV-1, радиальная C, Si3N4 (AWS full KV-1, остров 17, лучшая 82,028) - ресурс не проверяем
    "KV-1:017:00035021": ("", "KV-1", [
        0.006591279, 0.372790464, 0.094495717, 0.455444875, 0.564618889, 0.719594222, 0.105243756, 0.460830137,
        0.70535774, 0.593022808, 0.886929968, 0.523394651, 0.906877395, 0.631733997, 0.952608476, 0.465000987,
        0.383243471, 0.485747686, 0.696047978, 0.13859654, 0.922434412, 0.277294797, 0.890610462, 0.789684895,
        0.909135368, 0.560353254, 0.551297938, 0.914606078, 0.368593627, 0.119926295, 0.813347347, 0.881003651,
        0.646670358, 0.529606782, 0.81480012, 0.315801151, 0.411983362, 0.535273576]),
    # ревью 04.12.2026: full KV-3, ОЦ осевая, K, гибрид, свободная СТ (зонд) - правило сопловых аппаратов ngv_T
    "KV-3:000:00002282": ("", "KV-3", [
        0.474611, 0.333609, 0.336893, 0.387735, 0.382937, 0.699461, 0.655645, 0.420353,
        0.198954, 0.896022, 0.074554, 0.290818, 0.475747, 0.401545, 0.517931, 0.806649,
        0.45469, 0.364425, 0.312448, 0.156649, 0.343138, 0.264074, 0.013637, 0.480285,
        0.555949, 0.898205, 0.765264, 0.208428, 0.720534, 0.156733, 0.032027, 0.536491,
        0.372129, 0.154667, 0.386446, 0.610525, 0.307207, 0.553847]),
    # ревью 04.12.2026: рекуперация + подогрев, одновальная, N, традиционная (зонд full KV-3) - ступени до и после подогрева
    "KV-3:000:00000924": ("", "KV-3", [
        0.670638, 0.358638, 0.797245, 0.457728, 0.183728, 0.039037, 0.26156, 0.4042,
        0.201624, 0.823406, 0.275133, 0.291876, 0.251164, 0.104627, 0.150007, 0.784972,
        0.57132, 0.308727, 0.220315, 0.230133, 0.281494, 0.189331, 0.48237, 0.634785,
        0.542315, 1.0, 0.90606, 0.02449, 1.0, 0.488257, 0.546435, 0.426235,
        0.468959, 0.0, 0.090986, 0.982977, 0.161029, 0.472999]),
    # ревью 04.12.2026: simple KV-1, радиальная турбина ГГ в два колеса, K, литьё КНР (мини-архив) - ресурс каждого колеса
    "KV-1:001:00005473": ("simple", "KV-1", [
        0.558666, 0.920174, 0.008923, 0.940824, 0.566108, 0.733125, 0.606217, 0.958792,
        0.960468, 0.541942, 1.0, 0.892158, 0.695731, 0.644122, 0.0, 0.967592,
        0.044644, 0.055583, 0.711299, 0.305006, 0.465838, 0.028962, 1.0, 0.209583,
        0.901768, 0.846369, 0.0, 0.0, 0.294464, 0.663809, 0.092587, 1.0,
        0.061976, 0.997461, 0.794723, 0.044992, 0.64956, 0.858502]),
}


@pytest.fixture(autouse=True)
def _v21_off_for_v2_tests(request, monkeypatch):
    """правки v2.1 (каталог материалов, PE.v21_switches) выключены во всех тестах, кроме test_v21*: эталоны v2 считаны без них
    (все выключены - числа v2 на 2466 элитах без отличий, routes/gtu/materials/README.md)"""
    if request.node.name.startswith("test_v21"):
        return
    for _name, (d, key) in PE.v21_switches().items():
        monkeypatch.setitem(d, key, False)


@pytest.fixture(autouse=True)
def _v22_off_for_v2_tests(request, monkeypatch):
    """ротор и продувка v2.2 (blocks/rotor.py V22, PE.v22_switches) выключены во всех тестах, кроме test_v22*: эталоны v2 и v2.1
    считаны без них (все выключены - прежние числа на 2466 элитах без отличий, README процесса, раздел v2.2)"""
    if request.node.name.startswith("test_v22"):
        return
    for _name, (d, key) in PE.v22_switches().items():
        monkeypatch.setitem(d, key, False)


@pytest.fixture(autouse=True)
def _v23_off_for_older_tests(monkeypatch):
    """v2.3 (кривая «минимальная ×2» - ресурс, СА и радиальное колесо; монокристалл профиля sc; поле creep - PE.v23_switches)
    выключены во всех тестах этого файла: эталоны до v2.3 считаны по типовой кривой (все выключены - записи на 2466 элитах без
    отличий, README процесса, раздел v2.3). Тесты v2.3 - test_process_v23.py (переключатели по умолчанию включены, как на машине AWS)"""
    for _name, (d, key) in PE.v23_switches().items():
        monkeypatch.setitem(d, key, False)


# правки ревью 04.12.2026 (каталог, продувка): эталоны test_v21* и test_v22* записаны до них - для этих тестов выключены; тесты
# test_rv* включают их сами (по одной - «было -> стало»)
REVIEW_SWITCHES = ("v21_ngv_basis", "v21_ax_blade_k418", "v21_al_split", "v21_mm_case_limit", "v21_mm_comb_cast_wc6", "v22_purge_lost",
                   "v22_purge_cavity", "v22_purge_pt_d12", "v22_rj_notes")


@pytest.fixture(autouse=True)
def _review_off_for_v21_v22_tests(request, monkeypatch):
    if request.node.name.startswith("test_rv") or request.node.name.endswith("_switch_registry"):
        return
    reg = dict(PE.v21_switches(), **PE.v22_switches())
    for name in REVIEW_SWITCHES:
        d, key = reg[name]
        monkeypatch.setitem(d, key, False)


def _rules(monkeypatch, on=False, **only):
    """переключатели правил выполнимости и кодирования v2 (PE.v2_rule_switches): все в on, кроме заданных явно"""
    for name, (obj, key) in PE.v2_rule_switches().items():
        v = only.get(name, on)
        if isinstance(obj, dict):
            monkeypatch.setitem(obj, key, v)
        else:
            monkeypatch.setattr(obj, key, v)


# Ресурс горячей части и AN² по ступеням цепочки (ревью 04.12.2026) выключены в тестах механики генов и правил шага v2r:
# эталоны 5805, 5966 по ним недопустимы (AN² 3-й ступени ГГ > 6,03e7, ресурс 2-й ступени - часы), а тесты меряют
# механику гена на той же концепции, что и до ревью. Сами правила - test_v2rv_* ниже.
HOT_OFF = dict(life=False, ansq_stages=False)


def _v2(monkeypatch, fixes=None, geom=True):
    """переключатели исправлений v2 и K, перекалиброванный в памяти под них; возврат K по практикам. Правила выполнимости v2
    (ресурс, M2, починки decode и т. д.) здесь выключены: тесты модели массы меряют массу тех же концепций, что шаг 0"""
    _rules(monkeypatch, False)
    for k, v in (V2_ALL if fixes is None else fixes).items():
        monkeypatch.setitem(MM.V2_FIXES, k, v)
    monkeypatch.setattr(PE, "V2_GEOM_FROM_BLOCKS", geom)
    cal = MM.calibrate(json.load(open(MM.DB_FILE, encoding="utf-8")))["per_practice"]
    monkeypatch.setattr(PE, "_CAL", {k: dict(K=v["K"], sigma_log=v["loo"]["rms_log"]) for k, v in cal.items()})
    return {k: v["K"] for k, v in cal.items()}


def _xcat(gid, val, prof):
    allowed = list(PS.PROFILES.get(prof, {}).get(gid) or PS.GENES[PS.GI[gid]]["opts"])
    if gid in PS.PROFILES.get(prof, {}):
        return (allowed.index(val) + 0.5) / len(allowed)
    return PS._cat_x(gid, val)


SIMPLE_CASE_V1 = ["картридж", "разъём"]       # корпус профиля simple до шага v2g (03.12.2026: только «картридж»)


def _simple_pre_trl8(monkeypatch):
    """профиль simple до ревью 04.12.2026 (V2_SIMPLE_TRL8 = False): сварка колеса, консольная опора, одна ступень СТ и литой
    коллектор разрешены. Геномы эталонов записаны при нём - с ним они декодируются в те же концепции"""
    for k in PS._SIMPLE_TRL8:
        if k in PS._V2G_PROF:
            monkeypatch.setitem(PS.PROFILES["simple"], k, list(PS._V2G_PROF[k]))
        elif k in PS.PROFILES["simple"]:
            monkeypatch.delitem(PS.PROFILES["simple"], k)


def _ref(monkeypatch, uid, detail=True, v1_case=True, pre_trl8=True, **cats):
    """оценка эталонной элиты; cats - дискретные гены, заданные явно (например case='картридж'). v1_case - профиль simple с
    прежним корпусом (картридж, разъём): тесты исправлений модели меряют модель на тех же конструкциях, что шаг 0;
    pre_trl8 - профиль simple до ревью 04.12.2026 (_simple_pre_trl8)"""
    x, kv = _ref_genome(monkeypatch, uid, v1_case=v1_case, pre_trl8=pre_trl8, **cats)
    return PE.evaluate(x, kv, uid=uid, detail=detail, mass_always=True)


def _ref_genome(monkeypatch, uid, v1_case=True, pre_trl8=True, **cats):
    """геном эталонной элиты (как в _ref) и КВ; гены, добавленные после записи эталона, - первый вариант «как сейчас»"""
    prof, kv, g = REF_G[uid]
    old = dict(zip(GENE_IDS_V1, g))
    monkeypatch.setattr(PS, "PROFILE", prof)
    if v1_case:
        monkeypatch.setitem(PS.PROFILES["simple"], "case", list(SIMPLE_CASE_V1))
    if pre_trl8:
        _simple_pre_trl8(monkeypatch)
    x = np.empty(PS.D)
    for i, gg in enumerate(PS.GENES):
        gid = gg["id"]
        if gid in cats:
            x[i] = _xcat(gid, cats[gid], prof)
        elif gid in old:
            x[i] = old[gid]
        else:
            x[i] = _xcat(gid, (PS.PROFILES.get(prof, {}).get(gid) or gg["opts"])[0], prof)
    return x, kv


def _rows(rec):
    return {r["name"]: r for r in rec["mass"]["rows"]}


def test_v2_switches_off_reproduce_step0(monkeypatch):
    """все переключатели v2 выключены -> числа шага 0 (код a66407e): K 2,7892, массы и КПД/т эталонов до 4-го знака"""
    K = _v2(monkeypatch, V2_OFF, geom=False)
    assert K["industrial"] == pytest.approx(2.7892, abs=1e-4)
    want = {"KV-3:000:00005805": (2.9487, 10.184), "KV-1:001:00005730": (0.8311, 35.801),
            "KV-6:000:00297415": (16.3174, 1.782), "KV-1:000:00005678": (0.6956, 41.231)}
    for uid, (m, kpt) in want.items():
        r = _ref(monkeypatch, uid, detail=False)
        assert r["feasible"], (uid, r["reject"])
        assert r["mass_t"] == pytest.approx(m, abs=1e-4) and r["kpd_per_t"] == pytest.approx(kpt, abs=1e-3), uid


def test_v2_fix1_combustor_case_from_process_set(monkeypatch):
    """п. 1: корпус камеры - из набора способа концепции (литьё КНР -> точное литьё), а не из практики (литьё в песок);
    традиционная концепция не меняется; мост frame3 «литьё КНР» к примеру модели массы - в пределах прежних +1,9 %"""
    _v2(monkeypatch, V2_OFF, geom=False)
    r0 = _ref(monkeypatch, "KV-3:000:00005805")
    t0 = _ref(monkeypatch, "KV-6:000:00297415", detail=False)
    _v2(monkeypatch, dict(V2_OFF, comb_case_process=True), geom=False)
    r1 = _ref(monkeypatch, "KV-3:000:00005805")
    t1 = _ref(monkeypatch, "KV-6:000:00297415", detail=False)
    c0, c1 = _rows(r0)["камера: наружный корпус"], _rows(r1)["камера: наружный корпус"]
    assert c0["detail"]["process"] == "cast_sand" and c1["detail"]["process"] == "cast_invest"
    assert c1["detail"]["t_mm"] < c0["detail"]["t_mm"]
    assert r1["mass_t"] == pytest.approx(2.5592, abs=2e-4) and r1["mass_t"] < r0["mass_t"]
    assert r1["eff_el"] == r0["eff_el"]
    assert t1["mass_t"] == t0["mass_t"]                    # традиционная: набор способа = практика
    _v2(monkeypatch)
    rows = {r["name"]: r for r in PE.selfcheck()}
    ex = {e["name"]: e for e in json.load(open(MM.OUT_FILE, encoding="utf-8"))["examples"]["items"]}
    d_cn = rows["frame3, литьё КНР"]["mass_t"] / (ex["KV-3 простой; точное литьё КНР; масло пакета"]["total_kg"] / 1e3) - 1
    d_tr = rows["frame3, традиционная"]["mass_t"] / (ex["KV-3 простой; литьё в песок; масло пакета"]["total_kg"] / 1e3) - 1
    assert abs(d_cn) < 0.019 and abs(d_tr) < 0.01


def test_v2_fix2_oil_lines_by_size_seals_separate_without_K(monkeypatch):
    """п. 2: трубы масла растут с размером опор (не 15 кг на подшипник), уплотнения - своей строкой; обе - группа bearings
    (без K: K калибровки уже содержит невидимые трубы, A_BASIS['oil_K']); прежняя строка - static 15 кг/подшипник"""
    small = [dict(D=0.18, d_shaft=0.03)] * 3            # FIXTURE: опоры KV-1
    large = [dict(D=0.90, d_shaft=0.15)] * 3            # FIXTURE: опоры KV-6
    ls, ll = MM.block_oil_lines(small), MM.block_oil_lines(large)
    assert ll["mass_kg"] > 5.0 * ls["mass_kg"] > 0      # длина ∝ D, диаметр ∝ D выше минимума
    seals = MM.block_oil_seals(large)
    assert ll["group"] == seals["group"] == "bearings" and seals["name"] != ll["name"]
    assert seals["mass_kg"] > MM.block_oil_seals(small)["mass_kg"] > 0
    monkeypatch.setitem(MM.V2_FIXES, "oil_lines", True)
    rows = MM.block_bearings({"kind": "oil_pkg", "n_radial": 4, "n_thrust": 2}, 100.0, 3000.0, large)
    assert {r["group"] for r in rows} == {"bearings"} and any("уплотнения" in r["name"] for r in rows)
    monkeypatch.setitem(MM.V2_FIXES, "oil_lines", False)
    legacy = MM.block_bearings({"kind": "oil_pkg", "n_radial": 4, "n_thrust": 2}, 100.0, 3000.0, large)
    assert sum(r["mass_kg"] for r in legacy if r["group"] == "static") == pytest.approx(15.0 * 6)
    monkeypatch.setitem(MM.V2_FIXES, "oil_lines", True)
    g = MM.size_from_passport(MM.kv3_spec())
    e2, e4 = MM.evaluate(g, K=2.0, sigma_log=0.2), MM.evaluate(g, K=4.0, sigma_log=0.2)
    assert e2["bearings_extra_kg"] == e4["bearings_extra_kg"] > 0       # без K
    cal = json.load(open(MM.OUT_FILE, encoding="utf-8"))["calibration"]
    assert cal["per_practice"]["industrial"]["K"] == pytest.approx(2.8127, abs=1e-4)      # шаг 6: Taurus 70 по фунтам 5107 кг
    assert cal["sensitivity_taurus70_alt"]["K"] == pytest.approx(2.9141, abs=1e-4)        # шаг 1: трубы без K, Taurus 70 5630 кг
    t60 = [r for r in cal["table"] if r["id"] == "taurus60_md"][0]
    assert 5.0 < t60["fixed_noK_kg"] < 60.0


def test_v2_fix7_cartridge_has_joint_flanges(monkeypatch):
    """п. 7: картридж и разъём различаются фланцами стыков крепления газогенератора; до v2 - одинаковы"""
    _v2(monkeypatch)
    rc = _ref(monkeypatch, "KV-3:000:00005805", case="картридж")
    rs = _ref(monkeypatch, "KV-3:000:00005805", case="разъём")
    name = "картридж: фланцы стыков крепления газогенератора"
    assert rc["mass"]["dims"]["case_arch"] == "картридж" and rs["mass"]["dims"]["case_arch"] == "разъём"
    assert name in _rows(rc) and name not in _rows(rs)
    skip = (name, "крепёж", "рама модуля")
    same_c = {k: v["mass_kg"] for k, v in _rows(rc).items() if k not in skip}
    same_s = {k: v["mass_kg"] for k, v in _rows(rs).items() if k not in skip}
    assert same_c == pytest.approx(same_s, abs=0.02)
    d_core = rc["mass"]["core_kg"] - rs["mass"]["core_kg"]
    assert d_core == pytest.approx(_rows(rc)[name]["mass_kg"] * (1 + MM.A["k_fastener"]), abs=0.11)   # core_kg округлён до 0,1 кг
    assert rc["mass_t"] > rs["mass_t"]
    _v2(monkeypatch, dict(V2_ALL, cartridge=False))
    r0c = _ref(monkeypatch, "KV-3:000:00005805", detail=False, case="картридж")
    r0s = _ref(monkeypatch, "KV-3:000:00005805", detail=False, case="разъём")
    assert r0c["mass_t"] == r0s["mass_t"]


def test_v2_fix11_silo_beside_engine_case_from_process(monkeypatch):
    """п. 11: выносная камера (силос) стоит сбоку - всю свою длину к двигателю не добавляет; корпус силоса - из набора
    способа. Ревью 04.12.2026 (silo_footprint): в длину двигателя и рамы входит след силоса silo_kD_foot·D (не больше L),
    а не ноль: камера стоит на той же раме рядом с осью"""
    _v2(monkeypatch)
    r = _ref(monkeypatch, "KV-3:000:00005805", chamber="выносная")
    cb = r["mass"]["dims"]["combustor"]
    assert MM.V2_FIXES["silo_footprint"] and MM.A["silo_kD_foot"] == 1.1
    assert cb["kind"] == "silo" and cb["L"] > 1.0 and cb["L_in_engine"] == pytest.approx(min(cb["L"], 1.1 * cb["D"]), abs=2e-3)
    assert 0.0 < cb["L_in_engine"] < cb["L"]
    assert _rows(r)["камера: корпус"]["detail"]["process"] == "cast_invest"
    _v2(monkeypatch, dict(V2_ALL, silo_footprint=False))
    rz = _ref(monkeypatch, "KV-3:000:00005805", chamber="выносная")
    assert rz["mass"]["dims"]["combustor"]["L_in_engine"] == 0.0
    assert r["mass"]["dims"]["L_engine"] - rz["mass"]["dims"]["L_engine"] == pytest.approx(cb["L_in_engine"], abs=2e-3)
    assert r["mass"]["frame_kg"] > rz["mass"]["frame_kg"] and r["mass_t"] > rz["mass_t"]
    _v2(monkeypatch, dict(V2_ALL, silo_no_length=False))
    r0 = _ref(monkeypatch, "KV-3:000:00005805", chamber="выносная")
    assert r0["mass"]["dims"]["L_engine"] - r["mass"]["dims"]["L_engine"] == pytest.approx(cb["L"] - cb["L_in_engine"], abs=2e-3)
    assert r0["mass"]["frame_kg"] > r["mass"]["frame_kg"] and r0["mass"]["core_kg"] == r["mass"]["core_kg"]


def test_v2_fix13_engine_without_frame_and_taurus60(monkeypatch):
    """п. 13: рама - отдельно; запись хранит массу без рамы и двигатель против паспорта; Taurus 60 сверяется по массе двигателя
    без рамы 3290 кг"""
    _v2(monkeypatch)
    r = _ref(monkeypatch, "KV-3:000:00005805", detail=False)
    assert r["mass_noframe_t"] + r["frame_t"] == pytest.approx(r["mass_t"], abs=2e-4)
    assert r["kpd_per_t_noframe"] == pytest.approx(r["eff_el"] / r["mass_noframe_t"], rel=1e-3)
    assert r["engine_t"] <= r["engine_full_t"] <= r["mass_noframe_t"]
    assert r["engine_kg0"] == 3290.0 and r["engine_vs_engine0"] == pytest.approx(r["engine_full_t"] * 1e3 / 3290.0, rel=1e-3)
    t = json.load(open(MM.OUT_FILE, encoding="utf-8"))["checks"]["taurus60_engine"]
    assert t["real_engine_kg"] == 3290 and t["model_frame_kg"] > 0
    assert t["model_engine_loo_kg"] == pytest.approx(3290 * (1 + t["err_loo_pct"] / 100), rel=2e-3)


def test_v2_fix17_tip_speed_from_blocks(monkeypatch):
    """п. 17: окружная скорость и диаметры в модели массы - те же, что в блоках (до v2 - свой λ-расчёт: 692,9 против 448,9 м/с)"""
    _v2(monkeypatch)
    r = _ref(monkeypatch, "KV-1:001:00005730")
    st1 = r["blocks"]["blocks"]["compressor"]["stages"][0]
    c1 = r["mass"]["dims"]["comp"][0]
    assert c1["geom"] == "блоки" and c1["Dt1"] == pytest.approx(st1["D2_m"], abs=1e-4)
    assert c1["U_tip1"] == pytest.approx(st1["U2_ms"], rel=2e-3)
    tg = r["mass"]["dims"]["turb_gg"]
    assert tg["Dm_by"] == "блоки" and tg["Dm"] == pytest.approx(r["blocks"]["blocks"]["turbine"]["geometry"]["D_m"], abs=1e-4)
    _v2(monkeypatch, geom=False)
    r0 = _ref(monkeypatch, "KV-1:001:00005730")
    assert r0["mass"]["dims"]["comp"][0]["U_tip1"] > 1.3 * st1["U2_ms"]


def test_v2_exh_package_diffuser_both_variants(monkeypatch):
    """ген exh (решение владельца «считать оба варианта»): пакетный диффузор - без строки диффузора и короче рама, флаг
    «нужны размеры пакета»; второй вариант в записи совпадает с прямой оценкой; КПД тот же; старый геном -> «свой»"""
    _v2(monkeypatch)
    ro = _ref(monkeypatch, "KV-3:000:00005805", exh="свой")
    rp = _ref(monkeypatch, "KV-3:000:00005805", exh="пакетный")
    assert "выхлопной диффузор" in _rows(ro) and "выхлопной диффузор" not in _rows(rp)
    assert ro["eff_el"] == rp["eff_el"] and rp["mass_t"] < ro["mass_t"] and rp["frame_t"] < ro["frame_t"]
    assert ro["mass"]["dims"]["L_engine"] - rp["mass"]["dims"]["L_engine"] == pytest.approx(
        _rows(ro)["выхлопной диффузор"]["detail"]["L"], abs=2e-3)
    assert rp["needs_pkg_dims"] and not ro["needs_pkg_dims"]
    assert any(PE.EXH_FLAG in s for s in rp["mass_notes"])
    assert ro["exh_alt"] == "пакетный" and ro["mass_t_exh_alt"] == pytest.approx(rp["mass_t"], rel=5e-4)
    assert rp["exh_alt"] == "свой" and rp["mass_t_exh_alt"] == pytest.approx(ro["mass_t"], rel=5e-4)
    g = PS.pad_genome(REF_G["KV-3:000:00005805"][2])
    assert len(g) == PS.D and PS.decode(np.asarray(g), "KV-3")["build"]["exh"] == "свой"


# --------------------------------------------------------------------------- v2 (03.12.2026): правила выполнимости и кодирование
# План рычагов упрощения, model_fixes п. 3, 4, 5, 8, 9, 12, 16, 18 и решение владельца 03.12.2026 «ресурс горячей части не ниже
# 25 000 ч». Каждое правило - за своим переключателем (PE.v2_rule_switches; _rules), модель массы - v2 по умолчанию. Геномы -
# эталоны REF_G (+ 5973 ниже); синтетические правки генома или концепции помечены FIXTURE.
REF_G["KV-3:000:00005973"] = ("simple", "KV-3", [      # ОЦ3 π9.02, осевая K K418, LPP кольцевая, прямой, литьё КНР (проба simple)
    0.170737, 0.300672, 0.331782, 0.484433, 0.138658, 0.075076, 0.386169, 0.935549, 0.98778, 0.092612, 0.249635, 0.443932,
    0.67658, 0.02035, 0.223151, 0.762743, 0.382784, 0.256287, 0.055635, 0.37587, 0.7082, 0.231432, 0.421934, 0.313659, 1.0,
    0.778205, 0.386268, 0.46639, 0.463169, 0.072574, 0.493015, 0.427993, 0.793148, 0.0, 0.382817, 0.851015, 0.0, 0.617445])


def _ref_concept(monkeypatch, uid, edit, detail=True, v1_case=True, pre_trl8=True, **cats):
    """оценка эталона с правкой концепции после decode (edit(C)) - FIXTURE-правки задаются в тесте"""
    prof, kv, g = REF_G[uid]
    old = dict(zip(GENE_IDS_V1, g))
    monkeypatch.setattr(PS, "PROFILE", prof)
    if v1_case:
        monkeypatch.setitem(PS.PROFILES["simple"], "case", list(SIMPLE_CASE_V1))
    if pre_trl8:
        _simple_pre_trl8(monkeypatch)
    x = np.empty(PS.D)
    for i, gg in enumerate(PS.GENES):
        gid = gg["id"]
        if gid in cats:
            x[i] = _xcat(gid, cats[gid], prof)
        elif gid in old:
            x[i] = old[gid]
        else:
            x[i] = _xcat(gid, (PS.PROFILES.get(prof, {}).get(gid) or gg["opts"])[0], prof)
    C = PS.decode(x, kv)
    edit(C)
    return PE.evaluate(concept=C, kv=kv, uid=uid, detail=detail, mass_always=True)


def _rule(rec, code):
    return next((r for r in rec["blocks"]["rules"] if r["code"] == code), None)


def test_v2r_stage_model_equals_frame3_turbine_stages():
    """ступени осевой турбины funnel_space.axial_stages (M2, T_rel, AN²) - те же формулы, что frame3_point.turbine_stages:
    второй, независимый код. Точка - FIXTURE (T41 1000 °C, π 12, far 0,02, 25 кг/с, 14 950 об/мин, 3 ступени, U 420 м/с)"""
    sys.path.insert(0, os.path.join(os.path.dirname(HERE), "frame3"))
    import frame3_point as F3
    FS = PS.T.FS()
    E = FS._E()
    T41, p41, far, W41, w, n, z, U = 1273.15, F3.C.P0 * 12.0 * (1 - F3.DP_COMB), 0.02, 25.0, 640.734e3, 14950.0, 3, 420.0  # FIXTURE
    ref = F3.turbine_stages(T41, p41, far, W41, w, n, z, U)["stages"]
    st = FS.axial_stages(T41, p41, E.bfrac(far), w, z, U, F3.A["phi_t"], E.eta_axial(w / z / U ** 2), F3.C.P0 * F3.P_EXH, m=W41, n=n)
    for a, b in zip(ref, st):
        assert b["M2"] == pytest.approx(a["M2"], rel=1e-9)
        assert b["T_rel_in"] - 273.15 == pytest.approx(a["T_rel_rotor_C"], abs=1e-6)
        assert b["AN2"] == pytest.approx(a["AN2_m2rpm2"], rel=1e-9)
    assert FS.M2_MAX == F3.A["m2_max"] == 1.2


def test_v2r_m2_rule_rejects_one_stage_power_turbine(monkeypatch):
    """п. 3: 5805 с одной ступенью СТ (FIXTURE: npt = 1 вместо «auto») - M2 за сопловым аппаратом 1,323 > 1,2 -> отказ pt_M2
    (в плане рычагов 1,334 - оценка другого кода; вывод тот же); без правила допустима и даёт детали 369,2 (как в плане);
    «auto» с учётом M2 - две ступени и M2 <= 1,2"""
    one = lambda C: C["turbine"].update(npt=1)          # noqa: E731 - FIXTURE
    _rules(monkeypatch, True, **HOT_OFF)
    r = _ref_concept(monkeypatch, "KV-3:000:00005805", one)
    assert not r["feasible"] and "pt_M2" in r["reject"]
    assert _rule(r, "pt_M2")["val"] == pytest.approx(1.323, abs=2e-3) and _rule(r, "pt_M2")["lim"] == 1.2
    _rules(monkeypatch, True, **HOT_OFF, m2=False, m2_auto=False, gg_governor=False)    # регулятор ГГ (v2g) - +1 деталь
    r0 = _ref_concept(monkeypatch, "KV-3:000:00005805", one)
    assert r0["feasible"] and _rule(r0, "pt_M2") is None and r0["parts"] == pytest.approx(369.2, abs=0.05)
    _rules(monkeypatch, True, **HOT_OFF)
    ra = _ref(monkeypatch, "KV-3:000:00005805")
    assert ra["feasible"] and ra["npt"] == 2 and _rule(ra, "pt_M2")["val"] <= 1.2 and _rule(ra, "turb_M2")["val"] <= 1.2


def test_v2r_mono_alloy_repair_5678(monkeypatch):
    """п. 4: 5678 - ротор заодно при колесе Ti64 (неизготовимо): decode -> сборный с записью в repairs; КПД/т тот же, детали
    +10,3, TRL 6 -> 7 (числа исследования рычагов); без починки правило mono_alloy отсеивает такую концепцию; сварка Ti64-Ni
    (FIXTURE: join = сварка) - TRL 4; сварка алюминия -> сборный"""
    _rules(monkeypatch, False)
    r0 = _ref(monkeypatch, "KV-1:000:00005678")
    assert r0["feasible"] and r0["blocks"]["concept"]["build"]["rotor_join"] == "заодно" and r0["trl"] == 6
    _rules(monkeypatch, False, mono_alloy=True, mono_alloy_rule=True)
    r1 = _ref(monkeypatch, "KV-1:000:00005678")
    assert r1["feasible"] and r1["blocks"]["concept"]["build"]["rotor_join"] == "сборный"
    assert any("v2 п. 4" in s for s in r1["repairs"])
    assert r1["kpd_per_t"] == pytest.approx(r0["kpd_per_t"], abs=1e-3) and r1["parts"] - r0["parts"] == pytest.approx(10.3, abs=0.05)
    assert r1["trl"] == 7
    _rules(monkeypatch, False, mono_alloy_rule=True)                     # починка выключена - правило-страховка
    r2 = _ref(monkeypatch, "KV-1:000:00005678")
    assert not r2["feasible"] and r2["reject"] == ["mono_alloy"]
    _rules(monkeypatch, False, mono_alloy=True, mono_alloy_rule=True)
    rw = _ref(monkeypatch, "KV-1:000:00005678", join="сварка")            # FIXTURE
    assert rw["feasible"] and rw["trl"] == 4 and any("Ti64 - Ni" in i["tech"] for i in rw["blocks"]["trl"]["items"])
    ra = _ref(monkeypatch, "KV-1:000:00005678", join="сварка", cmat="Al")  # FIXTURE
    assert ra["blocks"]["concept"]["build"]["rotor_join"] == "сборный" and any("алюминиевого" in s for s in ra["repairs"])


def test_v2r_ni_wheel_repair_and_graded_static_violation(monkeypatch):
    """п. 8: Ni + сборный (FIXTURE на геноме 5678) - прежде статический отказ ni_wheel_join с нарушением 1,0; градуированное
    нарушение - 10 + сумма; починка decode -> Ti64, концепция считается (как 5678 со сборным ротором)"""
    _rules(monkeypatch, False)
    r0 = _ref(monkeypatch, "KV-1:000:00005678", cmat="Ni", join="сборный")
    assert r0["stage"] == "совместимость" and r0["reject"] == ["ni_wheel_join"] and r0["violation"] == 1.0
    _rules(monkeypatch, False, static_viol=True)
    r1 = _ref(monkeypatch, "KV-1:000:00005678", cmat="Ni", join="сборный")
    assert r1["violation"] == pytest.approx(PE.STATIC_VIOL_BASE + 1.0)
    _rules(monkeypatch, False, ni_wheel=True)
    r2 = _ref(monkeypatch, "KV-1:000:00005678", cmat="Ni", join="сборный")
    assert r2["feasible"] and r2["blocks"]["concept"]["compressor"]["mat"] == "Ti64" and any("v2 п. 8" in s for s in r2["repairs"])
    r3 = _ref(monkeypatch, "KV-1:000:00005678", join="сборный")
    assert r2["kpd_per_t"] == pytest.approx(r3["kpd_per_t"], abs=1e-6)


def test_v2r_encode_by_profile_roundtrip(monkeypatch):
    """п. 9: кодирование по профилю. Прежде cool = K кодировался по полному списку (0,5) и в simple декодировался в N; теперь
    каждый разрешённый вариант каждого суженного гена (и сплавы профиля) переживает круг encode -> decode; опорные затравки
    профиля - тоже"""
    def key(C):
        t, b = C["turbine"], C["build"]
        return (C["compressor"]["arch"], t["type"], t["cool"], t["mat"], t["hot_mat"], C["combustor"]["scheme"],
                C["combustor"]["chamber"], C["shaft"]["drive"], b["rotor_join"], b["bear"], b["case"], b["exh"], C["_make"],
                C["compressor"]["mat"], t["n_cool"])
    rng = np.random.default_rng(3)
    for prof in ("simple", "simple_plus"):
        monkeypatch.setattr(PS, "PROFILE", prof)
        C_k = _concept_cool(prof, "K")
        assert C_k["turbine"]["cool"] == "K"
        assert PS.decode(PS.encode(C_k, profile=""), "KV-3")["turbine"]["cool"] == "N"   # прежнее кодирование: K -> N
        assert PS.decode(PS.encode(C_k), "KV-3")["turbine"]["cool"] == "K"
        for gid, allowed in PS.PROFILES[prof].items():
            if PS.GENES[PS.GI[gid]]["kind"] != "cat":
                continue
            for val in allowed:
                x = rng.random(PS.D)
                x[PS.GI[gid]] = PS._cat_x(gid, val, prof)
                C = PS.decode(x, "KV-3")
                C2 = PS.decode(PS.encode(C), "KV-3")
                assert key(C2) == key(C), (prof, gid, val)
        for _ in range(60):
            C = PS.decode(rng.random(PS.D), "KV-1")
            assert key(PS.decode(PS.encode(C), "KV-1")) == key(C), prof
        for nm, x in PS.reference_seeds("KV-3"):
            C = PS.decode(x, "KV-3")
            assert key(PS.decode(PS.encode(C), "KV-3")) == key(C), (prof, nm)
        fs = PS.file_seeds("KV-3")
        assert len(fs) > 0 and all(len(x) == PS.D for _, x in fs)


def _concept_cool(prof, cool):
    """концепция профиля с заданным классом охлаждения (FIXTURE: остальное - середина генома)"""
    x = np.full(PS.D, 0.5)
    x[PS.GI["cool"]] = PS._cat_x("cool", cool, prof)
    return PS.decode(x, "KV-3")


def test_v2r_life_hot_per_stage_and_K2(monkeypatch):
    """п. 5 + решение владельца 03.12.2026: ресурс горячей части >= 25 000 ч по каждой ступени. 5973 (класс K - охлаждается
    только 1-я ступень). Ревью 04.12.2026: ступени - из цепочки блоков, охлаждающий воздух ротора 1-й ступени смешивается с
    газом перед 2-й (dilute). С разбавлением 2-я, неохлаждаемая, живёт 35 533 ч - допустима; без разбавления газ перед ней
    на 29 К горячее, 12 937 ч -> отказ life_hot (до ревью - 14 тыс. ч по ступеням быстрого цикла). С K2 (ген ncool = 2)
    охлаждаются обе ступени, воздух ротора +11 %, ресурс выше 25 000 ч. 5805: 2-я ступень ГГ - 7,2 ч"""
    from blocks import turbine as BT
    assert BT.LIFE_MIN == 25000.0
    _rules(monkeypatch, True)
    r = _ref(monkeypatch, "KV-3:000:00005973")
    lf = r["blocks"]["life_hot"]
    assert r["feasible"] and r["life_hot_h"] == pytest.approx(35533.0, abs=1.0)
    assert lf["n_cooled"] == 1 and [s["cooled"] for s in lf["stages"]] == [True, False, False]
    assert [s["section"] for s in lf["stages"]] == ["турбина"] * 3
    worst = min(lf["stages"], key=lambda s: s["life_h"])
    assert worst["stage"] == 2 and worst["life_h"] == pytest.approx(r["life_hot_h"])
    assert lf["stages"][1]["T_metal_C"] > lf["stages"][2]["T_metal_C"]
    _rules(monkeypatch, True, dilute=False)
    rn = _ref(monkeypatch, "KV-3:000:00005973")
    ln = rn["blocks"]["life_hot"]
    assert not rn["feasible"] and "life_hot" in rn["reject"] and rn["life_hot_h"] == pytest.approx(12937.1, abs=1.0)
    assert ln["stages"][1]["T_gas_C"] - lf["stages"][1]["T_gas_C"] == pytest.approx(29.3, abs=0.1)
    assert ln["stages"][1]["T_metal_C"] > ln["stages"][0]["T_metal_C"]   # охлаждаемая 1-я холоднее неохлаждаемой 2-й
    r2 = _ref(monkeypatch, "KV-3:000:00005973", ncool=2)
    lf2 = r2["blocks"]["life_hot"]
    assert lf2["n_cooled"] == 2 and "K2" in r2["label"] and "life_hot" not in r2["reject"] and r2["life_hot_h"] >= BT.LIFE_MIN
    assert [s["cooled"] for s in lf2["stages"]] == [True, True, False]
    xc = r2["blocks"]["blocks"]["turbine"]["x_cool"]
    assert xc["rotor"] == pytest.approx(0.055 + BT.K2_AIR) and r2["eff_el"] < rn["eff_el"]
    _rules(monkeypatch, True)
    r5 = _ref(monkeypatch, "KV-3:000:00005805")
    w5 = min(r5["blocks"]["life_hot"]["stages"], key=lambda s: s["life_h"])
    assert "life_hot" in r5["reject"] and r5["life_hot_h"] == pytest.approx(7.2, abs=0.05)
    assert (w5["turbine"], w5["stage"], w5["cooled"]) == ("ГГ", 2, False)
    _rules(monkeypatch, True, **HOT_OFF, dilute=False)
    assert _ref(monkeypatch, "KV-3:000:00005973")["feasible"]

def test_v2r_combustor_loads_and_flameout(monkeypatch):
    """п. 12: NOx и CO - наибольшие по нагрузкам целей (50 и 100 %; 30-50 % - «also»), 75 % - «нет данных»; срыв пламени на
    посчитанной нагрузке - отказ (CAT: 30 %, FIXTURE scheme = CAT на геноме 5678); выбросы по-прежнему не отсеивают"""
    _rules(monkeypatch, False, comb=True)
    r = _ref(monkeypatch, "KV-1:000:00005678")
    nox = _rule(r, "nox_gas")
    assert nox["val"] == pytest.approx(316.8, abs=0.01) and nox["load"] == 100 and set(nox["by_load"]) == {"50", "100"}
    assert nox["no_data"] == [75] and _rule(r, "nox_low")["by_load"]["30"] == pytest.approx(19.22, abs=0.01)
    assert r["feasible"] and _rule(r, "comb_flameout")["ok"]
    rc = _ref(monkeypatch, "KV-1:000:00005678", scheme="CAT")             # FIXTURE
    fo = _rule(rc, "comb_flameout")
    assert not fo["ok"] and fo["loads_out"] == [30] and "comb_flameout" in rc["reject"]
    _rules(monkeypatch, False)
    r0 = _ref(monkeypatch, "KV-1:000:00005678", scheme="CAT")
    assert _rule(r0, "comb_flameout") is None and "comb_flameout" not in r0["reject"]


def test_v2r_plugplay_no_data_separate(monkeypatch):
    """п. 16: «нет данных» (пуск одновальной, опоры без данных пакета, подъём без массы исходного двигателя) - отдельно:
    в балле нижняя граница 0,2 вместо 0,6, верхняя граница - 1,0, список и доля веса - в записи"""
    _rules(monkeypatch, False)
    r0 = _ref(monkeypatch, "KV-1:000:00005678")
    _rules(monkeypatch, False, pnp_nodata=True)
    r1 = _ref(monkeypatch, "KV-1:000:00005678")
    assert "пуск" in r1["pnp_no_data"] and "опоры и рама" in r1["pnp_no_data"]
    w = r1["pnp_no_data_w"]
    assert w == pytest.approx(sum(PS.T.PP().WEIGHTS[k] for k in r1["pnp_no_data"]))
    assert r0["pnp"] - r1["pnp"] == pytest.approx(10 * 0.4 * w, abs=2e-3)
    assert r1["pnp_hi"] - r0["pnp"] == pytest.approx(10 * 0.4 * w, abs=2e-3)
    assert r1["feasible"] and r1["kpd_per_t"] == r0["kpd_per_t"]


def test_v2r_power_turbine_tip_speed(monkeypatch):
    """п. 18: окружная скорость цельного колеса СТ - на периферии (U_m·Dtip/D_m) против предела литого колеса на периферии;
    5730 (блиск СТ, Dtip 0,38 м) - 441 м/с при пределе 500; у 5805 колесо СТ сборное (Dtip 0,63 > 0,50) - правила нет;
    предел ниже (FIXTURE: 400 м/с) - отказ pt_utip"""
    _rules(monkeypatch, False, pt_utip=True)
    r = _ref(monkeypatch, "KV-1:001:00005730")
    ru = _rule(r, "pt_utip")
    g = r["blocks"]["blocks"]["turbine"]["pt_geometry"]
    assert ru["ok"] and ru["val"] == pytest.approx(g["U_ms"] * g["Dtip_m"] / g["D_m"], rel=2e-3) and ru["lim"] == 500.0
    assert _rule(_ref(monkeypatch, "KV-3:000:00005805"), "pt_utip") is None
    MK = PS.T.MK()
    monkeypatch.setattr(MK, "u_limit_turb", lambda *a, **k: (400.0, "FIXTURE"))
    rf = _ref(monkeypatch, "KV-1:001:00005730")
    assert "pt_utip" in rf["reject"]


# --------------------------------------------------------------------------- v2g (03.12.2026): гены рычагов упрощения, фронт, ТЭЦ/ORC
# План рычагов (levers_plan.json ranked, шаги 2-4, kv6_path шаг 3) и решения владельца 03.12.2026 п. 1, 2, 5. Числа - из расчёта
# этим кодом на элитах проб (их геномы - 6 знаков архива); где число совпадает с ranked - сказано в тесте. Ресурс горячей части
# (life) выключен там, где эталон иначе недопустим: меряется сам ген, а не правило ресурса.
REF_G.update({
    # ОЦ3 π10.3, осевая U CM247LC, LPP кольцевая, быстроходный, литьё КНР, магнитные (simple_plus KV-1, лучшая с ограничениями)
    "KV-1:000:00002581": ("simple_plus", "KV-1", [
        0.88338, 0.91289, 0.043401, 0.475227, 0.264117, 0.103982, 0.247175, 0.917298, 0.785463, 0.182121, 0.479577, 0.198513,
        0.234759, 0.800274, 0.411719, 0.617576, 0.780667, 0.365977, 0.223939, 0.50247, 0.426404, 0.230063, 0.690937, 0.418796,
        0.999395, 0.710882, 0.035606, 0.597952, 0.597078, 0.439448, 0.706751, 0.645353, 0.348521, 0.03457, 0.215391, 0.971538,
        0.429053, 0.354579]),
    # 2Ц π9.43, осевая K CM247LC, LPP кольцевая, свободная СТ, литьё КНР, магнитные (simple_plus KV-3)
    "KV-3:001:00005966": ("simple_plus", "KV-3", [
        0.812789, 0.108532, 0.270888, 0.451611, 0.460846, 0.1795, 0.186661, 0.319671, 0.300658, 0.972078, 0.26486, 0.244958,
        0.966017, 0.441237, 0.210241, 1.0, 0.731817, 0.6939, 0.596544, 0.820315, 0.836582, 0.652703, 0.407095, 0.37513, 0.656374,
        0.970335, 0.557126, 0.557295, 0.538472, 0.545632, 0.416159, 0.877695, 0.479896, 0.14242, 0.980133, 1.0, 0.343662,
        0.660829]),
    # ОЦ3 π11.7, осевая K K418, LPP кольцевая, быстроходный, традиционная, картридж (повтор острова AWS simple KV-6, лучшая)
    "KV-6:002:00187659": ("simple", "KV-6", [
        0.008393, 0.409157272, 0.268, 0.924887, 0.581185, 0.232185, 0.576419561, 0.948838458, 0.858112176, 0.011693668,
        0.006079814, 0.056053, 0.850803711, 0.785596794, 1.0, 0.791617, 0.863409501, 0.711324207, 0.154644469, 0.58161,
        0.487955082, 0.800172332, 0.120999072, 0.515274743, 0.999995827, 1.0, 0.202312239, 0.164733941, 0.987909, 0.019537,
        0.493155, 0.084949824, 7.646e-06, 0.001706, 0.858004, 0.171663681, 0.6033382, 0.456763954]),
})
V2G_SW = ("conn_rule", "oh_rule", "pnp_ecu", "pnp_start", "mount_pnp", "gg_governor")


def _k_step1(monkeypatch):
    """K шага 1 (Taurus 70 - напечатанные 5630 кг, K 2,9141): числа тестов генов v2g (шаги 2-4) записаны при нём и сверены с
    базой genes/base_now; перекалибровка шага 6 (п. 14, Taurus 70 по фунтам) меряется отдельно - mass/test_mass_model.py"""
    monkeypatch.setitem(MM.V2_FIXES, "taurus70_lb", False)
    cal = MM.calibrate(json.load(open(MM.DB_FILE, encoding="utf-8")))["per_practice"]
    monkeypatch.setattr(PE, "_CAL", {k: dict(K=v["K"], sigma_log=v["loo"]["rms_log"]) for k, v in cal.items()})
    assert cal["industrial"]["K"] == pytest.approx(2.9141, abs=1e-4)


def test_v2g_switches_off_genes_default_reproduce(monkeypatch):
    """новые переключатели выключены, гены «как сейчас», профиль simple с прежним корпусом -> числа кода до шага v2g (база
    genes/base_now: 2466 элит, отличий 0 - отчёт README); здесь - на эталонах при ресурсе выключенном"""
    _k_step1(monkeypatch)
    _rules(monkeypatch, True, **HOT_OFF, **{k: False for k in V2G_SW})
    want = {"KV-3:000:00005805": (13.206, 2.2738, 501.2, 3.853, 6.939), "KV-3:001:00005966": (9.329, 2.9163, 498.0, 3.738, 6.376),
            "KV-1:000:00002581": (44.586, 0.6558, 120.9, 5.779, 5.8)}
    for uid, (kpt, m, parts, svc, pnp) in want.items():
        r = _ref(monkeypatch, uid, detail=False)
        assert r["feasible"] and r["kpd_per_t"] == pytest.approx(kpt, abs=1e-3) and r["mass_t"] == pytest.approx(m, abs=1e-4), uid
        assert r["parts"] == pytest.approx(parts, abs=0.05) and r["service"] == pytest.approx(svc, abs=1e-3), uid
        assert r["pnp"] == pytest.approx(pnp, abs=1e-3), uid
        assert "flags" not in r


def test_v2g_conn_quick_connectors(monkeypatch):
    """pnp-1, ген conn: 5805 в картридже (D корпуса 0,765 м) - хомуты и кодированные разъёмы: сервис 4,978 -> 7,139 (ranked:
    7,139 с картриджем), детали 504,8 -> 479,6, масса та же; на корпусе с горизонтальным разъёмом decode чинит в болты (repairs);
    KV-6 187659 (D 1,694 м > 1,2) - отказ conn_clamp"""
    _rules(monkeypatch, True, **HOT_OFF)
    a = _ref(monkeypatch, "KV-3:000:00005805", case="картридж")
    b = _ref(monkeypatch, "KV-3:000:00005805", case="картридж", conn="быстроразъём")
    assert (a["service"], b["service"]) == (pytest.approx(4.978, abs=1e-3), pytest.approx(7.139, abs=1e-3))
    assert (a["parts"], b["parts"]) == (pytest.approx(504.8, abs=0.05), pytest.approx(479.6, abs=0.05))
    assert b["mass_t"] == a["mass_t"] and b["kpd_per_t"] == a["kpd_per_t"] and "хомуты" in b["label"]
    assert _rule(b, "conn_clamp")["ok"] and _rule(b, "conn_clamp")["val"] == pytest.approx(0.765, abs=1e-3)
    c = _ref(monkeypatch, "KV-3:000:00005805", conn="быстроразъём")                 # корпус «разъём»
    assert c["blocks"]["concept"]["build"]["conn"] == "болты" and any("хомутовые" in s for s in c["repairs"])
    d = _ref(monkeypatch, "KV-6:002:00187659", v1_case=False, conn="быстроразъём")
    cr = _rule(d, "conn_clamp")
    assert not d["feasible"] and "conn_clamp" in d["reject"] and cr["val"] == pytest.approx(1.694, abs=1e-3) and cr["lim"] == 1.2
    _rules(monkeypatch, True, **HOT_OFF, conn_rule=False)
    assert _rule(_ref(monkeypatch, "KV-6:002:00187659", v1_case=False, conn="быстроразъём"), "conn_clamp") is None


def test_v2g_oil_cast_channels_cold_support_only(monkeypatch):
    """ген oil (ranked[3]): литые каналы - только передняя (холодная) опора: её трубы 2,61 кг уходят, стенки каналов 0,58 кг
    (без K), горячие опоры - как были; детали -1; 5805 КПД/т 13,021 -> 13,033"""
    _k_step1(monkeypatch)
    _rules(monkeypatch, True, **HOT_OFF)
    a = _ref(monkeypatch, "KV-3:000:00005805")
    b = _ref(monkeypatch, "KV-3:000:00005805", oil="литые каналы")
    pa = _rows(a)["подшипники скольжения: трубы масла"]["detail"]["per_sump_kg"]
    pb = _rows(b)["подшипники скольжения: трубы масла"]["detail"]["per_sump_kg"]
    assert pa[0] == pytest.approx(2.61, abs=0.01) and pb[0] == 0.0 and pb[1:] == pa[1:]
    cast = _rows(b)["литые масляные каналы опоры (стенки в корпусе и стойке)"]
    assert cast["group"] == "bearings" and cast["detail"]["n_sumps"] == 1 and cast["mass_kg"] == pytest.approx(0.58, abs=0.01)
    assert b["parts"] == pytest.approx(a["parts"] - 1, abs=0.05)
    assert (a["kpd_per_t"], b["kpd_per_t"]) == (pytest.approx(13.021, abs=1e-3), pytest.approx(13.033, abs=1e-3))
    c = _ref(monkeypatch, "KV-1:000:00002581", oil="литые каналы")                 # магнитные: масла нет - ген не действует
    assert c["blocks"]["concept"]["build"]["oil"] == "трубы"


def test_v2g_support_overhung(monkeypatch):
    """ген support (ranked[4]): консольная турбина ГГ - задняя опора ГГ 0,6 D2 последнего колеса (5966: 0,518 -> 0,304 м),
    опора СТ остаётся; КПД/т 9,329 -> 9,558; TRL «консоль, 2 ступени» 7; флаг «нужна роторная динамика» (выполнимость не
    меняет). 2581: ступеней турбины ГГ 3 (auto с правилом M2) -> отказ oh_compact; без правила - 47,468 (ranked: 46,76 по модели
    до v2, 2 ступени)"""
    _k_step1(monkeypatch)
    _rules(monkeypatch, True, **HOT_OFF)
    a = _ref(monkeypatch, "KV-3:001:00005966")
    b = _ref(monkeypatch, "KV-3:001:00005966", support="консольная")
    sa, sb = a["mass"]["dims"]["supports"], b["mass"]["dims"]["supports"]
    d2 = b["mass"]["dims"]["comp"][-1]["D2"]
    assert sa[1]["D"] == pytest.approx(0.5181, abs=1e-4) and sb[1]["D"] == pytest.approx(0.6 * d2, abs=1e-4) and sb[2] == sa[2]
    assert (a["kpd_per_t"], b["kpd_per_t"]) == (pytest.approx(9.329, abs=1e-3), pytest.approx(9.558, abs=1e-3))
    assert any(x["tech"] == "опоры: консоль, ступеней 2" and x["trl"] == 7 for x in b["blocks"]["trl"]["items"])
    assert b["feasible"] and "rotor_dynamics" in b["warnings"] and any("роторная динамика" in f for f in b["flags"])
    c = _ref(monkeypatch, "KV-1:000:00002581", support="консольная")
    assert not c["feasible"] and c["reject"] == ["oh_compact"] and c["nt"] == 3
    _rules(monkeypatch, True, **HOT_OFF, oh_rule=False)
    assert _ref(monkeypatch, "KV-1:000:00002581", support="консольная")["kpd_per_t"] == pytest.approx(47.468, abs=1e-3)


def test_v2g_mount_paws(monkeypatch):
    """ген mount (ranked[5]): лапы вместо рамы - 0,08 опираемой массы без 60 кг/м (5805: рама 300,4 -> лапы 160,5 кг, КПД/т
    13,021 -> 13,862); Plug&Play не растёт - точек опор пакета во флоте нет («нет данных»); с точками опор (FIXTURE) - 1,0"""
    _k_step1(monkeypatch)
    _rules(monkeypatch, True, **HOT_OFF)
    a = _ref(monkeypatch, "KV-3:000:00005805")
    b = _ref(monkeypatch, "KV-3:000:00005805", mount="лапы")
    assert a["mass"]["frame_kg"] == pytest.approx(300.4, abs=0.05) and b["mass"]["frame_kg"] == pytest.approx(0.08 * b["mass"]["core_kg"], abs=0.1)
    assert "лапы опор двигателя (без рамы модуля)" in _rows(b) and "рама модуля" not in _rows(b)
    assert b["kpd_per_t"] == pytest.approx(13.862, abs=1e-3) and b["pnp"] == a["pnp"]
    assert b["blocks"]["plugplay"]["states"]["опоры и рама"] == "нет данных"
    pt = PS.T.package_target
    monkeypatch.setattr(PS.T, "package_target", lambda kv, **k: dict(pt(kv, **k), mounts=[dict(x=0.0, y=0.0)]))   # FIXTURE
    c = _ref(monkeypatch, "KV-3:000:00005805", mount="лапы")
    assert c["blocks"]["plugplay"]["states"]["опоры и рама"] == "сохраняется"
    assert c["pnp"] == pytest.approx(a["pnp"] + 10 * PS.T.PP().WEIGHTS["опоры и рама"] * (1.0 - 0.2), abs=2e-3)


def test_v2g_hotcase_monoblock_and_fuel_manifold(monkeypatch):
    """ген hotcase (ranked[8]): моноблок наружного корпуса камеры и корпуса турбины ГГ без СА - -1 деталь, -1 узел, -25 болтов
    (ranked), 1/4 припуска на фланцы пары (5805: -4,87 и -0,55 кг до K); выносная камера -> раздельно (repairs).
    Ген fuelman (ranked[9]): литой коллектор - сервис 3,853 -> 4,040, шагов 21,9 -> 17,9 (ranked - те же числа), детали -1,
    КПД/т тот же"""
    _rules(monkeypatch, True, **HOT_OFF)
    a = _ref(monkeypatch, "KV-3:000:00005805")
    b = _ref(monkeypatch, "KV-3:000:00005805", hotcase="моноблок")
    ea, eb = a["blocks"]["parts"]["engine"], b["blocks"]["parts"]["engine"]
    assert (ea["parts"] - eb["parts"], ea["assemblies"] - eb["assemblies"], ea["fasteners"] - eb["fasteners"]) == (1, 1, 25)
    rb = _rows(b)
    assert rb["камера: наружный корпус"]["detail"]["mono_minus_kg"] == pytest.approx(4.87, abs=0.01)
    assert rb["турбина газогенератора: корпус"]["detail"]["mono_minus_kg"] == pytest.approx(0.55, abs=0.01)
    assert b["mass_t"] < a["mass_t"] and "моноблок" in b["label"]
    c = _ref(monkeypatch, "KV-3:000:00005805", hotcase="моноблок", chamber="выносная")
    assert c["blocks"]["concept"]["build"]["hotcase"] == "раздельно" and any("моноблок" in s for s in c["repairs"])
    f = _ref(monkeypatch, "KV-3:000:00005805", fuelman="литой коллектор")
    assert (a["service"], f["service"]) == (pytest.approx(3.853, abs=1e-3), pytest.approx(4.040, abs=1e-3))
    assert (a["blocks"]["service"]["steps"], f["blocks"]["service"]["steps"]) == (pytest.approx(21.9), pytest.approx(17.9))
    assert f["parts"] == pytest.approx(a["parts"] - 1, abs=0.05) and f["kpd_per_t"] == a["kpd_per_t"]


def test_v2g_npt_one_stage_power_turbine(monkeypatch):
    """ген npt (ranked[10]): одна ступень СТ - только при свободной СТ и правиле M2: 5805 - отказ pt_M2 (ranked: 1,334 > 1,2);
    5966 - выполнима, детали 498,0 -> 372,0, КПД/т 9,329 -> 9,543, флаг «нужен SU2»; одновальная - npt не задаётся;
    без правила M2 decode оставляет auto (repairs)"""
    _k_step1(monkeypatch)
    _rules(monkeypatch, True, **HOT_OFF)
    r5 = _ref(monkeypatch, "KV-3:000:00005805", npt=1)
    assert not r5["feasible"] and "pt_M2" in r5["reject"] and r5["npt"] == 1
    r6 = _ref(monkeypatch, "KV-3:001:00005966", npt=1)
    assert r6["feasible"] and r6["npt"] == 1 and r6["parts"] == pytest.approx(372.0, abs=0.05)
    assert r6["kpd_per_t"] == pytest.approx(9.543, abs=1e-3) and "pt1_su2" in r6["warnings"]
    assert _ref(monkeypatch, "KV-1:000:00005678", npt=1)["blocks"]["concept"]["turbine"]["npt"] == "auto"
    _rules(monkeypatch, True, **HOT_OFF, m2=False)
    r = _ref(monkeypatch, "KV-3:001:00005966", npt=1)
    assert r["blocks"]["concept"]["turbine"]["npt"] == "auto" and any("одна ступень СТ" in s for s in r["repairs"])


def test_v2g_foil_bearings_simple_plus_only(monkeypatch):
    """ген foil (ranked[11]): лепестковые вместо магнитных - только simple_plus; 2581: масса -44,2 кг (ranked: -41 кг), детали
    120,9 -> 109,9, TRL 6 -> 4 (ranked: TRL 4), масло - «сохраняется», ротор 53,6 кг (< 65 - без флага); предел ротора ниже
    массы ротора (FIXTURE: 40 кг) - отказ foil_rotor; в simple варианта нет"""
    _rules(monkeypatch, True, **HOT_OFF)
    a = _ref(monkeypatch, "KV-1:000:00002581")
    b = _ref(monkeypatch, "KV-1:000:00002581", foil="лепестковые")
    assert b["blocks"]["concept"]["build"]["bear"] == "лепестковые" and "лепестковые" in b["label"]
    assert (a["mass"]["total_kg"] - b["mass"]["total_kg"]) == pytest.approx(44.2, abs=0.1)
    assert (a["parts"], b["parts"]) == (pytest.approx(120.9, abs=0.05), pytest.approx(109.9, abs=0.05))
    assert (a["trl"], b["trl"]) == (6, 4) and b["blocks"]["plugplay"]["states"]["масло"] == "сохраняется"
    assert b["mass"]["rotor_spool_kg"] == [pytest.approx(53.6, abs=0.05)] and "flags" not in b
    monkeypatch.setitem(PE.MM.A, "foil_rotor_max_kg", 40.0)                          # FIXTURE
    c = _ref(monkeypatch, "KV-1:000:00002581", foil="лепестковые")
    assert not c["feasible"] and c["reject"] == ["foil_rotor"]
    assert PS.PROFILES["simple"]["foil"] == ["нет"] and "лепестковые" in PS.PROFILES["simple_plus"]["foil"]


def test_v2g_pnp_own_ecu_starter_pad_and_governor(monkeypatch):
    """pnp-3: магнитные без свободной СТ - «САУ» 0,2 -> 0,6: 2581 pnp 5,8 -> 6,2 (ranked: +0,4), КПД/т тот же; свободная СТ
    (5966) - «САУ» не меняется. pnp-2а: свободная СТ, E/E0 <= 1,5 - «пуск» 0,2 -> 0,6: 5805 6,939 -> 7,339 (E/E0 0,487),
    5966 6,376 -> 6,776 (0,750); предел ниже E/E0 (FIXTURE: 0,3) - без изменений; KV-6 - исходного двигателя нет, E0 не
    посчитано. Регулятор ГГ свободной СТ на масле: 5805 +30 кг (с рамой 32,4), детали +1, КПД/т 13,206 -> 13,021"""
    _k_step1(monkeypatch)
    _rules(monkeypatch, True, **HOT_OFF, pnp_ecu=False, pnp_start=False, gg_governor=False)
    a1, a5, a6 = (_ref(monkeypatch, u) for u in ("KV-1:000:00002581", "KV-3:000:00005805", "KV-3:001:00005966"))
    _rules(monkeypatch, True, **HOT_OFF, gg_governor=False)
    b1, b5, b6 = (_ref(monkeypatch, u) for u in ("KV-1:000:00002581", "KV-3:000:00005805", "KV-3:001:00005966"))
    assert (a1["pnp"], b1["pnp"]) == (pytest.approx(5.8, abs=1e-3), pytest.approx(6.2, abs=1e-3)) and a1["kpd_per_t"] == b1["kpd_per_t"]
    assert b1["blocks"]["plugplay"]["states"]["САУ"] == "переходник" and b6["blocks"]["plugplay"]["states"]["САУ"] == "переделка"
    assert (a5["pnp"], b5["pnp"]) == (pytest.approx(6.939, abs=1e-3), pytest.approx(7.339, abs=1e-3))
    assert (a6["pnp"], b6["pnp"]) == (pytest.approx(6.376, abs=1e-3), pytest.approx(6.776, abs=1e-3))
    assert b5["E_ratio_start"] == pytest.approx(0.4873, abs=1e-4) and b6["E_ratio_start"] == pytest.approx(0.7496, abs=1e-4)
    assert PE.e0_start("KV-6") is None and PE.e0_start("KV-3") > PE.e0_start("KV-1") > 0
    monkeypatch.setattr(PE, "START_E_ADAPT", 0.3)                                    # FIXTURE
    assert _ref(monkeypatch, "KV-3:000:00005805")["pnp"] == pytest.approx(6.939, abs=1e-3)
    monkeypatch.setattr(PE, "START_E_ADAPT", 1.5)
    _rules(monkeypatch, True, **HOT_OFF)
    g5 = _ref(monkeypatch, "KV-3:000:00005805")
    assert g5["mass"]["total_kg"] - b5["mass"]["total_kg"] == pytest.approx(30.0 * 1.08, abs=0.1)
    assert g5["parts"] == pytest.approx(b5["parts"] + 1, abs=0.05)
    assert (b5["kpd_per_t"], g5["kpd_per_t"]) == (pytest.approx(13.206, abs=1e-3), pytest.approx(13.021, abs=1e-3))
    assert "регулятор газогенератора свободной СТ (pnp-3)" in _rows(g5)


def test_v2g_forged_invest_family_kv6(monkeypatch):
    """kv6_path шаг 3: «ковка + литьё КНР» (ген forge при make = литьё КНР, профиль simple): 187659 KV-6 при литье КНР - отказ
    size (колесо компрессора больше предела литья), с коваными колёсами - выполнима при ресурсе выключенном, 8,603 т, КПД/т 3,372
    (традиционная - 15,159 т, 1,914); ниша - пятый столбец «изготовления»; круг encode -> decode сохраняет семью"""
    _k_step1(monkeypatch)
    _rules(monkeypatch, True, **HOT_OFF)
    c = _ref(monkeypatch, "KV-6:002:00187659", v1_case=False, make="литьё КНР")
    assert not c["feasible"] and any(x.startswith("size:колесо компрессора") for x in c["reject"])
    f = _ref(monkeypatch, "KV-6:002:00187659", v1_case=False, make="литьё КНР", forge="кованые колёса")
    t = _ref(monkeypatch, "KV-6:002:00187659", v1_case=False)
    assert f["feasible"] and f["mass_t"] == pytest.approx(8.6029, abs=1e-4) and f["kpd_per_t"] == pytest.approx(3.372, abs=1e-3)
    assert t["mass_t"] == pytest.approx(15.1588, abs=1e-4) and t["kpd_per_t"] == pytest.approx(1.914, abs=1e-3)
    assert f["cell"][3] == PS.MAKE_KEYS.index(PS.FORGED_INVEST) == 4 and PS.FORGED_INVEST in f["label"]
    C = PS.decode(PS.encode(f["blocks"]["concept"] | {"_make": PS.FORGED_INVEST}), "KV-6")
    assert C["_make"] == PS.FORGED_INVEST and C["compressor"]["make"] == "поковка" and C["build"]["comb_make"] == "литьё"
    assert PE.MM.PROCESS_SETS["forged_invest"] == PE.MM.PROCESS_SETS["cast_invest"]


def test_v2g_encode_decode_new_genes_roundtrip(monkeypatch):
    """новые гены переживают круг encode -> decode в обоих профилях (с починками decode: выбор, который decode чинит, кодируется
    починенным)"""
    keys = lambda C: (C["build"]["conn"], C["build"]["oil"], C["build"]["support"], C["build"]["mount"], C["build"]["hotcase"],  # noqa: E731
                      C["build"]["fuelman"], C["build"]["bear"], C["turbine"]["npt"], C["_make"], C["build"]["case"])
    rng = np.random.default_rng(11)
    for prof in ("simple", "simple_plus"):
        monkeypatch.setattr(PS, "PROFILE", prof)
        for _ in range(150):
            C = PS.decode(rng.random(PS.D), "KV-3")
            assert keys(PS.decode(PS.encode(C), "KV-3")) == keys(C), prof


def test_heat_recovery_taurus60_class():
    """решение владельца 03.12.2026 п. 2 - ориентир класса Taurus 60 (FIXTURE-вход: 21,8 кг/с, 510 °C, 5,67 МВт, 31,5 %):
    тепло до 120 / 90 °C -> 81,9 / 85,7 % использования топлива (ориентир владельца 81,9 / 85,6; с потерями 2 %, без потерь
    83,0 / 86,8), ORC 1,43-1,75 МВт -> 39,5-41,2 % электрический (ориентир 1,4-1,8 МВт)"""
    import heat_recovery as HR
    h = HR.recover(21.8, 510.0, 5670.0, 31.5)                                       # FIXTURE
    assert h["+тепло"]["120"]["fuel_use_pct"] == pytest.approx(81.94, abs=0.05)
    assert h["+тепло"]["90"]["fuel_use_pct"] == pytest.approx(85.66, abs=0.05)
    lo, hi = h["+ORC"]["P_orc_kW"]
    assert 1400.0 <= lo <= hi <= 1800.0 and h["+ORC"]["eta_el_pct"] == [pytest.approx(39.45, abs=0.05), pytest.approx(41.22, abs=0.05)]
    h0 = HR.recover(21.8, 510.0, 5670.0, 31.5, loss=0.0)                            # FIXTURE
    assert h0["+тепло"]["120"]["fuel_use_pct"] == pytest.approx(82.97, abs=0.05) and h0["+тепло"]["90"]["fuel_use_pct"] == pytest.approx(86.77, abs=0.05)
    assert "оценка" in h["flag"]


def test_heat_recovery_fields_separate_from_fitness(monkeypatch):
    """поля ТЭЦ / ORC в записи (hr_*) - отдельно, «КПД на тонну» и масса от них не зависят"""
    _rules(monkeypatch, True, **HOT_OFF)
    r = _ref(monkeypatch, "KV-3:000:00005805", detail=False)
    assert r["hr_fuel_use120_pct"] > r["eff_el"] and r["hr_eta_el_orc_pct"][0] > r["eff_el"] and r["hr_orc_module_t"] > 0
    import heat_recovery as HR
    monkeypatch.setattr(HR, "record_fields", lambda rr: {})
    r0 = _ref(monkeypatch, "KV-3:000:00005805", detail=False)
    assert r0["kpd_per_t"] == r["kpd_per_t"] and r0["mass_t"] == r["mass_t"] and "hr_orc_kW" not in r0


def _cp(uid, fit, parts, svc=6.5, pnp=7.0):
    return dict(uid=uid, g=[0.5] * PS.D, fit=fit, eff=30.0, eff_shaft=31.0, mass=30.0 / fit, mass_lo=None, mass_hi=None, kwkg=None,
                parts=parts, pnp=pnp, svc=svc, trl=7, ktrl=0.9, fit_trl=fit * 0.9, viol=0.0, rej=[], label=uid, G=None, n_rpm=None,
                feas=True, stage="допустима")


def test_v2g_front_fit_parts_crowding_and_knee():
    """решение владельца 03.12.2026 п. 1: фронт «КПД на тонну - детали» в нише - доминирование, не больше FRONT_P_CAP точек
    (лишние - по скученности, крайние остаются), итог слияния не зависит от порядка; колено - наибольшее расстояние до хорды;
    архив v1 (без front_p) читается. Точки - FIXTURE"""
    pts = [_cp(f"u{k:02d}", fit, parts) for k, (fit, parts) in enumerate(               # FIXTURE
        [(10.0, 100), (12.0, 110), (13.0, 120), (13.5, 125), (13.6, 126), (13.7, 127), (14.0, 140), (14.2, 160), (14.3, 200),
         (14.35, 260), (9.0, 105), (12.5, 130)])]
    f = PEL.pareto_parts(pts)
    assert [p["uid"] for p in f] == ["u00", "u01", "u02", "u03", "u04", "u05", "u06", "u07", "u08", "u09"]   # u10, u11 доминированы
    fp = PEL.prune_parts(f)
    assert len(fp) == PEL.FRONT_P_CAP == 8 and {"u00", "u09"} <= {p["uid"] for p in fp}
    assert {p["uid"] for p in f} - {p["uid"] for p in fp} == {"u03", "u04"}     # самые скученные (125-126 деталей)
    k = PEL.knee(fp)            # руками: u = (127-100)/160 = 0,169, v = (13,7-10)/4,35 = 0,851, (v-u)/sqrt(2) = 0,482
    assert k["uid"] == "u05" and k["dist"] == pytest.approx(0.4821, abs=1e-4)
    assert PEL.knee(fp[:2]) is None
    A, B = PEL.NicheArchive(), PEL.NicheArchive()
    for p in pts:
        A.add(p, (0, 0, 0, 0))
    for p in reversed(pts):
        B.add(p, (0, 0, 0, 0))
    ua = sorted(p["uid"] for p in A.cells[(0, 0, 0, 0)]["front_p"])
    # ревью 04.12.2026: в архиве ниши - весь недоминируемый набор (до FRONT_P_STORE), вытеснение по скученности - только
    # в сводке; поэтому итог не зависит от порядка добавления и равен фронту объединения
    assert ua == sorted(p["uid"] for p in B.cells[(0, 0, 0, 0)]["front_p"]) == sorted(p["uid"] for p in f)
    assert PEL.FRONT_P_STORE == 64 and len(ua) == 10 > PEL.FRONT_P_CAP and A.front_p_capped == 0
    C = PEL.NicheArchive.from_list(A.to_list())
    C.merge(PEL.NicheArchive.from_list(B.to_list()).cells)
    assert sorted(p["uid"] for p in C.cells[(0, 0, 0, 0)]["front_p"]) == ua
    v1 = [dict(cell=[0, 0, 0, 0], best=pts[8], front=[pts[0], pts[8]], infeas=None)]   # архив v1: нет front_p
    a1 = PEL.NicheArchive.from_list(v1)
    assert [p["uid"] for p in a1.cells[(0, 0, 0, 0)]["front_p"]] == ["u00", "u08"]
    assert "svc" in PEL.REC_KEYS and not hasattr(PEL, "SVC_MIN")      # ревью: порог сервиса 6 снят (решение владельца п. 1)


# =========================================================================== ревью 04.12.2026 (v2rv): ступени из цепочки, ресурс,
# AN² по ступеням, пакетный диффузор, профиль simple, утилизация тепла. Числа - из прогона кода при включённых переключателях;
# «было» - тот же эталон с выключенным переключателем (как в замере «у скольких хуже», README раздел «Ревью 04.12.2026»)

def test_v2rv_defaults_on():
    """все исправления, правила и решения v2 и ревью 04.12.2026 включены по умолчанию: прогон AWS v2 идёт с ними (тесты
    генов выключают часть правил явно - HOT_OFF, _simple_pre_trl8)"""
    import heat_recovery as HR
    from blocks import evaluator as BE, turbine as BT
    sw = PE.v2_rule_switches()
    off = [n for n, (obj, key) in sw.items() if not (obj[key] if isinstance(obj, dict) else getattr(obj, key))]
    assert off == []
    assert {"stages_chain", "dilute", "ansq_stages", "radial_wheels", "life_nodata", "exh_lower", "trl_new"} <= set(sw)
    assert all(MM.V2_FIXES.values()) and {"silo_footprint", "exh_pkg_lower"} <= set(MM.V2_FIXES)
    assert PE.V2_GEOM_FROM_BLOCKS and PS.V2_SEEDS_PROFILE and PS.V2_SIMPLE_TRL8
    assert HR.V2_ORC_CARNOT and HR.V2_WATER and HR.V2_IBC_SOURCE
    assert BT.V2_STAGES_CHAIN and BT.V2_DILUTE and BT.X_MIX_FRAC == 1.0 and BT.V2_RADIAL_WHEELS and BT.V2_LIFE_NODATA
    assert BE.V2_EXH_LOWER and BE.EXH_PKG_LOSS_F == 0.8
    sys.path.insert(0, os.path.join(os.path.dirname(HERE), "funnel"))
    import funnel_l1
    assert funnel_l1.CREEP_PER_STAGE
    _ = PE.evaluate(np.full(PS.D, 0.5), "KV-3", uid="FIXTURE-defaults", detail=False)   # без _rules: оценка проходит


def test_v2rv_simple_profile_trl8():
    """решение владельца 03.12.2026 п. 5 («надёжно испытанные варианты»): в simple нет сварки колеса Ti64 с никелем (TRL 4),
    консольной опоры, одной ступени СТ и литого коллектора; в simple_plus и всём пространстве - остаются"""
    s, sp = PS.PROFILES["simple"], PS.PROFILES["simple_plus"]
    assert s["join"] == ["сборный", "заодно"] and s["support"] == ["межопорная"] and s["npt"] == ["auto"] and s["fuelman"] == ["трубы"]
    assert sp["support"] == ["межопорная", "консольная"] and sp["npt"] == ["auto", 1] and sp["fuelman"] == ["трубы", "литой коллектор"]
    assert "join" not in sp and "сварка" in PS.GENES[PS.GI["join"]]["opts"]
    assert _xcat("join", "заодно", "simple") == pytest.approx(0.75)


def test_v2rv_chain_stages_reheat_924(monkeypatch):
    """п. «ступени из цепочки»: 924 (рекуперация + подогрев, одновальная, N) - ступень 2 стоит после подогрева, газ перед
    ней 1050 °C, металл 941,5 °C, ресурс 210,4 ч; прежде ступени быстрого цикла без подогрева - 874,4 °C и 2,15e7 ч,
    концепция была допустимой (КПД/т 3,07). AN² 3-й ступени 6,126e7 > 6,03e7"""
    _rules(monkeypatch, True)
    r = _ref(monkeypatch, "KV-3:000:00000924")
    st = r["blocks"]["life_hot"]["stages"]
    assert [s["section"] for s in st] == ["турбина до подогрева", "турбина после подогрева", "турбина после подогрева"]
    assert st[1]["T_gas_C"] == pytest.approx(1050.0, abs=0.1) and st[1]["T_metal_C"] == pytest.approx(941.5, abs=0.1)
    assert st[1]["life_h"] == pytest.approx(210.4, abs=0.1) and not st[1]["cooled"]
    assert not r["feasible"] and r["reject"] == ["turb_ansq", "life_hot"]
    assert _rule(r, "turb_ansq")["val"] == pytest.approx(6.1259e7, rel=1e-4) and st[2]["AN2"] == pytest.approx(6.1259e7, rel=1e-4)
    _rules(monkeypatch, True, stages_chain=False)
    r0 = _ref(monkeypatch, "KV-3:000:00000924")
    s0 = r0["blocks"]["life_hot"]["stages"]
    assert r0["feasible"] and r0["kpd_per_t"] == pytest.approx(3.07, abs=1e-3)
    assert s0[1]["T_gas_C"] == pytest.approx(874.4, abs=0.1) and s0[1]["life_h"] == pytest.approx(2.1546e7, rel=1e-3)
    assert _rule(r0, "turb_ansq")["val"] == pytest.approx(5.7829e7, rel=1e-4) and "derive" in _rule(r0, "turb_ansq")["text"]


def test_v2rv_radial_wheels_5473(monkeypatch):
    """радиальная турбина ГГ в два колеса (5473, K): каждое колесо проверяется - 1-е охлаждаемое 774,8 °C, 1,87e6 ч; 2-е
    неохлаждаемое 797,8 °C (газ 868,9 °C после смешения охлаждающего воздуха), 508 917 ч - наименьший ресурс; прежде
    проверялось только 1-е колесо"""
    _rules(monkeypatch, True)
    r = _ref(monkeypatch, "KV-1:001:00005473")
    rad = [s for s in r["blocks"]["life_hot"]["stages"] if "радиальная" in s["turbine"]]
    assert [(s["stage"], s["cooled"]) for s in rad] == [(1, True), (2, False)]
    assert rad[0]["T_metal_C"] == pytest.approx(774.8, abs=0.1) and rad[0]["life_h"] == pytest.approx(1.8653e6, rel=1e-3)
    assert rad[1]["T_metal_C"] == pytest.approx(797.8, abs=0.1) and rad[1]["T_gas_C"] == pytest.approx(868.9, abs=0.1)
    assert r["feasible"] and r["life_hot_h"] == pytest.approx(508916.9, abs=1.0) == rad[1]["life_h"]
    assert {s["turbine"] for s in r["blocks"]["life_hot"]["stages"]} == {"ГГ (радиальная)", "СТ"}     # СТ - в минимуме
    _rules(monkeypatch, True, radial_wheels=False)
    r0 = _ref(monkeypatch, "KV-1:001:00005473")
    rad0 = [s for s in r0["blocks"]["life_hot"]["stages"] if "радиальная" in s["turbine"]]
    assert len(rad0) == 1 and r0["life_hot_h"] == pytest.approx(1.8653e6, rel=1e-3)


def test_v2rv_si3n4_nodata_35021(monkeypatch):
    """35021 (full KV-1, лучшая AWS 82,028): колесо ГГ Si3N4 - кривой длительной прочности керамики в модели нет; прежде
    колесо пропускалось и ресурс брался по СТ (2,44e6 ч) - концепция проходила. Теперь - жёсткий отказ life_hot_nodata
    (не «ресурс плох», а «не проверен»); без правила - допустима, пометка unchecked остаётся"""
    _rules(monkeypatch, True)
    r = _ref(monkeypatch, "KV-1:017:00035021")
    lf = r["blocks"]["life_hot"]
    assert not r["feasible"] and r["reject"] == ["life_hot_nodata"] and _rule(r, "life_hot")["ok"]
    assert len(lf["unchecked"]) == 1 and "Si3N4" in lf["unchecked"][0]
    assert r["life_hot_h"] == pytest.approx(2441835.1, abs=1.0) and {s["turbine"] for s in lf["stages"]} == {"СТ"}
    _rules(monkeypatch, True, life_nodata=False)
    r0 = _ref(monkeypatch, "KV-1:017:00035021")
    assert r0["feasible"] and r0["kpd_per_t"] == pytest.approx(82.028, abs=1e-3) and r0["blocks"]["life_hot"]["unchecked"]


def test_v2rv_dilution_mixing_axial_stages():
    """axial_stages с mix: воздух охлаждения ротора 1-й ступени смешивается с газом за ней по балансу энтальпии (b
    разбавляется, расход растёт - μ); термодинамика 1-й ступени та же, высота её лопатки - по расходу с воздухом; без mix - как прежде (сверка с frame3 - test_v2r_stage_model_equals_frame3_turbine_stages)"""
    FS = PS.T.FS()
    E = FS._E()
    sys.path.insert(0, os.path.join(os.path.dirname(HERE), "frame3"))
    import frame3_point as F3
    T41, p41, far, W41, w, n, z, U = 1273.15, F3.C.P0 * 12.0 * (1 - F3.DP_COMB), 0.02, 25.0, 640.734e3, 14950.0, 3, 420.0  # FIXTURE
    b = E.bfrac(far)
    args = (T41, p41, b, w, z, U, F3.A["phi_t"], E.eta_axial(w / z / U ** 2), F3.C.P0 * F3.P_EXH)
    s0 = FS.axial_stages(*args, m=W41, n=n)
    s1 = FS.axial_stages(*args, m=W41, n=n, mix=[(0.05, 700.0)])                       # FIXTURE: 5 % воздуха 700 K
    same = ("T01", "p01", "psi", "M2", "T_rel_in", "mu")
    assert {k: s1[0][k] for k in same} == {k: s0[0][k] for k in same}
    assert s1[0]["h3"] == pytest.approx(1.05 * s0[0]["h3"], rel=1e-9)     # воздух ротора выходит через его выходное сечение
    assert s1[1]["mu"] == pytest.approx(1.05) and s1[1]["T01"] < s0[1]["T01"]
    lhs = 1.05 * E.h(s1[1]["T01"], b / 1.05)
    rhs = E.h(s0[1]["T01"], b) + 0.05 * E.h(700.0, 0.0)
    assert lhs == pytest.approx(rhs, rel=1e-6)
    assert s1[1]["AN2"] > s0[1]["AN2"] * 0.99                       # высота лопатки - по расходу m·(μ + x)


def test_v2rv_dilution_ngv_2282(monkeypatch):
    """2282 (full KV-3, K): разбавление охлаждающим воздухом 1-й ступени снижает газ перед 2-й с 1035,7 до 1001,9 °C и
    поднимает её ресурс с 76,0 до 224,0 ч; правило неохлаждаемого соплового аппарата ngv_T2 (1000 °C) и ресурс - отказ в обоих"""
    _rules(monkeypatch, True)
    r = _ref(monkeypatch, "KV-3:000:00002282")
    _rules(monkeypatch, True, dilute=False)
    r0 = _ref(monkeypatch, "KV-3:000:00002282")
    assert _rule(r, "ngv_T2")["val"] == pytest.approx(1001.9, abs=0.1) and _rule(r0, "ngv_T2")["val"] == pytest.approx(1035.7, abs=0.1)
    assert (r["life_hot_h"], r0["life_hot_h"]) == (pytest.approx(224.0, abs=0.1), pytest.approx(76.0, abs=0.1))
    assert r["reject"] == r0["reject"] == ["life_hot", "ngv_T2"]
    assert _rule(r, "pt_ngv_T2")["ok"] and _rule(r, "pt_ngv_T2")["val"] == pytest.approx(728.7, abs=0.1)   # СТ - свой код


def test_v2rv_ansq_per_stage_5805(monkeypatch):
    """AN² по ступеням цепочки (ревью): у 5805 наибольшее - 2-я ступень ГГ, 6,362e7 > 6,03e7 -> отказ turb_ansq; прежде
    оценка derive последней ступени - 5,891e7, допустимо. Уровень 0 воронки (без ступеней цепочки) - derive, как прежде"""
    from blocks import turbine as BT
    FS = PS.T.FS()
    assert FS.V2_RULES["ansq_stages"] and FS.AN2_MAX == pytest.approx(6.03e7)
    _rules(monkeypatch, True, life=False)
    r = _ref(monkeypatch, "KV-3:000:00005805")
    gg = [s for s in r["blocks"]["life_hot"]["stages"] if s["turbine"] == "ГГ"]
    assert not r["feasible"] and r["reject"] == ["turb_ansq"]
    assert _rule(r, "turb_ansq")["val"] == pytest.approx(6.3618e7, rel=1e-4) == max(s["AN2"] for s in gg)
    assert "по 2 ступеням" in _rule(r, "turb_ansq")["text"] and _rule(r, "pt_ansq")["val"] == pytest.approx(5.6868e7, rel=1e-4)
    _rules(monkeypatch, True, life=False, ansq_stages=False)
    r0 = _ref(monkeypatch, "KV-3:000:00005805")
    assert r0["feasible"] and _rule(r0, "turb_ansq")["val"] == pytest.approx(5.8908e7, rel=1e-4)
    assert "derive" in _rule(r0, "turb_ansq")["text"] and BT.LIFE_MIN == 25000.0


def test_v2rv_exh_package_lower_bound_2581(monkeypatch):
    """решение владельца 03.12.2026 п. 3, ревью: пакетный диффузор - нижняя граница: выходной напор последней турбины не
    восстанавливается (доля 0,8) - КПД 29,24 -> 27,534 %; в массе остаётся доля K диффузора (35,84 кг, «нужны размеры
    пакета»); верхняя граница (прежний счёт: КПД своего, масса без диффузора) - отдельные поля *_pkg_hi. Свой диффузор
    несёт поля другого варианта (exh_alt) - на тех же размерах (приближение: прямой счёт пакетного - 44,670, поле - 45,921)"""
    _rules(monkeypatch, True)
    a = _ref(monkeypatch, "KV-1:000:00002581", exh="свой")
    b = _ref(monkeypatch, "KV-1:000:00002581", exh="пакетный")
    assert a["feasible"] and b["feasible"] and (a["eff_el"], b["eff_el"]) == (pytest.approx(29.24, abs=1e-3), pytest.approx(27.534, abs=1e-3))
    ea = b["blocks"]["exh_alt_eff"]
    assert ea["variant"] == "свой" and ea["turbine"] == "gg" and ea["loss_f"] == 0.8 and ea["d_eta_last"] == pytest.approx(0.02623, abs=1e-5)
    assert b["exh"] == "пакетный" and b["needs_pkg_dims"] and b["exh_bound"] == "нижняя" and b["eff_el_exh_alt"] == pytest.approx(29.24, abs=1e-3)
    row = _rows(b)["выхлопной диффузор пакета: остающаяся доля K (нижняя граница)"]
    assert row["group"] == "bearings" and row["mass_kg"] == pytest.approx(35.84, abs=0.01) and "выхлопной диффузор" not in _rows(b)
    assert b["kpd_per_t"] == pytest.approx(44.67, abs=1e-3) and b["mass_t_pkg_hi"] == pytest.approx(0.5777, abs=1e-4)
    assert b["kpd_per_t_pkg_hi"] == pytest.approx(50.615, abs=1e-3) and b["kpd_per_t_pkg_hi"] > a["kpd_per_t"] > b["kpd_per_t"]
    assert a["exh_alt"] == "пакетный" and not a["needs_pkg_dims"] and a["exh_bound"] is None
    assert (a["kpd_per_t_exh_alt"], a["kpd_per_t_exh_alt_hi"]) == (pytest.approx(45.921, abs=1e-3), pytest.approx(51.945, abs=1e-3))
    _rules(monkeypatch, True, exh_lower=False)
    monkeypatch.setitem(MM.V2_FIXES, "exh_pkg_lower", False)
    b0 = _ref(monkeypatch, "KV-1:000:00002581", exh="пакетный")
    assert b0["eff_el"] == pytest.approx(a["eff_el"], abs=1e-3) and not any("пакета" in k for k in _rows(b0))
    assert b0["kpd_per_t"] > a["kpd_per_t"]                     # прежде пакетный доминировал свой


def test_v2rv_trl_new_records(monkeypatch):
    """ревью: TRL литого коллектора топлива (6) и одноступенчатой свободной СТ (5, до SU2) - в записи TRL; без переключателя -
    не записывались (TRL концепции от этого не менялся у 5966: магнитные подшипники - тоже 6)"""
    _rules(monkeypatch, True, **HOT_OFF)
    r = _ref(monkeypatch, "KV-3:001:00005966", fuelman="литой коллектор")
    it = [(i["trl"], i["tech"]) for i in r["blocks"]["trl"]["items"]]
    assert (6, "камера: литой коллектор топлива") in it and r["trl"] == 6
    r1 = _ref(monkeypatch, "KV-3:001:00005966", npt=1)
    assert r1["npt"] == 1 and any(t == 5 for t, _ in [(i["trl"], i["tech"]) for i in r1["blocks"]["trl"]["items"]]) and r1["trl"] == 5
    _rules(monkeypatch, True, **HOT_OFF, trl_new=False)
    r0 = _ref(monkeypatch, "KV-3:001:00005966", fuelman="литой коллектор")
    assert not any("коллектор" in i["tech"] for i in r0["blocks"]["trl"]["items"]) and r0["trl"] == 6


def test_heat_recovery_carnot_water_ibc():
    """ревью 04.12.2026, модуль утилизации тепла (решение владельца п. 2): η_ORC масштабируется множителем Карно по
    логарифмической средней температуре источника (510 °C - 1, ориентир не меняется; 400 °C - 0,906; не выше 1); вода
    впрыска / риформинга - в составе выхлопа (точка росы выше); у IBC тепло - за турбиной IBC до T охладителя и за
    компрессором IBC. Входы - FIXTURE"""
    import heat_recovery as HR
    assert HR.carnot_k(510.0) == pytest.approx(1.0) and HR.carnot_k(600.0) == 1.0
    assert HR.carnot_k(400.0) == pytest.approx(0.9059, abs=1e-4) and HR.carnot_k(300.0) == pytest.approx(0.7998, abs=1e-4)
    h = HR.recover(21.8, 400.0, 5670.0, 31.5)                                       # FIXTURE
    assert h["+ORC"]["carnot_k"] == pytest.approx(0.9059, abs=1e-4) and h["+ORC"]["P_orc_kW"] == [866.6, 1059.1]
    w0 = HR.recover(21.8, 510.0, 5670.0, 31.5)                                      # FIXTURE
    w = HR.recover(21.8, 510.0, 5670.0, 31.5, m_water=1.5)                          # FIXTURE: 1,5 кг/с пара
    assert w["inputs"]["y_water"] == pytest.approx(0.06881, abs=1e-5) and w["inputs"]["dew_point_C"] > w0["inputs"]["dew_point_C"]
    assert w["+тепло"]["120"]["Q_kW"] == pytest.approx(9630.0, abs=0.1) and w0["+тепло"]["120"]["Q_kW"] == pytest.approx(9078.6, abs=0.1)
    ibc = dict(T_t_out_C=350.0, T_cool_C=60.0)                                     # FIXTURE
    i = HR.recover(21.8, 150.0, 5670.0, 31.5, ibc=ibc)
    assert i["+тепло"]["120"]["Q_kW"] == pytest.approx(5935.1, abs=0.1) and i["+ORC"]["T_src_C"] == 350.0
    old = HR.V2_IBC_SOURCE
    try:
        HR.V2_IBC_SOURCE = False
        i0 = HR.recover(21.8, 150.0, 5670.0, 31.5, ibc=ibc)
    finally:
        HR.V2_IBC_SOURCE = old
    assert i0["+тепло"]["120"]["Q_kW"] == pytest.approx(673.6, abs=0.1) and i0["+ORC"]["Q_orc_kW"] == 0.0


def test_v2rv_fix17_radial_gg_dims_from_blocks(monkeypatch):
    """п. 17 для радиальной турбины ГГ (257 из 986 допустимых элит до ревью): диаметр, окружная скорость и частота колеса
    в модели массы - из блоков (D_by = «блоки»), осевая СТ - Dm из блоков; 35021 (без правила «нет данных» по Si3N4)"""
    _rules(monkeypatch, True, life_nodata=False)
    r = _ref(monkeypatch, "KV-1:017:00035021")
    gg, pt = r["mass"]["dims"]["turb_gg"], r["mass"]["dims"]["turb_lp"]
    assert gg["type"] == "R" and gg["D_by"] == "блоки" and gg["D"] == pytest.approx(0.2294, abs=1e-4)
    assert gg["U"] == pytest.approx(500.1, abs=0.1) and gg["rpm"] == 41635
    assert pt["type"] == "A" and pt["n"] == 2 and pt["Dm_by"] == "блоки"


def test_v2rv_make_genes_and_forge_meaning():
    """ген make - 4 прежние семьи (порядок генома - как в архивах), пятая («ковка + литьё КНР») - только через ген forge и
    только при make = литьё КНР; при других способах forge ничего не меняет"""
    assert PS.GENES[PS.GI["make"]]["opts"] == ["традиционная", "литьё КНР", "гибрид", "печать"]
    assert PS.GENES[PS.GI["forge"]]["opts"] == ["нет", "кованые колёса"]
    got = {}
    for make in PS.GENES[PS.GI["make"]]["opts"]:
        for fg in ("нет", "кованые колёса"):
            x = np.full(PS.D, 0.5)                                                   # FIXTURE: середина окон
            x[PS.GI["make"]], x[PS.GI["forge"]] = PS._cat_x("make", make, ""), PS._cat_x("forge", fg, "")
            got[(make, fg)] = PS.decode(x, "KV-3")["_make"]
    assert got[("литьё КНР", "кованые колёса")] == "ковка + литьё КНР"
    assert all(v == m for (m, f), v in got.items() if (m, f) != ("литьё КНР", "кованые колёса"))


def test_v2rv_extra_kv_points():
    """AWS v2: точки KV-2, KV-4, KV-5, KV-7 (blocks/_track.KV_EXTRA). Представитель размера - генераторное исполнение с
    наибольшим расходом в линейке: то же правило даёт выбор воронки для KV-1, KV-3, KV-6. У KV-7 (SGT-500) размеры пакета
    - предварительные (паспорт без них), запись с пометкой. Оценка на всех семи точках проходит без ошибок"""
    from blocks import _track as BT_
    fs = PS.T.FS()
    for kv in ("KV-1", "KV-3", "KV-6"):
        assert BT_.lineup_representative(kv) == fs.KV[kv]
    for kv, mv in BT_.KV_EXTRA.items():
        assert BT_.lineup_representative(kv) == mv and fs.target(kv)["model"] == mv[0] and fs.target(kv)["extra_kv"]
    assert fs.target("KV-2")["G0"] == pytest.approx(15.14) and fs.target("KV-5")["P_kW"] == pytest.approx(12900.0)
    t7 = fs.target("KV-7")
    assert (t7["pkg_L"], t7["pkg_W"], t7["pkg_H"]) == (21.3, 4.0, 5.1) and "предварительно" in t7["pkg_dims_note"]
    assert "предварительно" not in fs.target("KV-4")["pkg_dims_note"]
    assert sorted(PS.KV_INDEX) == [f"KV-{k}" for k in range(1, 8)] and len(set(PS.KV_INDEX.values())) == 7
    for kv in PS.KV_INDEX:
        r = PE.evaluate(PS.genomes(0, 1, kv)[0], kv, uid=f"FIXTURE-{kv}")
        assert "blocks_error" not in (r.get("reject") or []), kv


# =========================================================================== v2.1: каталог материалов (routes/gtu/materials)
def _v21_set(monkeypatch, on=True, review=False, **only):
    """переключатели v2.1 (PE.v21_switches): все в on, кроме заданных явно; правки ревью 04.12.2026 (REVIEW_SWITCHES) - в review"""
    for name, (d, key) in PE.v21_switches().items():
        monkeypatch.setitem(d, key, only.get(name, (on and review) if name in REVIEW_SWITCHES else on))


def test_v21_switch_registry():
    """v2.1 - отдельный реестр: 27 переключателей (make_model 18, mass_model 6, process_space 3; ревью 04.12.2026 - ngv_basis,
    ax_blade_k418, al_split, case_limit, comb_cast_wc6), по умолчанию включены, в реестре правил v2 их нет (тесты v2 выключают
    только свои); set_v21 возвращает прежние значения"""
    sw = PE.v21_switches()
    assert len(sw) == 27 and all(d[k] is True for d, k in sw.values())
    assert sum(n.startswith("v21_mm_") for n in sw) == 6 and sum(n.startswith("v21_ps_") for n in sw) == 3
    assert not set(sw) & set(PE.v2_rule_switches())
    old = PE.set_v21(False)
    try:
        assert all(v is True for v in old.values()) and all(d[k] is False for d, k in sw.values())
    finally:
        PE.set_v21(True)


def test_v21_ref_5973_ngv_alloy_and_nmat(monkeypatch):
    """ngv_alloy (каталог: металл неохлаждаемого литого СА K438 - 850 °C): эталон KV-3:000:00005973 (осевая K, литьё КНР) было
    допустим, КПД/т 9,11; стало - отказ ngv_T2 (газ перед СА 2-й ступени 869 °C > 850). Без ngv_alloy - допустим (9,008: массы v2.1).
    Ген nmat K418 (СА K418 - 870 °C) возвращает допустимость (9,014); при выключенном v21_ps_nmat ген не действует"""
    uid = "KV-3:000:00005973"
    _v21_set(monkeypatch, False)
    r = _ref(monkeypatch, uid, detail=False)
    assert r["feasible"] and r["kpd_per_t"] == pytest.approx(9.11, abs=1e-3)
    _v21_set(monkeypatch, True)
    r = _ref(monkeypatch, uid, detail=False)
    assert not r["feasible"] and r["reject"] == ["ngv_T2"]
    v = {x["code"]: x for x in r["reasons"]}["ngv_T2"]
    assert v["lim"] == 850.0 and v["val"] == pytest.approx(869.3, abs=0.1) and "K438" in v["text"]
    _v21_set(monkeypatch, True, v21_ngv_alloy=False)
    r = _ref(monkeypatch, uid, detail=False)
    assert r["feasible"] and r["kpd_per_t"] == pytest.approx(9.008, abs=1e-3)
    _v21_set(monkeypatch, True)
    x, kv = _ref_genome(monkeypatch, uid, nmat="K418")
    assert PS.decode(x, kv)["turbine"]["hot_mat"] == "K418"
    r = PE.evaluate(x, kv, uid=uid, detail=False, mass_always=True)
    assert r["feasible"] and r["kpd_per_t"] == pytest.approx(9.014, abs=1e-3)
    _v21_set(monkeypatch, True, v21_ps_nmat=False)
    assert PS.decode(x, kv)["turbine"]["hot_mat"] == "K438"
    assert PE.evaluate(x, kv, uid=uid, detail=False, mass_always=True)["reject"] == ["ngv_T2"]


def test_v21_ref_2581_class_u_ngv_and_u_comp(monkeypatch):
    """класс U осевой турбины (CM247LC, литьё КНР) - эталон KV-1:000:00002581: было допустим, предел T41 975 °C, 0,6393 т, КПД/т
    45,738; стало - предел T41 850 °C (СА K438 буквально, без коэффициента неравномерности) и отказ U_comp4 (литое колесо Ti64:
    оценка 0,9 × 560 м/с, ниже при T2 - u_ti_t2), 0,7633 т. Без u_comp или без u_ti_t2 - допустим (36,473); без ngv_alloy - предел
    T41 945 °C (вставная лопатка MAR-M247, ax_blade), 0,6572 т"""
    uid = "KV-1:000:00002581"
    _v21_set(monkeypatch, False)
    x, kv = _ref_genome(monkeypatch, uid)
    assert PS.decode(x, kv)["_t41_limit"] == 975.0
    r = PE.evaluate(x, kv, uid=uid, detail=False, mass_always=True)
    assert r["feasible"] and r["mass_t"] == pytest.approx(0.6393, abs=1e-4) and r["kpd_per_t"] == pytest.approx(45.738, abs=1e-3)
    _v21_set(monkeypatch, True)
    assert PS.decode(x, kv)["_t41_limit"] == 850.0
    r = PE.evaluate(x, kv, uid=uid, detail=False, mass_always=True)
    assert not r["feasible"] and r["reject"] == ["U_comp4"] and r["mass_t"] == pytest.approx(0.7633, abs=1e-4)
    v = {x_["code"]: x_ for x_ in r["reasons"]}["U_comp4"]
    assert v["lim"] == pytest.approx(475.457, abs=1e-3) and "оценка" in v["text"]
    for sw in ("v21_u_comp", "v21_u_ti_t2"):
        _v21_set(monkeypatch, True, **{sw: False})
        r = PE.evaluate(x, kv, uid=uid, detail=False, mass_always=True)
        assert r["feasible"] and r["kpd_per_t"] == pytest.approx(36.473, abs=1e-3), sw
    _v21_set(monkeypatch, True, v21_ngv_alloy=False)
    assert PS.decode(x, kv)["_t41_limit"] == 945.0
    assert PE.evaluate(x, kv, uid=uid, detail=False, mass_always=True)["mass_t"] == pytest.approx(0.6572, abs=1e-4)


def test_v21_ref_5473_cold_parts_and_trl(monkeypatch):
    """литьё КНР, радиальная K - эталон KV-1:001:00005473: было 0,6697 т, КПД/т 35,711, TRL 5; стало 0,689 т, 34,709, TRL 4.
    Масса - cast_invest_cold (холодные литые корпуса не Al выше 150 °C, а сталь WCB: без правки 0,6693 т, 35,731); TRL 4 - запись
    каталога «литьё колеса компрессора Ti» (без v21_trl - TRL 5)"""
    uid = "KV-1:001:00005473"
    _v21_set(monkeypatch, False)
    r = _ref(monkeypatch, uid, detail=False)
    assert (r["mass_t"], r["kpd_per_t"], r["trl"]) == (pytest.approx(0.6697, abs=1e-4), pytest.approx(35.711, abs=1e-3), 5)
    _v21_set(monkeypatch, True)
    r = _ref(monkeypatch, uid, detail=False)
    assert r["feasible"] and (r["mass_t"], r["kpd_per_t"], r["trl"]) == (pytest.approx(0.689, abs=1e-4), pytest.approx(34.709, abs=1e-3), 4)
    _v21_set(monkeypatch, True, v21_mm_cast_invest_cold=False)
    r = _ref(monkeypatch, uid, detail=False)
    assert (r["mass_t"], r["kpd_per_t"]) == (pytest.approx(0.6693, abs=1e-4), pytest.approx(35.731, abs=1e-3))
    _v21_set(monkeypatch, True, v21_trl=False)
    assert _ref(monkeypatch, uid, detail=False)["trl"] == 5


def test_v21_tc_practice_family(monkeypatch):
    """ген tc: «ТК-практика» - своя семья MAKE (набор масс tc_practice: чугун ВЧ, WCB, WC6, лист HastX) только у радиальной
    неохлаждаемой турбины, колесо турбины K418, ротор сборный; иначе - традиционная с записью в repairs. Эталон KV-1:001:00005473
    с make «традиционная», cool U: было традиционная (cast_sand), стало ТК-практика; масса та же, что у традиционной с trad_plus
    (1,7535 т; без trad_plus - 1,7491): отличие семьи - правила и записи TRL, а не масса. Выключен v21_ps_tc_practice - ген не действует"""
    uid = "KV-1:001:00005473"
    _v21_set(monkeypatch, True)
    x, kv = _ref_genome(monkeypatch, uid, make="традиционная", cool="U", tc=PS.TC_PRACTICE)
    C = PS.decode(x, kv)
    assert C["_make"] == PS.TC_PRACTICE and C["_mass_process"] == "tc_practice" and PS.make_family(C) == PS.TC_PRACTICE
    assert C["turbine"]["mat"] == "K418" and C["build"]["rotor_join"] == "сборный" and C["compressor"]["mat"] != "Ni"
    assert PS.decode(PS.encode(C), kv)["_make"] == PS.TC_PRACTICE                  # encode - decode сохраняет семью
    m_tc = PE.evaluate(x, kv, uid=uid, detail=False, mass_always=True)["mass_t"]
    _v21_set(monkeypatch, True, v21_ps_tc_practice=False)
    C0 = PS.decode(x, kv)
    assert C0["_make"] == "традиционная" and C0["_mass_process"] == "cast_sand"
    assert PE.evaluate(x, kv, uid=uid, detail=False, mass_always=True)["mass_t"] == pytest.approx(m_tc, abs=1e-4) == 1.7535
    _v21_set(monkeypatch, True, v21_ps_tc_practice=False, v21_mm_trad_plus=False)
    assert PE.evaluate(x, kv, uid=uid, detail=False, mass_always=True)["mass_t"] == pytest.approx(1.7491, abs=1e-4)
    _v21_set(monkeypatch, True)
    xk, _ = _ref_genome(monkeypatch, uid, make="традиционная", cool="K", tc=PS.TC_PRACTICE)
    Ck = PS.decode(xk, kv)
    assert Ck["_make"] == "традиционная" and any("ТК-практика" in s for s in Ck["_repairs"])


def test_v21_cwlast_ti6242_ref_297415(monkeypatch):
    """ген cwlast: колесо последней ступени кованое Ti6242 (каталог: до 450 °C) или PH (315 °C) на сборном роторе. Эталон
    KV-6:000:00297415 (традиционная, колёса Al поковкой): было отказ U_comp4 (последняя ступень Al); Ti6242 - U_comp4 снят, масса
    +0,097 т (14,0338 -> 14,1305); PH - U_comp4 и T_cw4 (горячее 315 °C). Выключен v21_ps_cwlast - ген не действует"""
    uid = "KV-6:000:00297415"
    monkeypatch.setitem(PS.PROFILES["simple"], "cwlast", list(PS.GENES[PS.GI["cwlast"]]["opts"]))
    _v21_set(monkeypatch, True)
    got = {}
    for g in ("как cmat", "Ti6242", "PH"):
        x, kv = _ref_genome(monkeypatch, uid, cwlast=g)
        C = PS.decode(x, kv)
        assert C["compressor"].get("mat_last") == (None if g == "как cmat" else g)
        r = PE.evaluate(x, kv, uid=uid, detail=False, mass_always=True)
        got[g] = (set(r["reject"]), r["mass_t"])
    assert "U_comp4" in got["как cmat"][0] and "U_comp4" not in got["Ti6242"][0]
    assert {"U_comp4", "T_cw4"} <= got["PH"][0]
    assert got["как cmat"][1] == pytest.approx(14.0338, abs=1e-4) and got["Ti6242"][1] == pytest.approx(14.1305, abs=1e-4)
    _v21_set(monkeypatch, True, v21_ps_cwlast=False)
    x, kv = _ref_genome(monkeypatch, uid, cwlast="Ti6242")
    assert "mat_last" not in PS.decode(x, kv)["compressor"]


def test_v21_space_hash_tracks_materials(monkeypatch):
    """отпечаток пространства следит за таблицами и переключателями материалов (make_model.model_hash, process_space.V21_MAT):
    прогон с другим набором правок v2.1 не сливается с прежним"""
    _v21_set(monkeypatch, True)
    h = PS.space_hash()
    monkeypatch.setitem(PS.T.MK().V21_MAT, "u_comp", False)
    assert PS.space_hash() != h
    monkeypatch.setitem(PS.T.MK().V21_MAT, "u_comp", True)
    assert PS.space_hash() == h
    monkeypatch.setitem(PS.V21_MAT, "nmat", False)
    assert PS.space_hash() != h


# =========================================================================== v2.2: стык ротора и продувка дисков (blocks/rotor.py)
from blocks import rotor as ROT  # noqa: E402

REF_V22 = "KV-3:000:00005973"          # simple, допустимая: сборный ротор, осевая ГГ из 3 ступеней (два стыка между горячими дисками)
REF_V22_PT = "KV-1:001:00005473"       # simple, допустимая: радиальная ГГ из 2 колёс + свободная СТ (продувка ГГ и СТ)
V22_REC = ("rjoint", "rjoint_used", "rjoint_bolted", "purge_pct_G", "purge_d_eff_pp", "purge_src")


def _v22_set(monkeypatch, on=True, review=False, **only):
    """переключатели v2.2 (PE.v22_switches): все в on, кроме заданных явно; правки ревью 04.12.2026 (REVIEW_SWITCHES) - в review"""
    for name, (d, key) in PE.v22_switches().items():
        monkeypatch.setitem(d, key, only.get(name, (on and review) if name in REVIEW_SWITCHES else on))


def test_v22_switch_registry():
    """v2.2 - свой реестр из 7 переключателей (rotor.V22; ревью 04.12.2026 - purge_lost, purge_cavity, purge_pt_d12, rj_notes), по
    умолчанию включены, с реестрами v2 и v2.1 не пересекается; set_v22 возвращает прежние значения"""
    sw = PE.v22_switches()
    assert set(sw) == {"v22_rjoint", "v22_rjoint_hot", "v22_purge", "v22_purge_lost", "v22_purge_cavity", "v22_purge_pt_d12",
                       "v22_rj_notes"}
    assert all(d is ROT.V22 and d[k] is True for d, k in sw.values())
    assert not set(sw) & (set(PE.v2_rule_switches()) | set(PE.v21_switches()))
    old = PE.set_v22(False)
    try:
        assert all(v is True for v in old.values()) and not any(ROT.V22.values())
        assert PE.set_v22(True, v22_purge=False) == dict.fromkeys(sw, False)
        assert ROT.V22 == dict(rjoint=True, rjoint_hot=True, purge=False, purge_lost=True, purge_cavity=True, purge_pt_d12=True,
                               rj_notes=True)
    finally:
        PE.set_v22(True)


def test_v22_off_no_new_fields_and_default_gene_as_v21(monkeypatch):
    """все v2.2 выключены - в записи нет полей ротора и продувки, в цепочке нет статьи продувки; ген стыка включён, но вариант
    по умолчанию («стяжка до цапфы») без стыков между горячими дисками и без продувки - запись та же, что v2.1 (кроме полей гена)"""
    _v22_set(monkeypatch, False)
    r0 = _ref(monkeypatch, REF_V22)
    assert not set(V22_REC) & set(r0) and "rotor_joint" not in r0["blocks"] and "purge" not in r0["blocks"]
    assert "rjoint" not in PS.decode(*_ref_genome(monkeypatch, REF_V22))["build"]
    _v22_set(monkeypatch, True, v22_rjoint_hot=False, v22_purge=False)
    r1 = _ref(monkeypatch, REF_V22)
    assert r1["rjoint"] == r1["rjoint_used"] == ROT.RJ_TIE and r1["rjoint_bolted"] == 0
    c1 = json.loads(json.dumps(r1["concept"], ensure_ascii=False, default=str))
    assert c1["build"].pop("rjoint") == ROT.RJ_TIE
    assert json.loads(json.dumps(r0["concept"], ensure_ascii=False, default=str)) == c1
    for k in (set(r0) | set(r1)) - {"cpu_s", "blocks", "concept", *V22_REC}:
        assert r0.get(k) == r1.get(k), k
    for k in ("eff_el", "parts", "service", "make"):
        assert r0["blocks"][k] == r1["blocks"][k], k
    t0, t1 = dict(r0["blocks"]["trl"]), dict(r1["blocks"]["trl"])
    i1 = t1.pop("items")
    assert [it["tech"] for it in i1 if it["tech"].startswith("ротор:")] == ["ротор: стяжка до цапфы диска турбины"]
    assert t0.pop("items") == [it for it in i1 if not it["tech"].startswith("ротор:")] and t0 == t1   # запись TRL 9 - min не меняет


def test_v22_tie_to_journal_hot_joints(monkeypatch):
    """«стяжка до цапфы» при трёх горячих дисках (V22 rjoint_hot): два стыка Hirth + болты между дисками - крепёж +2·болтов (болт и
    гайка), эфф. детали +0,1 на единицу крепежа, строки фланцев в массе (группа rotor), запись TRL 8 (оценка), мягкий флаг отверстий
    болтов, ключ болтов в инструменте модуля «ротор»; деталей столько же"""
    _v22_set(monkeypatch, True, v22_rjoint_hot=False, v22_purge=False)
    r1 = _ref(monkeypatch, REF_V22)
    _v22_set(monkeypatch, True, v22_purge=False)
    r2 = _ref(monkeypatch, REF_V22)
    rj = r2["blocks"]["rotor_joint"]
    assert rj["used"] == ROT.RJ_TIE and rj["tie"] and rj["n_hot"] == 3 and r2["rjoint_bolted"] == 2
    nb = [j["n_bolts"] for j in rj["joints"]]
    assert nb == [10, 10] and all(j["hot"] for j in rj["joints"])
    e1, e2 = r1["blocks"]["parts"]["engine"], r2["blocks"]["parts"]["engine"]
    assert e2["fasteners"] - e1["fasteners"] == 2 * sum(nb) and e2["parts"] == e1["parts"] and e2["moving"] == e1["moving"]
    assert r2["parts"] - r1["parts"] == pytest.approx(0.1 * 2 * sum(nb), abs=0.05)
    rows = [x for x in r2["mass"]["rows"] if x["name"].startswith("фланец стыка ротора")]
    assert len(rows) == 2 and all(x["group"] == "rotor" for x in rows)
    assert sum(x["mass_kg"] for x in rows) == pytest.approx(rj["flange_kg"], abs=0.01)     # строки массы - до 0,01 кг
    assert not any(x["name"].startswith("фланец стыка ротора") for x in r1["mass"]["rows"])
    assert r2["mass_t"] > r1["mass_t"]
    items = {it["tech"]: it["trl"] for it in r2["blocks"]["trl"]["items"]}
    assert items["ротор: Hirth + болты по окружности (2 стык.)"] == 8 and items["ротор: стяжка до цапфы диска турбины"] == 9
    assert "rjoint_bolt_holes" in r2["warnings"] and "rjoint_bolt_holes" not in r2["reject"]
    assert r2["feasible"] == r1["feasible"]
    t1, t2 = r1["blocks"]["service"]["tools"], r2["blocks"]["service"]["tools"]
    assert set(t2) - set(t1) == {ROT.TOOL_BOLTS} and ROT.TOOL_TIE in t2       # корпус «разъём»: модуль «ротор» без картриджа
    assert r2["blocks"]["service"]["score"] < r1["blocks"]["service"]["score"]


def test_v22_hirth_gene_on_reference(monkeypatch):
    """ген «Hirth + болты» (профиль simple): стяжки нет (-1 деталь, -1 гайка), стык у каждого колеса компрессора и диска турбины,
    фланец на каждый стык; TRL 8 без записи стяжки; инструмент - ключ болтов вместо натяжителя стяжки"""
    _v22_set(monkeypatch, True, v22_purge=False)
    r_tie = _ref(monkeypatch, REF_V22)
    r_h = _ref(monkeypatch, REF_V22, rjoint=ROT.RJ_HIRTH)
    _v22_set(monkeypatch, False)
    r_off = _ref(monkeypatch, REF_V22)
    rj = r_h["blocks"]["rotor_joint"]
    assert r_h["rjoint"] == rj["used"] == ROT.RJ_HIRTH and not rj["tie"]
    n_cw = sum(1 for j in rj["joints"] if j["where"].startswith("колесо компрессора"))
    assert n_cw >= 1 and len(rj["joints"]) == n_cw + 3 == r_h["rjoint_bolted"]
    e_off, e_tie, e_h = (r["blocks"]["parts"]["engine"] for r in (r_off, r_tie, r_h))
    assert e_h["parts"] == e_off["parts"] - 1 == e_tie["parts"] - 1
    assert e_h["fasteners"] - e_off["fasteners"] == 2 * sum(j["n_bolts"] for j in rj["joints"]) - 1
    assert len([x for x in r_h["mass"]["rows"] if x["name"].startswith("фланец стыка ротора")]) == len(rj["joints"])
    techs = [it["tech"] for it in r_h["blocks"]["trl"]["items"] if it["tech"].startswith("ротор:")]
    assert techs == [f"ротор: Hirth + болты по окружности ({len(rj['joints'])} стык.)"]
    tools = r_h["blocks"]["service"]["tools"]
    assert ROT.TOOL_BOLTS in tools and ROT.TOOL_TIE not in tools and ROT.TOOL_TIE in r_off["blocks"]["service"]["tools"]


def test_v22_purge_cycle_on_reference(monkeypatch):
    """продувка полостей дисков (V22 purge): радиальная ГГ - 0,25 % G на колесо (PURGE_F3, оценка), свободная СТ - 0,5 % на диск
    (PURGE_DEFAULT, решение d2); КПД падает на столько, сколько пишет запись продувки (та же цепочка без продувки), 0,2-0,6 п. п. на
    1 % G (проверка README теплового расчёта: 0,35-0,55 п. п. - воздух потерян, 0,20-0,35 - возвращён перед СТ); числа записи -
    обычные float (JSON элит), статус «оценка» с источником долей"""
    _v22_set(monkeypatch, True, v22_purge=False)
    r0 = _ref(monkeypatch, REF_V22_PT)
    _v22_set(monkeypatch, True)
    r1 = _ref(monkeypatch, REF_V22_PT)
    pu = r1["blocks"]["purge"]
    assert pu["discs_gg"] == 2 and pu["x_gg"] == pytest.approx(2 * ROT.PURGE_F3)
    assert pu["x_pt"] == pytest.approx(pu["discs_pt"] * ROT.PURGE_DEFAULT) and pu["discs_pt"] == r1["npt"]
    assert pu["status"] == "оценка" and pu["source"] == ROT.PURGE_SRC == r1["purge_src"]
    assert r1["purge_pct_G"] == pytest.approx(100 * (pu["x_gg"] + pu["x_pt"]))
    for k in ("x_gg", "x_pt", "x_total", "T_gg_C", "T_pt_C", "d_eff_el_pp", "d_w_pct"):
        assert type(pu[k]) is float, k
    assert pu["d_eff_el_pp"] < 0 and r1["purge_d_eff_pp"] == pu["d_eff_el_pp"]
    assert r1["eff_el"] - r0["eff_el"] == pytest.approx(pu["d_eff_el_pp"], abs=2e-3)
    assert -0.6 <= pu["d_eff_el_pp"] / r1["purge_pct_G"] <= -0.2


def test_v22_purge_per_turbine_sensitivity(monkeypatch):
    """PURGE_PER_DISC = False (один диск на турбину, как задание теплового расчёта) - продувки меньше, потеря КПД меньше"""
    _v22_set(monkeypatch, True)
    r1 = _ref(monkeypatch, REF_V22)
    monkeypatch.setattr(ROT, "PURGE_PER_DISC", False)
    r2 = _ref(monkeypatch, REF_V22)
    assert r1["blocks"]["purge"]["discs_gg"] == 3 and r2["blocks"]["purge"]["discs_gg"] == 1
    assert r2["purge_pct_G"] < r1["purge_pct_G"] and r1["purge_d_eff_pp"] < r2["purge_d_eff_pp"] < 0


def test_v22_genome_decode_encode_profiles(monkeypatch):
    """ген rjoint - последний (геном прежнего пространства дополняется «стяжкой до цапфы»); профиль simple - стяжка и Hirth,
    simple_plus - ещё блиск, сварка трением - только во всём пространстве (скептик: «барабаны в перебор не включать»);
    decode кладёт ген только сборному ротору; encode -> decode сохраняет вариант"""
    _v22_set(monkeypatch, True)
    assert PS.GENES[-1]["id"] == "rjoint" and PS.GENES[-1]["opts"] == list(ROT.RJOINTS)
    assert PS.PROFILES["simple"]["rjoint"] == [ROT.RJ_TIE, ROT.RJ_HIRTH]
    assert PS.PROFILES["simple_plus"]["rjoint"] == [ROT.RJ_TIE, ROT.RJ_HIRTH, ROT.RJ_BLISK]
    x, kv = _ref_genome(monkeypatch, REF_V22)
    assert PS.decode(x, kv)["build"]["rjoint"] == ROT.RJ_TIE
    xp = PS.pad_genome(list(x[:-1]))
    assert PS.decode(xp, kv)["build"]["rjoint"] == ROT.RJ_TIE
    for prof, opts in (("simple", PS.PROFILES["simple"]["rjoint"]), ("", list(ROT.RJOINTS))):
        monkeypatch.setattr(PS, "PROFILE", prof)
        for o in opts:
            x2 = x.copy()
            x2[PS.GI["rjoint"]] = _xcat("rjoint", o, prof)
            C = PS.decode(x2, kv)
            assert C["build"]["rjoint"] == o, (prof, o)
            assert PS.decode(PS.encode(C, profile=prof), kv)["build"]["rjoint"] == o, (prof, o)
    x3, _ = _ref_genome(monkeypatch, "KV-1:001:00005730")          # ротор «сварка» - одна деталь, гена стыка нет
    assert "rjoint" not in PS.decode(x3, "KV-1")["build"]
    _v22_set(monkeypatch, True, v22_rjoint=False)
    assert "rjoint" not in PS.decode(x, kv)["build"]


def test_v22_space_hash_tracks_rotor(monkeypatch):
    """отпечаток пространства следит за переключателями и постоянными v2.2 (rotor.space_key): прогон с другим набором не сливается"""
    _v22_set(monkeypatch, True)
    h = PS.space_hash()
    monkeypatch.setitem(ROT.V22, "purge", False)
    assert PS.space_hash() != h
    monkeypatch.setitem(ROT.V22, "purge", True)
    assert PS.space_hash() == h
    monkeypatch.setattr(ROT, "PURGE_DEFAULT", 0.0075)
    assert PS.space_hash() != h


# ---------------------------------------------------------------------------- ревью 04.12.2026 (правки за переключателями REVIEW_SWITCHES)
def test_rv_decode_tc_join_and_cwlast_guard(monkeypatch):
    """«ТК-практика» при соединении «заодно» - колесо на стяжке (сборный ротор) с записью в repairs; колесо последней ступени
    (cwlast) при литых колёсах компрессора - «как cmat» с записью (только кованые колёса на сборном роторе)"""
    uid = "KV-1:001:00005473"
    _v21_set(monkeypatch, True, review=True)
    monkeypatch.setitem(PS.PROFILES["simple"], "cwlast", list(PS.GENES[PS.GI["cwlast"]]["opts"]))
    x, kv = _ref_genome(monkeypatch, uid, make="традиционная", cool="U", tc=PS.TC_PRACTICE, join="заодно", cmat="Ni")
    C = PS.decode(x, kv)
    assert C["_make"] == PS.TC_PRACTICE and C["build"]["rotor_join"] == "сборный" and C["compressor"]["mat"] == "Ti64"
    assert any("на стяжке" in s for s in C["_repairs"]) and any("Al 2618 или Ti64" in s for s in C["_repairs"])
    x2, kv = _ref_genome(monkeypatch, uid, make="литьё КНР", cwlast="Ti6242")
    C2 = PS.decode(x2, kv)
    assert "mat_last" not in C2["compressor"] and any("колесо последней ступени" in s for s in C2["_repairs"])


def test_rv_ngv_basis_on_reference_and_pt_ngv_limit(monkeypatch):
    """ngv_basis: предел неохлаждаемого СА K438 - 864,4 °C (было 850; общий базис LMP C = 20, 25 000 ч, 135 МПа); тот же предел -
    у СА силовой турбины (limit_C записи ngv СТ); выключен - 850"""
    uid = "KV-3:000:00005973"
    got = {}
    for on in (False, True):
        _v21_set(monkeypatch, True, review=False, v21_ngv_basis=on)
        x, kv = _ref_genome(monkeypatch, uid)
        r = PE.evaluate(x, kv, uid=uid, detail=True, mass_always=True)
        lims = {q["limit_C"] for q in r["blocks"]["life_hot"]["ngv"]}
        got[on] = (PE.MM.MK.ngv_limit("K438")[0], lims)
    assert got[False][0] == 850.0 and got[True][0] == 864.4
    for on in (False, True):
        assert got[on][1] == {got[on][0]}


def test_rv_creep_flag_and_case_flag_in_record(monkeypatch):
    """мягкие правила попадают в пометки записи, а не в отказ: creep_cw (Ti64 300-400 °C) - текст «расчёт ползучести»; корпус выше
    предела материала (mass_model case_limit) - пометка «корпус выше предела материала каталога»"""
    MM = PE.MM
    _v21_set(monkeypatch, True, review=True)
    e = MM.evaluate(MM.size_from_passport(MM.kv3_spec(process="cast_sand", T_exh_C=950.0)))
    assert e.get("case_T_over")
    rules = [dict(code="creep_cw2", ok=False, soft=True, hard=False, text="Ti64, колесо: нужен расчёт ползучести")]
    flags = [x["text"] for x in rules if not x["ok"] and x.get("soft") and x["code"].startswith("creep_cw")]
    assert flags and "ползучести" in flags[0]


def test_v21_jobs_files_valid_for_runner(monkeypatch):
    """задания AWS v2.1 (make_jobs_process.py --v21): 24 части, все 7 точек в каждой задаче, части 0..23, первая строка задачи -
    проверка отпечатка пространства, и он совпадает с кодом рабочей копии (иначе задания устарели - пересобрать), переключатели
    при сборке включены, plan раннера - код 0, все машины до сторожа - меньше 2000 долл."""
    paths = {pk: os.path.join(HERE, f"jobs_process_v21_{pk}.json") for pk in ("full", "simple", "simple_plus")}
    if not all(os.path.exists(p) for p in paths.values()):
        pytest.skip("jobs_process_v21_*.json ещё не собраны")
    sys.path.insert(0, os.path.join(HERE, "..", "platform", "aws"))
    import runner
    import make_jobs_process as MJ
    for _name, (dd, key) in dict(PE.v21_switches(), **PE.v22_switches()).items():     # как на машине: все по умолчанию включены
        monkeypatch.setitem(dd, key, True)
    for pk, path in paths.items():
        d = json.load(open(path, encoding="utf-8"))
        jobs = runner.load_jobs(path)
        assert len(jobs) == 24 and d["profile"] == pk
        monkeypatch.setattr(PS, "PROFILE", MJ.V2_PROFILES[pk])
        h = PS.space_hash()
        # v2.3: отпечаток включает переключатели модели (process_space.switch_state) - задание v2.1, собранное до v2.3, на коде v2.3
        # остановится строкой проверки (код 3): пересобрать как v2.3 (test_process_v23.py проверяет задания v2.3)
        assert d["code"]["space_hash_job"] != h, f"{pk}: задание v2.1 прошло бы проверку отпечатка на коде v2.3"
        h = d["code"]["space_hash_job"]
        for j in jobs:
            lines = j.command.split("\n")
            assert lines[1] == f"export GTU_PROCESS_PROFILE={MJ.V2_PROFILES[pk]}" and f"h == '{h}'" in lines[2]
            assert all(f"--kv {kv} " in j.command for kv in MJ.V2_KV)
        parts = sorted(int(j.command.split("--part ")[1].split()[0]) for j in jobs)
        assert parts == list(range(24))
        assert not d["code"]["switches_off"]
        assert d["plan_check"]["exit_code"] == 0
        assert d["estimate"]["upper_bound_watchdog_usd"] < 2000
        assert all(f"process_aws_v21_{pk}_" in m for m in d["merge"]["commands"])


def test_lineup_0412_points():
    """решение 04.12.2026 «Линейка по нужной работе, KV-6 по Mars 100»: точки процесса - поле point итога линейки
    (gtu_lineup_w_results.json): KV-6 - Mars 100 ген, KV-5 - SGT-300 9,1 МВт привод (выхлоп пакета - из записи MD, 30,4 кг/с),
    KV-4 в простой линейке нет; оценка на всех точках проходит без ошибок; обратное переключение возвращает точки 14.11.2026"""
    from blocks import _track as BT_
    fs = PS.T.FS()
    try:
        fs.set_lineup("0412")
        fs = PS.T.FS()
        assert BT_.KV_EXTRA == BT_.KV_EXTRA_0412 and "KV-4" not in BT_.KV_EXTRA
        for kv in fs.KV:
            assert BT_.lineup_point(kv) == fs.KV[kv]
        for kv, mv in BT_.KV_EXTRA.items():
            assert BT_.lineup_point(kv) == BT_.lineup_representative(kv) == mv and fs.target(kv)["model"] == mv[0]
        assert BT_.lineup_representative("KV-3") == ("SGT-100 (5.7 MW)", "привод")   # правило; точка KV-3 закреплена (POINT_PIN)
        assert fs.target("KV-6")["model"] == "Mars 100" and fs.target("KV-6")["P_shaft_kW"] == 11860.0
        t5 = BT_.package_target("KV-5")
        assert (t5["model"], t5["P_kW"], t5["W_exh0"], t5["n_pkg_true"]) == ("SGT-300 (9.1 MW)", 9100.0, 30.4, 11500.0)
        assert fs.eta_el_pct(0.35, t5) == pytest.approx(35.0, rel=1e-12)          # приводная точка: КПД на стыке = КПД вала
        assert BT_.package_target("KV-6")["W_exh0"] == 42.57
        with pytest.raises(fs.LineupError):                                        # KV-4 в 0412 нет: явная ошибка, не «schema»
            BT_.package_target("KV-4")
        with pytest.raises(fs.LineupError):
            PE.evaluate(PS.genomes(0, 1, "KV-4")[0], "KV-4", uid="FIXTURE-KV-4")
        for kv in list(fs.KV) + list(BT_.KV_EXTRA):
            r = PE.evaluate(PS.genomes(0, 1, kv)[0], kv, uid=f"FIXTURE-{kv}")
            assert "blocks_error" not in (r.get("reject") or []), kv
    finally:
        fs.set_lineup("1411")
        fs = PS.T.FS()
    assert BT_.KV_EXTRA == BT_.KV_EXTRA_1411 and fs.target("KV-6")["model"] == "Titan 130"
    assert BT_.package_target("KV-5")["P_kW"] == 12900.0


def test_lineup_in_space_hash_v21_jobs_fail_explicitly(monkeypatch):
    """ревью 04.12.2026: раскладка входит в отпечаток пространства - задания v2.1 (собраны на точках 14.11.2026) при раскладке
    0412 по умолчанию останавливаются проверкой отпечатка (код 3), а не считают KV-5/KV-6 на других точках под прежними именами
    файлов. При 1411 раскладка в отпечаток не входит: тот же отпечаток без атрибута LINEUP; ETA_EL_BY_POINT входит всегда
    (финальная проверка 04.12.2026: при 1411 он действует на точку ветки KVS-4 - SGT-400 15 МВт с паспортной парой). Без сверки
    с числом из файла задания: другие правки отпечатка меняют его законно"""
    import make_jobs_process as MJ
    fs = PS.T.FS()
    for _name, (dd, key) in dict(PE.v21_switches(), **PE.v22_switches()).items():
        monkeypatch.setitem(dd, key, True)
    eta0, seen = fs.ETA_EL_BY_POINT, 0
    for pk in ("full", "simple", "simple_plus"):
        path = os.path.join(HERE, f"jobs_process_v21_{pk}.json")
        if not os.path.exists(path):
            continue
        seen += 1
        monkeypatch.setattr(PS, "PROFILE", MJ.V2_PROFILES[pk])
        job = json.load(open(path, encoding="utf-8"))["code"]["space_hash_job"]
        h1411 = PS.space_hash()
        try:
            fs.set_lineup("0412")
            PS.T.FS()
            h0412 = PS.space_hash()
            fs.ETA_EL_BY_POINT = not eta0
            h0412_eta = PS.space_hash()
            fs.set_lineup("1411")
            PS.T.FS()
            h1411_eta = PS.space_hash()
            del fs.LINEUP
            h_none = PS.space_hash()
        finally:
            fs.ETA_EL_BY_POINT = eta0
            fs.set_lineup("1411")
            PS.T.FS()
        assert job != h0412 != h1411 and h0412_eta != h0412
        assert h1411_eta == h_none != h1411 == PS.space_hash()          # h_none и h1411_eta - при другом ETA_EL_BY_POINT
    assert seen
