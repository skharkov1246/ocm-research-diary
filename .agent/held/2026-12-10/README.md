# Отложено 10.12.2026: L1 v3.5, круг 5 — калибровка (до конца прогона L1 v3.5)

Круг 5 проверки L1 v3.5 (11 мелких замечаний двух проверяющих круга 4, `routes/gtu/funnel/README.md`, «Проверка 10.12, круг 5»).
Часть правок меняет входы прогона L1 v3.5, поэтому она не в ветке, а в патче. Выбор способа (отложенный патч, а не правка в ветке)
— принято как рекомендованное (10.12.2026).

## Отложенная правка (готова, проверена, не применена)

Применять нельзя, пока идёт прогон L1 v3.5 из ветки `claude/lucid-allen-yvps5d` (задания
`routes/gtu/funnel/jobs_l1_v35.json`, CalculiX — `jobs_l1_v35_fea.json`). Каждая машина, в том числе повтор после отзыва спота,
клонирует верхушку ветки. `funnel_l1.code_sha` покрывает `funnel_l1.CODE_FILES` (среди них `strength_l1_3d.py`) и отпечаток
калибровки. `merge_l1` при слиянии записывает sha256 `strength_l1_3d.py` и `l1_calib_3d.json` (`merge_l1.inputs`).

| патч | что | прогон, который блокирует | условие применения |
|---|---|---|---|
| `0001-l1-v35-r5-calib.patch` | `rim_check`: данные у расточки по колёсам; `rule_vs_3d`: пометка «по построению»; текст `k_hub_transfer` при k_hub_l3raw; варианты a и b `l3_gate` по фактическому состоянию | L1 v3.5 (`jobs_l1_v35.json`, `jobs_l1_v35_fea.json`) | прогон L1 v3.5 завершён (все части, включая повторы спота) и первое слияние (`merge_l1.py`) выполнено и закоммичено |

Что в патче (коммит `6e71c23` поверх `4b20213`, в ветке не оставлен):
- `calib_l1_from_3d.py`, `rim_check`: `no_bore_data` — сочетания класса и сплава колёс `hub_rim`, у которых нет ни одного колеса с
  пиком ступицы не на ободе (single/Al); `bore_unconverged_only` — такое колесо есть, но все они `hub_unconverged` (double/Ni);
  `rim_combos` и `bore_peak_wheels` — по колёсам. Замечание 3.
- `calib_l1_from_3d.py`, `rule_vs_3d`: у колеса `in_k_set` (входит в множество, по которому взят его k), список `out_of_k_set`
  (при решении c — одно колесо, l3_v34_choke:r11_j3147/comp1), в `note` — «rule_softer = 0 у колёс in_k_set выполняется по
  построению». Замечание 9.
- `strength_l1_3d.py`, `wheel_rules`: при k_hub_l3raw (`KH_L3RAW_BASIS`) пометка `k_hub_transfer` называет базу k — k_hub_l3raw,
  число цельных колёс `l3_gate.solid_wheels`, колесо, задающее k; перенос с этих колёс, не по тепловому члену. Замечание 4.
- `calib_l1_from_3d.py`, `l3_gate_problems`: вариант a — по фактическому состоянию стороны L3 (`l3_side_applied`: флаг
  `reverdict_l3_solid.APPLIED_TO_L3` и файл отбора или задач L3 по `L3_SIDE_GLOBS` со ссылкой `solid_verdict` на
  `reverdict_l3_solid_KV-3.json` с текущим sha256); вариант b — номер задачи (без пробелов по краям) должен быть именем задачи
  закоммиченного файла задач `fea_mass` (`FEA_MASS_JOBS_GLOB`, `fea_mass_job_names`). Замечание 7.
- Пересобраны в той же копии: `l1_calib_3d.json`, `recheck_l1_rules_KV-3.json`, `recheck_l1_rules_KV-3_delta.json`
  (`--prev` = файл c2ab68a, `--prev-label c2ab68a`), `reverdict_l3_solid_KV-3.json` (изменился только sha256
  `calib_l1_from_3d.py` в поле `code`). Строка документации `make_jobs_l1.v35_ready`. README узла: строки 3, 4, 7, 9 таблицы круга 5,
  разделы калибровки и согласованности решения, список проверок. `test_l1_v35.py`: обновлены 4 проверки, 3 новые
  (`test_r5h_k_hub_transfer_l3raw`, `test_r5h_l3_gate_a_l3_side`, `test_r5h_l3_gate_b_fea_mass_job`).

Числа калибровки патч не меняет (только текст, пометки и новые поля). Сравнение пересборки `calib_l1_from_3d.py` до и после патча
в той же копии: числовых значений 2332 и 2332, изменённых 0; отличаются `rim_check.note`, `rim_check.no_bore_data`,
`rule_vs_3d.*.note`, sha256 кода; добавлены `rim_check.rim_combos`, `bore_peak_wheels`, `bore_unconverged_only`,
`rule_vs_3d.*.out_of_k_set`, `wheels[].in_k_set`. Отпечаток калибровки `strength_l1_3d.calib_fingerprint` — `52d4f58abd28f953` до
и после (= `calib.fingerprint` в `jobs_l1_v35.json`). Пересчёт `recheck_l1_rules_KV-3.json`: числовых значений 11406, изменённых 0
(изменились 16 текстов `k_hub_transfer` у двусторонних Ni-колёс и sha256). `reverdict_l3_solid_KV-3.json`: 99 числовых, изменённых
0. `funnel_l1.code_sha()` меняется (`8bda2fc58e35a32e` → `48debad3b1c75fe0`): текст в `strength_l1_3d.py`.

Порядок применения (после условия выше):

```bash
git am .agent/held/2026-12-10/0001-l1-v35-r5-calib.patch
python3 -m pytest -q routes/gtu/funnel/test_l1_v35.py      # ожидается 83 passed
# каталог: node tools/build_catalog.mjs в чистой копии HEAD → отдельный коммит, затем --check (патч каталог не трогает)
```

После применения:
- повторное слияние частей прогона L1 v3.5 (если понадобится) — из чистой копии коммита, с которого шёл прогон, а не с верхушки:
  `merge_l1.inputs` записывает sha256 `strength_l1_3d.py` и `l1_calib_3d.json` на момент слияния;
- следующий прогон L1 — с новыми заданиями `make_jobs_l1.py --v35` (код уровня 1 другой: `code_sha` сменился);
- если до применения ветка ушла вперёд и `git am` не накладывается — конфликт ожидается только в `routes/gtu/funnel/README.md`
  и `test_l1_v35.py`; `l1_calib_3d.json`, `recheck_l1_rules_KV-3*.json`, `reverdict_l3_solid_KV-3.json` в этом случае не править
  руками, а пересобрать (`calib_l1_from_3d.py`, затем `recheck_l1_rules.py --prev <файл c2ab68a> --prev-label c2ab68a`,
  `reverdict_l3_solid.py`) и сверить числовые поля, как выше.

Проверки (10.12.2026, копия с коммитом патча `6e71c23`):
- `test_l1_v35.py` — 83 passed; `test_funnel_l1.py` — 28 passed, 1 skipped, 1 failed (`test_jobs_files`, `plan_check`: тот же
  отказ, что на `24348a8` до круга 5); `test_funnel_l0.py` — 45 passed; `node tools/validate.mjs` — код 0, 6 предупреждений, как
  до правок; шаг сканера секретов `gate.yml` по 9 изменённым файлам — находок нет;
- мутации на коммите патча — 14 из 14 пойманы (`no_bore_data` = все сочетания, `bore_unconverged_only` пуст, `bore_peak_wheels` с
  колёсами `hub_rim`, `in_k_set` всегда True, `in_k_set` у цельных при общем k_hub, `note` без «по построению», `k_hub_transfer`
  всегда «по тепловому члену», без числа цельных колёс, вариант a только по флагу, ссылка без сверки sha256, вариант b без проверки
  по файлам `fea_mass`, номер без снятия пробелов, битый файл задач, шаблон файлов задач только v33);
- `git apply --check .agent/held/2026-12-10/0001-l1-v35-r5-calib.patch` — проходит на коммите, который добавил эту папку
  (родитель — `4b20213`).
