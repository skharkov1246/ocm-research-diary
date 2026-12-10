"""Generate KV-3-site.xlsx: python3 routes/gtu/market/economics_workbook.py."""
import argparse
import csv
import json
from datetime import datetime
from pathlib import Path

import xlsxwriter

from economics import FLEET, RECUP, SIMPLE, load_inputs


KEYS = ("taurus60_gs", "kv3_recup_compact", "kv3_recup_side", "kv3_recup_heat", "kv3_simple")
# Existing cell addresses are part of the customer workbook interface.
# Each tuple holds the case key, source row, electricity row and useful-heat row.
CASE_ROWS = [(key, 7+i, 14+i, 22+i) for i, key in enumerate(KEYS)] + [
    ("kv3_recup_heat_001", 23, 36, 42),
    ("kv3_recup_heat_008", 24, 37, 43),
]
OUTPUT = Path(__file__).with_name("KV-3-site.xlsx")
# Слова пояснения для каждого правила L1 v3.5, которое может не пройти; правило без слов останавливает сборку.
L1V35_WORDS = dict(creep_pt="ползучесть лопатки PT1", disc_t="диск турбины ГГ (отношение толщин ступицы и обода)",
                   blade_pt="разгон лопатки СТ", disc_pt="диск СТ", blade_t="разгон лопатки ГГ", creep_bl="ползучесть лопатки ГГ")


def l1v35_reasons(check):
    """Все правила из l1v35_fails gg_l1v35_check.json (любая из фиксированных форм) — словами, в порядке кодов.
    Слова creep_pt называют PT1: в каждой форме, где creep_pt не проходит, PT1 — худшая по ползучести ступень СТ (как в
    operator_pdf); иначе сборка останавливается."""
    codes = sorted({code.split(":", 1)[1] for code in check["l1v35_fails"]})
    if not codes or set(codes) - set(L1V35_WORDS):
        raise ValueError(f"Пояснение не называет правила L1 v3.5 {codes}")
    for form in sorted({code.split(":", 1)[0] for code in check["l1v35_fails"] if code.endswith(":creep_pt")}):
        blades = check["forms"][form]["pt_blades"]
        if blades[0]["stage"] != 1 or blades[0]["creep_ratio"] != max(q["creep_ratio"] for q in blades):
            raise ValueError(f"Пояснение называет PT1 худшей по ползучести ступенью СТ, а в форме {form} это не так")
    return ", ".join(L1V35_WORDS[c] for c in codes)


def build(path):
    power, cases, hashes = load_inputs()
    hours, price, boiler_eta = 6000, 6, 0.90
    with xlsxwriter.Workbook(path) as book:
        book.set_properties({"title": "КВ-3 | Расчёт газа и замещения тепла",
                             "author": "КВ-3", "created": datetime(1980, 1, 1)})
        scenario = book.add_worksheet("Сценарий")
        site = book.add_worksheet("Данные площадки")
        sources = book.add_worksheet("Источники")
        steam = book.add_worksheet("Спрос на пар")
        base = {"font_name": "Calibri", "font_size": 11, "valign": "vcenter", "font_color": "#1E3445"}
        def fmt(**kwargs):
            return book.add_format(base | kwargs)
        title = fmt(bold=True, font_size=20, font_color="white", bg_color="#12324B")
        band = fmt(bold=True, font_size=13, font_color="white", bg_color="#13676B")
        header = fmt(text_wrap=True, bold=True, font_color="#183C4F", bg_color="#DCEAEC", bottom=1,
                     bottom_color="#7B9BA0")
        label = fmt(text_wrap=True)
        note = fmt(text_wrap=True, font_color="#495E6D", font_size=10)
        num = fmt(num_format="#,##0.00;[Red](#,##0.00);0.00")
        ratio = fmt(num_format="0.000%")
        rate = fmt(num_format="0.000")
        threshold_number = fmt(num_format="0.00000")
        value = fmt(num_format="#,##0.00;[Red](#,##0.00);0.00", bold=True)
        entry = fmt(num_format="#,##0.000", font_color="#004A91", bg_color="#E2F2FF", bottom=1,
                    bottom_color="#70A4CD")
        entry_percent = fmt(num_format="0.0%", font_color="#004A91", bg_color="#E2F2FF", bottom=1,
                            bottom_color="#70A4CD")
        entry_text = fmt(font_color="#004A91", bg_color="#E2F2FF", text_wrap=True, bottom=1,
                         bottom_color="#70A4CD")
        link = fmt(font_color="#005A89", underline=True)
        for sheet in (scenario, site, sources, steam):
            sheet.hide_gridlines(2)
            sheet.set_landscape()
            sheet.set_paper(9)
            sheet.fit_to_pages(1, 1)
            sheet.set_margins(.35, .35, .4, .45)
            sheet.set_default_row(23)
        scenario.set_column("A:A", 27)
        scenario.set_column("B:C", 17)
        scenario.set_column("D:G", 22)
        site.set_column("A:A", 34)
        site.set_column("B:B", 33)
        site.set_column("C:C", 24)
        site.set_column("D:D", 77)
        sources.set_column("A:A", 26)
        sources.set_column("B:B", 33)
        sources.set_column("C:F", 18)
        sources.set_column("G:G", 55)

        def banner(sheet, row, last, text, style):
            sheet.merge_range(row-1, 0, row-1, last, text, style)
            sheet.set_row(row-1, 38 if style == title else 26)

        def headings(sheet, row, names):
            sheet.write_row(row-1, 0, names, header)
            sheet.set_row(row-1, 47)

        def rule(ws, cell, kind, criteria, limit, maximum=None):
            options = {"validate": kind, "criteria": criteria, "value": limit, "ignore_blank": False,
                       "error_type": "stop", "error_title": "Проверьте значение",
                       "error_message": "Введите число в допустимом диапазоне."}
            if maximum is not None:
                options.update({"minimum": limit, "maximum": maximum})
                del options["value"]
            ws.data_validation(cell, options)

        banner(sources, 1, 6, "Источники и границы расчёта", title)
        banner(sources, 3, 6, "Мощность в паспортной точке, МВт электрических", band)
        sources.write("A4", power, num)
        sources.merge_range("B4:G4", "Taurus 60 GS, полная нагрузка в условиях ISO, на клеммах генератора.", note)
        source_headers = ["Вариант / UID", "Основание", "Электрический КПД",
                          "Паспортный расход, ГДж/МВт·ч", "Модельная масса, т",
                          "Потенциал выхлопа >120 °C, доля GS", "Файл проекта"]
        headings(sources, 6, source_headers)
        banner(sources, 21, 6, "Ещё два варианта бокового отбора", band)
        headings(sources, 22, source_headers)
        for key, src_row, _, _ in CASE_ROWS:
            item = cases[key]
            sources.write(f"A{src_row}", item["id"], label)
            sources.write(f"B{src_row}", item["evidence"], label)
            sources.write(f"C{src_row}", item["efficiency_pct_at_terminals"] / 100, ratio)
            if key == "taurus60_gs":
                sources.write(f"D{src_row}", item["fuel_gj_lhv_per_mwh_e"], rate)
            if "model_mass_t" in item:
                sources.write(f"E{src_row}", item["model_mass_t"], num)
            if "exhaust_heat_above_120_c_relative_to_reference" in item:
                sources.write(f"F{src_row}", item["exhaust_heat_above_120_c_relative_to_reference"], ratio)
            sources.write(f"G{src_row}", item["source"], note)
            sources.set_row(src_row-1, 36)
        banner(sources, 13, 6, "Проверка происхождения исходных данных", band)
        sources.write_url("A14", cases[KEYS[0]]["oem_heat_rate_citation"].split()[0],
                          link, "Паспорт Taurus 60 GS (PDF)")
        sources.merge_range("B14:G14", "11 430 кДж/кВт·ч = 11,430 ГДж/МВт·ч. В пересчёте на КПД округлённое паспортное значение равно 31,5%.", note)
        for r, source in enumerate((FLEET, SIMPLE, RECUP), 15):
            sources.merge_range(f"A{r}:C{r}", source, note)
            sources.merge_range(f"D{r}:G{r}", f"SHA-256  {hashes[source]}", note)
        sources.merge_range("A19:G19", "Мощность и удельный расход GS взяты из паспорта. Проектные КПД получены расчётом, фактические показатели двигателя и площадки требуют измерений.", note)
        sources.merge_range("A20:G20", "Тепловой потенциал выхлопа — расчётное отношение к GS. Для отпуска полезного тепла нужны температуры, график потребителя и характеристики котла-утилизатора.", note)
        sources.set_row(18, 30)
        sources.set_row(19, 30)
        sources.freeze_panes(6, 1)
        sources.print_area("A1:G24")

        banner(scenario, 1, 6, "КВ-3  /  Газ для генерации и замещения тепла", title)
        scenario.merge_range("A2:G2", "Введите данные в голубые ячейки. Пример относится к одинаковой выработке на клеммах при полной нагрузке. Скобки обозначают перерасход относительно GS.", note)
        scenario.set_row(1, 32)
        scenario.write_url("A3", "internal:'Спрос на пар'!B3", link, "Рассчитать отпуск пара →")
        scenario.merge_range("B3:G3", "82 боковые компоновки, два режима спроса и полный расход газа с резервным котлом.", note)
        headings(scenario, 4, ["Параметр", "Значение", "Единица", "Как использовать", "", "", ""])
        scenario.merge_range("D4:G4", "Как использовать", header)
        settings = [
            (5, "Мощность по паспорту", "МВт эл.", "Одинаковая номинальная мощность для сравнения всех вариантов."),
            (6, "Работа на полной нагрузке", "ч/год", "От 0 до 8760. В остальные часы установка остановлена."),
            (7, "Цена газа с доставкой", "USD/ГДж LHV", "Одна цена газа для турбины и замещающего котла, база низшей теплоты сгорания (LHV)."),
            (8, "КПД замещающего котла", "%, по LHV", "Больше 0%, максимум 100%. Исходное значение 90% — допущение для примера."),
            (9, "Выработка за год", "МВт·ч эл./год", "Мощность на клеммах, умноженная на часы работы под полной нагрузкой."),
            (10, "Проверка общих входов", "", "Нулевые часы или нулевая цена газа допустимы."),
        ]
        for r, name, unit, desc in settings:
            scenario.write(f"A{r}", name, label)
            scenario.write(f"C{r}", unit, label)
            scenario.merge_range(f"D{r}:G{r}", desc, note)
        scenario.write_formula("B5", "='Источники'!A4", num, power)
        scenario.write("B6", hours, entry)
        scenario.write("B7", price, entry)
        scenario.write("B8", boiler_eta, entry_percent)
        scenario.write_formula("B9", '=IF(B10="Ввод принят",B5*B6,"")', num, power*hours)
        scenario.write_formula("B10", '=IF(IFERROR(AND(COUNT(B6:B8)=3,B6>=0,B6<=8760,B7>=0,B8>0,B8<=1),FALSE),"Ввод принят","Проверьте ввод")', label, "Ввод принят")
        rule(scenario, "B6", "decimal", "between", 0, 8760)
        rule(scenario, "B7", "decimal", ">=", 0)
        scenario.data_validation("B8", {"validate": "custom", "value": "=AND(ISNUMBER(B8),B8>0,B8<=1)",
                                        "ignore_blank": False, "error_type": "stop",
                                        "error_message": "Введите КПД больше 0% и до 100%."})

        banner(scenario, 12, 6, "Газ на производство одинакового количества электроэнергии", band)
        energy_headers = ["Вариант / UID", "Электрический КПД", "ГДж газа / МВт·ч эл.",
                          "Газ на выработку, ГДж/год", "Газ на выработку, USD/год",
                          "Экономия газа к GS, ГДж/год", "Экономия на газе к GS, USD/год"]
        headings(scenario, 13, energy_headers)
        banner(scenario, 20, 6, "С учётом замещения недоотпуска полезного тепла", band)
        thermal_headers = ["Вариант / UID", "Недоотпуск тепла, МВт тепл.",
                           "Газ котла, ГДж/год", "Весь газ, ГДж/год", "Весь газ, USD/год",
                           "Экономия к GS с котлом, USD/год", "Порог недоотпуска по газу, МВт тепл."]
        headings(scenario, 21, thermal_headers)
        banner(scenario, 32, 6, "Боковой отбор · три варианта из 82 · топливо на генерацию", band)
        scenario.merge_range("A33:G33", "Удельный расход газа ниже GS, ширина ≤2,60 м, высота ≤3,20 м, потенциал выхлопа выше 120 °C ≥90% от GS. Это номинальные габариты. При дополнительных 30 мм с каждой стороны все три выходят за предел ширины.", note)
        scenario.set_row(32, 32)
        headings(scenario, 34, energy_headers)
        banner(scenario, 38, 6, "Боковой отбор · сколько полезного тепла может заместить котёл", band)
        scenario.merge_range("A39:G39", "Введите недоотпуск для 010 в B25, для 001 и 008 — в B42 и B43. Для 010 строка 41 показывает результат из строки 25. Объём полезного отпуска задаёт площадка.", note)
        scenario.set_row(38, 32)
        headings(scenario, 40, thermal_headers)
        for key, src, r, t in CASE_ROWS:
            item = cases[key]
            reference = key == "taurus60_gs"
            efficiency, gas_rate = item["efficiency_pct_at_terminals"]/100, item["fuel_gj_lhv_per_mwh_e"]
            reference_rate = cases[KEYS[0]]["fuel_gj_lhv_per_mwh_e"]
            annual_gj = power*hours*gas_rate
            avoided_gj = power*hours*(reference_rate-gas_rate)
            def form(address, expr, cached, style=num):
                scenario.write_formula(address, "=" + expr, style, cached)
            def checked(col, row, expr, cached, style=num):
                form(f"{col}{row}", f'IF($B$10="Ввод принят",{expr},"")', cached, style)

            form(f"A{r}", f"'Источники'!A{src}", item["id"], label)
            form(f"B{r}", f"'Источники'!C{src}", efficiency, ratio)
            form(f"C{r}", f"'Источники'!D{src}" if reference else f"3.6/B{r}", gas_rate, rate)
            checked("D", r, f"$B$9*C{r}", annual_gj)
            checked("E", r, f"D{r}*$B$7", annual_gj*price)
            checked("F", r, f"$D$14-D{r}", avoided_gj)
            checked("G", r, f"F{r}*$B$7", avoided_gj*price, value)
            form(f"A{t}", f"A{r}", item["id"], label)
            if reference:
                form(f"B{t}", "0", 0)
            else:
                scenario.write(f"B{t}", 0, entry)
                rule(scenario, f"B{t}", "decimal", ">=", 0)
            valid_heat = f'IFERROR(AND($B$10="Ввод принят",ISNUMBER(B{t}),B{t}>=0),FALSE)'
            def thermal(col, expr, cached, style=num):
                form(f"{col}{t}", f'IF({valid_heat},{expr},"Проверьте ввод")', cached, style)
            thermal("C", f"B{t}*3.6*$B$6/$B$8", 0)
            thermal("D", f"D{r}+C{t}", annual_gj)
            thermal("E", f"D{t}*$B$7", annual_gj*price)
            thermal("F", f"E$14-E{t}", avoided_gj*price, value)
            threshold = power*(reference_rate-gas_rate)*boiler_eta/3.6
            threshold_expr = f'IF(AND($B$6>0,$C$14>C{r}),$B$5*($C$14-C{r})*$B$8/3.6,"")'
            checked("G", t, threshold_expr, threshold if threshold > 0 else "", threshold_number)

            if key == "kv3_recup_heat":
                # The original candidate has one editable heat input at B25.
                for col, style, cached_e, cached_t in zip(
                    "ABCDEFG", (label, ratio, rate, num, num, num, value),
                    (item["id"], efficiency, gas_rate, annual_gj, annual_gj*price, avoided_gj, avoided_gj*price),
                    (item["id"], 0, 0, annual_gj, annual_gj*price, avoided_gj*price, threshold),
                ):
                    form(f"{col}35", f'IF({col}{r}="","",{col}{r})', cached_e, style)
                    form(f"{col}41", f'IF({col}{t}="","",{col}{t})', cached_t,
                         {"A": label, "F": value, "G": threshold_number}.get(col, num))

        scenario.merge_range("A28:G28", "Недоотпуск — средняя потеря полезного тепла относительно GS в часы работы. Укажите её отдельно по каждой проектной конфигурации. По умолчанию 0 МВт соответствует электрогенерации без оплачиваемого тепла.", note)
        scenario.merge_range("A29:G29", "Порог показывает, при каком недоотпуске замещающий газовый котёл поглощает всю экономию газа. Вне часов работы и при отсутствии исходной экономии порог не выводится.", note)
        scenario.merge_range("A30:G30", "Сравнивается топливо при одном тарифе и равной полезной поставке. Капиталовложения, ремонт, простои, собственные нужды, пуски, частичная нагрузка и выручка требуют отдельного расчёта.", note)
        for r in (28,29,30):
            scenario.set_row(r-1, 33)
        scenario.freeze_panes(4, 1)
        scenario.fit_to_pages(1, 0)
        scenario.set_h_pagebreaks([31])
        scenario.print_area("A1:G43")

        banner(site, 1, 3, "Данные площадки  /  Запрос владельцу", title)
        site.merge_range("A2:D2", "Укажите источник, период и точку замера. Персональные и коммерческие поля заполняйте по необходимости. Числовые поля расчёта доступны по ссылкам ниже.", note)
        headings(site, 4, ["Параметр", "Ответ владельца", "Единица", "Какой документ или измерение использовать"])
        fields = [
            ("Площадка / контакт", "", "Обозначение площадки и ответственного за расчёт."),
            ("Установленная машина", "", "Производитель, модификация, компоновка, состояние."),
            ("Режим работы", "ряд по часам", "Годовой ряд мощности на клеммах, часов пуска, полной и частичной нагрузки."),
            ("Фактический расход газа", "ГДж LHV / МВт·ч эл.", "Синхронно измеренные подача газа, LHV и выработка. Укажите единицы, базу и даты."),
            ("Условия площадки", "°C, кПа, м", "Температура воздуха, высота, потери давления во впуске и выхлопе."),
            ("Утилизация тепла", "МВт тепл., °C", "Базовый полезный отпуск и температурный график по часам. Для каждого варианта — ожидаемый полезный отпуск на границе потребителя."),
            ("Данные котла", "%, по LHV", "КПД замещающей котельной по данным испытаний с указанием режима."),
            ("Тарифы и договор", "валюта / единица", "Переменная цена доставленного газа, пересчёт HHV/LHV, обязательные объёмы и тариф резервного топлива."),
            ("Обслуживание и простои", "ч/год, USD/год", "Выполненные ремонты, длительность и стоимость простоев, гарантийные условия."),
            ("Ввод и переоснащение", "USD, календарные дни", "Смета и план работ с границами поставки, требования к размещению и подключениям."),
        ]
        for r, (name, unit, desc) in enumerate(fields, 5):
            site.write(f"A{r}", name, label)
            site.write_blank(f"B{r}", None, entry_text)
            site.write(f"C{r}", unit, note)
            site.write(f"D{r}", desc, note)
            site.set_row(r-1, 37)
        banner(site, 16, 3, "Поля, которые изменяют расчёт", band)
        for r, cell, name in [(17, "B6", "Полные часы"), (18, "B7", "Цена газа"),
                              (19, "B8", "КПД котла"), (20, "B23", "Недоотпуск тепла по вариантам"),
                              (21, "A32", "Три варианта бокового отбора")]:
            site.write_url(f"A{r}", f"internal:'Сценарий'!{cell}", link, name)
            site.write(f"B{r}", f"Сценарий!{cell}", note)
        site.freeze_panes(4, 1)
        site.write_url("A22", "internal:'Спрос на пар'!B3", link, "Спрос на пар и все 82 варианта")
        site.write("B22", "Спрос на пар!B3", note)
        site.print_area("A1:D22")

        with Path(__file__).with_name("archive_steam.csv").open(encoding="utf-8", newline="") as source:
            rows = [r for r in csv.DictReader(source)
                    if float(r["pinch_K"]) == 15 and float(r["demand_t_h"]) == 8]
        rows.sort(key=lambda r: (-int(r["side_WH30mm_pass"]), -int(r["side_WH_pass"]),
                                 -float(r["net_fuel_saved_USD_y"]), r["uid"]))
        if not rows or len(rows) != len({r["uid"] for r in rows}):
            raise ValueError("Для каждого варианта требуется одна базовая строка расчёта по пару")
        reference_values = {(float(r["gs_steam_capacity_t_h"]), float(r["steam_enthalpy_rise_kJ_kg"]))
                            for r in rows}
        (reference_capacity, enthalpy), = reference_values
        steam.set_column("A:A", 27)
        steam.set_column("B:C", 17)
        steam.set_column("D:D", 22)
        steam.set_column("E:J", 17)
        banner(steam, 1, 9, "Расход газа на станции при одинаковом отпуске пара и электричества", title)
        steam.merge_range("A2:J2", "Введите обычный спрос в B3. Для второго режима укажите спрос и часы в строке 6. Общие часы, цена газа и КПД котла заданы на листе «Сценарий».", note)
        steam.write("A3", "Обычный спрос, т/ч", label)
        steam.write("B3", 8, entry)
        rule(steam, "B3", "decimal", ">=", 0)
        steam.merge_range("C3:I3", "Насыщенный пар 10,3 бар изб., питательная вода 105 °C, напор испарителя 15 K, уходящие газы ≥120 °C, номинал 5,67 МВт.", note)
        steam.write("A4", "Пар от выхлопа GS, т/ч", label)
        steam.write("B4", reference_capacity, rate)
        steam.merge_range("C4:D4", "Прирост энтальпии воды, кДж/кг", label)
        steam.write("E4", enthalpy, num)
        steam.merge_range("F4:I4", "Котёл покрывает недостающий пар у каждой машины.", note)
        steam.merge_range("A5:I5", "Экономия учитывает топливо обеих ГТУ и их котлов. Габариты относятся к эскизу боковой компоновки. Аэродинамика, монтаж, собственные нужды и капитальные затраты требуют отдельных проверок.", note)
        steam.set_row(4, 32)
        steam.write("A6", "Второй спрос, т/ч", label)
        steam.write("B6", 12, entry)
        rule(steam, "B6", "decimal", ">=", 0)
        steam.merge_range("C6:D6", "Часы второго режима за год", label)
        steam.write("E6", 0, entry)
        rule(steam, "E6", "decimal", "between", 0, 8760)
        steam.merge_range("F6:J6", "Остальные часы работы относятся к обычному спросу. Мощность ГТУ одинакова в двух режимах.", note)
        steam_headers = ["Вариант КВ-3", "Ширина, м", "Весь запас ширины, мм",
                            "Боковой габарит", "Пар от выхлопа, т/ч",
                            "Пар от котла КВ-3, т/ч", "Экономия газа ГТУ, ГДж/ч",
                            "Добавочный газ котла к GS, ГДж/ч", "Экономия при обычном спросе, USD/год",
                            "Экономия с учётом двух режимов, USD/год"]
        headings(steam, 7, steam_headers)
        valid = """IFERROR(AND(ISNUMBER($B$3),$B$3>=0,'Сценарий'!$B$10="Ввод принят"),FALSE)"""
        valid_second = f"""IFERROR(AND({valid},COUNT($B$6,$E$6)=2,$B$6>=0,$E$6>=0,$E$6<='Сценарий'!$B$6),FALSE)"""
        def write_steam_row(i, name, width, margin, fit, capacity, fuel):
            makeup = max(0, 8 - capacity)
            extra_gas = (makeup - max(0, 8 - reference_capacity)) * enthalpy / 1000 / boiler_eta
            steam.write_row(f"A{i}", [name, width, margin, fit])
            steam.write_number(f"E{i}", capacity, rate)
            steam.write_number(f"G{i}", fuel, rate)
            for col, expr, cached, style in (
                ("F", f"MAX(0,$B$3-E{i})", makeup, rate),
                ("H", f"(F{i}-MAX(0,$B$3-$B$4))*$E$4/1000/'Сценарий'!$B$8", extra_gas, rate),
                ("I", f"(G{i}-H{i})*'Сценарий'!$B$6*'Сценарий'!$B$7", (fuel-extra_gas)*hours*price, value),
            ):
                steam.write_formula(f"{col}{i}", f'=IF({valid},{expr},"Проверьте ввод")', style, cached)
            high_gas = f"(MAX(0,$B$6-E{i})-MAX(0,$B$6-$B$4))*$E$4/1000/'Сценарий'!$B$8"
            annual = f"((G{i}-H{i})*('Сценарий'!$B$6-$E$6)+(G{i}-{high_gas})*$E$6)*'Сценарий'!$B$7"
            steam.write_formula(f"J{i}", f'=IF({valid_second},{annual},"Проверьте ввод")',
                                value, (fuel-extra_gas)*hours*price)

        for i, r in enumerate(rows, 8):
            fit = "По 30 мм с боков" if int(r["side_WH30mm_pass"]) else (
                "Внешний габарит" if int(r["side_WH_pass"]) else "Вне габарита")
            write_steam_row(i, r["uid"], float(r["side_width_m"]), int(r["total_width_margin_mm"]), fit,
                            float(r["steam_capacity_t_h"]), float(r["turbine_fuel_saved_GJ_h"]))
        end = 7 + len(rows)
        steam.autofilter(f"A7:J{end}")
        # Рабочие точки — одна зафиксированная геометрия калиброванного номинала (gg_fixed_geometry.json).
        # Габарит ширины и высоты относится к этому же эскизу; он записан только в gg_match_margin.json
        # (модель «calibrated» той же геометрии), поэтому берётся оттуда при совпадении генома.
        fixed = json.loads(Path(__file__).with_name("gg_fixed_geometry.json").read_text())
        sketch = json.loads(Path(__file__).with_name("gg_match_margin.json").read_text())["winner"]["models"]["calibrated"]
        if "steam_basis" in fixed or (sketch["id"], sketch["sha256"]) != (fixed["id"], fixed["sha256"]):
            raise ValueError("Рабочие точки и эскиз габарита относятся к разным двигателям или к другому пару")
        models = fixed["local_section_match"]
        check = json.loads(Path(__file__).with_name("gg_l1v35_check.json").read_text())
        if check["id"] != fixed["id"]:
            raise ValueError("Проверка L1 v3.5 относится к другому двигателю")
        banner(steam, end+2, 9, f'Доработанный КВ-3  /  {fixed["id"]}  /  условный', band)
        steam.write_url("J4", f"internal:'Спрос на пар'!A{end+2}", link, "Новый вариант ↓")
        steam.merge_range(f"A{end+3}:J{end+3}",
                          "Одна зафиксированная геометрия, две модели потерь, 5,67 МВт на клеммах. Вариант условный: не проходит "
                          f"правила L1 v3.5 — {l1v35_reasons(check)}; камера сгорания не подтверждена.", note)
        steam.set_row(end+2, 33)
        headings(steam, end+4, ["Модель потерь"] + steam_headers[1:])
        for i, (model, label_text) in enumerate((("raw_fixed_power", "Исходные потери"),
                                                  ("calibrated_design", "С калибровкой")), end+5):
            case = models[model]
            margin = round(1000 * (2.60 - sketch["width"]))
            fit = "По 30 мм с боков" if margin >= 60 and sketch["height"] <= 3.2 else "Сверить габарит"
            saving = power*(cases["taurus60_gs"]["fuel_gj_lhv_per_mwh_e"] - 360/case["eff_el_pct"])
            write_steam_row(i, label_text, sketch["width"], margin, fit, case["steam_capacity_t_h"], saving)
        steam.freeze_panes(7, 1)
        steam.repeat_rows(6, 6)
        steam.fit_to_pages(1, 0)
        steam.print_area(f"A1:J{end+6}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    build(parser.parse_args().out)
