"""Generate the Russian site-operator brief from the KV-3 screening results.

python routes/gtu/market/operator_pdf.py               # links point to the main branch
python routes/gtu/market/operator_pdf.py --ref <SHA>   # links pinned to one commit (a branch name with '/' also works)
"""
import argparse
import csv
import json
import re
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4, landscape
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas



HERE = Path(__file__).resolve().parent
W, H = landscape(A4)
FONT_DIR = Path("/usr/share/fonts/truetype/dejavu")
for alias, filename in (("Sans", "DejaVuSans.ttf"), ("Bold", "DejaVuSans-Bold.ttf"), ("Serif", "DejaVuSerif.ttf")):
    pdfmetrics.registerFont(TTFont(alias, str(FONT_DIR / filename)))
INK, TEAL, MUTE = "#163540", "#00776F", "#455C60"
ORANGE, LINE, PAPER = "#A44823", "#CBD8D3", "#F8F9F5"
REPO = "https://github.com/skharkov1246/ocm-research-diary/blob/"
REF = "main"
OEM = "https://s7d2.scene7.com/is/content/Caterpillar/CM20150703-52095-49890#page=2"
PILOT = "https://s7d2.scene7.com/is/content/Caterpillar/CM20210420-53204-f59fa"


def num(x, n=1):
    return f"{x:,.{n}f}".replace(",", " ").replace(".", ",")


def and_list(items):
    """«a», «a и b», «a, b и c»."""
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " и " + items[-1]


def format_saving(value):
    return ("+" if value >= 0 else "−") + num(abs(value)/1000)


def glued(s, size, width):
    """Lines broken only at ordinary spaces: a no-break space keeps a number with its unit (simpleSplit breaks at both)."""
    lines, line = [], ""
    for word in s.split(" "):
        trial = f"{line} {word}" if line else word
        if line and pdfmetrics.stringWidth(trial, "Sans", size) > width:
            lines.append(line)
            line = word
        else:
            line = trial
    return lines + [line] if line else lines


class Brief:
    def __init__(self):
        self.c = canvas.Canvas(str(HERE / "KV-3-operator.pdf"), pagesize=(W, H), invariant=1)
        self.c.setTitle("KV-3 | Предпроектная оценка для оператора ГТЭС")
        self.c.setAuthor("MatterForge · проект KV-3")

    def rect(self, x, y, w, h, color):
        self.c.setFillColor(HexColor(color))
        self.c.rect(x, H-y-h, w, h, fill=1, stroke=0)

    def line(self, x1, y1, x2, y2, color=LINE, width=0.8):
        self.c.setStrokeColor(HexColor(color))
        self.c.setLineWidth(width)
        self.c.line(x1,H-y1,x2,H-y2)

    def text(self, x, y, s, size=11, font="Sans", color=INK):
        self.c.setFillColor(HexColor(color))
        self.c.setFont(font,size)
        self.c.drawString(x,H-y,s)

    def para(self, x, y, s, width, size=12, lead=18, color=INK, glue=False):
        for line in (glued(s, size, width) if glue else simpleSplit(s, "Sans", size, width)):
            self.text(x,y,line,size,color=color)
            y += lead
        return y

    def link(self,x,y,label,url):
        self.text(x,y,label,9,"Bold",TEAL)
        width=pdfmetrics.stringWidth(label,"Bold",9)
        self.line(x,y+3,x+width,y+3,TEAL,.5)
        self.c.linkURL(url,(x,H-y-5,x+width,H-y+10),relative=0,thickness=0)

    def page(self, name, n):
        self.rect(0,0,W,H,PAPER)
        self.text(42,32,"MATTERFORGE   /   KV-3",10,"Bold",TEAL)
        self.text(222,32,name,10,"Sans",MUTE)
        self.line(42,46,W-42,46)
        self.line(42,H-38,W-42,H-38)
        self.text(42,H-20,"Предпроектная оценка для оператора ГТЭС   ·   10 декабря 2026 г.",9,color=MUTE)
        self.text(W-78,H-20,f"{n} / 4",9,color=MUTE)

    def end(self):
        self.c.showPage()


def fixed_geometry(path=None):
    """Operating points of gg_fixed_geometry.json; a file written for a site steam basis (steam_basis) is refused."""
    fixed = json.loads(Path(path or HERE/"gg_fixed_geometry.json").read_text())
    if "steam_basis" in fixed:
        raise ValueError("gg_fixed_geometry.json must hold the published steam basis")
    return fixed


# A commit SHA or a branch or tag name as git allows it in a URL path: segments of letters, digits, '.', '_', '-' joined by
# single '/', no '..' and no segment that starts with '.'. GitHub resolves blob/<branch with slashes>/<path>.
REF_RE = re.compile(r"(?!.*\.\.)[A-Za-z0-9_-][A-Za-z0-9._-]*(/[A-Za-z0-9_-][A-Za-z0-9._-]*)*")


def draw(ref=REF):
    if not REF_RE.fullmatch(ref or "") or ref.endswith((".", ".lock")):
        raise ValueError("ref must be a commit SHA or a branch or tag name (letters, digits, '.', '_', '-', single '/')")
    BRANCH = REPO + ref + "/routes/gtu/"
    doc = Brief()
    with (HERE/"fit_screen.csv").open() as f:
        rows=list(csv.DictReader(f))
    with (HERE/"archive_steam.csv").open() as source:
        steam = {(r["uid"], int(r["demand_t_h"])): r for r in csv.DictReader(source)
                 if r["pinch_K"] == "15"}
    fits=sum(int(r["side_WH_pass"]) for r in rows)
    both=sum(int(r["fuel_WH_heat90_pass"]) for r in rows)
    reserved=sum(int(r["fuel_WH30mm_heat90_pass"]) for r in rows)

    doc.page("Модернизация существующей станции",1)
    doc.text(42,113,"Замена двигателя на действующей ГТЭС",31,"Serif")
    doc.para(44,152,"Предлагаем начать с обследования одной генераторной установки класса Solar Taurus 60. Результат для оператора — сравнение вариантов по топливу, полезному теплу и объёму переделок.",730,15,23)
    doc.rect(42,227,758,126,INK)
    for x,label,value,units in [(60,"Мощность на клеммах","5,67","МВт"),(307,"Удельный расход теплоты","11,43","ГДж/МВт·ч"),(554,"Температура выхлопа","510","°C")]:
        doc.text(x,253,label,11,"Sans","#C3DDD6")
        doc.text(x,304,value,37,"Bold","#FFFFFF")
        doc.text(x,330,units,11,"Sans","#FFFFFF")
    doc.text(44,376,"Паспортная точка Solar Taurus 60 GS, полная нагрузка в условиях ISO.",11,color=MUTE)
    doc.text(44,415,"Для площадки с котлом-утилизатором",16,"Bold")
    doc.para(44,442,"Меньший расход газа на электричество может сопровождаться снижением отпуска пара. На бумажной фабрике Cartiera Pirinoli при замене Taurus 60 на Taurus 70 модернизацию рассматривали вместе с котлом. KV-3 находится на стадии расчётной проработки.",745,12,18)
    doc.link(44,526,"Паспорт Taurus 60 GS",OEM)
    doc.link(230,526,"Пример реконструкции Cartiera Pirinoli",PILOT)
    doc.end()

    doc.page("Компоновка и полезное тепло",2)
    doc.text(42,105,"Что помещается в существующий пакет",29,"Serif")
    doc.para(43,143,"Сопоставлены 82 опубликованных рекуперативных варианта KV-3. По оси X показана ширина боковой компоновки, по оси Y — расчётный тепловой потенциал выхлопа выше 120 °C относительно Taurus 60.",749,12,17)
    x0,y0,gw,gh=80,440,445,210
    sx=lambda v:x0+(v-2.25)/(5.35-2.25)*gw
    sy=lambda v:y0-(v-.2)/.8*gh
    for v in (.25,.5,.75,1.0):
        doc.line(x0,sy(v),x0+gw,sy(v))
        doc.text(45,sy(v)+3,num(v*100,0)+"%",9,color=MUTE)
    for v in (2.5,3,4,5):
        doc.text(sx(v)-7,y0+16,num(v,1),9,color=MUTE)
    doc.line(sx(2.6),sy(1),sx(2.6),y0,TEAL,1.2)
    doc.line(x0,sy(.9),x0+gw,sy(.9),ORANGE,1)
    doc.text(sx(2.6)+4,sy(1)-8,"2,6 м",9,"Bold",TEAL)
    doc.text(x0+gw-54,sy(.9)-6,"90%",9,"Bold",ORANGE)
    for r in sorted(rows,key=lambda a:int(a["fuel_WH_heat90_pass"])):
        doc.c.setFillColor(HexColor(TEAL if int(r["fuel_WH_heat90_pass"]) else "#849DA3"))
        doc.c.circle(sx(float(r["side_width_m"])),H-sy(float(r["exhaust_heat_above_120C_vs_GS"])),3,stroke=0,fill=1)
    doc.text(178,479,"Ширина боковой компоновки, м",10,color=MUTE)
    doc.text(559,222,f"{fits} из {len(rows)}",25,"Bold",TEAL)
    doc.para(559,245,"укладываются во внешние ширину и высоту пакета.",231,11,16)
    doc.text(559,311,f"{both} из {len(rows)}",25,"Bold",TEAL)
    doc.para(559,334,"также сохраняют ≥90% теплового потенциала. Суммарный запас ширины 39–46 мм.",229,11,16)
    doc.text(559,414,f"{reserved} из {len(rows)}",25,"Bold",ORANGE)
    doc.para(559,437,"при тех же условиях и сценарном резерве по 30 мм с каждой стороны.",233,11,16)
    doc.para(43,500,"При верхнем размещении 8 вариантов сохраняют ≥90% потенциала и проходят оценку по высоте. Модель распределяет теплообменник по всей внешней ширине пакета. Для выбора нужны 3D-обмер, траектория обслуживания и фактический график отпуска тепла.",746,10,14,color=MUTE)
    doc.link(43,546,"Таблица всех 82 вариантов",BRANCH+"market/fit_screen.csv")
    doc.end()

    doc.page("Пар и топливо на площадке",3)
    doc.text(42,104,"Сколько пара нужно вашей станции?",28,"Serif")
    doc.para(43,142,"Сравнение с Taurus 60 GS при одинаковом отпуске электроэнергии и насыщенного пара. "
             "Котёл с КПД 90% восполняет недостающий пар. Обе установки работают на полной нагрузке "
             "5,67 МВт по 6 000 часов в год. Газ стоит 6 USD/ГДж по низшей теплоте сгорания.",750,12,17)
    xs = [49, 247, 425, 552, 689]
    doc.rect(42,205,758,44,INK)
    for x,head,unit in zip(xs, ["Вариант КВ-3","Пар от выхлопа","Спрос 8 т/ч","Спрос 12 т/ч","Порог экономии"],
                           ["","т/ч","тыс. USD/год","тыс. USD/год","т/ч пара"]):
        doc.text(x,223,head,10.5,"Bold","#FFFFFF")
        doc.text(x,239,unit,9,"Sans","#FFFFFF")
    fixed = fixed_geometry()
    comparison = []
    for key, label in (("calibrated_design","С калибровкой"),("raw_fixed_power","Исходные потери")):
        case = fixed["local_section_match"][key]
        low, high = case["station_fuel_saving_8_USD_y"], case["station_fuel_saving_12_USD_y"]
        parity = 8 + 4*low/(low-high)
        comparison.append((label, case["steam_capacity_t_h"], low, high, parity))
    uid = "KV-3:001:00937349"
    low, high = steam[uid,8], steam[uid,12]
    comparison.append((uid, float(low["steam_capacity_t_h"]), int(low["net_fuel_saved_USD_y"]),
                       int(high["net_fuel_saved_USD_y"]), float(low["fuel_parity_demand_t_h"])))
    for j,(label,capacity,low_saving,high_saving,parity) in enumerate(comparison):
        y=277+38*j
        for x,v in zip(xs,[label, num(capacity,2), format_saving(low_saving), format_saving(high_saving), num(parity,2)]):
            doc.text(x,y,v,12,"Bold")
        doc.line(42,y+12,800,y+12)
    doc.para(44,394,f"В первых двух строках — один доработанный двигатель {fixed['id']} "
             "при неизменных сечениях и двух моделях потерь; вариант условный, не проходит L1 v3.5 (с. 4). Последняя строка — исходный вариант с более горячим выхлопом. "
             "Плюс означает экономию топлива ГТУ и котла относительно GS при одинаковом отпуске.",745,11.3,17)
    doc.para(44,462,"Для доработанной машины экономия исчезает при постоянном спросе 9,32–9,33 т/ч. При 12 т/ч "
             "растут и затраты всех 82 исходных вариантов. Приняты давление 10,3 бар изб., питательная вода "
             "105 °C и температурный напор испарителя 15 K.",745,11.3,17,color=TEAL)
    doc.link(44,546,"Изменить спрос в Excel → лист «Спрос на пар»",BRANCH+"market/KV-3-site.xlsx")
    doc.link(474,546,"Исходный расчёт по всем 82 вариантам",BRANCH+"market/archive_steam.md")
    doc.end()

    doc.page("Данные площадки и решение о пилоте",4)
    doc.text(42,103,"Что проверить до выбора оборудования",29,"Serif")
    doc.text(43,150,"От оператора станции",16,"Bold",TEAL)
    doc.text(437,150,"Результат обследования",16,"Bold",TEAL)
    items=[
        ("Режимы и топливо","Годовой профиль выработки и тепла, расход и состав газа, температура воздуха, собственные нужды и цены замещения.","Сопоставимый годовой баланс электричества, газа и полезного тепла по реальным режимам."),
        ("Компоновка и останов","Чертёж пакета и стыков, проёмы, маршрут выкатки, грузовая характеристика крана и масса оснастки.","Эскиз размещения и замены, перечень переделок пуска, автоматики и опор; план проверки длительности останова."),
        ("Условия допуска","Требуемые располагаемая мощность, параметры пара, доступность, предельное окно простоя, нормы выбросов и шума.","Протокол приёмки с согласованными порогами, источниками сигналов и условиями остановки пилота."),
    ]
    for j,(head,left,right) in enumerate(items):
        y=180+70*j
        doc.text(44,y,head,12,"Bold")
        doc.para(44,y+19,left,359,10.5,15)
        doc.para(437,y+19,right,350,10.5,15)
        doc.line(43,y+57,798,y+57)
    check = json.loads((HERE/"gg_l1v35_check.json").read_text())
    if check["id"] != fixed["id"] or not check["status"].startswith("условный"):
        raise ValueError("gg_l1v35_check.json does not describe the conditional candidate")
    doc.rect(42,386,758,146,"#E6EFEB")
    doc.text(55,405,f"Вариант {fixed['id']} условный: не проходит L1 v3.5 на зафиксированной геометрии",12,"Bold",INK)
    # The last baseline stays inside the box (bottom 386 + 146, minus the descent of 10.5 pt text); the file is not saved.
    if doc.para(55,424,l1v35_text(check, fixed),718,10.5,14.5,glue=True) - 14.5 > 386 + 146 - 4:
        raise ValueError("The page 4 text runs out of its box")
    doc.link(44,546,"Исходные данные для проверки режима",BRANCH+"validation/plant_data_request.toml")
    doc.link(385,546,"Проверка доработанного варианта",BRANCH+"market/gg_fixed_geometry.md")
    doc.link(612,546,"Проверка по правилам L1 v3.5",BRANCH+"market/gg_l1v35_check.json")
    doc.end()
    doc.c.save()


def l1v35_text(check, fixed):
    """Page 4 text from gg_l1v35_check.json: every rule in l1v35_fails (any fixed form) is named with the calibrated numbers
    and listed for rework before the pilot, followed by the combustor when it misses its targets; a failing rule without
    wording here stops the build."""
    cal = check["forms"]["calibrated"]
    pt1 = cal["pt_blades"][0]
    if pt1["creep_ratio"] != max(q["creep_ratio"] for q in cal["pt_blades"]):
        raise ValueError("The operator text names PT1 as the PT stage that fails creep")
    disc = cal["discs"]["gg"]
    says = dict(
        creep_pt=f"лопатка PT1 — напряжение у корня на {num((pt1['creep_ratio']-1)*100)} % выше допустимого, средний ресурс "
                 f"{num(pt1['life_mean_h'],0)} ч при цели 25 000 ч",
        disc_t=f"диск турбины ГГ — отношение толщин ступицы и обода {num(disc['ratio'],2)} при пределе {num(disc['ratio_max'])}")
    # What the last sentence lists for rework before the pilot (genitive), one entry per failing rule.
    rework = dict(creep_pt="лопатки PT1", disc_t="диска ГГ")
    fails = sorted({code.split(":", 1)[1] for code in check["l1v35_fails"]})
    calibrated = sorted(code.split(":", 1)[1] for code in check["l1v35_fails"] if code.startswith("calibrated:"))
    if not fails or calibrated != fails or set(fails) - (set(says) & set(rework)):
        raise ValueError(f"The operator text names {sorted(set(says) & set(rework))}; L1 v3.5 failures are {fails}, "
                         f"calibrated {calibrated}")
    todo = [rework[c] for c in fails] + (["камеры"] if check["combustor_fails"] else [])
    words = {1: "одно правило", 2: "два правила", 3: "три правила", 4: "четыре правила"}
    text = f"Не проходят {words[len(fails)]} L1 v3.5: " + "; ".join(says[c] for c in fails) + "."
    if "disc_t" in fails:
        lim = disc["to_limit"]
        text += (f" Диску нужен сплав с длительной прочностью в {num(lim['sigma_d_factor'],2)} раза выше, обод холоднее на "
                 f"{num(lim['rim_cooling_K'],0)} K или частота ГГ ниже на {num((1-lim['speed_factor'])*100)} % (каждое отдельно, "
                 "оценка; частота меняет весь ГГ).")
    wheel, = cal["wheels"]
    if not all(x["ok"] or x["soft"] for x in wheel["rules"]):
        raise ValueError("The operator text says the compressor wheel passes its rules")
    comb = check["combustor"]
    low = check["exhaust_head"]["fixed_geometry"]["calibrated"]["power_held"]
    head = check["exhaust_head"]["process_model"]["loss_f"]
    text += (f" Колесо компрессора (ступень {wheel['stage']}, {wheel['material']}) правила L1 v3.5 проходит, предварительно. "
            f"Отдельно от L1 v3.5 — цели камеры: NOₓ {num(comb['NOx_ppmvd_15O2'])} ppmvd при 15% O₂ и цели "
            f"{num(comb['NOx_target_ppmvd'],0)} ppmvd, смесителям нужно {num(comb['dp_required_kPa'])} кПа при доступных "
            f"{num(comb['dp_available_kPa'])} кПа. КПД {num(fixed['local_section_match']['calibrated_design']['eff_el_pct'],2)} % "
            f"опирается на потери турбин модели L1 и на полное восстановление скоростного напора за PT2 "
            f"(q/p0 {num(cal['pt2_exit']['q_over_p0'],3)}); если {num(head*100,0)} % этого напора теряется (f = {num(head)}, "
            f"правило exh_alt_eff), на этой геометрии {num(low['eff_el_pct'],2)} % при {num(low['P_el_MW'],2)} МВт. "
            f"Всё — оценка. До пилота нужны доработка {and_list(todo)}, предел площадки и измерения.")
    # No-break spaces (glued): thousands, number and unit, "L1 v3.5", a dash after its word.
    text = re.sub(r"(?<=\d) (?=\d{3}\b|%|ч\b|K\b|кПа|МВт|ppmvd)", "\u00a0", text)
    return text.replace("L1 v3.5", "L1\u00a0v3.5").replace(" — ", "\u00a0— ")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    cli.add_argument("--ref", default=REF, help="commit SHA, branch or tag for the links, e.g. claude/lucid-allen-yvps5d "
                                                "(default: main)")
    draw(cli.parse_args().ref)
