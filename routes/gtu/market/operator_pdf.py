"""Generate the Russian site-operator brief from the KV-3 screening results."""
import csv
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4, landscape
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

from economics import load_inputs


HERE = Path(__file__).resolve().parent
W, H = landscape(A4)
FONT_DIR = Path("/usr/share/fonts/truetype/dejavu")
for alias, filename in (("Sans", "DejaVuSans.ttf"), ("Bold", "DejaVuSans-Bold.ttf"), ("Serif", "DejaVuSerif.ttf")):
    pdfmetrics.registerFont(TTFont(alias, str(FONT_DIR / filename)))
INK, TEAL, MUTE = "#163540", "#00776F", "#455C60"
ORANGE, LINE, PAPER = "#A44823", "#CBD8D3", "#F8F9F5"
BRANCH = "https://github.com/skharkov1246/ocm-research-diary/blob/claude/lucid-allen-yvps5d/routes/gtu/"
OEM = "https://s7d2.scene7.com/is/content/Caterpillar/CM20150703-52095-49890#page=2"
PILOT = "https://s7d2.scene7.com/is/content/Caterpillar/CM20210420-53204-f59fa"


def num(x, n=1):
    return f"{x:,.{n}f}".replace(",", " ").replace(".", ",")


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

    def para(self, x, y, s, width, size=12, lead=18, color=INK):
        for line in simpleSplit(s, "Sans", size, width):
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
        self.text(42,H-20,"Предпроектная оценка для оператора ГТЭС   ·   8 декабря 2026 г.",9,color=MUTE)
        self.text(W-78,H-20,f"{n} / 4",9,color=MUTE)

    def end(self):
        self.c.showPage()


def draw():
    doc = Brief()
    with (HERE/"fit_screen.csv").open() as f:
        rows=list(csv.DictReader(f))
    shortlist=[r for r in rows if int(r["fuel_WH_heat90_pass"])]
    if len(shortlist) != 3:
        raise ValueError("Update the three-row commercial shortlist layout")
    power, cases, _=load_inputs()
    baseline=cases["taurus60_gs"]["fuel_gj_lhv_per_mwh_e"]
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

    doc.page("Топливо и стоимость недоотпуска тепла",3)
    doc.text(42,105,"Сколько тепла меняет экономику решения",28,"Serif")
    doc.para(43,142,"Сценарий полной нагрузки: 5,67 МВт на клеммах, 6 000 часов в год, газ по 6 USD/ГДж по низшей теплоте сгорания. Сравнение предполагает, что выбранная машина выдаст заданную мощность.",750,12,17)
    xs=[49,325,500,656]
    doc.rect(42,204,758,34,INK)
    for x,s in zip(xs,["Вариант KV-3","КПД модели","Экономия в год¹","Порог потери²"]):
        doc.text(x,226,s,11,"Bold","#FFFFFF")
    for j,r in enumerate(shortlist):
        key=r["uid"]; eta=float(r["eta_el_model_pct"]); delta=baseline-360/eta
        y=257+41*j
        for x,s in zip(xs,[key,num(eta,2)+"%",num(delta*power*6000*6/1000,1)+" тыс. $",num(delta*power*.9/3.6,2)+" МВт"]):
            doc.text(x,y,s,13,"Bold",INK)
        doc.text(xs[0],y+14,"Потенциал выхлопа "+num(100*float(r["exhaust_heat_above_120C_vs_GS"]),1)+"% от паспортного",9,color=MUTE)
        doc.line(42,y+21,800,y+21)
    doc.para(44,386,"¹ Расчётное сокращение стоимости газа относительно паспортного Taurus 60 до компенсации потери полезного тепла. Капзатраты, сервис, простои и финансирование в расчёт не входят.",745,10.5,15,color=MUTE)
    doc.para(44,431,"² Средний недоотпуск полезного тепла в часы работы, при котором исчезает экономия газа, если потерю покрывает газовый котёл с КПД 90%. Каждый дополнительный 1 МВт тепла при этих условиях стоит 144 тыс. USD в год.",745,11.5,17)
    doc.para(44,496,"При 8 т/ч пара три варианта экономят 53–71 тыс. USD/год. При 12 т/ч затраты растут на 17–27 тыс. USD/год. Приняты 10,3 бар изб., вода 105 °C, напор испарителя 15 K и КПД резервного котла 90%.",744,11,16,color=TEAL)
    doc.link(44,546,"Изменить цену, часы и потерю тепла в таблице расчёта",BRANCH+"market/KV-3-site.xlsx")
    doc.link(525,546,"Расчёт по пару и чувствительности",BRANCH+"market/steam_screen.md")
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
        y=186+85*j
        doc.text(44,y,head,12,"Bold")
        doc.para(44,y+19,left,359,10.5,15)
        doc.para(437,y+19,right,350,10.5,15)
        doc.line(43,y+67,798,y+67)
    doc.rect(42,439,758,77,"#E6EFEB")
    doc.text(55,461,"Открытая инженерная проверка",12,"Bold",INK)
    doc.para(55,481,"У всех трёх вариантов поток у втулки второй ступени превышает проектный предел числа Маха, а степень реактивности отрицательна. Перед изготовлением прототипа требуется доработка проточной части.",718,10.5,15)
    doc.link(44,546,"Исходные данные для проверки режима",BRANCH+"validation/plant_data_request.toml")
    doc.link(385,546,"Проверка второй ступени трёх кандидатов",BRANCH+"market/turb2_meanline.md")
    doc.end()
    doc.c.save()


if __name__=="__main__":
    draw()
