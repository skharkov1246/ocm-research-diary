"""Build the two-page partner memo from partner_brief.md using ReportLab.

Fonts are read from /usr/share/fonts/truetype (open-sans/, dejavu/); KV3_FONT_DIR points to another directory
with the same layout."""
from html import escape
from datetime import datetime, timezone
import os
from pathlib import Path
import re

from reportlab.lib.colors import HexColor
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.platypus import Paragraph


ROOT = Path(__file__).resolve().parent
W, H = A4
MARGIN = 42
WIDTH = W - 2 * MARGIN
INK = "#132E3B"
BODY = "#273C44"
ACCENT = "#006858"
PALE = "#E6F2EE"
LINE = "#BDCEC8"


def register_fonts():
    directories = Path(os.environ.get("KV3_FONT_DIR", "/usr/share/fonts/truetype"))
    fonts = {
        "Open": directories / "open-sans/OpenSans-Regular.ttf",
        "OpenBold": directories / "open-sans/OpenSans-Semibold.ttf",
        "Display": directories / "dejavu/DejaVuSerif.ttf",
    }
    for name, font in fonts.items():
        pdfmetrics.registerFont(TTFont(name, str(font)))
    pdfmetrics.registerFontFamily("Open", normal="Open", bold="OpenBold")


def markup(text):
    text = escape(text.replace("\u2011", "-"))
    text = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", text)
    return re.sub(
        r"\[([^\]]+)\]\((https?://[^\s]+?)\)",
        lambda match: f'<link href="{match[2]}" color="{ACCENT}"><u>{match[1]}</u></link>',
        text,
    )


def paragraph(text, font, size, leading, color=BODY):
    style = ParagraphStyle("memo", fontName=font, fontSize=size, leading=leading,
                           textColor=HexColor(color), alignment=TA_LEFT,
                           splitLongWords=False)
    return Paragraph(markup(text), style)


def place(canvas, text, x, top, width, font, size, leading, color=BODY):
    p = paragraph(text, font, size, leading, color)
    _, height = p.wrap(width, H)
    p.drawOn(canvas, x, top - height)
    return top - height


def draw_table(canvas, rows, page, top, scale):
    left = 64 if page == 1 else 149
    columns = [left, WIDTH - left]
    for index, row in enumerate(rows):
        header = index == 0
        top_pad = (6 if header else 6.5) * scale
        style = [("OpenBold", 9.2, 12.6), ("Open", 9.7, 13.2)]
        if header:
            style = [("OpenBold", 8.6, 11.6)] * 2
        elif page == 1:
            style[0] = ("OpenBold", 16.8, 18)
        p = [paragraph(t, font, size * scale, leading * scale,
                       "#FFFFFF" if header else (ACCENT if col == 0 else BODY))
             for col, (t, (font, size, leading)) in enumerate(zip(row, style))]
        heights = [cell.wrap(width - 20, H)[1] for cell, width in zip(p, columns)]
        height = max(heights) + 2 * top_pad
        if header:
            canvas.setFillColor(HexColor(INK))
            canvas.rect(MARGIN, top - height, WIDTH, height, fill=1, stroke=0)
        else:
            canvas.setFillColor(HexColor(PALE))
            canvas.rect(MARGIN, top - height, left, height, fill=1, stroke=0)
            canvas.setStrokeColor(HexColor(LINE))
            canvas.setLineWidth(0.5)
            canvas.line(MARGIN, top - height, W - MARGIN, top - height)
        x = MARGIN
        for cell, h, width in zip(p, heights, columns):
            cell.drawOn(canvas, x + 10, top - (height + h) / 2)
            x += width
        top -= height
    return top


def page_chrome(canvas, page):
    canvas.setFillColor(HexColor(ACCENT))
    canvas.rect(MARGIN, H - 37, 5, 11, stroke=0, fill=1)
    canvas.setFillColor(HexColor(INK))
    canvas.setFont("OpenBold", 8.8)
    canvas.drawString(MARGIN + 13, H - 35, "КВ-3   /   ПРОМЫШЛЕННАЯ ЭНЕРГЕТИКА")
    canvas.setFont("Open", 8.5)
    canvas.drawRightString(W - MARGIN, H - 35, "Меморандум для партнёра")
    canvas.setStrokeColor(HexColor(LINE))
    canvas.line(MARGIN, H - 45, W - MARGIN, H - 45)
    canvas.line(MARGIN, 40, W - MARGIN, 40)
    canvas.setFillColor(HexColor(BODY))
    canvas.setFont("Open", 8.5)
    canvas.drawString(MARGIN, 25, "10 декабря 2026 года")
    canvas.drawRightString(W - MARGIN, 25, f"{page} / 2")


def draw_page(canvas, blocks, page, scale):
    page_chrome(canvas, page)
    top = H - 60
    after_title = False
    for raw in blocks:
        if raw.startswith("# "):
            top = place(canvas, raw[2:], MARGIN, top, WIDTH, "Display",
                        27.5 * scale, 33 * scale, INK) - 9 * scale
            after_title = True
        elif raw.startswith("## "):
            top -= 6 * scale
            top = place(canvas, raw[3:], MARGIN, top, WIDTH, "OpenBold",
                        14.2 * scale, 19.3 * scale, INK) - 5 * scale
        elif raw.startswith("|"):
            cells = [[c.strip() for c in row.strip("|").split("|")]
                     for row in raw.splitlines() if not row.startswith("|---")]
            top = draw_table(canvas, cells, page, top, scale) - 8 * scale
        else:
            size, leading = (11.4, 16.3) if after_title else (10.3, 14.4)
            if raw.startswith("Основание"):
                size, leading = 8.6, 11.6
            top = place(canvas, raw, MARGIN, top, WIDTH, "Open",
                        size * scale, leading * scale) - 6 * scale
            after_title = False
    return top


def build():
    register_fonts()
    lines = (ROOT / "partner_brief.md").read_text().strip().split("\n\n")
    pages = []
    for block in lines:
        if block.startswith("# "):
            pages.append([])
        pages[-1].append(block)
    if len(pages) != 2:
        raise ValueError("The memo must have two page titles.")
    os.environ.setdefault("SOURCE_DATE_EPOCH", str(int(datetime(2026, 12, 10, tzinfo=timezone.utc).timestamp())))
    canvas = Canvas(str(ROOT / "KV-3-partner.pdf"), pagesize=A4,
                    pageCompression=1, invariant=1)
    canvas.setTitle("КВ-3 для действующей газотурбинной электростанции")
    canvas.setSubject("Меморандум для промышленного партнёра")
    canvas.setAuthor("Проект КВ-3")
    canvas.setCreator("Меморандум для промышленного партнёра")
    for page, blocks in enumerate(pages, 1):
        bottom = draw_page(canvas, blocks, page, 1.00)
        if bottom < 45:
            raise ValueError(f"Page {page} overflows at y={bottom:.1f}")
        print(f"Page {page}: text ends {bottom:.0f} pt from the bottom.")
        canvas.showPage()
    canvas.save()


if __name__ == "__main__":
    build()
