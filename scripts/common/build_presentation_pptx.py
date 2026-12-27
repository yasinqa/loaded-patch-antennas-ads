# -*- coding: utf-8 -*-
"""
Build the 18-slide Persian RTL PowerPoint Presentation:
    presentation/Loaded_Patch_Antennas_Presentation_FA.pptx

Enforces strict OOXML RTL/BiDi correctness for Microsoft PowerPoint:
  - <a:pPr rtl="1" algn="r|ctr"> on every Persian paragraph
  - <a:rPr lang="fa-IR"> on Persian runs, <a:rPr lang="en-US"> on English/numeric runs
  - Explicit <a:latin>, <a:ea>, <a:cs> = "Tahoma" on every run (schema-ordered)
  - Unicode LRI/PDI isolation (\u2066...\u2069) + true Unicode minus (\u2212) on inline LTR spans
  - <a:tblPr rtl="1"> on every table
  - Native aspect-ratio-preserving embedding of all 5 animated GIFs
  - Rich Persian speaker notes on all 18 slides
"""

from __future__ import annotations

import re
from pathlib import Path
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.oxml.xmlchemy import OxmlElement
from pptx.util import Inches, Pt

# ==============================================================================
# Paths & Constants
# ==============================================================================
ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / "figures"
OUT_DIR = ROOT / "presentation"
OUT_PPTX = OUT_DIR / "Loaded_Patch_Antennas_Presentation_FA.pptx"

SLIDE_W = Inches(13.333)
SLIDE_H = Inches(7.5)
FONT_NAME = "Tahoma"

# Academic Engineering Palette
NAVY = RGBColor(0x0F, 0x27, 0x44)
NAVY_MID = RGBColor(0x1E, 0x3A, 0x5F)
TEAL = RGBColor(0x0D, 0x94, 0x88)
TEAL_DARK = RGBColor(0x0F, 0x76, 0x6E)
AMBER = RGBColor(0xD9, 0x77, 0x06)
RED_ACC = RGBColor(0xB9, 0x1C, 0x1C)
SLATE = RGBColor(0x33, 0x41, 0x55)
MUTED = RGBColor(0x64, 0x74, 0x8B)
BG = RGBColor(0xF8, 0xFA, 0xFC)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
BORDER = RGBColor(0xCB, 0xD5, 0xE1)
TINT_BLUE = RGBColor(0xEF, 0xF6, 0xFF)
TINT_TEAL = RGBColor(0xF0, 0xFD, 0xFA)
TINT_AMBER = RGBColor(0xFF, 0xFB, 0xEB)
TINT_SLATE = RGBColor(0xF1, 0xF5, 0xF9)

# ==============================================================================
# OOXML RTL / BiDi Helpers
# ==============================================================================
TOKEN_RE = re.compile(r"\[\[(.*?)\]\]")
NEG_NUM_RE = re.compile(r"(?:(?<=^)|(?<=[\s=<>(\[/,;×~]))-(?=\d|\.)")


def normalize_ltr_span(text: str) -> str:
    """Convert ASCII minus before digits to true Unicode minus and protect LTR with invisible LRM."""
    cleaned = NEG_NUM_RE.sub("\u2212", text)
    # Use non-breaking spaces before units / around short symbols so units never orphan-wrap
    cleaned = re.sub(r"(\d)\s+(dBi?|GHz|MHz|mm|pF|nH|Ω|sr|%)", "\\1\u00A0\\2", cleaned)
    cleaned = cleaned.replace("H X-pol", "H\u00A0X-pol").replace("E X-pol", "E\u00A0X-pol")
    return f"\u200E{cleaned}\u200E"


def set_rtl_pPr(
    p,
    align: str = "r",
    rtl: bool = True,
    space_before: float = 0,
    space_after: float = 3,
    line_spacing: float = 1.18,
):
    """Explicitly configure <a:pPr> with rtl and algn attributes."""
    p.alignment = {
        "r": PP_ALIGN.RIGHT,
        "l": PP_ALIGN.LEFT,
        "ctr": PP_ALIGN.CENTER,
    }.get(align, PP_ALIGN.RIGHT)
    p.space_before = Pt(space_before)
    p.space_after = Pt(space_after)
    p.line_spacing = line_spacing
    pPr = p._p.get_or_add_pPr()
    pPr.set("rtl", "1" if rtl else "0")
    pPr.set("algn", align)


def set_run_fonts(rPr, font_name: str = FONT_NAME):
    """Ensure <a:latin>, <a:ea>, <a:cs> are set in schema-valid order."""
    for tag in ("a:latin", "a:ea", "a:cs"):
        existing = rPr.find(qn(tag))
        if existing is not None:
            rPr.remove(existing)
    for tag in ("a:latin", "a:ea", "a:cs"):
        el = OxmlElement(tag)
        el.set("typeface", font_name)
        rPr.append(el)


def style_run(
    run,
    size_pt: float,
    bold: bool = False,
    italic: bool = False,
    color: RGBColor = SLATE,
    is_en: bool = False,
    font_name: str = FONT_NAME,
):
    run.font.size = Pt(size_pt)
    run.font.bold = bold
    run.font.italic = italic
    run.font.color.rgb = color
    rPr = run._r.get_or_add_rPr()
    rPr.set("lang", "en-US" if is_en else "fa-IR")
    rPr.set("dirty", "0")
    set_run_fonts(rPr, font_name)


def add_bidi_text(
    p,
    text: str,
    size_pt: float = 13,
    bold: bool = False,
    color: RGBColor = SLATE,
    en_color: RGBColor | None = None,
    en_bold: bool | None = None,
    font_name: str = FONT_NAME,
):
    """
    Parse text containing [[...]] inline English/numeric/formula tokens.
    Every [[...]] token is wrapped in Unicode LRI/PDI (\u2066...\u2069) with
    true Unicode minus and tagged lang="en-US".
    """
    pos = 0
    for m in TOKEN_RE.finditer(text):
        if m.start() > pos:
            fa_seg = text[pos : m.start()]
            r = p.add_run()
            r.text = fa_seg
            style_run(r, size_pt, bold=bold, color=color, is_en=False, font_name=font_name)
        ltr_seg = normalize_ltr_span(m.group(1))
        r = p.add_run()
        r.text = ltr_seg
        style_run(
            r,
            size_pt,
            bold=(bold if en_bold is None else en_bold),
            color=(color if en_color is None else en_color),
            is_en=True,
            font_name=font_name,
        )
        pos = m.end()
    if pos < len(text):
        fa_seg = text[pos:]
        r = p.add_run()
        r.text = fa_seg
        style_run(r, size_pt, bold=bold, color=color, is_en=False, font_name=font_name)


def add_pure_ltr_text(
    p,
    text: str,
    size_pt: float = 10,
    bold: bool = False,
    italic: bool = False,
    color: RGBColor = MUTED,
    align: str = "l",
):
    set_rtl_pPr(p, align=align, rtl=False, space_before=0, space_after=0, line_spacing=1.1)
    r = p.add_run()
    r.text = NEG_NUM_RE.sub("\u2212", text)
    style_run(r, size_pt, bold=bold, italic=italic, color=color, is_en=True)


def set_cell_border(cell, color_hex: str = "CBD5E1", width_emu: str = "9525"):
    tcPr = cell._tc.get_or_add_tcPr()
    for edge in ("lnL", "lnR", "lnT", "lnB"):
        old = tcPr.find(qn(f"a:{edge}"))
        if old is not None:
            tcPr.remove(old)
        ln = OxmlElement(f"a:{edge}")
        ln.set("w", width_emu)
        ln.set("cap", "flat")
        ln.set("cmpd", "sng")
        ln.set("algn", "ctr")
        sf = OxmlElement("a:solidFill")
        srgb = OxmlElement("a:srgbClr")
        srgb.set("val", color_hex)
        sf.append(srgb)
        ln.append(sf)
        tcPr.append(ln)


def set_table_rtl(table):
    tblPr = table._tbl.tblPr
    tblPr.set("rtl", "1")
    tblPr.set("firstRow", "0")
    tblPr.set("bandRow", "0")
    tblPr.set("firstCol", "0")
    tblPr.set("bandCol", "0")


def set_slide_bg(slide, color: RGBColor = BG):
    fill = slide.background.fill
    fill.solid()
    fill.fore_color.rgb = color


def add_box(
    slide,
    left,
    top,
    width,
    height,
    fill_color: RGBColor = WHITE,
    border_color: RGBColor | None = BORDER,
    border_pt: float = 0.75,
    rounded: bool = True,
    adj: float = 0.04,
):
    stype = MSO_SHAPE.ROUNDED_RECTANGLE if rounded else MSO_SHAPE.RECTANGLE
    sh = slide.shapes.add_shape(stype, left, top, width, height)
    if rounded and len(sh.adjustments) > 0:
        sh.adjustments[0] = adj
    sh.fill.solid()
    sh.fill.fore_color.rgb = fill_color
    if border_color is not None:
        sh.line.color.rgb = border_color
        sh.line.width = Pt(border_pt)
    else:
        sh.line.fill.background()
    sh.shadow.inherit = False
    return sh


def add_textbox(
    slide,
    left,
    top,
    width,
    height,
    margin_lr: float = 0.08,
    margin_tb: float = 0.04,
    anchor=MSO_ANCHOR.TOP,
):
    tb = slide.shapes.add_textbox(left, top, width, height)
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(margin_lr)
    tf.margin_right = Inches(margin_lr)
    tf.margin_top = Inches(margin_tb)
    tf.margin_bottom = Inches(margin_tb)
    tf.vertical_anchor = anchor
    return tf


def add_picture_fit(slide, path: Path, left: float, top: float, max_w: float, max_h: float, frame: bool = True):
    """Insert image or animated GIF preserving exact aspect ratio inside box."""
    if not path.exists():
        raise FileNotFoundError(f"Missing figure: {path}")
    with Image.open(path) as im:
        px_w, px_h = im.size
    ratio = px_w / px_h
    box_ratio = max_w / max_h
    if ratio > box_ratio:
        w = max_w
        h = max_w / ratio
    else:
        h = max_h
        w = max_h * ratio
    x = left + (max_w - w) / 2.0
    y = top + (max_h - h) / 2.0
    if frame:
        pad = 0.04
        add_box(
            slide,
            Inches(x - pad),
            Inches(y - pad),
            Inches(w + 2 * pad),
            Inches(h + 2 * pad),
            fill_color=WHITE,
            border_color=BORDER,
            border_pt=0.75,
            rounded=False,
        )
    pic = slide.shapes.add_picture(str(path), Inches(x), Inches(y), width=Inches(w), height=Inches(h))
    return pic


def add_notes(slide, text: str):
    ns = slide.notes_slide
    tf = ns.notes_text_frame
    tf.text = ""
    for i, line in enumerate(text.strip().split("\n")):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        set_rtl_pPr(p, align="r", rtl=True, space_after=4, line_spacing=1.25)
        add_bidi_text(p, line, size_pt=12, color=SLATE)


def add_slide_chrome(
    slide,
    title: str,
    subtitle: str | None,
    badge: str,
    slide_num: int,
    total_slides: int = 18,
    citation: str | None = None,
    badge_color: RGBColor = TEAL,
):
    """Unified header bar, accent strip, badge, and clean footer."""
    set_slide_bg(slide, BG)

    # Top Navy Banner
    add_box(slide, Inches(0), Inches(0), SLIDE_W, Inches(0.95), fill_color=NAVY, border_color=None, rounded=False)
    # Thin Teal Accent Strip
    add_box(slide, Inches(0), Inches(0.95), SLIDE_W, Inches(0.055), fill_color=TEAL, border_color=None, rounded=False)

    # Track / Section Badge on LEFT
    if badge:
        bw = Inches(2.35)
        add_box(slide, Inches(0.45), Inches(0.26), bw, Inches(0.43), fill_color=badge_color, border_color=None, rounded=True, adj=0.22)
        btf = add_textbox(slide, Inches(0.45), Inches(0.26), bw, Inches(0.43), margin_lr=0.05, margin_tb=0.02, anchor=MSO_ANCHOR.MIDDLE)
        bp = btf.paragraphs[0]
        if re.search(r"[\u0600-\u06FF]", badge):
            set_rtl_pPr(bp, align="ctr", rtl=True, space_after=0, line_spacing=1.0)
            add_bidi_text(bp, badge, size_pt=10.5, bold=True, color=WHITE)
        else:
            add_pure_ltr_text(bp, badge, size_pt=10.5, bold=True, color=WHITE, align="ctr")

    # Main Title on RIGHT
    ttf = add_textbox(slide, Inches(2.95), Inches(0.11), Inches(9.92), Inches(0.74), margin_lr=0.06, margin_tb=0.02, anchor=MSO_ANCHOR.MIDDLE)
    tp = ttf.paragraphs[0]
    set_rtl_pPr(tp, align="r", rtl=True, space_after=1 if subtitle else 0, line_spacing=1.08)
    add_bidi_text(tp, title, size_pt=19.5, bold=True, color=WHITE)
    if subtitle:
        sp = ttf.add_paragraph()
        set_rtl_pPr(sp, align="r", rtl=True, space_before=1, space_after=0, line_spacing=1.05)
        add_bidi_text(sp, subtitle, size_pt=10.5, bold=False, color=RGBColor(0xCB, 0xD5, 0xE1))

    # Footer separator line
    add_box(slide, Inches(0.45), Inches(7.02), Inches(12.433), Inches(0.015), fill_color=BORDER, border_color=None, rounded=False)

    # Slide number on LEFT
    ntf = add_textbox(slide, Inches(0.45), Inches(7.05), Inches(1.4), Inches(0.36), margin_lr=0.02, margin_tb=0.02, anchor=MSO_ANCHOR.MIDDLE)
    np = ntf.paragraphs[0]
    add_pure_ltr_text(np, f"{slide_num} / {total_slides}", size_pt=9.5, bold=True, color=NAVY, align="l")

    # Citation or project footer centered/right
    ftf = add_textbox(slide, Inches(1.85), Inches(7.05), Inches(11.03), Inches(0.36), margin_lr=0.02, margin_tb=0.02, anchor=MSO_ANCHOR.MIDDLE)
    fp = ftf.paragraphs[0]
    if citation:
        add_pure_ltr_text(fp, citation, size_pt=8.8, italic=True, color=MUTED, align="r")
    else:
        set_rtl_pPr(fp, align="r", rtl=True, space_after=0, line_spacing=1.0)
        add_bidi_text(fp, "پروژه ریزموج و آنتن | دانشگاه صنعتی امیرکبیر | یاسین قاسمی ([[40223423]])", size_pt=8.8, color=MUTED)


def add_bullets_card(
    slide,
    left: float,
    top: float,
    width: float,
    height: float,
    heading: str,
    bullets: list[str],
    accent: RGBColor = TEAL,
    font_size: float = 12.2,
    fill_color: RGBColor = WHITE,
    heading_size: float = 13.5,
):
    add_box(slide, Inches(left), Inches(top), Inches(width), Inches(height), fill_color=fill_color, border_color=BORDER, border_pt=0.85, rounded=True, adj=0.035)
    # Right vertical accent bar
    add_box(slide, Inches(left + width - 0.085), Inches(top + 0.08), Inches(0.085), Inches(height - 0.16), fill_color=accent, border_color=None, rounded=False)

    tf = add_textbox(slide, Inches(left + 0.14), Inches(top + 0.11), Inches(width - 0.30), Inches(height - 0.20), margin_lr=0.06, margin_tb=0.03)
    hp = tf.paragraphs[0]
    set_rtl_pPr(hp, align="r", rtl=True, space_before=0, space_after=6, line_spacing=1.15)
    add_bidi_text(hp, heading, size_pt=heading_size, bold=True, color=NAVY)

    for b in bullets:
        p = tf.add_paragraph()
        set_rtl_pPr(p, align="r", rtl=True, space_before=2, space_after=5, line_spacing=1.22)
        rb = p.add_run()
        rb.text = "\u2022  "
        style_run(rb, font_size, bold=True, color=accent, is_en=False)
        add_bidi_text(p, b, size_pt=font_size, color=SLATE)


def add_kpi_card(
    slide,
    left: float,
    top: float,
    width: float,
    height: float,
    value_ltr: str,
    label_fa: str,
    sub_fa: str = "",
    accent: RGBColor = TEAL,
    bg_color: RGBColor = WHITE,
    val_size: float = 20.0,
):
    add_box(slide, Inches(left), Inches(top), Inches(width), Inches(height), fill_color=bg_color, border_color=BORDER, border_pt=0.85, rounded=True, adj=0.06)
    add_box(slide, Inches(left), Inches(top), Inches(width), Inches(0.07), fill_color=accent, border_color=None, rounded=False)

    tf = add_textbox(slide, Inches(left + 0.08), Inches(top + 0.10), Inches(width - 0.16), Inches(height - 0.16), margin_lr=0.04, margin_tb=0.02, anchor=MSO_ANCHOR.MIDDLE)
    vp = tf.paragraphs[0]
    add_pure_ltr_text(vp, value_ltr, size_pt=val_size, bold=True, color=NAVY, align="ctr")

    lp = tf.add_paragraph()
    set_rtl_pPr(lp, align="ctr", rtl=True, space_before=3, space_after=1 if sub_fa else 0, line_spacing=1.12)
    add_bidi_text(lp, label_fa, size_pt=10.8, bold=True, color=accent)

    if sub_fa:
        sp = tf.add_paragraph()
        set_rtl_pPr(sp, align="ctr", rtl=True, space_before=1, space_after=0, line_spacing=1.08)
        add_bidi_text(sp, sub_fa, size_pt=9.2, color=MUTED)


def add_caption_bar(slide, left: float, top: float, width: float, text: str, height: float = 0.30, align: str = "ctr", size_pt: float = 9.8):
    tf = add_textbox(slide, Inches(left), Inches(top), Inches(width), Inches(height), margin_lr=0.04, margin_tb=0.01, anchor=MSO_ANCHOR.MIDDLE)
    p = tf.paragraphs[0]
    set_rtl_pPr(p, align=align, rtl=True, space_after=0, line_spacing=1.05)
    add_bidi_text(p, text, size_pt=size_pt, bold=True, color=NAVY_MID)


def populate_cell(cell, text: str, is_ltr: bool = False, size_pt: float = 9.5, bold: bool = False, color: RGBColor = SLATE, bg: RGBColor = WHITE, align: str = "ctr"):
    cell.fill.solid()
    cell.fill.fore_color.rgb = bg
    cell.vertical_anchor = MSO_ANCHOR.MIDDLE
    cell.margin_left = Inches(0.05)
    cell.margin_right = Inches(0.05)
    cell.margin_top = Inches(0.04)
    cell.margin_bottom = Inches(0.04)
    set_cell_border(cell)
    tf = cell.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    if is_ltr:
        add_pure_ltr_text(p, text, size_pt=size_pt, bold=bold, color=color, align=align)
    else:
        set_rtl_pPr(p, align=align, rtl=True, space_after=0, line_spacing=1.12)
        add_bidi_text(p, text, size_pt=size_pt, bold=bold, color=color)


# ==============================================================================
# Main Deck Builder (18 Slides)
# ==============================================================================
def build_deck():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    prs = Presentation()
    prs.slide_width = SLIDE_W
    prs.slide_height = SLIDE_H
    blank = prs.slide_layouts[6]

    # ------------------------------------------------------------------
    # SLIDE 1 — Title Slide
    # ------------------------------------------------------------------
    s1 = prs.slides.add_slide(blank)
    set_slide_bg(s1, NAVY)

    # Subtle geometric accent bars
    add_box(s1, Inches(0), Inches(0), Inches(0.24), SLIDE_H, fill_color=TEAL, border_color=None, rounded=False)
    add_box(s1, Inches(13.093), Inches(0), Inches(0.24), SLIDE_H, fill_color=TEAL, border_color=None, rounded=False)
    add_box(s1, Inches(0.24), Inches(0), Inches(12.853), Inches(0.10), fill_color=AMBER, border_color=None, rounded=False)

    # Decorative outer card
    add_box(s1, Inches(0.75), Inches(0.55), Inches(11.833), Inches(6.40), fill_color=NAVY_MID, border_color=TEAL, border_pt=1.5, rounded=True, adj=0.025)

    # University banner pill
    add_box(s1, Inches(2.15), Inches(0.88), Inches(9.033), Inches(0.72), fill_color=NAVY, border_color=TEAL, border_pt=0.9, rounded=True, adj=0.18)
    tf = add_textbox(s1, Inches(2.15), Inches(0.88), Inches(9.033), Inches(0.72), anchor=MSO_ANCHOR.MIDDLE)
    p = tf.paragraphs[0]
    set_rtl_pPr(p, align="ctr", rtl=True, space_after=0, line_spacing=1.08)
    add_bidi_text(p, "دانشگاه صنعتی امیرکبیر (پلی‌تکنیک تهران)  |  دانشکده مهندسی برق  |  درس ریزموج و آنتن", size_pt=14, bold=True, color=WHITE)

    # Main Title
    tf = add_textbox(s1, Inches(1.15), Inches(1.90), Inches(11.033), Inches(1.95), anchor=MSO_ANCHOR.MIDDLE)
    p = tf.paragraphs[0]
    set_rtl_pPr(p, align="ctr", rtl=True, space_after=10, line_spacing=1.22)
    add_bidi_text(p, "آنتن‌های پچ میکروستریپ بارگذاری‌شده", size_pt=33, bold=True, color=WHITE)
    p2 = tf.add_paragraph()
    set_rtl_pPr(p2, align="ctr", rtl=True, space_after=0, line_spacing=1.22)
    add_bidi_text(p2, "تحلیل، شبیه‌سازی تمام‌موج [[Momentum 2.5D]] و مقایسه جامع در [[Keysight ADS 2027]]", size_pt=17.0, bold=True, color=RGBColor(0x99, 0xF6, 0xE4))

    # Divider line
    add_box(s1, Inches(3.2), Inches(3.98), Inches(6.933), Inches(0.035), fill_color=AMBER, border_color=None, rounded=False)

    # Metadata panel
    add_box(s1, Inches(2.05), Inches(4.24), Inches(9.233), Inches(1.52), fill_color=NAVY, border_color=BORDER, border_pt=0.6, rounded=True, adj=0.06)
    mtf = add_textbox(s1, Inches(2.20), Inches(4.32), Inches(8.933), Inches(1.36), anchor=MSO_ANCHOR.MIDDLE)
    mp1 = mtf.paragraphs[0]
    set_rtl_pPr(mp1, align="ctr", rtl=True, space_after=10, line_spacing=1.18)
    add_bidi_text(mp1, "دانشجو: یاسین قاسمی ([[40223423]])   |   استاد درس: جناب آقای دکتر ایاز قربانی", size_pt=13.5, bold=True, color=WHITE)
    mp2 = mtf.add_paragraph()
    set_rtl_pPr(mp2, align="ctr", rtl=True, space_after=0, line_spacing=1.18)
    add_bidi_text(mp2, "تهران  –  دی ۱۴۰۵   |   [[RFPro Momentum]] و [[EM-Circuit Co-Simulation]] در [[hpeesofsim]]", size_pt=11.0, color=RGBColor(0xCB, 0xD5, 0xE1))

    # 4 Method Pills at bottom
    pills = [
        ("[[H-DGS]]  |  حذف هارمونیک", TEAL_DARK),
        ("شیار + وارکتور  |  دوباند تنظیم‌پذیر", AMBER),
        ("شیار قائمه + [[U]]  |  افزایش پهنای باند", RGBColor(0x25, 0x63, 0xEB)),
        ("[[Via]] + شکاف  |  کوچک‌سازی موج آهسته", RGBColor(0x7C, 0x3A, 0xED)),
    ]
    pw, gap, start_x = 2.60, 0.21, 1.15
    for idx, (lbl, col) in enumerate(pills):
        px = start_x + idx * (pw + gap)
        add_box(s1, Inches(px), Inches(6.08), Inches(pw), Inches(0.56), fill_color=col, border_color=None, rounded=True, adj=0.22)
        ptf = add_textbox(s1, Inches(px), Inches(6.08), Inches(pw), Inches(0.56), anchor=MSO_ANCHOR.MIDDLE)
        pp = ptf.paragraphs[0]
        set_rtl_pPr(pp, align="ctr", rtl=True, space_after=0, line_spacing=1.05)
        add_bidi_text(pp, lbl, size_pt=10.5, bold=True, color=WHITE)

    add_notes(
        s1,
        "با سلام و احترام خدمت استاد ارجمند جناب آقای دکتر ایاز قربانی و حضار گرامی.\n"
        "این ارائه جمع‌بندی پروژه درس ریزموج و آنتن با موضوع تحلیل، اعتبارسنجی تمام‌موج و مقایسه جامع چهار مکانیزم اصلی بارگذاری آنتن‌های پچ میکروستریپ در نرم‌افزار [[Keysight ADS 2027]] است.\n"
        "در این پروژه هم چهار مقاله معتبر مرجع بازتولید شده‌اند و هم هر چهار روش روی یک آنتن پایه واحد در فرکانس [[2.45 GHz]] به‌صورت منصفانه مقایسه گردیده‌اند."
    )

    # ------------------------------------------------------------------
    # SLIDE 2 — Motivation & Two-Track Roadmap
    # ------------------------------------------------------------------
    s2 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s2,
        "انگیزه پژوهشی و نقشه راه دو‌مسیره پروژه",
        "چرا آنتن پچ استاندارد را بارگذاری می‌کنیم و چگونه چهار روش را منصفانه می‌سنجیم؟",
        "مقدمه و ساختار",
        2,
    )

    # Right Card: Limitations of standard patch
    add_bullets_card(
        s2, 6.85, 1.32, 6.03, 3.65,
        "محدودیت‌های ذاتی آنتن پچ میکروستریپ پایه",
        [
            "پهنای باند امپدانسی باریک: معمولاً [[1%]] تا [[2%]] در زیرلایه‌های نازک.",
            "ابعاد فیزیکی بزرگ: طول تشدید نزدیک به [[λg/2]] در فرکانس کاری.",
            "عملکرد تک‌بانده ثابت و ناتوانی در تنظیم‌پذیری فرکانسی.",
            "تشعشع هارمونیک‌های مزاحم مرتبه بالاتر مانند [[TM02]] و [[TM03]].",
            "قید بنیادین [[Chu–Harrington]]: کوچک‌سازی با کاهش [[BW]] و بهره همراه است.",
        ],
        accent=AMBER, font_size=12.6, fill_color=WHITE,
    )

    # Left Card: Two-track architecture
    add_bullets_card(
        s2, 0.45, 1.32, 6.10, 3.65,
        "معماری علمی دو‌مسیره در [[Keysight ADS 2027]]",
        [
            "مسیر الف ([[Track A]]): اعتبارسنجی چهار مقاله مرجع با ابعاد و زیرلایه‌های اصلی در برابر [[HFSS]] و نتایج اندازه‌گیری.",
            "مسیر ب ([[Track B]]): پیاده‌سازی هر چهار روش روی یک آنتن پایه واحد در [[2.45 GHz]] با زیرلایه [[RT/duroid 5880]].",
            "مطالعه کنترل‌شده تغذیه: مقایسه مستقیم [[Inset TML]] در برابر [[Coaxial Probe]] روی هندسه یکسان.",
            "خروجی‌های فیزیکی: استخراج تمام‌موج [[S11]]، الگوی [[E/H]]، جریان سطحی [[|J_surf|]] و انیمیشن‌های فازی.",
        ],
        accent=TEAL, font_size=12.2, fill_color=TINT_TEAL,
    )

    # Bottom 4-step visual roadmap strip
    steps = [
        ("[[Track A]]  |  [[A1–A4]]", "بازتولید ۴ مقاله مرجع", "اعتبارسنجی موتور [[Momentum]] و [[Co-Sim]]", NAVY),
        ("[[B0_base]]  |  [[2.45 GHz]]", "کالیبراسیون بیسلاین واحد", "[[48.40 × 40.97 mm]] روی زمین [[90 × 90 mm]]", TEAL_DARK),
        ("[[B1–B4]]  |  مقایسه هم‌سنج", "اعمال ۴ مکانیزم بارگذاری", "مقایسه دستاوردها و مصالحه‌های واقعی", AMBER),
        ("[[Inset]] در برابر [[Probe]]", "مطالعه کنترل‌شده تغذیه", "کشف اثر راکتانس سری برش داخلی", RGBColor(0x25, 0x63, 0xEB)),
    ]
    sw, sgap, sx0 = 2.95, 0.21, 0.45
    for idx, (hdr, mid, bot, col) in enumerate(steps):
        sx = 12.883 - (idx + 1) * sw - idx * sgap  # Right-to-left flow!
        add_box(s2, Inches(sx), Inches(5.28), Inches(sw), Inches(1.42), fill_color=WHITE, border_color=col, border_pt=1.2, rounded=True, adj=0.06)
        add_box(s2, Inches(sx), Inches(5.28), Inches(sw), Inches(0.42), fill_color=col, border_color=None, rounded=False)
        htf = add_textbox(s2, Inches(sx), Inches(5.28), Inches(sw), Inches(0.42), anchor=MSO_ANCHOR.MIDDLE)
        hp = htf.paragraphs[0]
        set_rtl_pPr(hp, align="ctr", rtl=True, space_after=0)
        add_bidi_text(hp, hdr, size_pt=10.5, bold=True, color=WHITE)

        btf = add_textbox(s2, Inches(sx + 0.08), Inches(5.78), Inches(sw - 0.16), Inches(0.84), anchor=MSO_ANCHOR.MIDDLE)
        bp1 = btf.paragraphs[0]
        set_rtl_pPr(bp1, align="ctr", rtl=True, space_after=3, line_spacing=1.1)
        add_bidi_text(bp1, mid, size_pt=11.5, bold=True, color=NAVY)
        bp2 = btf.add_paragraph()
        set_rtl_pPr(bp2, align="ctr", rtl=True, space_after=0, line_spacing=1.1)
        add_bidi_text(bp2, bot, size_pt=9.6, color=MUTED)

    add_notes(
        s2,
        "آنتن پچ میکروستریپ با تمام مزایای ساخت مسطح، چهار ضعف کلاسیک دارد: پهنای باند باریک، ابعاد بزرگ نصف طول موج، تک‌بانده بودن، و تشعشع هارمونیک‌های مرتبه بالاتر.\n"
        "نکته مهم این است که مقایسه مستقیم اعداد چهار مقاله با هم درست نیست، چون هرکدام در فرکانس و زیرلایه متفاوتی طراحی شده‌اند.\n"
        "بنابراین پروژه را دو‌مسیره طراحی کردیم: ابتدا در مسیر الف صحت روش‌شناسی [[ADS]] را روی خود مقالات اثبات می‌کنیم، سپس در مسیر ب هر چهار روش را روی یک پچ پایه مشترک در [[2.45 GHz]] مقایسه می‌کنیم."
    )

    # ------------------------------------------------------------------
    # SLIDE 3 — Equivalent Circuits & ADS Methodology
    # ------------------------------------------------------------------
    s3 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s3,
        "مدارهای معادل چهار روش و متدولوژی [[Keysight ADS 2027]]",
        "مدل‌سازی دقیق [[RFPro Momentum 2.5D]] و شبیه‌سازی مشترک مدار–میدان",
        "مبانی و روش‌شناسی",
        3,
    )

    add_picture_fit(s3, FIG / "circuits" / "equivalent_circuits_4methods.png", 0.45, 1.24, 7.65, 5.28)
    add_caption_bar(s3, 0.45, 6.56, 7.65, "مدارهای معادل [[RLC]] / خط انتقال برای هر چهار مکانیزم بارگذاری مسطح", size_pt=10.2)

    add_bullets_card(
        s3, 8.28, 1.24, 4.60, 5.56,
        "چهار استاندارد کلیدی شبیه‌سازی [[ADS 2027]]",
        [
            "زمین محدود [[cond2]] بدون [[Cover]] نامحدود: ثبت واقعی شکاف [[DGS]] و لوب پشتی با پین مرجع [[P1−]].",
            "حفره [[Anti-pad]] دوازده‌ضلعی در تغذیه پراب کواکسیال ([[A2, A3, A4]] و نسخه‌های [[Probe]]) برای جلوگیری از اتصال کوتاه پورت.",
            "پد پله‌ای ۱۲-راسی در پورت تفاضلی [[Port 2]] ([[A2, B4]]) جهت جلوگیری از ادغام لبه‌ها در [[MomEngine]] و تطابق [[0.00000 dB]] با مکمل [[Schur]].",
            "استخراج مستقل میدان دور [[single_only]] با کنترل زاویه فضایی [[Ω = 12.5584 sr]] (خطای [[< 0.07%]] نسبت به [[4π]]).",
            "استخراج جریان سطحی [[|J_surf|]] از فایل‌های [[proj.msh / proj.msf]] برای ساخت نقشه‌ها و انیمیشن‌های فازی.",
        ],
        accent=NAVY, font_size=11.0, fill_color=WHITE, heading_size=12.6,
    )

    add_notes(
        s3,
        "در سمت چپ، مدارهای معادل هر چهار روش دیده می‌شود: (الف) رزوناتورهای جفت‌شده در آنتن شیاردار پهنای باند، (ب) خازن‌های کوپلینگ بین‌نواری و اندوکتانس شنت [[Via]] در موج آهسته، (ج) مدار [[LC]] موازی میان‌نگذر در خط تغذیه برای [[H-DGS]]، و (د) امپدانس سری شیار و وارکتور در مرکز خط انتقال پچ.\n"
        "در سمت راست چهار نکته مهندسی مهم که در [[ADS 2027]] رعایت کردیم تا شبیه‌سازی‌ها کاملاً دقیق و عاری از خطای پورت باشند خلاصه شده است."
    )

    # ------------------------------------------------------------------
    # SLIDE 4 — Track A, Paper 1: Sung 2003 (H-DGS)
    # ------------------------------------------------------------------
    s4 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s4,
        "مقاله اول ([[A1]]): حذف هارمونیک با [[H-DGS]]",
        "بازتولید ساختار زمین معیوب [[H]]‌شکل زیر خط تغذیه روی [[RT/duroid 5880]] به ضخامت [[0.508 mm]]",
        "Track A  |  A1",
        4,
        citation="Y. J. Sung, M. Kim, & Y.-S. Kim, IEEE Antennas and Wireless Propagation Letters (AWPL), vol. 2, pp. 111–113, 2003.",
    )

    add_bullets_card(
        s4, 0.45, 1.20, 12.433, 1.32,
        "ایده کلیدی و نتایج اعتبارسنجی ([[L = W = 52 mm]]، نسخه تطبیق‌شده [[L_I = 15.0 mm]])",
        [
            "شکاف [[H]]‌شکل در زمین [[cond2]] یک فیلتر میان‌نگذر [[LC]] موازی می‌سازد که فرکانس‌های [[2f0]] و [[3f0]] را مسدود می‌کند.",
            "با تطبیق برش تغذیه، [[|S11(f0)|]] به [[−11.37 dB]] ([[f0 = 1.962 GHz]]) و تغییر بهره پایه تنها به [[0.003 dB]] رسید.",
        ],
        accent=TEAL, font_size=11.8, fill_color=WHITE, heading_size=12.4,
    )

    add_picture_fit(s4, FIG / "track_a" / "A1_matched_s11_comparison.png", 0.45, 2.70, 5.75, 3.85)
    add_caption_bar(s4, 0.45, 6.58, 5.75, "مقایسه [[|S11|]] پهن‌باند: [[A1_base_matched]] در برابر [[A1_dgs_matched]]")

    add_picture_fit(s4, FIG / "track_a" / "A1_matched_patterns_f0_2f0.png", 6.38, 2.70, 6.50, 3.85)
    add_caption_bar(s4, 6.38, 6.58, 6.50, "الگوهای [[E/H]] در [[f0]] (حفظ بهره) و [[2f0]] (سرکوب شدید تشعشع)")

    add_notes(
        s4,
        "اولین مقاله مسیر الف کار [[Sung, Kim & Kim]] در سال [[2003]] است. با حک کردن یک شکاف [[H]]‌شکل روی زمین محدود [[cond2]] زیر خط تغذیه، یک مدار میان‌نگذر موازی ایجاد می‌شود.\n"
        "همان‌طور که در نمودار [[S11]] و الگوها می‌بینید، فرکانس پایه [[f0]] عملاً دست‌نخورده می‌ماند و بهره تغییر نامحسوس [[0.003 dB]] دارد، اما در هارمونیک دوم بازتاب به نزدیکی [[0 dB]] می‌رود و الگوی تشعشع به شدت سرکوب می‌شود."
    )

    # ------------------------------------------------------------------
    # SLIDE 5 — Track A, Paper 1 Animation
    # ------------------------------------------------------------------
    s5 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s5,
        "انیمیشن زنده [[A1]]: مسدودسازی هارمونیک دوم در [[3.797 GHz]]",
        "مقایسه جریان سطحی لحظه‌ای [[|J_inst(x,y,t)|]] روی مقیاس رنگ کاملاً یکسان ([[36]] فریم چرخه کامل [[RF]])",
        "Track A  |  انیمیشن ۱",
        5,
        citation="Animation extracted directly from Momentum proj.msh / proj.msf complex currents (A1_matched @ 2f0 = 3.797 GHz).",
        badge_color=AMBER,
    )

    add_picture_fit(s5, FIG / "animations" / "anim_01_hdgs_2f0_blocking.gif", 0.45, 1.22, 12.433, 4.18)

    kpis_5 = [
        ("17.85 dB", "سرکوب توان تشعشعی [[2f0]]", "[[P_rad]] کل تمام‌فضا", TEAL),
        ("19.70 dB", "سرکوب پیک صفحه [[E]]", "در هارمونیک دوم", NAVY),
        ("24.06 dB", "افت جریان سطحی [[|J_surf|]]", "روی بدنه پچ ([[p98]])", AMBER),
        ("0.003 dB", "تغییر بهره در [[f0]]", "[[5.92 dBi]] حفظ کامل", TEAL_DARK),
    ]
    kw, kgap = 2.94, 0.224
    for idx, (val, lbl, sub, col) in enumerate(kpis_5):
        kx = 12.883 - (idx + 1) * kw - idx * kgap
        add_kpi_card(s5, kx, 5.56, kw, 1.32, val, lbl, sub, accent=col, val_size=21)

    add_notes(
        s5,
        "این انیمیشن ۳۶ فریمی مستقیماً از جریان‌های مختلط خروجی [[Momentum]] تولید شده و یک سیکل کامل [[RF]] را در فرکانس هارمونیک دوم نمایش می‌دهد.\n"
        "در سمت چپ (آنتن پایه)، موج ایستاده [[TM02]] تمام بدنه پچ را روشن می‌کند. در سمت راست، انرژی هارمونیک دوم از خط تغذیه وارد می‌شود و دقیقاً روی محل خط‌چین شکاف [[H-DGS]] متوقف می‌گردد، به‌طوری‌که بدنه پچ کاملاً تاریک می‌ماند ([[24.06 dB]] افت جریان)."
    )

    # ------------------------------------------------------------------
    # SLIDE 6 — Track A, Paper 2: Khidre 2015 (Varactor Slot)
    # ------------------------------------------------------------------
    s6 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s6,
        "مقاله دوم ([[A2]]): آنتن دوباند تنظیم‌پذیر با وارکتور",
        "مدل [[Wheeler]] و شبیه‌سازی مشترک [[EM-Circuit Co-Simulation]] در [[hpeesofsim]] ([[C = 0.50 pF]])",
        "Track A  |  A2",
        6,
        citation="A. Khidre, F. Yang, & A. Z. Elsherbeni, IEEE Trans. Antennas Propag., vol. 63, no. 2, pp. 755–760, Feb. 2015.",
    )

    add_bullets_card(
        s6, 0.45, 1.20, 12.433, 1.32,
        "ساختار و روش اعتبارسنجی دو‌سطحی (پچ [[38 × 38 mm]]، [[RT/duroid 5880]] با [[h = 3.175 mm]])",
        [
            "شیار عرضی مرکزی ([[20 × 0.5 mm]]) با پورت داخلی [[Port 2]] برش خورده و با مدل [[hpeesofsim]] در دو سطح ایده‌آل ([[Tier 1]]) و پارازیتی ([[Tier 2: Rs = 1.2 Ω, Lp = 0.45 nH]]) جاروب شد.",
            "در [[C = 0.50 pF]] فرکانس‌های [[2.276 / 3.926 GHz]] با خطای تنها [[+0.04% / −0.61%]] نسبت به [[HFSS]] به‌دست آمد.",
        ],
        accent=TEAL, font_size=11.6, fill_color=WHITE, heading_size=12.4,
    )

    add_picture_fit(s6, FIG / "track_a" / "A2_cosim_s11_C0p50pF.png", 0.45, 2.70, 5.75, 3.85)
    add_caption_bar(s6, 0.45, 6.58, 5.75, "مقایسه [[|S11|]] پایه، [[Tier 1]] ایده‌آل و [[Tier 2]] واقعی")

    add_picture_fit(s6, FIG / "track_a" / "A2_patterns_C0p50pF_f1_f2.png", 6.38, 2.70, 6.50, 3.85)
    add_caption_bar(s6, 6.38, 6.58, 6.50, "الگوهای [[E/H]] در [[f1]] و [[f2]] (هر دو مد [[TM01]] هم‌سو)")

    add_notes(
        s6,
        "دومین مقاله متعلق به [[Khidre]] و همکاران ([[2015]]) است. با ایجاد یک شیار باریک در مرکز پچ و قرار دادن خازن یا وارکتور روی آن، آنتن از حالت تک‌بانده [[2.45 GHz]] به حالت دوباند تنظیم‌پذیر با هر دو باند در مد پهن‌سو [[TM01]] تبدیل می‌شود.\n"
        "استخراج دوپورتی [[EM]] و شبیه‌سازی مشترک در [[hpeesofsim]] خطای زیر [[0.65%]] نسبت به [[HFSS]] را نشان می‌دهد."
    )

    # ------------------------------------------------------------------
    # SLIDE 7 — Track A, Paper 2 Animation 1 (Live Sweep)
    # ------------------------------------------------------------------
    s7 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s7,
        "انیمیشن زنده [[A2]]: تنظیم‌پذیری الکترونیکی پیوسته فرکانس",
        "جاروب تحلیلی دقیق مکمل [[Schur]] روی [[A2_slot_em_em2p.s2p]] برای [[C = 0.31 → 0.74 pF]] ([[60]] فریم)",
        "Track A  |  انیمیشن ۲",
        7,
        citation="Analytical Schur-complement sweep directly from cached ADS 2-port Touchstone data (zero EM re-runs).",
        badge_color=AMBER,
    )

    add_picture_fit(s7, FIG / "animations" / "anim_02_varactor_live_sweep.gif", 0.45, 1.22, 12.433, 4.18)

    kpis_7 = [
        ("+0.04% / −0.61%", "خطای [[f1 / f2]] نسبت به [[HFSS]]", "در نقطه مرجع [[C = 0.50 pF]]", NAVY),
        ("1.54 – 1.95×", "نسبت تنظیم [[f2/f1]] ایده‌آل", "[[Tier 1]] (ناحیه اول)", TEAL),
        ("1.47 – 1.90×", "نسبت تنظیم [[f2/f1]] واقعی", "[[Tier 2]] با [[Rs, Lp]]", AMBER),
    ]
    kw3, kg3 = 3.98, 0.246
    for idx, (val, lbl, sub, col) in enumerate(kpis_7):
        kx = 12.883 - (idx + 1) * kw3 - idx * kg3
        add_kpi_card(s7, kx, 5.56, kw3, 1.32, val, lbl, sub, accent=col, val_size=21)

    add_notes(
        s7,
        "این انیمیشن بدون هیچ اجرای مجدد [[EM]] و صرفاً با حل تحلیلی مکمل [[Schur]] از فایل [[S2P]] ساخته شده است.\n"
        "همان‌طور که مشاهده می‌کنید، با تغییر ظرفیت وارکتور از [[0.31]] تا [[0.74 pF]]، فرکانس پایین [[f1]] در حوالی [[2.27 GHz]] تقریباً ثابت می‌ماند در حالی‌که فرکانس بالا [[f2]] به‌صورت پیوسته و روان بازه [[3.4]] تا [[4.5 GHz]] را جاروب می‌کند."
    )

    # ------------------------------------------------------------------
    # SLIDE 8 — Track A, Paper 2 Animation 2 (Dual-Mode Currents & Trade-off)
    # ------------------------------------------------------------------
    s8 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s8,
        "انیمیشن زنده [[A2]]: مکانیزم دو‌باند و منشأ افت بهره [[I²Rs]]",
        "سوپرپوزیشن مختلط [[J_loaded = a1·J1 + a2·J2]] در [[C = 0.50 pF]] برای مقایسه مسیر جریان در [[f1]] و [[f2]]",
        "Track A  |  انیمیشن ۳",
        8,
        citation="Complex port-excitation superposition verified at 0.00000 dB error against direct RFPro SeriesRLC simulation.",
        badge_color=AMBER,
    )

    add_picture_fit(s8, FIG / "animations" / "anim_03_varactor_f1_vs_f2_currents.gif", 0.45, 1.22, 12.433, 4.18)

    # 3 crisp takeaway cards
    cards_8 = [
        ("حالت اول ([[f1 = 2.276 GHz]])", "جریان‌ها نوک‌های بالا و پایین شیار را دور می‌زنند؛ مسیر بلندتر ⇒ [[f1 < f0]] و تلفات ناچیز خازن.", TEAL),
        ("حالت دوم ([[f2 = 3.926 GHz]])", "جریان شدید مستقیماً از پل خازنی مرکزی عبور می‌کند؛ امپدانس خازنی ⇒ [[f2 > f0]] و تمرکز [[I²Rs]].", AMBER),
        ("بازتولید دقیق افت بهره واقعی", "در [[Tier 2]] ([[Rs = 1.2 Ω]]): بهره [[f2]] از [[6.96]] به [[5.16 dBi]] و [[η_rad]] از [[83.7%]] به [[63.5%]] می‌افتد.", NAVY),
    ]
    for idx, (hdr, body, col) in enumerate(cards_8):
        cx = 12.883 - (idx + 1) * kw3 - idx * kg3
        add_box(s8, Inches(cx), Inches(5.56), Inches(kw3), Inches(1.32), fill_color=WHITE, border_color=BORDER, border_pt=0.85, rounded=True, adj=0.06)
        add_box(s8, Inches(cx), Inches(5.56), Inches(kw3), Inches(0.07), fill_color=col, border_color=None, rounded=False)
        ctf = add_textbox(s8, Inches(cx + 0.12), Inches(5.68), Inches(kw3 - 0.24), Inches(1.12), anchor=MSO_ANCHOR.MIDDLE)
        p1 = ctf.paragraphs[0]
        set_rtl_pPr(p1, align="r", rtl=True, space_after=4, line_spacing=1.12)
        add_bidi_text(p1, hdr, size_pt=11.4, bold=True, color=col)
        p2 = ctf.add_paragraph()
        set_rtl_pPr(p2, align="r", rtl=True, space_after=0, line_spacing=1.2)
        add_bidi_text(p2, body, size_pt=10.2, color=SLATE)

    add_notes(
        s8,
        "این انیمیشن پاسخ بسیار زیبایی به یک سؤال کلیدی طراحی می‌دهد: چرا در مقاله [[Khidre]] بهره باند دوم حدود [[2 dB]] کمتر از باند اول است؟\n"
        "در سمت چپ ([[f1]]) جریان‌ها اطراف شیار می‌چرخند و سهم خازن کوچک است. در سمت راست ([[f2]]) تمام جریان از گلوگاه باریک وسط یعنی مقاومت سری وارکتور عبور می‌کند؛ بنابراین تلفات [[I²Rs]] راندمان تشعشعی باند بالا را به شدت کاهش می‌دهد."
    )

    # ------------------------------------------------------------------
    # SLIDE 9 — Track A, Paper 3: Sze & Wong 2000 (Slot BW)
    # ------------------------------------------------------------------
    s9 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s9,
        "مقاله سوم ([[A3]]): افزایش پهنای باند با شیارهای قائمه و [[U]] اصلاح‌شده",
        "بازتولید نسخه [[Rogers RO3003]] ([[Fig. 5]]): ادغام مدهای [[TM10]] و [[TMδ0]] در [[h = 1.524 mm]]",
        "Track A  |  A3",
        9,
        citation="J.-Y. Sze & K.-L. Wong, IEEE Trans. Antennas Propag., vol. 48, no. 8, pp. 1149–1152, Aug. 2000.",
    )

    add_bullets_card(
        s9, 0.45, 1.20, 12.433, 1.32,
        "جهت‌گیری صحیح شیار [[U]] اصلاح‌شده و نتایج ادغام پیوسته زیر [[−10 dB]]",
        [
            "شیارهای قائمه کناری ([[l1 = 10.4, l2 = 33.9 mm]]) مد [[TMδ0]] را نزدیک به [[TM10]] می‌آورند؛ شیار [[U]] (باز رو به مرکز، بسته در لبه بیرونی) آن دو را هم‌تراز می‌کند.",
            "پهنای باند پیوسته زیر [[−10 dB]] به [[46.73 MHz]] ([[2.04%]]) معادل [[2.13×]] آنتن پایه با زین [[−12.16 dB]] و پیک بهره [[5.61 dBi]] رسید.",
        ],
        accent=TEAL, font_size=11.6, fill_color=WHITE, heading_size=12.4,
    )

    add_picture_fit(s9, FIG / "track_a" / "A3_s11_comparison.png", 0.45, 2.70, 5.75, 3.85)
    add_caption_bar(s9, 0.45, 6.58, 5.75, "مقایسه [[|S11|]]: [[A3_base]] ([[21.9 MHz]]) در برابر [[A3_slotted]] ([[46.7 MHz]])")

    add_picture_fit(s9, FIG / "track_a" / "A3_gain_and_patterns.png", 6.38, 2.70, 6.50, 3.85)
    add_caption_bar(s9, 6.38, 6.58, 6.50, "منحنی بهره در کل پهنای باند [[−10 dB]] و الگوهای [[E/H]] دو مد")

    add_notes(
        s9,
        "در مقاله [[Sze & Wong (2000)]] بدون افزایش ضخامت زیرلایه، پهنای باند بیش از دو برابر شده است. نکته حیاتی هندسه این بود که دهانه شیار [[U]] اصلاح‌شده به سمت مرکز پچ باز است و ضلع بسته آن در نزدیکی لبه تشعشعی بیرونی قرار می‌گیرد.\n"
        "نتیجه نهایی ما ادغام کامل دو مد با سطح زین [[−12.16 dB]] و پهنای باند [[46.73 MHz]] یعنی [[2.13]] برابر آنتن پایه است که کاملاً هم‌خوان با عدد [[2.2]] برابر مقاله می‌باشد."
    )

    # ------------------------------------------------------------------
    # SLIDE 10 — Track A, Paper 3 Animation
    # ------------------------------------------------------------------
    s10 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s10,
        "انیمیشن زنده [[A3]]: حفظ پلاریزاسیون هم‌سو در دو مد ادغام‌شده",
        "مقایسه هم‌زمان فاز جریان سطحی در [[TM10 (2.278 GHz)]] و [[TMδ0 (2.306 GHz)]] روی [[A3_slotted]]",
        "Track A  |  انیمیشن ۴",
        10,
        citation="Animation extracted directly from locked A3_slotted Momentum complex currents (2.13× BW enhancement).",
        badge_color=AMBER,
    )

    add_picture_fit(s10, FIG / "animations" / "anim_05_slot_bw_dual_modes.gif", 0.45, 1.22, 12.433, 4.18)

    kpis_10 = [
        ("46.73 MHz", "پهنای باند پیوسته [[−10 dB]]", "در برابر [[21.93 MHz]] پایه", NAVY),
        ("2.13×", "ضریب افزایش پهنای باند", "هدف مقاله: [[2.2×]]", TEAL),
        ("−12.16 dB", "سطح زین بین دو مد", "ادغام واقعی زیر [[−10 dB]]", AMBER),
        ("5.61 dBi", "پیک بهره تشعشعی", "هدف مقاله: [[~5.3 dBi]]", TEAL_DARK),
    ]
    for idx, (val, lbl, sub, col) in enumerate(kpis_10):
        kx = 12.883 - (idx + 1) * kw - idx * kgap
        add_kpi_card(s10, kx, 5.56, kw, 1.32, val, lbl, sub, accent=col, val_size=21)

    add_notes(
        s10,
        "داشتن دو رزونانس نزدیک به هم به‌تنهایی برای آنتن پهن‌باند کافی نیست؛ هر دو مد باید جهت پلاریزاسیون خطی یکسانی داشته باشند تا الگوی تشعشع در کل باند ثابت بماند.\n"
        "این انیمیشن نشان می‌دهد در سمت چپ مد [[TM10]] عمدتاً روی نوارهای کناری و در سمت راست مد [[TMδ0]] با تعامل قوی حول پله شیار [[U]] تشدید می‌شود، اما بردارهای جریان در هر دو مد دقیقاً هم‌جهت و پهن‌سو باقی می‌مانند."
    )

    # ------------------------------------------------------------------
    # SLIDE 11 — Track A, Paper 4: Nguyen-Huy 2026 (Via + Gap Slow-Wave)
    # ------------------------------------------------------------------
    s11 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s11,
        "مقاله چهارم ([[A4]]): کوچک‌سازی موج آهسته و [[X-pol]] فوق‌پایین",
        "روند تکاملی ۴ مرحله‌ای ([[Ant #1 → Ant #4]]) با ۵ نوار، شکاف [[0.14 mm]] و ۴ پین اتصال کوتاه",
        "Track A  |  A4",
        11,
        citation="H. Nguyen-Huy et al., PLoS One, vol. 21, no. 2, p. e0341549, Feb. 2026 (Taconic RF-35, h = 1.52 mm).",
    )

    add_bullets_card(
        s11, 0.45, 1.20, 12.433, 1.32,
        "اثبات ۴ مرحله‌ای تکامل روی طول ثابت [[L = 9.8 mm]] و زمین فشرده [[30 × 30 mm]]",
        [
            "[[Ant #2]] (صرفاً شکاف بدون [[Via]]) فرکانس را کاهش نمی‌دهد؛ افزودن ۴ [[Via]] در [[Ant #3]] جهش اصلی به [[~5.0 GHz]] را می‌سازد.",
            "در [[Ant #4]] (۵ نوار + ۴ [[Via]]): کاهش فرکانس [[−39.6%]] در نسخه دقیق و [[−38.4%]] (مساحت معادل [[−62.0%]]، [[G = 5.69 dBi]]، [[X-pol < −40.9 dB]]) در نسخه تطبیق‌شده.",
        ],
        accent=TEAL, font_size=11.5, fill_color=WHITE, heading_size=12.4,
    )

    add_picture_fit(s11, FIG / "track_a" / "A4_matched_evolution_s11.png", 0.45, 2.70, 5.75, 3.85)
    add_caption_bar(s11, 0.45, 6.58, 5.75, "منحنی [[|S11|]] تکامل ۴ مرحله‌ای از [[7.62]] تا [[4.70 GHz]]")

    add_picture_fit(s11, FIG / "track_a" / "A4_matched_ant4_patterns_copol_xpol.png", 6.38, 2.70, 6.50, 3.85)
    add_caption_bar(s11, 6.38, 6.58, 6.50, "الگوهای [[Co-pol]] و [[X-pol]] آنتن [[Ant #4]] ([[X-pol < −40.9 dB]])")

    add_notes(
        s11,
        "چهارمین مقاله مسیر الف از [[PLoS One (2026)]] است که یک آنتن فوق‌فشرده با پلاریزاسیون متقاطع کمتر از [[−40 dB]] برای [[5G IoT]] معرفی می‌کند.\n"
        "جالب‌ترین نکته فیزیکی آن است که برش شکاف‌های عرضی به تنهایی هیچ کوچک‌سازی ایجاد نمی‌کند؛ بلکه افزودن چهار [[Via]] کناری است که فاز نوارهای میانی را قفل می‌کند و فرکانس تشدید را نزدیک به [[40%]] پایین می‌آورد."
    )

    # ------------------------------------------------------------------
    # SLIDE 12 — Track A, Paper 4 Animation
    # ------------------------------------------------------------------
    s12 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s12,
        "انیمیشن زنده [[A4]]: فعال‌سازی موج آهسته توسط ۴ پین [[Via]]",
        "مقایسه [[Ant #2]] (بدون [[Via]] در [[8.25 GHz]]) در برابر [[Ant #4]] (۵ نوار + ۴ [[Via]] در [[4.70 GHz]])",
        "Track A  |  انیمیشن ۵",
        12,
        citation="Animation extracted directly from Momentum proj.msh / proj.msf complex currents (A4_ant2 vs A4_ant4_matched).",
        badge_color=AMBER,
    )

    add_picture_fit(s12, FIG / "animations" / "anim_04_slowwave_vias_activation.gif", 0.45, 1.22, 12.433, 4.18)

    kpis_12 = [
        ("−38.4% / −39.6%", "کاهش فرکانس تشدید", "تطبیق‌شده / دقیق (هدف [[−40%]])", NAVY),
        ("62.0%", "کاهش مساحت معادل", "روی [[L = 9.8 mm]] ثابت", TEAL),
        ("< −40.9 dB", "سطح [[X-pol]] صفحات [[E/H]]", "[[−40.9]] و [[−41.5 dB]]", AMBER),
        ("5.69 dBi", "بهره واقعی [[Ant #4]]", "با [[BW = 37.2 MHz]]", TEAL_DARK),
    ]
    for idx, (val, lbl, sub, col) in enumerate(kpis_12):
        kx = 12.883 - (idx + 1) * kw - idx * kgap
        add_kpi_card(s12, kx, 5.56, kw, 1.32, val, lbl, sub, accent=col, val_size=19.5)

    add_notes(
        s12,
        "این انیمیشن نقش جادویی ۴ [[Via]] اتصال کوتاه را کاملاً بصری اثبات می‌کند.\n"
        "در سمت چپ ([[Ant #2]] بدون [[Via]])، نوارهای کناری کاملاً خاموش و بی‌اثر هستند و تنها نوار میانی تشدید می‌کند. در سمت راست، پس از اضافه شدن ۴ [[Via]]، تمام ۴ شکاف کوپل‌شده با جریان‌های شدید، متقارن و هم‌فاز روشن می‌شوند که هم سرعت فاز را کم می‌کند و هم پلاریزاسیون متقاطع را به زیر [[−40.9 dB]] می‌رساند."
    )

    # ------------------------------------------------------------------
    # SLIDE 13 — Track A Validation Summary Table
    # ------------------------------------------------------------------
    s13 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s13,
        "جمع‌بندی اعتبارسنجی مسیر اول ([[Track A: A1–A4]])",
        "مقایسه کمی اهداف مقالات مرجع با نتایج [[Keysight ADS 2027 Momentum]] و [[hpeesofsim]]",
        "Track A  |  خلاصه",
        13,
    )

    cols, rows = 7, 6
    tbl_shape = s13.shapes.add_table(rows, cols, Inches(0.45), Inches(1.28), Inches(12.433), Inches(4.55))
    tbl = tbl_shape.table
    set_table_rtl(tbl)
    col_widths = [1.55, 1.80, 1.65, 1.85, 1.50, 1.45, 2.633]
    for i, cw in enumerate(col_widths):
        tbl.columns[i].width = Inches(cw)

    headers = [
        "مقاله / شناسه",
        "مکانیزم بارگذاری",
        "هدف مقاله [[(GHz)]]",
        "خروجی [[ADS]] بارگذاری‌شده",
        "بهره واقعی [[(dBi)]]",
        "[[X-pol E/H (dB)]]",
        "شاخص کلیدی محقق‌شده",
    ]
    for c, h in enumerate(headers):
        populate_cell(tbl.cell(0, c), h, is_ltr=False, size_pt=10.5, bold=True, color=WHITE, bg=NAVY, align="ctr")

    data_a = [
        ("[[A1_matched]]\n[[Sung 2003]]", "[[H-DGS]] زیر خط تغذیه", "1.820", "1.962 GHz\n(|S11| −11.4 dB)", "5.92\n(ΔG = 0.003)", "−64.1 / −37.4", "سرکوب [[2f0]]: [[17.85]] توان / [[19.70]] پیک [[E]] / [[24.1 dB]] جریان"),
        ("[[A2_T1]]\n[[Khidre 2015]]", "شیار + وارکتور (ایده‌آل)", "2.275 / 3.950", "2.276 / 3.926 GHz\n(C = 0.50 pF)", "7.07 / 6.10", "−60.1 / −28.7", "خطای [[+0.04% / −0.61%]]\n[[f2/f1 = 1.54–1.95×]]"),
        ("[[A2_T2]]\n[[Khidre 2015]]", "شیار + وارکتور (پارازیتی)", "2.275 / 3.950", "2.274 / 3.758 GHz\n(Rs 1.2 Ω, Lp 0.45 nH)", "6.96 / 5.16", "−59.7 / −28.4", "بازتولید دقیق افت بهره [[I²Rs]] در [[f2]] ([[~7 / ~5 dBi]])"),
        ("[[A3_slotted]]\n[[Sze 2000]]", "شیار قائمه + [[U]] اصلاح‌شده", "2.224\n(BW 53 MHz)", "2.278 / 2.306 GHz\n(saddle −12.16 dB)", "peak 5.61", "−51.0 / −40.3", "[[BW = 46.73 MHz (2.04%)]] معادل [[2.13×]] پایه"),
        ("[[A4_matched]]\n[[Nguyen-Huy 2026]]", "۵ نوار + شکاف + ۴ [[Via]]", "4.500", "4.698 GHz\n(|S11| −22.6 dB)", "5.69\n(BW 37.2 MHz)", "−40.9 / −41.5", "[[Δf = −38.4%]] (دقیق [[−39.6%]])، مساحت [[−62.0%]]"),
    ]
    for r_idx, row in enumerate(data_a, start=1):
        bg = TINT_BLUE if r_idx % 2 == 1 else WHITE
        for c_idx, val in enumerate(row):
            is_ltr = c_idx in (2, 3, 4, 5)
            populate_cell(
                tbl.cell(r_idx, c_idx),
                val,
                is_ltr=is_ltr,
                size_pt=9.6,
                bold=(c_idx == 0),
                color=(NAVY if c_idx == 0 else SLATE),
                bg=bg,
                align="ctr",
            )

    # Bottom insight banner
    add_box(s13, Inches(0.45), Inches(6.02), Inches(12.433), Inches(0.76), fill_color=TINT_TEAL, border_color=TEAL, border_pt=1.0, rounded=True, adj=0.08)
    btf = add_textbox(s13, Inches(0.65), Inches(6.06), Inches(12.033), Inches(0.68), anchor=MSO_ANCHOR.MIDDLE)
    bp = btf.paragraphs[0]
    set_rtl_pPr(bp, align="ctr", rtl=True, space_after=0, line_spacing=1.18)
    add_bidi_text(bp, "نتیجه دروازه [[Track A]]: هر چهار مقاله مرجع از نظر فرکانس، شاخص بهبود، الگوهای تشعشعی و فیزیک جریان سطحی در [[Keysight ADS 2027]] با دقت بالا تأیید شدند — اکنون بستر علمی برای مقایسه منصفانه [[Track B]] آماده است.", size_pt=11.4, bold=True, color=NAVY)

    add_notes(
        s13,
        "این جدول جمع‌بندی تمام چهار مقاله مسیر الف است. همه شاخص‌های کلیدی اعم از فرکانس تشدید، سرکوب هارمونیک، نسبت تنظیم‌پذیری، افزایش پهنای باند، کوچک‌سازی و پلاریزاسیون متقاطع در [[ADS 2027]] با خطای ناچیز بازتولید شده‌اند.\n"
        "این مرحله به ما اطمینان کامل داد که مدل‌سازی زمین محدود، [[Anti-pad]]، پورت تفاضلی و شبیه‌سازی مشترک [[hpeesofsim]] کاملاً قابل اعتماد هستند."
    )

    # ------------------------------------------------------------------
    # SLIDE 14 — Track B: Unified Baseline B0_base @ 2.45 GHz
    # ------------------------------------------------------------------
    s14 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s14,
        "مسیر دوم ([[Track B]]): بیسلاین واحد [[B0_base]] در [[2.45 GHz]]",
        "ایجاد زمین بازی یکسان برای مقایسه علمی و منصفانه هر چهار مکانیزم بارگذاری",
        "Track B  |  B0",
        14,
    )

    # Top specs card
    add_box(s14, Inches(0.45), Inches(1.18), Inches(12.433), Inches(1.15), fill_color=WHITE, border_color=NAVY, border_pt=0.9, rounded=True, adj=0.06)
    kpis_b0 = [
        ("2.4538 GHz", "فرکانس تشدید [[f0]]", "[[|S11| = −32.24 dB]]", NAVY),
        ("33.98 MHz", "پهنای باند زیر منفی [[10 dB]]", "معادل [[1.39%]]", TEAL),
        ("7.67 dBi", "بهره واقعی ([[exact FF]])", "[[η_rad = 93.0% | F/B = 22.6 dB]]", AMBER),
        ("4.658 GHz", "هارمونیک دوم [[2f0]]", "مرجع سنجش [[B3]]", RED_ACC),
    ]
    b0w, b0g = 2.95, 0.14
    for idx, (val, lbl, sub, col) in enumerate(kpis_b0):
        kx = 12.74 - (idx + 1) * b0w - idx * b0g
        add_kpi_card(s14, kx, 1.25, b0w, 1.00, val, lbl, sub, accent=col, bg_color=TINT_SLATE, val_size=16.5)

    add_picture_fit(s14, FIG / "geom_checks" / "geom_check_B0_base.png", 0.45, 2.52, 5.45, 3.82)
    add_caption_bar(s14, 0.45, 6.38, 5.45, "هندسه قفل‌شده [[B0_base]]: پچ [[48.40 × 40.97 mm]]، زمین [[90 × 90 mm]]")

    add_picture_fit(s14, FIG / "track_b" / "B0_base_s11_broadband.png", 6.10, 2.52, 6.78, 3.82)
    add_caption_bar(s14, 6.10, 6.38, 6.78, "پاسخ پهن‌باند [[1.2–8.0 GHz]] با ثبت [[f0]]، [[2f0 = 4.658 GHz]] و [[3f0 = 7.095 GHz]]")

    add_box(s14, Inches(0.45), Inches(6.66), Inches(12.433), Inches(0.31), fill_color=TINT_BLUE, border_color=None, rounded=False)
    stf = add_textbox(s14, Inches(0.55), Inches(6.66), Inches(12.233), Inches(0.31), anchor=MSO_ANCHOR.MIDDLE)
    sp = stf.paragraphs[0]
    set_rtl_pPr(sp, align="ctr", rtl=True, space_after=0)
    add_bidi_text(sp, "زیرلایه مشترک کل [[Track B]]: [[Rogers RT/duroid 5880 (εr = 2.2, h = 1.575 mm, tan δ = 0.0009)]]  |  تغذیه [[50 Ω]]: [[Wf = 4.80 mm, gi = 1.00 mm, LI = 13.44 mm]]", size_pt=9.6, bold=True, color=NAVY)

    add_notes(
        s14,
        "در مسیر دوم، دیگر اجازه ندادیم زیرلایه یا ابعاد زمین تغییر کند. یک پچ پایه واحد در باند پرکاربرد [[2.45 GHz]] با [[RT/duroid 5880]] به ضخامت [[1.575 mm]] و زمین محدود [[90 × 90 mm]] کالیبره و قفل کردیم.\n"
        "همه بهبودهای [[B1]] تا [[B4]] دقیقاً روی همین قاب بیرونی [[48.40 × 40.97 mm]] اجرا شدند. نکته جالب این است که هارمونیک دوم واقعی [[B0_base]] در [[4.658 GHz]] قرار دارد، نه [[4.90 GHz]]."
    )

    # ------------------------------------------------------------------
    # SLIDE 15 — Track B: Progressive 2x2 Comparison B0 vs B1-B4
    # ------------------------------------------------------------------
    s15 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s15,
        "مقایسه پیش‌رونده [[Track B]]: [[B0_base]] در برابر [[B1]] تا [[B4]]",
        "اعمال هر چهار مکانیزم بارگذاری روی ابعاد ثابت [[48.40 × 40.97 mm]] با تغذیه [[Inset TML]]",
        "Track B  |  B1–B4",
        15,
    )

    add_picture_fit(s15, FIG / "track_b" / "master_B0_to_B4_s11_comparison.png", 0.45, 1.24, 7.65, 5.26)
    add_caption_bar(s15, 0.45, 6.54, 7.65, "مقایسه [[2×2]] منحنی [[|S11|]]: هر روش در برابر [[B0_base]]")

    # 4 compact stacked achievement cards on right
    b_cards = [
        ("[[B1_slot_bw]]  |  شیار قائمه + [[U]]", "جذب مد دوم رخ داد، اما راکتانس برش [[Inset]] زین را در [[−2.06 dB]] قفل کرد ([[BW = 28.7 MHz, 0.85×]]).", RGBColor(0x25, 0x63, 0xEB)),
        ("[[B2_via_gap_mini]]  |  موج آهسته + ۴ [[Via]]", "کاهش [[−29.5%]] فرکانس ([[1.730 GHz]])، مساحت [[−50.3%]]، بهره [[6.04 dBi]] و [[η_rad = 83.4%]].", RGBColor(0x7C, 0x3A, 0xED)),
        ("[[B3_h_dgs]]  |  [[H-DGS]] زیر برش داخلی", "تضعیف [[13.76 dB]] پیک صفحه [[E]] و [[10.57 dB]] توان [[2f0]] با افت بهره تنها [[0.04 dB]] ([[Δf0 = +0.27%]]).", TEAL),
        ("[[B4_varactor]]  |  وارکتور [[C = 0.60 pF]]", "تنظیم یکنوای [[1.34–1.79×]]؛ افت بهره [[I²Rs]] در [[f2]] از [[7.71]] به [[5.62 dBi]] ([[η_rad: 91→50%]]).", AMBER),
    ]
    cy0, ch, cgap = 1.24, 1.22, 0.16
    for idx, (hdr, body, col) in enumerate(b_cards):
        cy = cy0 + idx * (ch + cgap)
        add_box(s15, Inches(8.28), Inches(cy), Inches(4.60), Inches(ch), fill_color=WHITE, border_color=BORDER, border_pt=0.8, rounded=True, adj=0.06)
        add_box(s15, Inches(8.28 + 4.515), Inches(cy + 0.08), Inches(0.085), Inches(ch - 0.16), fill_color=col, border_color=None, rounded=False)
        ctf = add_textbox(s15, Inches(8.38), Inches(cy + 0.08), Inches(4.32), Inches(ch - 0.16), anchor=MSO_ANCHOR.MIDDLE)
        p1 = ctf.paragraphs[0]
        set_rtl_pPr(p1, align="r", rtl=True, space_after=4, line_spacing=1.12)
        add_bidi_text(p1, hdr, size_pt=11.0, bold=True, color=col)
        p2 = ctf.add_paragraph()
        set_rtl_pPr(p2, align="r", rtl=True, space_after=0, line_spacing=1.2)
        add_bidi_text(p2, body, size_pt=9.8, color=SLATE)

    add_notes(
        s15,
        "این اسلاید مقایسه دو در دو هر چهار روش بارگذاری در برابر بیسلاین واحد [[B0_base]] است.\n"
        "[[B2]] و [[B3]] مستقیماً با تغذیه [[Inset]] به نتایج بسیار خوبی رسیدند: [[B2]] مساحت معادل را نصف کرد و [[B3]] هارمونیک دوم را حدود [[13.8 dB]] سرکوب نمود.\n"
        "اما برای [[B1]] و [[B4]] به یک یافته بسیار مهم برخوردیم: خود برش [[Inset]] در ساختار چندمدی یک راکتانس سلفی مزاحم وارد می‌کند که در اسلاید ۱۷ آن را با تغذیه پراب بررسی و حل کردیم."
    )

    # ------------------------------------------------------------------
    # SLIDE 16 — Track B: Unified Overlay & Pattern Preservation
    # ------------------------------------------------------------------
    s16 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s16,
        "هم‌پوشانی کلان [[|S11|]] و حفظ الگوی تشعشعی [[TM01]]",
        "مقایسه یکپارچه تمام طراحی‌های [[Track B]] در بازه [[1.2–6.0 GHz]] و صفحات اصلی [[E]] و [[H]]",
        "Track B  |  الگوها",
        16,
    )

    add_picture_fit(s16, FIG / "track_b" / "master_B0_to_B4_s11_overlay.png", 0.45, 1.24, 6.08, 4.72)
    add_caption_bar(s16, 0.45, 6.02, 6.08, "هم‌پوشانی [[|S11|]] یکپارچه در بازه [[1.2–6.0 GHz]]")

    add_picture_fit(s16, FIG / "track_b" / "master_B0_to_B4_patterns_overlay.png", 6.75, 1.24, 6.13, 4.72)
    add_caption_bar(s16, 6.75, 6.02, 6.13, "الگوهای نرمال‌شده [[Co-pol]] صفحات [[E (φ=90°)]] و [[H (φ=0°)]]")

    add_box(s16, Inches(0.45), Inches(6.38), Inches(12.433), Inches(0.54), fill_color=TINT_TEAL, border_color=TEAL, border_pt=0.9, rounded=True, adj=0.10)
    btf = add_textbox(s16, Inches(0.60), Inches(6.40), Inches(12.133), Inches(0.50), anchor=MSO_ANCHOR.MIDDLE)
    bp = btf.paragraphs[0]
    set_rtl_pPr(bp, align="ctr", rtl=True, space_after=0)
    add_bidi_text(bp, "یافته کلیدی: تمام روش‌های [[B1–B4]] الگوی تشعشعی پهن‌سو [[TM01]] را حفظ می‌کنند — بیشترین افت [[F/B]] متعلق به [[B2]] ([[9.5 dB]]) به‌دلیل کوچک‌تر شدن دهانه الکتریکی است.", size_pt=10.8, bold=True, color=NAVY)

    add_notes(
        s16,
        "در نمودار چپ می‌توان جابه‌جایی فرکانسی چشمگیر [[B2]]، دو‌باند شدن [[B4]]، و مسطح شدن هارمونیک دوم در [[B3]] را در یک قاب دید.\n"
        "در نمودار راست، الگوهای نرمال‌شده صفحه [[E]] و [[H]] نشان می‌دهند که هیچ‌یک از روش‌ها موجب کج‌شدگی پرتو یا از بین رفتن الگوی پهن‌سو نشده‌اند."
    )

    # ------------------------------------------------------------------
    # SLIDE 17 — Controlled Feed Study: Inset vs Coaxial Probe
    # ------------------------------------------------------------------
    s17 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s17,
        "مطالعه کنترل‌شده تغذیه: [[Inset TML]] در برابر [[Coaxial Probe]]",
        "جداسازی اثر راکتانس سلفی سری برش داخلی ([[+60j]] تا [[+88j Ω]]) از فیزیک بارگذاری روی [[B0]] ثابت",
        "یافته کلیدی",
        17,
        badge_color=AMBER,
    )

    add_picture_fit(s17, FIG / "track_b" / "B_inset_vs_probe_comparison.png", 0.45, 1.24, 7.65, 5.26)
    add_caption_bar(s17, 0.45, 6.54, 7.65, "مقایسه مستقیم [[|S11|]]: [[B1]] (چپ) و [[B4]] (راست) با دو معماری تغذیه روی ابعاد یکسان")

    feed_cards = [
        ("کنترل پایه [[B0_base_probe]]", "[[BW = 34.55]] در برابر [[33.98 MHz]] و بهره [[7.62]] در برابر [[7.67 dBi]]؛ تطبیق عمیق [[−50.65 dB]] ([[yp = −6.70 mm]]).", NAVY),
        ("جهش [[+81%]] پهنای باند در [[B1_probe]]", "حذف راکتانس [[+88j Ω]] برش داخلی ⇒ افت زین به منفی [[10.65 dB]] (از منفی [[2.06 dB]]) و [[BW = 52.09 MHz (2.19%, 1.51×)]].", TEAL),
        ("گسترش بازه تنظیم در [[B4_probe]]", "نسبت تنظیم‌پذیری از [[1.34–1.79×]] به [[1.47–1.89×]] رسید؛ در [[Tier 2]]، اندوکتانس [[Lp]] مود [[TM20]] را دور کرده و [[H X-pol]] را به [[−13.0 dB]] می‌رساند.", AMBER),
    ]
    fy0, fh, fgap = 1.32, 1.62, 0.22
    for idx, (hdr, body, col) in enumerate(feed_cards):
        fy = fy0 + idx * (fh + fgap)
        add_box(s17, Inches(8.28), Inches(fy), Inches(4.60), Inches(fh), fill_color=WHITE, border_color=BORDER, border_pt=0.85, rounded=True, adj=0.06)
        add_box(s17, Inches(8.28 + 4.515), Inches(fy + 0.08), Inches(0.085), Inches(fh - 0.16), fill_color=col, border_color=None, rounded=False)
        ftf = add_textbox(s17, Inches(8.38), Inches(fy + 0.10), Inches(4.32), Inches(fh - 0.20), anchor=MSO_ANCHOR.MIDDLE)
        p1 = ftf.paragraphs[0]
        set_rtl_pPr(p1, align="r", rtl=True, space_after=6, line_spacing=1.15)
        add_bidi_text(p1, hdr, size_pt=12.0, bold=True, color=col)
        p2 = ftf.add_paragraph()
        set_rtl_pPr(p2, align="r", rtl=True, space_after=0, line_spacing=1.24)
        add_bidi_text(p2, body, size_pt=10.4, color=SLATE)

    add_notes(
        s17,
        "این اسلاید یکی از ارزشمندترین یافته‌های پژوهشی پروژه است. با نگه داشتن دقیقاً همان ابعاد [[48.40 × 40.97 mm]] و همان زمین [[90 × 90 mm]]، تنها نوع تغذیه را از برش داخلی [[Inset]] به پراب کواکسیال تغییر دادیم.\n"
        "روی آنتن پایه [[B0]] عملاً هیچ تفاوتی ایجاد نشد؛ اما روی [[B1]] حذف راکتانس سلفی باعث ادغام واقعی دو مد و جهش [[+81%]] پهنای باند شد، و روی [[B4]] بازه تنظیم‌پذیری به [[1.47–1.89]] برابر گسترش یافت."
    )

    # ------------------------------------------------------------------
    # SLIDE 18 — Master KPI, Trade-Off Matrix & Conclusion
    # ------------------------------------------------------------------
    s18 = prs.slides.add_slide(blank)
    add_slide_chrome(
        s18,
        "جمع‌بندی کلان [[KPI]]، ماتریس انتخاب کاربردی و نتیجه‌گیری",
        "هیچ روش برتر مطلقی وجود ندارد — انتخاب بهینه تابع اولویت‌های سامانه مخابراتی است",
        "جمع‌بندی و نتیجه‌گیری",
        18,
    )

    add_picture_fit(s18, FIG / "track_b" / "master_B0_to_B4_kpi_summary.png", 0.45, 1.20, 6.75, 4.78)
    add_caption_bar(s18, 0.45, 6.02, 6.75, "نمودار مقایسه‌ای شاخص‌های کلیدی و مصالحه‌های مهندسی [[Track B]]")

    # Compact Application Selection Matrix (RTL table on right)
    mtbl_sh = s18.shapes.add_table(5, 3, Inches(7.38), Inches(1.26), Inches(5.50), Inches(3.82))
    mtbl = mtbl_sh.table
    set_table_rtl(mtbl)
    for i, cw in enumerate([1.62, 1.38, 2.50]):
        mtbl.columns[i].width = Inches(cw)

    mheaders = ["کاربرد هدف", "روش بهینه", "مزیت کلیدی / مصالحه"]
    for c, h in enumerate(mheaders):
        populate_cell(mtbl.cell(0, c), h, is_ltr=False, size_pt=9.8, bold=True, color=WHITE, bg=NAVY, align="ctr")

    mrows = [
        ("[[5G]] پهن‌باند کم‌ارتفاع", "[[A3 / B1]]\n(تغذیه [[Probe]])", "[[BW: 1.51–2.13×]] بدون افزایش ضخامت\nمصالحه: حساسیت به تغذیه"),
        ("گره‌های فشرده [[IoT]]", "[[A4 / B2]]\n(موج آهسته)", "مساحت [[−50..−64%]] و [[X-pol < −40 dB]]\nمصالحه: کاهش [[BW]] و بهره"),
        ("آنتن فعال / [[PA]]", "[[A1 / B3]]\n([[H-DGS]])", "سرکوب [[14–20 dB]]، افت زیر [[0.04 dB]]\nمصالحه: لوب پشتی [[2f0]]"),
        ("رادیو شناختی دوباند", "[[A2 / B4]]\n(وارکتور)", "تنظیم [[f2/f1 ≈ 1.47–1.95×]]\nمصالحه: تلفات [[I²Rs]] و بایاس [[DC]]"),
    ]
    for r_idx, row in enumerate(mrows, start=1):
        bg = TINT_SLATE if r_idx % 2 == 1 else WHITE
        for c_idx, val in enumerate(row):
            populate_cell(mtbl.cell(r_idx, c_idx), val, is_ltr=False, size_pt=9.0, bold=(c_idx == 0), color=(NAVY if c_idx == 0 else SLATE), bg=bg, align="ctr")

    # Closing Q&A card
    add_box(s18, Inches(7.38), Inches(5.26), Inches(5.50), Inches(1.10), fill_color=NAVY, border_color=TEAL, border_pt=1.3, rounded=True, adj=0.10)
    qtf = add_textbox(s18, Inches(7.52), Inches(5.32), Inches(5.22), Inches(0.98), anchor=MSO_ANCHOR.MIDDLE)
    qp1 = qtf.paragraphs[0]
    set_rtl_pPr(qp1, align="ctr", rtl=True, space_after=4, line_spacing=1.15)
    add_bidi_text(qp1, "با سپاس از توجه شما  —  آماده پاسخ به پرسش‌ها", size_pt=13.5, bold=True, color=WHITE)
    qp2 = qtf.add_paragraph()
    set_rtl_pPr(qp2, align="ctr", rtl=True, space_after=0, line_spacing=1.1)
    add_bidi_text(qp2, "یاسین قاسمی ([[40223423]])  |  استاد درس: دکتر ایاز قربانی", size_pt=10.2, color=RGBColor(0x99, 0xF6, 0xE4))

    # Bottom concise synthesis bar
    add_box(s18, Inches(0.45), Inches(6.46), Inches(12.433), Inches(0.46), fill_color=TINT_TEAL, border_color=TEAL, border_pt=0.8, rounded=True, adj=0.12)
    btf = add_textbox(s18, Inches(0.60), Inches(6.48), Inches(12.133), Inches(0.42), anchor=MSO_ANCHOR.MIDDLE)
    bp = btf.paragraphs[0]
    set_rtl_pPr(bp, align="ctr", rtl=True, space_after=0)
    add_bidi_text(bp, "آینده پژوهش: ترکیب دو روش مکمل (مثل [[B1_probe + H-DGS]])، طراحی شبکه بایاس [[DC]] واقعی برای [[B4]] و ساخت و اندازه‌گیری آزمایشگاهی [[VNA]].", size_pt=10.0, bold=True, color=NAVY)

    add_notes(
        s18,
        "در این اسلاید پایانی، جمع‌بندی تمام مصالحه‌های مهندسی پروژه را مشاهده می‌کنید. هر روش یک شاخص کلیدی را به‌طور چشمگیر ارتقا می‌دهد و بهای فیزیکی آن روی شاخص دیگر قابل پیش‌بینی است.\n"
        "بر اساس ماتریس انتخاب سمت راست، طراح می‌تواند سریع‌ترین و بهینه‌ترین تکنیک را متناسب با نیاز سامانه خود برگزیند.\n"
        "از توجه استاد ارجمند و حضار گرامی سپاسگزارم و آماده پاسخ به پرسش‌ها هستم."
    )

    prs.save(str(OUT_PPTX))
    size_mb = OUT_PPTX.stat().st_size / (1024 * 1024)
    print(f"Saved: {OUT_PPTX}")
    print(f"Slides: {len(prs.slides)} | Size: {size_mb:.2f} MB ({OUT_PPTX.stat().st_size:,} bytes)")


if __name__ == "__main__":
    build_deck()
