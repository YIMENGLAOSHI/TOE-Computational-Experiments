"""Typeset paper09.md into the .docx, with placeholders filled from data/facts.json.

The markdown is a tiny markup of its own:
  # h1 / ## h2 / ### h3   headings
  - item                 bullet
  @quote line            quoted box line (consecutive lines form one box)
  @fig name | caption [| width_cm]
  @table caption | widths   +  |a|b|c rows ... @end
  @ref entry             hanging-indent reference
  @sub line              centred subtitle line
  {key}                  value from facts.json
"""
from __future__ import annotations

import json
import re
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

HERE = Path(__file__).resolve().parent
FIGS = HERE / "figout"
facts = json.loads((HERE / "data" / "facts.json").read_text(encoding="utf-8"))
OUT = HERE / "09_噪声下的因果环判读.docx"
SRC = HERE / "paper09.md"

INK, BLUE, GREY = RGBColor(0x1A, 0x1A, 0x1A), RGBColor(0x1F, 0x4E, 0x79), RGBColor(0x5A, 0x5A, 0x5A)

TOK = {"repo_head": facts["repo_head"]}
for k, v in facts["prereg"].items():
    TOK["pre_%s" % k] = v

E30, E31, E32, E33, E35 = facts["e30"], facts["e31"], facts["e32"], facts["e33"], facts["e35"]
TOK.update({
    "e30_p1": "%.1f" % E30["p1"], "e30_p2": "%.1f" % E30["p2"],
    "e30_p5": "%.1f" % E30["p5"], "e30_p10": "%.2f" % E30["p10"],
    "e30_p20": "%.0f" % E30["p20"],
    "e31_swap1": "%.2f" % E31["swap_q1"], "e31_swap20": "%.1f" % E31["swap_q20"],
    "e31_drop_reps": "%d" % E31["drop_reps"],
    "e32_flip": "%.2f" % E32["flip"], "e32_add": "%.2f" % E32["add"],
    "e32_ring_flip": "%.0f" % E32["ring_flip"],
    "e32_ring_flip_n": "%d" % E32["ring_flip_n"], "e32_ring_flip_of": "%d" % E32["ring_flip_of"],
    "e32_ringB_flip_n": "%d" % E32["ringB_flip_n"], "e32_ringB_flip_of": "%d" % E32["ringB_flip_of"],
    "e33_k1": "%.2f" % E33["k1"], "e33_k2": "%.2f" % E33["k2"], "e33_k3": "%.2f" % E33["k3"],
    "e33_u1": "%.2f" % E33["u1"], "e33_u2": "%.2f" % E33["u2"], "e33_u3": "%.2f" % E33["u3"],
    "e33_drop_pp": "%.2f" % E33["drop_pp"],
    "e33_k1_d0": "%.2f" % E33["k1_d0"], "e33_k1_d5": "%.2f" % E33["k1_d5"],
    "e33_e30p1": "%.2f" % E33["e30_p1"],
    "e35_mean_p": "%.2f" % E35["mean_p"], "e35_p_lo": "%.1f" % E35["p_lo"],
    "e35_p_hi": "%.1f" % E35["p_hi"], "e35_n_lo": "%d" % E35["n_lo"], "e35_n_hi": "%d" % E35["n_hi"],
    "e35_obs1": "%.2f" % E35["obs1"], "e35_obs2": "%.2f" % E35["obs2"], "e35_obs3": "%.2f" % E35["obs3"],
    "e35_pred1": "%.2f" % E35["pred1"], "e35_pred2": "%.2f" % E35["pred2"], "e35_pred3": "%.2f" % E35["pred3"],
    "e35_gap1": "%.2f" % (100 * E35["gap1"]), "e35_gap2": "%.2f" % E35["gap2"], "e35_gap3": "%.2f" % E35["gap3"],
    "e35_inband": "%d" % E35["in_band"],
    "e35_rank_lo": "%.1f" % E35["rank_lo"], "e35_rank_hi": "%.1f" % E35["rank_hi"],
    "e35_rho": "%.3f" % E35["rho"],
    "e35_err_exact": "%.4f" % E35["err_exact"], "e35_err_union": "%.4f" % E35["err_union"],
    "e35_adv": "%.2f" % E35["adv"], "e35_pure": "%d" % E35["pure"],
    "e35_w4mean": "%.3f" % E35["w4_mean"], "e35_w4max": "%.3f" % E35["w4_max"],
    "e35_w4used": "%d" % E35["w4_used"], "e35_w4skip": "%d" % E35["w4_skip"],
    "e35_worst_tag": E35["worst_tag"], "e35_worst_kh": "%.2f" % E35["worst_kh"],
    "e35_worst_p": "%.1f" % E35["worst_p"], "e35_worst_r": "%.0f" % E35["worst_r"],
    "e35_calls": "%d" % E35["calls"], "e35_seconds": "%.1f" % E35["seconds"],
    "e35_graphs": "%d" % E35["graphs"],
})


def equation(latex, width_cm=12.0, size=13):
    """Typeset one display formula with matplotlib mathtext and place it centred."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(0.01, 0.01))
    fig.text(0, 0, "$%s$" % latex, fontsize=size, color="#111")
    FIGS.mkdir(exist_ok=True)
    eq_no = len(list(FIGS.glob("_eq*.png"))) + 1
    path = FIGS / ("_eq%d.png" % eq_no)
    fig.savefig(path, dpi=340, bbox_inches="tight", pad_inches=0.03, facecolor="white")
    plt.close(fig)
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(6)
    p.paragraph_format.space_after = Pt(8)
    p.add_run().add_picture(str(path), width=Cm(width_cm))


UNKNOWN = set()


def fill(s):
    def sub(m):
        key = m.group(1)
        if key not in TOK:
            # LaTeX group braces (\binom{N-c}{k}) look like placeholders; keep them verbatim and
            # report them, so a typo in a real placeholder is still visible at the end of the build.
            UNKNOWN.add(key)
            return m.group(0)
        return str(TOK[key])
    return re.sub(r"\{([A-Za-z0-9_]+)\}", sub, s)


doc = Document()
st = doc.styles["Normal"]
st.font.name = "Times New Roman"
st.font.size = Pt(10.5)
st.element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
st.paragraph_format.line_spacing = 1.5
st.paragraph_format.space_after = Pt(6)
for sec in doc.sections:
    sec.top_margin = Cm(2.4)
    sec.bottom_margin = Cm(2.4)
    sec.left_margin = Cm(2.6)
    sec.right_margin = Cm(2.6)

fig_no, tab_no = 0, 0


def cjk(run, font="宋体"):
    run.font.name = "Times New Roman"
    run._element.rPr.rFonts.set(qn("w:eastAsia"), font)


def heading(text, level):
    p = doc.add_paragraph()
    r = p.add_run(text.replace("**", ""))
    r.bold = True
    r.font.size = Pt({1: 15.5, 2: 12.8, 3: 11.4}[level])
    r.font.color.rgb = BLUE if level == 1 else INK
    cjk(r, "黑体")
    p.paragraph_format.space_before = Pt({1: 18, 2: 12, 3: 9}[level])
    p.paragraph_format.space_after = Pt(6)
    if level in (1, 2, 3):
        p.paragraph_format.keep_with_next = True


def add_rich(p, text, size=10.5, color=None, font=None):
    """Add runs to p, honouring **bold** spans and $inline math$ (rendered italic, dollars dropped)."""
    for i, seg in enumerate(text.split("**")):
        if not seg:
            continue
        for j, piece in enumerate(seg.split("$")):
            if not piece:
                continue
            r = p.add_run(piece)
            r.font.size = Pt(size)
            r.bold = (i % 2 == 1)
            if color is not None:
                r.font.color.rgb = color
            cjk(r, font) if font else cjk(r)
            if j % 2 == 1:
                r.italic = True
                r.font.name = "Cambria Math"


def para(text):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.first_line_indent = Pt(21)
    add_rich(p, text)


def bullet(text):
    p = doc.add_paragraph(style="List Bullet")
    p.paragraph_format.space_after = Pt(3)
    p.paragraph_format.line_spacing = 1.42
    add_rich(p, text)


def caption(text, size=9.2, color=GREY, keep=False):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    add_rich(p, text, size=size, color=color)
    p.paragraph_format.space_after = Pt(10)
    if keep:
        p.paragraph_format.keep_with_next = True
        p.paragraph_format.space_after = Pt(3)
    return p


def quote_box(lines):
    t = doc.add_table(rows=1, cols=1)
    t.style = "Table Grid"
    cell = t.rows[0].cells[0]
    for i, ln in enumerate(lines):
        p = cell.paragraphs[0] if i == 0 else cell.add_paragraph()
        add_rich(p, ln, font="楷体")
        p.paragraph_format.space_after = Pt(2)
    doc.add_paragraph().paragraph_format.space_after = Pt(2)


def figure(name, cap, width):
    global fig_no
    fig_no += 1
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.add_run().add_picture(str(FIGS / ("%s.png" % name)), width=Cm(width))
    p.paragraph_format.space_before = Pt(8)
    p.paragraph_format.space_after = Pt(2)
    caption("图 %d　%s" % (fig_no, cap))


def table(cap, widths, rows):
    global tab_no
    tab_no += 1
    head = caption("表 %d　%s" % (tab_no, cap), keep=True)
    ncol = len(rows[0])
    t = doc.add_table(rows=0, cols=ncol)
    t.style = "Table Grid"
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    for ri, row in enumerate(rows):
        cells = t.add_row().cells
        for ci, val in enumerate(row):
            cells[ci].text = ""
            pr = cells[ci].paragraphs[0]
            pr.alignment = WD_ALIGN_PARAGRAPH.CENTER if (ci or not ri) else WD_ALIGN_PARAGRAPH.LEFT
            r = pr.add_run(str(val))
            r.font.size = Pt(9.2)
            r.bold = (ri == 0)
            cjk(r, "黑体" if ri == 0 else "宋体")
    if widths:
        for row in t.rows:
            for i, w in enumerate(widths):
                row.cells[i].width = Cm(w)
    tr = t.rows[0]._tr
    trPr = tr.get_or_add_trPr()
    el = OxmlElement("w:tblHeader")
    el.set(qn("w:val"), "true")
    trPr.append(el)
    for row in t.rows:
        trPr = row._tr.get_or_add_trPr()
        cs = OxmlElement("w:cantSplit")
        trPr.append(cs)
    for row in t.rows[:-1]:
        for c in row.cells:
            for pr in c.paragraphs:
                pr.paragraph_format.keep_with_next = True


def reference(text):
    p = doc.add_paragraph()
    p.paragraph_format.left_indent = Pt(21)
    p.paragraph_format.first_line_indent = Pt(-21)
    p.paragraph_format.space_after = Pt(3)
    p.paragraph_format.line_spacing = 1.25
    r = p.add_run(text)
    r.font.size = Pt(9.2)
    cjk(r)


lines = SRC.read_text(encoding="utf-8").split("\n")
i = 0
quote_buf = []
while i < len(lines):
    raw = lines[i].rstrip()
    if raw.startswith("@quote"):
        quote_buf.append(fill(raw[6:].strip()))
        i += 1
        continue
    if quote_buf:
        quote_box(quote_buf)
        quote_buf = []

    if not raw.strip():
        i += 1
        continue
    if raw.startswith("### "):
        heading(fill(raw[4:]), 3)
    elif raw.startswith("## "):
        heading(fill(raw[3:]), 2)
    elif raw.startswith("# "):
        txt = fill(raw[2:])
        if i <= 1:
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            r = p.add_run(txt)
            r.bold = True
            r.font.size = Pt(18)
            cjk(r, "黑体")
            p.paragraph_format.space_before = Pt(26)
            p.paragraph_format.space_after = Pt(4)
        else:
            heading(txt, 1)
    elif raw.startswith("@sub "):
        caption(fill(raw[5:]), size=10.5, color=BLUE if "论文 09" in raw else GREY)
    elif raw.startswith("@eq "):
        parts = [x.strip() for x in raw[4:].rsplit("|", 1)]
        equation(parts[0], float(parts[1]) if len(parts) > 1 else 12.0)
    elif raw.startswith("@fig "):
        parts = [x.strip() for x in raw[5:].split("|")]
        figure(parts[0], fill(parts[1]), float(parts[2]) if len(parts) > 2 else 15.4)
    elif raw.startswith("@table "):
        head = [x.strip() for x in raw[7:].split("|")]
        widths = [float(x) for x in head[1].split(",")] if len(head) > 1 else None
        rows = []
        i += 1
        while not lines[i].startswith("@end"):
            cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
            rows.append([fill(c) for c in cells])
            i += 1
        table(fill(head[0]), widths, rows)
    elif raw.startswith("@ref "):
        reference(fill(raw[5:]))
    elif raw.startswith("- "):
        bullet(fill(raw[2:]))
    else:
        para(fill(raw))
    i += 1

if quote_buf:
    quote_box(quote_buf)

doc.save(str(OUT))
print("saved", OUT, "| figures", fig_no, "| tables", tab_no)
print("unfilled braces:", sorted(UNKNOWN))
