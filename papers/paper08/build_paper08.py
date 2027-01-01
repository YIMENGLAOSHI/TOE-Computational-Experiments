"""Typeset paper08.md into the .docx, with placeholders filled from data/facts.json.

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
OUT = HERE / "08_从干预响应矩阵读出因果环.docx"
SRC = HERE / "paper08.md"

INK, BLUE, GREY = RGBColor(0x1A, 0x1A, 0x1A), RGBColor(0x1F, 0x4E, 0x79), RGBColor(0x5A, 0x5A, 0x5A)

PR = facts["price"]["mean_pairs"]
TOK = {
    "repo_head": facts["repo_head"],
    "ex_total": str(sum(e["n"] for e in facts["existence"])),
    "ex_hit": str(sum(e["detected"] for e in facts["existence"])),
    "tw_total": str(sum(e["n"] for e in facts["twins"])),
    "tw_bad": str(sum(e["n"] - e["clean"] for e in facts["twins"])),
    "ms_mean": facts["mstar"]["mean"],
    "half": PR["mhalf"],
    "full": PR["mfull"],
}
for k, v in facts["prereg"].items():
    TOK["pre_%s" % k] = v

NZ = facts["noise"]
AL = NZ["alarm"]
TOK["a0"], TOK["a1"], TOK["a2"], TOK["a5"] = AL["0"], AL["0.01"], AL["0.02"], AL["0.05"]
TOK["a10"], TOK["a20"] = AL["0.1"], AL["0.2"]
D02 = NZ["detect"]["0.02"]
TOK["d_pct"] = "%.0f" % (100.0 * D02["hit"] / D02["n"])
TOK["d_hit"], TOK["d_n"] = str(D02["hit"]), str(D02["n"])
TOK["twfire"], TOK["twreps"] = str(NZ["twin_fired"]), str(NZ["twin_reps"])
TOK["famA01"], TOK["famB01"] = str(NZ["famA_p01"]), str(NZ["famB_p01"])


def fill(s):
    def sub(m):
        key = m.group(1)
        if key not in TOK:
            raise SystemExit("missing placeholder {%s}" % key)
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
    r = p.add_run(text)
    r.bold = True
    r.font.size = Pt({1: 15.5, 2: 12.8, 3: 11.4}[level])
    r.font.color.rgb = BLUE if level == 1 else INK
    cjk(r, "黑体")
    p.paragraph_format.space_before = Pt({1: 18, 2: 12, 3: 9}[level])
    p.paragraph_format.space_after = Pt(6)
    if level == 1:
        p.paragraph_format.keep_with_next = True


def para(text):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.first_line_indent = Pt(21)
    for i, seg in enumerate(text.split("**")):
        if not seg:
            continue
        r = p.add_run(seg)
        r.font.size = Pt(10.5)
        r.bold = (i % 2 == 1)
        cjk(r)


def bullet(text):
    p = doc.add_paragraph(style="List Bullet")
    p.paragraph_format.space_after = Pt(3)
    p.paragraph_format.line_spacing = 1.42
    r = p.add_run(text)
    r.font.size = Pt(10.5)
    cjk(r)


def caption(text, size=9.2, color=GREY):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = p.add_run(text)
    r.font.size = Pt(size)
    r.font.color.rgb = color
    cjk(r)
    p.paragraph_format.space_after = Pt(10)


def quote_box(lines):
    t = doc.add_table(rows=1, cols=1)
    t.style = "Table Grid"
    cell = t.rows[0].cells[0]
    for i, ln in enumerate(lines):
        p = cell.paragraphs[0] if i == 0 else cell.add_paragraph()
        r = p.add_run(ln)
        r.font.size = Pt(10.5)
        cjk(r, "楷体")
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
    caption("表 %d　%s" % (tab_no, cap))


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
        caption(fill(raw[5:]), size=10.5, color=BLUE if "论文 08" in raw else GREY)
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
