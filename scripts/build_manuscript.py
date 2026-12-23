"""Build docs/manuscript_draft.docx from docs/manuscript_draft.md. Run from the repo root.

shortcut: handles only the markdown this manuscript uses (headings, paragraphs, bold, tables, numbered references,
figure legends with an image path); switch to pandoc if the formatting grows.
"""
import re
from pathlib import Path

from docx import Document
from docx.shared import Inches, Pt

SRC, OUT = Path("docs/manuscript_draft.md"), Path("docs/manuscript_draft.docx")
text = re.sub(r"<!--.*?-->", "", SRC.read_text(encoding="utf-8"), flags=re.S)
doc = Document()
doc.styles["Normal"].font.name = "Times New Roman"
doc.styles["Normal"].font.size = Pt(11)


def runs(p, s):
    for i, part in enumerate(re.split(r"\*\*(.+?)\*\*", s)):
        p.add_run(part.replace("+-", "\u00b1")).bold = bool(i % 2)


images = 0
for block in re.split(r"\n\s*\n", text):
    lines = [l.strip() for l in block.strip().splitlines()]
    if not lines or lines == ["---"]:
        continue
    if lines[0].startswith("#"):
        assert len(lines) == 1, f"heading glued to text: {lines[:2]}"
        level = len(lines[0]) - len(lines[0].lstrip("#"))
        doc.add_heading(lines[0].lstrip("# "), level - 1)
    elif lines[0].startswith("|"):
        rows = [[c.strip() for c in l.strip("|").split("|")] for l in lines if not re.match(r"^\|[-| ]+\|$", l)]
        t = doc.add_table(rows=len(rows), cols=len(rows[0]), style="Table Grid")
        for r, row in zip(t.rows, rows):
            for c, v in zip(r.cells, row):
                runs(c.paragraphs[0], f"**{v}**" if row is rows[0] else v)
        doc.add_paragraph()
    elif re.match(r"\d+\. ", lines[0]):
        for l in lines:
            runs(doc.add_paragraph(), l)
    elif re.search(r"`results/\S+\.png`", block):
        for legend in re.findall(r"\*\*(?:Supplementary )?Figure.*?\.png`\)\.", " ".join(lines)):
            doc.add_picture(re.search(r"`(\S+\.png)`", legend).group(1), width=Inches(6))
            images += 1
            runs(doc.add_paragraph(), re.sub(r" \(`\S+`\)", "", legend))
    else:
        runs(doc.add_paragraph(), " ".join(lines))
assert images == text.count(".png`"), f"embedded {images} of {text.count('.png`')} figures"
doc.save(OUT)
print("wrote", OUT, "|", images, "figures |", len(doc.tables), "tables")
