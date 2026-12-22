import os
import re
from docx import Document
from docx.shared import Inches, Pt, RGBColor

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
BLACK = RGBColor(0, 0, 0)

def set_black_runs(paragraph):
    for r in paragraph.runs:
        r.font.color.rgb = BLACK

def main():
    md_path = os.path.join(BASE_DIR, "manuscript_final.md")
    docx_path = os.path.join(BASE_DIR, "manuscript_final.docx")

    with open(md_path, "r", encoding="utf-8") as f:
        lines = f.readlines()

    doc = Document()
    for style_name in ["Normal", "Heading 1", "Heading 2", "Heading 3", "Title", "Subtitle", "List Bullet"]:
        if style_name in doc.styles:
            s = doc.styles[style_name]
            s.font.name = "Times New Roman"
            s.font.color.rgb = BLACK
    doc.styles["Normal"].font.size = Pt(12)
    doc.styles["Normal"].paragraph_format.line_spacing = 1.5

    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if not line or line == "---":
            i += 1
            continue

        if line.startswith("# "):
            p = doc.add_heading(line[2:], level=0)
            set_black_runs(p)
        elif line.startswith("## "):
            p = doc.add_heading(line[3:], level=1)
            set_black_runs(p)
        elif line.startswith("### "):
            p = doc.add_heading(line[4:], level=2)
            set_black_runs(p)
        elif line.startswith("!["):
            m = re.match(r"!\[(.*?)\]\((.*?)\)", line)
            if m:
                img_rel = m.group(2)
                img_path = os.path.join(BASE_DIR, img_rel)
                if os.path.exists(img_path):
                    doc.add_picture(img_path, width=Inches(6.2))
        elif line.startswith("|"):
            table_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                row_txt = lines[i].strip()
                if not re.match(r"^\|[\s:\-\|]+\|$", row_txt):
                    cells = [c.strip().replace("**", "").replace("`", "") for c in row_txt.strip("|").split("|")]
                    table_lines.append(cells)
                i += 1
            if table_lines:
                table = doc.add_table(rows=len(table_lines), cols=len(table_lines[0]))
                table.style = "Table Grid"
                for r_idx, row_cells in enumerate(table_lines):
                    for c_idx, val in enumerate(row_cells):
                        cell = table.cell(r_idx, c_idx)
                        cell.text = val
                        for p in cell.paragraphs:
                            set_black_runs(p)
            continue
        else:
            clean = line.replace("**", "").replace("`", "")
            if line.startswith("- "):
                p = doc.add_paragraph(clean[2:], style="List Bullet")
                set_black_runs(p)
            elif line.startswith("*") and line.endswith("*") and not line.startswith("**"):
                p = doc.add_paragraph()
                run = p.add_run(clean.strip("*"))
                run.italic = True
                run.font.color.rgb = BLACK
            else:
                p = doc.add_paragraph(clean)
                set_black_runs(p)
        i += 1

    doc.save(docx_path)
    print(f"Saved black-ink {docx_path}")

if __name__ == "__main__":
    main()
