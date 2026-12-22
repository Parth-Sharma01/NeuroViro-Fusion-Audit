import os
import re
import docx
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import qn, nsdecls

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
BLACK = RGBColor(0, 0, 0)

def add_hyperlink(paragraph, url, text):
    part = paragraph.part
    r_id = part.relate_to(url, docx.opc.constants.RELATIONSHIP_TYPE.HYPERLINK, is_external=True)
    hyperlink = OxmlElement("w:hyperlink")
    hyperlink.set(qn("r:id"), r_id)

    new_run = OxmlElement("w:r")
    rPr = OxmlElement("w:rPr")
    color = OxmlElement("w:color")
    color.set(qn("w:val"), "000000")
    u = OxmlElement("w:u")
    u.set(qn("w:val"), "single")
    rFonts = OxmlElement("w:rFonts")
    rFonts.set(qn("w:ascii"), "Times New Roman")
    rFonts.set(qn("w:hAnsi"), "Times New Roman")
    rPr.append(rFonts)
    rPr.append(color)
    rPr.append(u)
    new_run.append(rPr)

    t = OxmlElement("w:t")
    t.text = text
    new_run.append(t)
    hyperlink.append(new_run)
    paragraph._p.append(hyperlink)

def add_formatted_runs(paragraph, text):
    # Split by URLs first, then handle **bold** and *italic*
    url_pattern = re.compile(r"(https?://[^\s\)\],]+)")
    tokens = url_pattern.split(text)
    for tok in tokens:
        if not tok:
            continue
        if url_pattern.fullmatch(tok):
            clean_url = tok.rstrip(".")
            add_hyperlink(paragraph, clean_url, clean_url)
            if tok.endswith("."):
                r = paragraph.add_run(".")
                r.font.color.rgb = BLACK
                r.font.name = "Times New Roman"
        else:
            # Handle **bold** and *italic*
            parts = re.split(r"(\*\*.*?\*\*|\*[^\*]+\*)", tok)
            for p in parts:
                if not p:
                    continue
                if p.startswith("**") and p.endswith("**"):
                    r = paragraph.add_run(p[2:-2])
                    r.bold = True
                    r.font.color.rgb = BLACK
                    r.font.name = "Times New Roman"
                elif p.startswith("*") and p.endswith("*"):
                    r = paragraph.add_run(p[1:-1])
                    r.italic = True
                    r.font.color.rgb = BLACK
                    r.font.name = "Times New Roman"
                else:
                    r = paragraph.add_run(p.replace("`", ""))
                    r.font.color.rgb = BLACK
                    r.font.name = "Times New Roman"

def add_page_number_footer(section):
    footer = section.footer
    p = footer.paragraphs[0]
    p.alignment = docx.enum.text.WD_ALIGN_PARAGRAPH.RIGHT
    fldSimple = OxmlElement("w:fldSimple")
    fldSimple.set(qn("w:instr"), "PAGE")
    r = OxmlElement("w:r")
    rPr = OxmlElement("w:rPr")
    color = OxmlElement("w:color")
    color.set(qn("w:val"), "000000")
    rPr.append(color)
    r.append(rPr)
    fldSimple.append(r)
    p._p.append(fldSimple)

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

    for sec in doc.sections:
        add_page_number_footer(sec)

    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if not line or line == "---":
            i += 1
            continue

        if line.startswith("# "):
            p = doc.add_heading(line[2:], level=0)
            for r in p.runs:
                r.font.color.rgb = BLACK
                r.font.name = "Times New Roman"
        elif line.startswith("## "):
            p = doc.add_heading(line[3:], level=1)
            for r in p.runs:
                r.font.color.rgb = BLACK
                r.font.name = "Times New Roman"
        elif line.startswith("### "):
            p = doc.add_heading(line[4:], level=2)
            for r in p.runs:
                r.font.color.rgb = BLACK
                r.font.name = "Times New Roman"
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
                            for r in p.runs:
                                r.font.color.rgb = BLACK
                                r.font.name = "Times New Roman"
            continue
        elif line.startswith("- "):
            p = doc.add_paragraph(style="List Bullet")
            add_formatted_runs(p, line[2:])
        else:
            p = doc.add_paragraph()
            add_formatted_runs(p, line)
        i += 1

    doc.save(docx_path)
    print(f"Saved Neuroinformatics black-ink hyperlinked {docx_path}")

if __name__ == "__main__":
    main()
