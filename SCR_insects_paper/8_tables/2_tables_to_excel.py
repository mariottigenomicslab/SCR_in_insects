#!/usr/bin/env python3
"""Assemble the Supplementary Tables (T1-T12, plus any further table listed in captions.tsv) (TSVs of 1_supplementary_tables.R) into one Excel file: an "Index and captions"
sheet, one sheet per table (caption above the header, header colours by column group, frozen header) and a "Column
definitions" sheet. No value is changed.
Usage: python3 -I 8_tables/2_tables_to_excel.py <tables_dir> <out.xlsx>     (refuses to overwrite)
"""
import csv, os, re, sys
import openpyxl
from openpyxl.styles import Alignment, Font
from openpyxl.utils import get_column_letter

csv.field_size_limit(10**9)
src, out = sys.argv[1], sys.argv[2]
here = os.path.dirname(os.path.abspath(__file__))
if os.path.exists(out):
    sys.exit(f"STOP: {out} exists (no overwriting)")

def read_tsv(p):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE))

NUMBER = re.compile(r"-?(\d+(\.\d*)?|\.\d+)([eE][-+]?\d+)?$")
TEXT_COLUMNS = {"symbol", "gene_name", "gene symbol", "primer", "sequence", "Sample", "Dataset"}   # never numbers

def value(x, column):
    if column in TEXT_COLUMNS or not NUMBER.match(x):
        return x
    return int(x) if x.lstrip("-").isdigit() else float(x)

columns = read_tsv(os.path.join(here, "columns.tsv"))[1:]
style = {(t, c): colour for t, c, colour, _ in columns}
caps = {r[0]: r for r in read_tsv(os.path.join(src, "captions.tsv"))[1:]}
wrap = Alignment(wrap_text=True, vertical="top")
wb = openpyxl.Workbook()
ix = wb.active
ix.title = "Index and captions"
ix.append(["Table", "Caption", "Source"])
for t in sorted(caps, key=lambda x: (int(re.sub(r'\D', '', x)), x)):   # every table with a caption (T1-T15, T17, T18)
    p = os.path.join(src, f"{t}.tsv")
    caption, source = caps[t][1], caps[t][2]
    ix.append([t, caption, source if os.path.exists(p) else "PENDING: table not built"])
    if not os.path.exists(p):
        continue
    rows = read_tsv(p)
    header = rows[0]
    undefined = [c for c in header if (t, c) not in style]
    if undefined:
        sys.exit(f"STOP: {t} columns without a definition in columns.tsv: {undefined}")
    ws = wb.create_sheet(f"Supplementary Table {t}")
    ws.append([caption])
    last = get_column_letter(max(len(header), 6))
    ws.merge_cells(f"A1:{last}1")
    ws["A1"].alignment = wrap
    ws["A1"].font = Font(bold=True)
    ws.row_dimensions[1].height = min(400, 15 * (2 + len(caption) // 100))
    ws.append(header)
    for j, c in enumerate(header, 1):
        ws.cell(2, j).font = Font(bold=True, color="FF" + style[(t, c)])
        ws.column_dimensions[get_column_letter(j)].width = min(45, max(14, len(c) + 2))
    for r in rows[1:]:
        ws.append([value(x, header[j]) for j, x in enumerate(r)])
    ws.freeze_panes = "A3"
d = wb.create_sheet("Column definitions")
d.append(["Table", "Column", "Definition"])
for t, c, colour, text in columns:
    d.append([t, c, text])
    d.cell(d.max_row, 2).font = Font(color="FF" + colour)
for sheet, widths in ((ix, (8, 120, 55)), (d, (8, 48, 100))):
    for j, w in enumerate(widths, 1):
        sheet.column_dimensions[get_column_letter(j)].width = w
    for cell in sheet[1]:
        cell.font = Font(bold=True)
    sheet.freeze_panes = "A2"
    for row in sheet.iter_rows(min_row=2):
        for cell in row:
            cell.alignment = wrap
wb.save(out)
print(f"{sum(s.startswith('Supplementary') for s in wb.sheetnames)} tables -> {out}")
