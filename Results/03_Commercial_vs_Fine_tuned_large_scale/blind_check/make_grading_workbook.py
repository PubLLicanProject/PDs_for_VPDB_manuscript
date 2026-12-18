"""Turn the blind grading sheet into a two-tab workbook.

Tab 1 "Grading"      one row per case, with a dropdown on the category column
Tab 2 "Definitions"  the Table S17 taxonomy

An xlsx rather than a CSV because the descriptions contain Greek letters
(alpha, beta) that Excel corrupts when it opens or saves a UTF-8 CSV.

Run: py make_grading_workbook.py
"""
import csv
import io
import os

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.datavalidation import DataValidation

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "blind_grading_sheet.csv")
OUT = os.path.join(HERE, "blind_grading_sheet.xlsx")

CATS = [
    ("symbol_abbreviation_identical",
     "Same meaning; one PD is the compressed or expanded form of the other "
     "via the gene symbol. e.g. 'histone H2B variant H2B.Z' vs 'histone H2B.Z'"),
    ("nomenclature_style_swap",
     "Same entity, but canonical family nomenclature replaced by a functional, "
     "complex or localisation paraphrase. No information change. "
     "e.g. 'cullin-1' vs 'SCF ubiquitin ligase complex subunit CUL1'"),
    ("information_gain",
     "B carries genuinely new, correct, specific content that A lacks. "
     "e.g. 'hypothetical protein' -> a named, correct product"),
    ("information_loss",
     "B drops to a vaguer or family-level term than A, with no compensating detail"),
    ("hedge_only", "Differs only by putative / probable / conserved"),
    ("different_entity",
     "Identity actually changed; one side is wrong. "
     "e.g. 'bromodomain protein 5 (BDP5)' vs 'TBP-associated factor TAF1'. Note required"),
    ("pipeline_failure_meta_text",
     "A refusal or model commentary in the description field in place of a PD"),
    ("other", "Anything not fitting the above. Note required"),
]

with io.open(SRC, encoding="utf-8", newline="") as fh:
    rows = list(csv.reader(fh))
head, body = rows[0], rows[1:]

wb = Workbook()
ws = wb.active
ws.title = "Grading"

HDR = Font(bold=True, color="FFFFFF")
FILL = PatternFill("solid", fgColor="44546A")
TOFILL = PatternFill("solid", fgColor="FFF2CC")

ws.append(head)
for c in range(1, len(head) + 1):
    cell = ws.cell(row=1, column=c)
    cell.font = HDR
    cell.fill = FILL
    cell.alignment = Alignment(vertical="center")

for r in body:
    ws.append(r)

widths = {"case_id": 9, "gene": 20, "organism": 16, "curated_PD": 46,
          "PD_A": 46, "PD_B": 46, "category": 30, "note": 42}
for i, name in enumerate(head, 1):
    ws.column_dimensions[get_column_letter(i)].width = widths.get(name, 16)

icat = head.index("category") + 1
inote = head.index("note") + 1
for i, name in enumerate(head, 1):
    for r in range(2, len(body) + 2):
        cell = ws.cell(row=r, column=i)
        cell.alignment = Alignment(wrap_text=name in
                                   ("curated_PD", "PD_A", "PD_B", "note"),
                                   vertical="top")
        if i in (icat, inote):
            cell.fill = TOFILL

dv = DataValidation(type="list",
                    formula1='"%s"' % ",".join(c for c, _ in CATS),
                    allow_blank=True, showDropDown=False)
dv.error = "Pick one of the eight categories from the Definitions tab."
dv.errorTitle = "Not a valid category"
ws.add_data_validation(dv)
dv.add("%s2:%s%d" % (get_column_letter(icat), get_column_letter(icat), len(body) + 1))

ws.freeze_panes = "A2"
ws.auto_filter.ref = "A1:%s%d" % (get_column_letter(len(head)), len(body) + 1)

# ---------------------------------------------------------------- tab 2
d = wb.create_sheet("Definitions")
d.append(["Category", "Meaning"])
for c in range(1, 3):
    d.cell(row=1, column=c).font = HDR
    d.cell(row=1, column=c).fill = FILL
for name, meaning in CATS:
    d.append([name, meaning])
d.column_dimensions["A"].width = 32
d.column_dimensions["B"].width = 100
for r in range(2, len(CATS) + 2):
    d.cell(row=r, column=2).alignment = Alignment(wrap_text=True, vertical="top")

d.append([])
d.append(["How to assign", ""])
d.cell(row=d.max_row, column=1).font = Font(bold=True)
for line in [
    "Judge the change FROM PD_A TO PD_B. Direction matters for information_gain "
    "and information_loss: gain means B adds content A lacks.",
    "Which arm is A is randomised per row and is not disclosed. Grade what you see.",
    "The curated PD is the curator's wording, for reference. It is not one of the two arms.",
    "A note is required for 'other' and 'different_entity', and is welcome anywhere.",
    "One category per row. If two apply, pick the one that carries the most "
    "consequence for a reader, and say so in the note.",
]:
    d.append(["", line])
    d.cell(row=d.max_row, column=2).alignment = Alignment(wrap_text=True, vertical="top")

wb.save(OUT)
print("wrote %s  (%d cases, %d categories)" % (os.path.basename(OUT), len(body), len(CATS)))
