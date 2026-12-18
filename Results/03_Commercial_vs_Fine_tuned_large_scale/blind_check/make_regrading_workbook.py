"""Build the re-grading workbook: the same blind cases under the v2 fields.

The v1 blind grading asked for one category on one axis. v2 asks three
independent questions, and the two cannot be compared directly, so the same
cases are offered again with the v2 fields beside the v1 answer.

Tab 1 "Regrading"    one row per case, three new dropdown columns
Tab 2 "Definitions"  the v2 categories and the rules that decide them

Carried over for reference, not to be scored again: the original category and
note. The arms stay blind and stay in the same A/B order as the first pass, so
the old answer still lines up with what is on screen.

Excluded: the eight cases that became worked examples in RETAG_V2_PROMPT.md.
Their answers are stated in that prompt, so they can no longer be graded
independently.

NOT included anywhere: the v2 labels. The point of the exercise is a second
independent reading.

An xlsx rather than a CSV because the descriptions contain Greek letters
(alpha, beta) that Excel corrupts when it opens or saves a UTF-8 CSV.

Run: py make_regrading_workbook.py
"""
import csv
import io
import os

from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.datavalidation import DataValidation

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "blind_grading_sheet.xlsx")
KEY = os.path.join(HERE, "blind_sample_key.csv")
OUT = os.path.join(HERE, "blind_regrade_sheet.xlsx")

# triple_ids used as worked examples in the v2 prompt
HOLDOUT_TRIPLES = {"SUPP_417", "FINE_008", "SUPP_205", "SUPP_445",
                   "FINE_203", "FINE_238", "SUPP_063", "SUPP_012"}

IDENTITY = [
    ("same_entity",
     "Both name the same protein, whatever wording each uses. A family name, a "
     "canonical name, a gene symbol, a complex-membership phrase and a "
     "functional paraphrase of one protein are all the same entity."),
    ("different_entity",
     "They name different proteins, so at least one is wrong."),
    ("refusal",
     "At least one is not a PD at all: pipeline commentary, a refusal, or a "
     "statement about the paper rather than about the protein, e.g. 'no "
     "relevant gene info in this paper'. Refusal wins over whatever the other "
     "side says."),
    ("other", "Neither PD can be read well enough to judge."),
]

INFORMATION = [
    ("none", "Neither PD states information the other does not."),
    ("gain_B", "B states information that A does not."),
    ("loss_B", "A states information that B does not."),
    ("exchange", "Each states information that the other does not."),
]

CORRECTNESS = [
    ("both_plausible", "Nothing in either PD looks wrong."),
    ("A_doubtful", "A states something that looks wrong, invented or misassigned."),
    ("B_doubtful", "B does."),
    ("cannot_tell", "No basis to judge either way."),
]

RULES = [
    "Information means a statement about function, complex, localisation, "
    "substrate, family or domain.",
    "Rule 1: judge information on what each PD STATES, not on what a reader "
    "could infer from a name they recognise. 'cullin-1' and 'SCF ubiquitin "
    "ligase complex subunit CUL1' are the same entity, but only the second "
    "states the complex, so that is gain, not no-change.",
    "Rule 2: wording, word order, capitalisation and punctuation are not "
    "information. Neither are putative, probable and conserved.",
    "Rule 3: expanding, abbreviating or reformatting the same name or symbol "
    "is not information: 'IMC sub-compartment protein ISP1' against 'inner "
    "membrane complex sub-compartment protein ISP1' is none. But adding a "
    "specific symbol the other PD does not carry at all IS information, "
    "because it identifies which family member is meant.",
    "Rule 4: do not reward proximity to the curated PD. It settles identity "
    "and informs correctness. A PD can gain information and move away from the "
    "curator's wording at the same time.",
    "Rule 5: correctness never changes the information answer. If B adds a "
    "detail you think wrong, information is still gain_B and the doubt goes in "
    "correctness_likely.",
    "Rule 6: you cannot consult the paper. Judge correctness from the curated "
    "PD and your own knowledge. Use cannot_tell freely.",
    "",
    "This is NOT a preference judgement. 'Which PD is better' is a different "
    "question and several notes from the first pass answered that one instead. "
    "If B is better but each side states something the other omits, the answer "
    "is exchange. Record the preference in note_v2 if it matters.",
    "",
    "Direction is FROM A TO B, as before. Which arm is A is randomised per row "
    "and is not disclosed.",
    "The three fields are independent. Any combination is allowed.",
    "note_v2 is required when identity is different_entity, refusal or other, "
    "when information is exchange, or when correctness names a doubtful side.",
]

# ------------------------------------------------------------------ source
key = {r["case_id"]: r for r in csv.DictReader(
    io.open(KEY, encoding="utf-8", newline=""))}

ws_in = load_workbook(SRC)["Grading"]
head_in = [c.value for c in ws_in[1]]
body_in = [dict(zip(head_in, r)) for r in ws_in.iter_rows(min_row=2, values_only=True)
           if r[0]]

rows = [d for d in body_in
        if key[d["case_id"]]["triple_id"] not in HOLDOUT_TRIPLES]
dropped = len(body_in) - len(rows)

HEAD = ["case_id", "gene", "organism", "curated_PD", "PD_A", "PD_B",
        "identity", "information", "correctness_likely", "note_v2",
        "v1_category", "v1_note"]

# ------------------------------------------------------------------- tab 1
wb = Workbook()
ws = wb.active
ws.title = "Regrading"

HDR = Font(bold=True, color="FFFFFF")
FILL = PatternFill("solid", fgColor="44546A")
TOFILL = PatternFill("solid", fgColor="FFF2CC")
OLDFILL = PatternFill("solid", fgColor="EDEDED")

ws.append(HEAD)
for c in range(1, len(HEAD) + 1):
    cell = ws.cell(row=1, column=c)
    cell.font = HDR
    cell.fill = FILL
    cell.alignment = Alignment(vertical="center")

for d in rows:
    ws.append([d["case_id"], d["gene"], d["organism"], d["curated_PD"],
               d["PD_A"], d["PD_B"], "", "", "", "",
               d.get("category") or "", (d.get("note") or "")])

widths = {"case_id": 9, "gene": 20, "organism": 16, "curated_PD": 44,
          "PD_A": 44, "PD_B": 44, "identity": 18, "information": 14,
          "correctness_likely": 18, "note_v2": 40, "v1_category": 28,
          "v1_note": 40}
for i, name in enumerate(HEAD, 1):
    ws.column_dimensions[get_column_letter(i)].width = widths.get(name, 16)

TO_FILL = {HEAD.index(n) + 1 for n in
           ("identity", "information", "correctness_likely", "note_v2")}
OLD = {HEAD.index(n) + 1 for n in ("v1_category", "v1_note")}
WRAP = {"curated_PD", "PD_A", "PD_B", "note_v2", "v1_note"}

for i, name in enumerate(HEAD, 1):
    for r in range(2, len(rows) + 2):
        cell = ws.cell(row=r, column=i)
        cell.alignment = Alignment(wrap_text=name in WRAP, vertical="top")
        if i in TO_FILL:
            cell.fill = TOFILL
        elif i in OLD:
            cell.fill = OLDFILL

for name, cats, msg in (("identity", IDENTITY, "four identity values"),
                        ("information", INFORMATION, "four information values"),
                        ("correctness_likely", CORRECTNESS,
                         "four correctness values")):
    col = get_column_letter(HEAD.index(name) + 1)
    dv = DataValidation(type="list",
                        formula1='"%s"' % ",".join(c for c, _ in cats),
                        allow_blank=True, showDropDown=False)
    dv.error = "Pick one of the %s from the Definitions tab." % msg
    dv.errorTitle = "Not a valid %s" % name
    ws.add_data_validation(dv)
    dv.add("%s2:%s%d" % (col, col, len(rows) + 1))

ws.freeze_panes = "G2"
ws.auto_filter.ref = "A1:%s%d" % (get_column_letter(len(HEAD)), len(rows) + 1)

# ------------------------------------------------------------------- tab 2
d2 = wb.create_sheet("Definitions")
d2.append(["Field", "Value", "Meaning"])
for c in range(1, 4):
    d2.cell(row=1, column=c).font = HDR
    d2.cell(row=1, column=c).fill = FILL
for field, cats in (("identity", IDENTITY), ("information", INFORMATION),
                    ("correctness_likely", CORRECTNESS)):
    for name, meaning in cats:
        d2.append([field, name, meaning])
    d2.append([])
d2.column_dimensions["A"].width = 20
d2.column_dimensions["B"].width = 20
d2.column_dimensions["C"].width = 96
for r in range(2, d2.max_row + 1):
    d2.cell(row=r, column=3).alignment = Alignment(wrap_text=True, vertical="top")

d2.append(["How to assign", "", ""])
d2.cell(row=d2.max_row, column=1).font = Font(bold=True)
for line in RULES:
    d2.append(["", "", line])
    d2.cell(row=d2.max_row, column=3).alignment = Alignment(wrap_text=True,
                                                            vertical="top")

wb.save(OUT)
print("wrote %s" % os.path.basename(OUT))
print("  %d cases, %d excluded as v2 prompt examples" % (len(rows), dropped))
print("  blank to fill: identity, information, correctness_likely, note_v2")
print("  carried for reference: v1_category, v1_note")
print("  the v2 labels are NOT in this workbook")
