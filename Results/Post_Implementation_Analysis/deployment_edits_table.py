"""
Table S16: what each user changed in a pipeline-generated comment before posting.

WHY
  The manuscript claims the human review step is real and that editing is mostly
  removal. That claim currently rests on two aggregate numbers. This table is the
  per-comment evidence behind it, broken down far enough to tell a user trimming
  length from a user disagreeing with the pipeline, and it is where a reader goes
  to find the ASAF1 comment shown in Figure 4C-D (TGGT1_212780).

SECTIONS
  The headline, then the body sections in the order the comment carries them:
  executive summary, details, the recommended product description (RPD, the first
  bullet of the AI-suggested product description section), the alternatives
  (APDs, the remaining bullets), evidence, additional inferences. A description
  bullet is its "- <description> [codes]" line plus the indented justification
  beneath it, so deleting a justification counts against its own description.

  Section splitting, the bullet parse and the diff all live in
  deployment_edit_sections.py; this module imports them so the table and the
  reading copy cannot drift.

CHARACTERS REMOVED AND ADDED
  Per section, from a character-level diff of draft against posted. A replace
  contributes its draft span to removed and its posted span to added, so a
  rewritten passage shows in both and the columns are NOT a net change.

THE CLASSIFICATION COLUMN IS READ, NOT COMPUTED
  edit_classification.csv, keyed by comment id, written by reading
  results/deployment_edit_cases.md case by case. A rule over character counts
  cannot tell a disagreement from a trim, which is the whole question, so none
  is attempted. A comment with no entry in that file is emitted with an empty
  classification rather than a guessed one.

  These 17 classifications were assigned by an LLM assistant reading the cases
  file, NOT adjudicated by an author. The cases file ships beside this script so
  every one can be checked against the diff it came from.

SCOPE
  Comment records to 9 October 2026, the date of the fetch behind
  user_comments_full.tsv. The most recent comment in it was posted 22 September
  2026.

Run:  py deployment_edits_table.py   (after deployment_edit_sections.py)
"""
import os

import pandas as pd

from deployment_edit_sections import ORDER, label_of, parts, removed_added, squish

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "user_comments_full.tsv")
CLASS = os.path.join(HERE, "edit_classification.csv")
OUT = os.path.join(HERE, "results")
os.makedirs(OUT, exist_ok=True)

# Column headings for the table, short enough to sit in a landscape page.
HEADING = {"Headline": "Headline", "Executive summary": "Summary",
           "Details": "Details", "RPD": "RPD", "APDs": "APDs",
           "Evidence": "Evidence", "Additional inferences": "Inferences"}


def cell(removed, added):
    """'removed', or 'removed/added' where the user also put something back."""
    if not removed and not added:
        return "–"
    return "%s/%s" % (format(removed, ","), format(added, ",")) if added \
        else format(removed, ",")


def main():
    d = pd.read_csv(SRC, sep="\t", dtype=str).fillna("")
    cls = (pd.read_csv(CLASS, dtype=str).set_index("comment_id").classification
           if os.path.exists(CLASS) else pd.Series(dtype=str))

    rows, totals, label_chars = [], {s: [0, 0] for s in ORDER}, 0
    kept = switched = deleted = rewritten = 0

    for _, r in d.iterrows():
        dh, ph = r["api.aiProvenance.originalHeadline"], r["api.headline"]
        db, pb = r["api.aiProvenance.originalContent"], r["api.content"]
        if squish(dh) == squish(ph) and squish(db) == squish(pb):
            continue

        dp, dsug = parts(dh, db)
        pp, psug = parts(ph, pb)
        draft_labels = [label_of(b) for b in dsug]
        post_labels = [label_of(b) for b in psug]

        row = {"Gene": r["Gene ID"],
               "What the user did": cls.get(r["Comment ID"], "")}
        for sec in ORDER:
            rem, add = removed_added(dp[sec], pp[sec])
            totals[sec][0] += rem
            totals[sec][1] += add
            row[HEADING[sec]] = cell(rem, add)
        rows.append(row)

        label_chars += sum(len(lb) for lb in draft_labels if lb not in post_labels)
        if not post_labels:
            deleted += 1
        elif post_labels[0] == draft_labels[0]:
            kept += 1
        elif post_labels[0] in draft_labels[1:]:
            switched += 1
        else:
            rewritten += 1

    t = pd.DataFrame(rows).sort_values("Gene").reset_index(drop=True)
    t.to_csv(os.path.join(OUT, "deployment_edits.csv"), index=False)

    n_all, n_ed = len(d), len(t)
    rem_all = sum(v[0] for v in totals.values())
    add_all = sum(v[1] for v in totals.values())

    print("comments in the fetch : %d" % n_all)
    print("edited before posting : %d" % n_ed)
    print("posted as generated   : %d" % (n_all - n_ed))
    print()
    print(t.to_string(index=False))
    print()
    print("%-22s %10s %8s  %s" % ("section", "removed", "added", "% of removed"))
    for s in ORDER:
        print("%-22s %10s %8s  %11.1f" % (s, format(totals[s][0], ","),
                                          format(totals[s][1], ","),
                                          100 * totals[s][0] / rem_all))
    print("%-22s %10s %8s" % ("TOTAL", format(rem_all, ","), format(add_all, ",")))
    print()
    print("What happened to the recommended description, of %d edited comments:" % n_ed)
    print("  kept in place                    : %d" % kept)
    print("  deleted with the whole section   : %d" % deleted)
    print("  replaced by an alternative       : %d" % switched)
    print("  replaced by something else       : %d" % rewritten)
    print()
    print("Of the %s characters removed, %s (%.1f%%) are the description strings"
          % (format(rem_all, ","), format(label_chars, ","),
             100 * label_chars / rem_all))
    print("themselves; the rest of the removal inside those sections is the")
    print("evidence-code justification printed beneath each description.")
    print("\n  %s" % os.path.join(OUT, "deployment_edits.csv"))


if __name__ == "__main__":
    main()
