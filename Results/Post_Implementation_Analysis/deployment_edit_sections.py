"""
Section-by-section diff of the 17 edited comments, so a removal can be attributed.

WHY
  Table S16 reports characters removed and added for the whole comment, which
  cannot distinguish a user deleting the alternative descriptions from a user
  disagreeing with the recommended one. Those two mean opposite things for the
  manuscript: the first is trimming length, the second is the human review step
  catching the pipeline out. This splits the diff by section.

SECTIONS
  Headline, then the body sections in the order the comment carries them:

    Executive summary
    Details
    RPD                     the FIRST bullet of the AI-suggested product
                            description section, which is the recommended PD
    APDs                    the remaining bullets, the alternatives
    Evidence
    Additional inferences

  A product-description bullet is its "- <description> [codes]" line plus the
  indented justification beneath it, so deleting a justification counts against
  the description it belongs to.

CHARACTERS REMOVED AND ADDED
  Per section, from a character-level difflib diff of draft against posted. A
  replace contributes its draft span to removed and its posted span to added, so
  a rewritten passage shows in both and the columns are not a net change. A
  section absent from the posted comment counts wholly as removed.

WHAT IS NOT AUTOMATED
  The per-comment classification in Table S16 is assigned by reading
  deployment_edit_cases.md, not by this script. A rule over character counts
  cannot tell a disagreement from a trim, which is the whole question.

Run:  py deployment_edit_sections.py
"""
import difflib
import os
import re

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "user_comments_full.tsv")
OUT = os.path.join(HERE, "results")
os.makedirs(OUT, exist_ok=True)

BODY_SECTIONS = ["Executive summary", "Details", "AI-suggested product description",
                 "Evidence", "Additional inferences"]
# Reporting order, which is the order the comment itself carries.
ORDER = ["Headline", "Executive summary", "Details", "RPD", "APDs",
         "Evidence", "Additional inferences"]


def squish(s):
    return re.sub(r"\s+", " ", str(s or "")).strip()


def split_sections(text):
    """
    -> {section: body}. Headings are 'Name:' alone on a line.

    Three users stripped the headings and posted the summary as a bare
    paragraph. With no heading to attach it to, that surviving text belongs to no
    section, and the diff then reports the executive summary as deleted and the
    replacement prose as added nowhere. Unheaded text is therefore read as the
    executive summary, which is what those comments in fact are.
    """
    text = str(text or "")
    hits = [(m.start(), m.end(), m.group(1).strip())
            for m in re.finditer(r"^([A-Z][A-Za-z /'-]{3,45}):\s*$", text, re.M)]
    if not hits:
        return {"Executive summary": text.strip()} if text.strip() else {}
    out = {}
    for i, (_s, e, name) in enumerate(hits):
        end = hits[i + 1][0] if i + 1 < len(hits) else len(text)
        key = next((s for s in BODY_SECTIONS if name.startswith(s)), name)
        out[key] = (out.get(key, "") + "\n" + text[e:end]).strip()
    return out


def suggestions(pd_section):
    """The PD bullets, each as its '- ...' line plus the indented lines under it."""
    out = []
    for line in str(pd_section or "").split("\n"):
        if re.match(r"^\s*-\s+\S", line) and not line.startswith((" ", "\t")):
            out.append([line.strip()])
        elif out and line.strip():
            out[-1].append(line.strip())
    return ["\n".join(b) for b in out]


def label_of(bullet):
    """The description itself, without the evidence codes or the justification."""
    head = str(bullet or "").split("\n")[0]
    head = re.sub(r"^\s*-\s*", "", head)
    return squish(re.sub(r"\s*\[[^\]]*\]\s*$", "", head))


def removed_added(a, b):
    a, b = str(a or ""), str(b or "")
    sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
    rem = add = 0
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag in ("delete", "replace"):
            rem += i2 - i1
        if tag in ("insert", "replace"):
            add += j2 - j1
    return rem, add


def parts(headline, body):
    """-> {reporting section: text}, with the PD section split into RPD and APDs."""
    sec = split_sections(body)
    sug = suggestions(sec.get("AI-suggested product description", ""))
    p = {"Headline": headline,
         "RPD": sug[0] if sug else "",
         "APDs": "\n".join(sug[1:])}
    for s in ("Executive summary", "Details", "Evidence", "Additional inferences"):
        p[s] = sec.get(s, "")
    return p, sug


def main():
    d = pd.read_csv(SRC, sep="\t", dtype=str).fillna("")

    rows, md = [], []
    md += ["# The 17 edited comments, section by section", "",
           "Read this to assign the one-line classification in Table S16. Characters",
           "removed and added are per section; a rewritten passage counts in both.", ""]

    for _, r in d.iterrows():
        dh, ph = r["api.aiProvenance.originalHeadline"], r["api.headline"]
        db, pb = r["api.aiProvenance.originalContent"], r["api.content"]
        if squish(dh) == squish(ph) and squish(db) == squish(pb):
            continue

        dp, dsug = parts(dh, db)
        pp, psug = parts(ph, pb)
        draft_labels = [label_of(b) for b in dsug]
        post_labels = [label_of(b) for b in psug]

        for sec in ORDER:
            rem, add = removed_added(dp[sec], pp[sec])
            rows.append({"comment_id": r["Comment ID"], "gene": r["Gene ID"],
                         "section": sec, "removed": rem, "added": add,
                         "draft_chars": len(dp[sec]), "posted_chars": len(pp[sec])})

        # Signals that bear on the three questions the editor asked.
        rpd_kept = bool(post_labels) and post_labels[0] == draft_labels[0] if draft_labels else None
        rpd_gone = len(post_labels) == 0
        switched = bool(post_labels) and post_labels[0] in draft_labels[1:]
        promoted = squish(ph) in draft_labels

        md += ["## %s  ·  %s  ·  %s" % (r["Comment ID"], r["Gene ID"], r["Organism"]), "",
               "| Section | Removed | Added | Draft chars |", "|---|---|---|---|"]
        for sec in ORDER:
            rem, add = removed_added(dp[sec], pp[sec])
            md += ["| %s | %s | %s | %s |" % (sec, format(rem, ","), format(add, ","),
                                              format(len(dp[sec]), ","))]
        md += ["",
               "**Headline draft:** %s" % squish(dh),
               "",
               "**Headline posted:** %s" % squish(ph),
               ""]
        if promoted:
            md += ["> The posted headline is suggestion %d of the draft."
                   % (draft_labels.index(squish(ph)) + 1), ""]
        md += ["**Suggested descriptions in the draft (%d):**" % len(draft_labels), ""]
        for i, lb in enumerate(draft_labels, 1):
            md += ["%d. %s%s" % (i, lb, "  <- kept" if lb in post_labels else "")]
        md += ["", "**Suggested descriptions posted (%d):**" % len(post_labels), ""]
        md += ([("%d. %s" % (i, lb)) for i, lb in enumerate(post_labels, 1)]
               or ["(the whole section was deleted)"])
        md += ["",
               "RPD kept: %s · switched to an alternative: %s · whole section deleted: %s"
               % (rpd_kept, switched, rpd_gone), ""]

        rows[-1]["_"] = None  # keep pandas from widening dtypes oddly
        md += ["---", ""]

    t = pd.DataFrame(rows).drop(columns=[c for c in ("_",) if c in rows[-1]])
    t.to_csv(os.path.join(OUT, "deployment_edit_sections.csv"), index=False)
    with open(os.path.join(OUT, "deployment_edit_cases.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(md))

    n = t.comment_id.nunique()
    print("edited comments: %d" % n)
    print()
    agg = (t.groupby("section")[["removed", "added"]].sum()
           .reindex(ORDER))
    agg["comments touched"] = (t[t.removed + t.added > 0].groupby("section")
                               .comment_id.nunique().reindex(ORDER).fillna(0).astype(int))
    agg["% of all removed"] = (100 * agg.removed / agg.removed.sum()).round(1)
    print(agg.to_string())
    print()
    print("  %s" % os.path.join(OUT, "deployment_edit_cases.md"))
    print("  %s" % os.path.join(OUT, "deployment_edit_sections.csv"))


if __name__ == "__main__":
    main()
