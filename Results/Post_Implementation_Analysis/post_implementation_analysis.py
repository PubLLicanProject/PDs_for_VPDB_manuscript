"""
Deployment telemetry: what users did with the 37 pipeline-generated comments.

WHY
  The manuscript states the pipeline is in production but reports no outcome from
  the human review step it depends on. These 37 comments are the whole population
  posted since release, and the API preserves the original AI draft alongside the
  posted text, so the review step can be measured rather than asserted.

WHAT CAN AND CANNOT BE ANSWERED
  Answerable here: how many users, how many comments each, source of the paper,
  whether the draft was edited, by how much, which section, and what tier of gene
  users chose to comment on.

  NOT answerable, because only POSTED comments exist in this dataset:
    * abandonment, the number of drafts generated and never submitted. This is the
      true rejection rate and the single most important missing number. It needs
      instrumentation at generation time, not at submission.
    * time from generation to submission: only the submission date is recorded.

TWO SIMILARITY MEASURES, DELIBERATELY
  Headlines are short, so normalised Levenshtein is computed exactly, the same
  measure used to score PDs in the paper. Full comment bodies run to thousands of
  characters, where a single edit-distance ratio is both expensive and
  uninformative, so those are reported as a difflib sequence-matching ratio plus
  the count of characters inserted, deleted and replaced. The two are NOT
  interchangeable and are labelled separately throughout.

PRIVACY
  Authors are reported as anonymous indices. No name, organisation or user ID
  reaches any output file, consistent with the handling of user-comment records
  elsewhere in the paper.

Run:  py post_implementation_analysis.py
"""
import difflib
import os
import re

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "user_comments_full.tsv")
OUT = os.path.join(HERE, "results")
os.makedirs(OUT, exist_ok=True)

SECTIONS = ["Executive summary", "Details", "Evidence", "Additional inferences",
            "AI-suggested product description"]


def norm_lev(a, b):
    """Normalised Levenshtein similarity, 1 = identical. Exact, two-row DP."""
    a, b = str(a or ""), str(b or "")
    if not a and not b:
        return 1.0
    if not a or not b:
        return 0.0
    if len(a) < len(b):
        a, b = b, a
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return 1.0 - prev[-1] / max(len(a), len(b))


def split_sections(text):
    """-> {section: body}. Headings are 'Name:' alone on a line."""
    text = str(text or "")
    hits = [(m.start(), m.end(), m.group(1).strip())
            for m in re.finditer(r"^([A-Z][A-Za-z /'-]{3,45}):\s*$", text, re.M)]
    out = {}
    for i, (_s, e, name) in enumerate(hits):
        end = hits[i + 1][0] if i + 1 < len(hits) else len(text)
        key = next((s for s in SECTIONS if name.startswith(s)), name)
        out[key] = (out.get(key, "") + "\n" + text[e:end]).strip()
    return out


def diff_stats(a, b):
    """difflib ratio plus characters inserted / deleted / replaced."""
    a, b = str(a or ""), str(b or "")
    sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
    ins = dele = rep = 0
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "insert":
            ins += j2 - j1
        elif tag == "delete":
            dele += i2 - i1
        elif tag == "replace":
            rep += max(i2 - i1, j2 - j1)
    return sm.ratio(), ins, dele, rep


def main():
    d = pd.read_csv(SRC, sep="\t", dtype=str).fillna("")
    n = len(d)
    print("=" * 72)
    print("POST-IMPLEMENTATION TELEMETRY  -  %d comments" % n)
    print("=" * 72)

    # ---------------------------------------------------------------- uptake
    users = d["api.author.userId"].replace("", pd.NA).dropna()
    per_user = users.value_counts()
    print("\n1. UPTAKE")
    print("  distinct users                : %d" % per_user.size)
    print("  comments per user             : median %.0f, max %d"
          % (per_user.median(), per_user.max()))
    print("  users posting more than one   : %d (%d comments)"
          % ((per_user > 1).sum(), int(per_user[per_user > 1].sum())))
    print("  distinct genes                : %d" % d["Gene ID"].nunique())
    print("  distinct organisms            : %d" % d["Organism"].nunique())
    print("  component databases           : %s"
          % ", ".join("%s (%d)" % (k, v) for k, v in d["Database"].value_counts().items()))

    # api.commentDate is epoch milliseconds; the "Comment Date" column is the same
    # instant already rendered, so it is used directly.
    dates = pd.to_datetime(d["Comment Date"], errors="coerce")
    if dates.notna().any():
        print("  first / last comment          : %s / %s"
              % (dates.min().date(), dates.max().date()))
        by_month = dates.dt.to_period("M").value_counts().sort_index()
        print("  by month                      : %s"
              % ", ".join("%s %d" % (k, v) for k, v in by_month.items()))

    pd.DataFrame({"comments": per_user.values}).assign(
        user=["user_%02d" % (i + 1) for i in range(per_user.size)]
    )[["user", "comments"]].to_csv(os.path.join(OUT, "comments_per_user.csv"), index=False)

    # ---------------------------------------------------------------- source
    print("\n2. SOURCE OF THE PAPER")
    kind = d["api.aiProvenance.source.kind"].replace("", "unrecorded").value_counts()
    for k, v in kind.items():
        print("  %-28s: %d" % (k, v))
    has_pmid = (d["api.aiProvenance.source.pubmedId"] != "").sum()
    print("  with a PubMed identifier      : %d" % has_pmid)
    print("  PDF upload, no PMID           : %d" % (n - has_pmid))
    print("  (a PDF upload reaches literature the open-access route cannot)")

    # ----------------------------------------------------------------- edits
    print("\n3. EDITING")
    d["is_edited"] = d["api.aiProvenance.isEdited"].str.lower().eq("true")
    d["text_changed"] = d["api.content"].str.strip() != d["api.aiProvenance.originalContent"].str.strip()
    d["headline_changed"] = d["api.headline"].str.strip() != d["api.aiProvenance.originalHeadline"].str.strip()
    print("  flagged isEdited              : %d of %d" % (d.is_edited.sum(), n))
    print("  body text actually differs    : %d" % d.text_changed.sum())
    print("  headline actually differs     : %d" % d.headline_changed.sum())
    print("  posted completely unchanged   : %d (%.0f%%)"
          % ((~d.text_changed & ~d.headline_changed).sum(),
             100 * (~d.text_changed & ~d.headline_changed).mean()))
    flagged_identical = (d.is_edited & ~d.text_changed & ~d.headline_changed).sum()
    if flagged_identical:
        print("  flagged edited but identical  : %d (opened and saved without change)"
              % flagged_identical)

    ch = d[d.text_changed].copy()
    if len(ch):
        stats = ch.apply(lambda r: diff_stats(r["api.aiProvenance.originalContent"],
                                              r["api.content"]), axis=1, result_type="expand")
        ch[["ratio", "ins", "del", "rep"]] = stats
        ch["orig_len"] = ch["api.aiProvenance.originalContent"].str.len()
        ch["pct_changed"] = 100 * (ch["ins"] + ch["del"] + ch["rep"]) / ch["orig_len"]
        print("\n  Among the %d whose body changed (difflib ratio, NOT the PD Levenshtein):"
              % len(ch))
        print("    similarity to the draft     : median %.3f (min %.3f, max %.3f)"
              % (ch.ratio.median(), ch.ratio.min(), ch.ratio.max()))
        print("    characters added            : median %.0f" % ch.ins.median())
        print("    characters deleted          : median %.0f" % ch["del"].median())
        print("    share of the draft touched  : median %.1f%% (90th pct %.1f%%)"
              % (ch.pct_changed.median(), ch.pct_changed.quantile(0.9)))
        print("    changed by less than 5%%     : %d of %d"
              % ((ch.pct_changed < 5).sum(), len(ch)))
        print("    net length change           : median %+.0f characters"
              % (ch["api.content"].str.len() - ch.orig_len).median())
        pure = int((ch.ins + ch.rep == 0).sum())
        added_any = ch[ch.ins + ch.rep > 0]
        print("    PURE DELETIONS, nothing added: %d of %d" % (pure, len(ch)))
        print("    added anything at all        : %d, median %.0f characters"
              % (len(added_any), added_any.ins.median() if len(added_any) else 0))
        print("    -> editing is trimming, not rewriting")

    # WHO IS DOING THE EDITING. This must be reported with the edit rate, because
    # the edits are not independent observations: a single user accounts for most of
    # them, so "15 of 37 were edited" describes one person's editorial habit far more
    # than it describes how users in general treat the drafts.
    print("\n  CONCENTRATION, read this before quoting any edit rate:")
    byu = (d.groupby("api.author.userId")
           .agg(comments=("Comment ID", "size"), edited=("text_changed", "sum"))
           .sort_values("comments", ascending=False))
    top = byu.iloc[0]
    print("    users who edited anything   : %d of %d" % ((byu.edited > 0).sum(), len(byu)))
    print("    busiest user                : %d comments, %d edited"
          % (top.comments, top.edited))
    print("    that user's share of edits  : %d of %d" % (top.edited, byu.edited.sum()))
    print("    users posting only unedited : %d (%d comments)"
          % ((byu.edited == 0).sum(), int(byu.loc[byu.edited == 0, "comments"].sum())))
    byu.reset_index(drop=True).assign(
        user=["user_%02d" % (i + 1) for i in range(len(byu))]
    )[["user", "comments", "edited"]].to_csv(
        os.path.join(OUT, "edits_by_user.csv"), index=False)

    hl = d[d.headline_changed]
    if len(hl):
        sim = hl.apply(lambda r: norm_lev(r["api.aiProvenance.originalHeadline"],
                                          r["api.headline"]), axis=1)
        print("\n  Among the %d changed headlines (exact normalised Levenshtein):" % len(hl))
        print("    similarity to the draft     : median %.3f (min %.3f)"
              % (sim.median(), sim.min()))

    # --------------------------------------------------- which section edited
    print("\n4. WHICH SECTION WAS EDITED")
    rows = []
    for _, r in d.iterrows():
        o = split_sections(r["api.aiProvenance.originalContent"])
        p = split_sections(r["api.content"])
        for s in SECTIONS:
            a, b = o.get(s, ""), p.get(s, "")
            if not a and not b:
                continue
            rows.append({"comment": r["Comment ID"], "section": s,
                         "changed": a.strip() != b.strip(),
                         "removed": bool(a) and not b,
                         "orig_chars": len(a), "posted_chars": len(b)})
    sec = pd.DataFrame(rows)
    tbl = (sec.groupby("section")
           .agg(present=("changed", "size"), changed=("changed", "sum"),
                removed=("removed", "sum"))
           .reindex(SECTIONS).dropna(how="all"))
    tbl["pct_changed"] = (100 * tbl.changed / tbl.present).round(1)
    print(tbl.to_string())
    tbl.to_csv(os.path.join(OUT, "edits_by_section.csv"))
    sec.to_csv(os.path.join(OUT, "section_level_edits.csv"), index=False)

    # ------------------------------------------- what happened to the PD list
    print("\n5. THE SUGGESTED PRODUCT DESCRIPTIONS")
    bullets = lambda t: [b.strip() for b in re.findall(r"^- (.+)$", str(t or ""), re.M)]
    pdrows = []
    for _, r in d.iterrows():
        o = split_sections(r["api.aiProvenance.originalContent"]).get(
            "AI-suggested product description", "")
        p = split_sections(r["api.content"]).get("AI-suggested product description", "")
        ob, pb = bullets(o), bullets(p)
        pdrows.append({"comment": r["Comment ID"], "n_suggested": len(ob),
                       "n_posted": len(pb), "kept_all": len(ob) == len(pb) and len(ob) > 0,
                       "pruned": len(pb) < len(ob),
                       "pruned_kept_some": len(pb) < len(ob) and len(pb) > 0,
                       "section_dropped": bool(ob) and not pb})
    pdf = pd.DataFrame(pdrows)
    print("  comments with a PD section    : %d" % (pdf.n_suggested > 0).sum())
    print("  descriptions suggested        : median %.0f (total %d)"
          % (pdf.loc[pdf.n_suggested > 0, "n_suggested"].median(), pdf.n_suggested.sum()))
    print("  kept every suggestion         : %d" % pdf.kept_all.sum())
    print("  pruned but kept some          : %d" % pdf.pruned_kept_some.sum())
    print("  dropped the section entirely  : %d" % pdf.section_dropped.sum())
    print("  (pruning is the closest available signal to users choosing among RPD and APDs;")
    print("   which specific description was retained is not recorded as a structured field)")
    pdf.to_csv(os.path.join(OUT, "pd_section_outcomes.csv"), index=False)

    # ------------------------------------------------ what genes users chose
    print("\n6. WHAT USERS COMMENTED ON")
    scope = os.path.join(os.path.dirname(HERE), "04_User_Comment_Application",
                         "04_1_Scope", "gene_current_PD.tsv")
    if os.path.exists(scope):
        g = pd.read_csv(scope, sep="\t", dtype=str)
        gcol = next((c for c in g.columns if c.lower() in ("gene_id", "gene id")), None)
        pcol = next((c for c in g.columns if "product" in c.lower() or c.lower() == "pd"), None)
        ucol = next((c for c in g.columns if "uninformative" in c.lower()), None)
        if gcol:
            j = d.merge(g.drop_duplicates(gcol), left_on="Gene ID", right_on=gcol, how="left")
            print("  genes matched to a current PD : %d of %d"
                  % (j[gcol].notna().sum(), n))
            if ucol:
                u = j[ucol].astype(str).str.lower().isin(["true", "1"])
                print("  currently uninformative PD    : %d" % u.sum())
                print("  already has an informative PD : %d" % (j[gcol].notna() & ~u).sum())
            if pcol:
                j[["Gene ID", pcol] + ([ucol] if ucol else [])].to_csv(
                    os.path.join(OUT, "commented_genes_current_pd.csv"), index=False)
    else:
        print("  gene_current_PD.tsv not found; tier join skipped")

    d[["Comment ID", "Gene ID", "Database", "Organism", "is_edited",
       "text_changed", "headline_changed"]].to_csv(
        os.path.join(OUT, "per_comment_summary.csv"), index=False)

    print("\n7. NOT ANSWERABLE FROM THIS DATASET")
    print("  Abandonment: drafts generated and never posted. This is the true")
    print("  rejection rate and needs instrumentation at generation time.")
    print("  Time from generation to submission: only the submission date exists.")
    print("\nWritten to %s" % OUT)


if __name__ == "__main__":
    main()
