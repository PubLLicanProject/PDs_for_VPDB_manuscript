"""
Is the fungal Bronze rate concentrated in a few papers, and is it a naming issue?

WHY
  Fungi is the weakest genus group in Figure 3A: 51.7% Gold against 60-73% for
  the apicomplexans and trypanosomatids. AJ recalls the fungal low scores coming
  from a small number of papers and being mostly a house-style difference rather
  than wrong biology. This checks both halves of that recollection, so the
  Results either gains a sentence or does not.

WHAT IT REPORTS
  1. the fungal tier split, and the Bronze pairs per publication: the top 10
     PMIDs by Bronze count and the share of all fungal Bronze they carry
  2. a concentration comparison against the other genus groups, because a top-10
     share means nothing without one: fungal papers may simply be larger
  3. the failure-type split of the fungal Bronze pairs, from the 2,475-row
     2,475-row classified review set, beside the split for every other genus

  Coverage is stated rather than assumed: only the low-scoring pairs were read,
  so the failure-type split covers the reviewed subset of fungal Bronze, not all
  of it, and the printed percentages carry that denominator.

INPUTS
  LARGE_SCALE_WITH_SUPP/analysis_set_RPD.csv          tier and genus per pair
  for_manual_review/low_scorers_review_annotated.csv  failure type, 2,475 pairs

Run:  py fungi_bronze_concentration.py
"""
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "fungi_bronze")
os.makedirs(OUT, exist_ok=True)

BRONZE = "Bronze (acceptable or worse)"
GOLD = "Gold (excellent)"
NAMING = ["nomenclature_divergence", "shared_symbol_reframed"]


def pct(n, d):
    return 100.0 * n / d if d else float("nan")


def main():
    a = pd.read_csv(os.path.join(HERE, "LARGE_SCALE_WITH_SUPP",
                                 "analysis_set_RPD.csv"),
                    dtype=str, low_memory=False).fillna("")
    rv = pd.read_csv(os.path.join(HERE, "for_manual_review",
                                  "low_scorers_review_annotated.csv"),
                     dtype=str, low_memory=False)

    # ---- 1. the fungal tier split ------------------------------------------
    f = a[a.genus_group == "Fungi"]
    print("FUNGI, %s pairs over %s publications and %s species"
          % (len(f), f.pmid.nunique(), f.species_short.nunique()))
    for tier, n in f.tier_class.value_counts().items():
        print("  %-30s %4d  %5.1f%%" % (tier, n, pct(n, len(f))))

    fb = f[f.tier_class == BRONZE]
    print("\nBRONZE: %d pairs over %d publications" % (len(fb), fb.pmid.nunique()))

    # ---- 2. concentration ---------------------------------------------------
    per_paper = fb.pmid.value_counts()
    top = per_paper.head(10)
    print("\nTop 10 publications by fungal Bronze count")
    print("  %-12s %6s %8s %8s  %s" % ("PMID", "bronze", "of paper", "cum %",
                                       "species"))
    cum = 0
    for pmid, n in top.items():
        cum += n
        sp = ", ".join(sorted(f[f.pmid == pmid].species_short.unique()))
        print("  %-12s %6d %8d %7.1f%%  %s"
              % (pmid, n, (f.pmid == pmid).sum(), pct(cum, len(fb)), sp))
    print("  top 10 of %d publications carry %d of %d Bronze pairs (%.1f%%)"
          % (fb.pmid.nunique(), top.sum(), len(fb), pct(top.sum(), len(fb))))

    # A top-10 share is only comparable where the groups have comparable
    # numbers of papers, so the top-2 share is given beside it.
    print("\nSame measure for every genus group, so the share has a yardstick")
    print("  %-12s %7s %7s %8s %8s %8s" % ("genus", "bronze", "papers",
                                           "top2 %", "top10", "top10 %"))
    conc = []
    for g, sub in a.groupby("genus_group"):
        b = sub[sub.tier_class == BRONZE]
        if not len(b):
            continue
        per = b.pmid.value_counts()
        conc.append((g, len(b), b.pmid.nunique(), pct(per.head(2).sum(), len(b)),
                     per.head(10).sum(), pct(per.head(10).sum(), len(b))))
        print("  %-12s %7d %7d %7.1f%% %8d %7.1f%%" % conc[-1])

    # The test of the recollection: does the fungal Gold rate recover once the
    # Bronze-heaviest papers are set aside? If the low scores are an artefact of
    # a few papers, it should.
    print("\nFungal tier split with the Bronze-heaviest publications left out")
    print("  %-14s %6s %8s %8s" % ("left out", "pairs", "gold", "bronze"))
    for k in (0, 1, 2, 5, 10):
        drop = set(per_paper.head(k).index)
        sub = f[~f.pmid.isin(drop)]
        print("  %-14s %6d %7.1f%% %7.1f%%"
              % ("none" if k == 0 else "top %d papers" % k, len(sub),
                 pct((sub.tier_class == "Gold (excellent)").sum(), len(sub)),
                 pct((sub.tier_class == BRONZE).sum(), len(sub))))

    print("\n  the two largest contributors, in full")
    for pmid in per_paper.head(2).index:
        sub = f[f.pmid == pmid]
        print("  PMID %s  %s  %d pairs" % (pmid, sub.species_short.iloc[0],
                                           len(sub)))
        for tier, n in sub.tier_class.value_counts().items():
            print("      %-30s %4d  %5.1f%%" % (tier, n, pct(n, len(sub))))

    # ---- 2b. the one publication the Results sentence rests on --------------
    # Named here rather than derived, because the Results cites it by name and
    # the number behind that sentence must be reproducible from this script.
    SENTENCE_PMID = "25299517"
    sp = f[f.pmid == SENTENCE_PMID]
    without = f[f.pmid != SENTENCE_PMID]
    print("\nThe single publication behind the Results sentence, PMID %s"
          % SENTENCE_PMID)
    print("  %d of %d fungal pairs, %d genes, %s"
          % (len(sp), len(f), sp.gene_ID.nunique(), sp.species_short.iloc[0]))
    print("  Gold within it            %5.2f%%  (%d of %d)"
          % (pct((sp.tier_class == GOLD).sum(), len(sp)),
             (sp.tier_class == GOLD).sum(), len(sp)))
    print("  fungal Gold with it       %5.2f%%  (%d of %d)"
          % (pct((f.tier_class == GOLD).sum(), len(f)),
             (f.tier_class == GOLD).sum(), len(f)))
    print("  fungal Gold without it    %5.2f%%  (%d of %d)"
          % (pct((without.tier_class == GOLD).sum(), len(without)),
             (without.tier_class == GOLD).sum(), len(without)))
    print("  distinct curated descriptions across those pairs: %d"
          % sp.Official_Description.nunique())
    for txt, n in sp.Official_Description.value_counts().items():
        print("    %d x  %s" % (n, txt))
    print("  generated descriptions naming the same family with the author's")
    print("  symbol appended: %d of %d"
          % (sp.RPD.str.contains("FZC", case=False, na=False).sum(), len(sp)))

    # ---- 3. failure types ---------------------------------------------------
    rv = rv.assign(failure=lambda d: d.failure_type.where(
        ~d.failure_type.isin(NAMING), "naming_divergence"))
    key = set(zip(fb.gene_ID.str.strip(), fb.pmid.str.strip()))
    rvf = rv[[(g, p) in key for g, p in
              zip(rv.gene_ID.str.strip(), rv.pmid.str.strip())]]

    print("\nFailure type of the fungal Bronze pairs")
    print("  reviewed: %d of %d fungal Bronze pairs (%.1f%%); only the"
          % (len(rvf), len(fb), pct(len(rvf), len(fb))))
    print("  low-scoring pairs were read, so the rest are not in the review set")
    for ft, n in rvf.failure.value_counts().items():
        print("    %-26s %4d  %5.1f%% of reviewed" % (ft, n, pct(n, len(rvf))))

    print("\n  against every other genus in the review set")
    tab = (rv.assign(grp=lambda d: d.genus.where(d.genus.isin(["Fungi"]) |
                                                 ~d.genus.isna(), "other"))
           .pivot_table(index="genus", columns="failure", values="pmid",
                        aggfunc="count", fill_value=0))
    share = tab.div(tab.sum(axis=1), axis=0).mul(100).round(1)
    print(share.to_string())

    # ---- files --------------------------------------------------------------
    paper = (fb.groupby("pmid")
             .agg(bronze_pairs=("gene_ID", "size"),
                  species=("species_short", lambda s: ", ".join(sorted(set(s)))))
             .join(f.groupby("pmid").size().rename("pairs_in_paper"))
             .sort_values("bronze_pairs", ascending=False))
    paper["pct_of_fungal_bronze"] = (100 * paper.bronze_pairs / len(fb)).round(1)
    paper.to_csv(os.path.join(OUT, "fungi_bronze_by_publication.csv"))

    rvf.groupby("failure").size().rename("pairs").to_frame().to_csv(
        os.path.join(OUT, "fungi_bronze_failure_type.csv"))
    pd.DataFrame(conc, columns=["genus_group", "bronze_pairs", "publications",
                                "top2_pct", "top10_pairs", "top10_pct"]).to_csv(
        os.path.join(OUT, "bronze_concentration_by_genus.csv"), index=False)
    print("\n  %s" % OUT)


if __name__ == "__main__":
    main()
