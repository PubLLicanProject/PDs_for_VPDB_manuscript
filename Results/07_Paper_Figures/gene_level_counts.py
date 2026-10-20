"""
Gene-level counts to sit beside the gene-paper-pair counts in the paper.

WHY
  Every number in the manuscript is in gene-paper pairs, but the deliverable a
  reader cares about is genes: how many genes now have a usable description. A
  gene can be commented on against several publications, so the two units differ
  and the abstract's "1,259 descriptions for genes that currently have
  uninformative ones" reads as genes while being pairs.

THE COUNTING RULE, WHICH MUST BE STATED WHEREVER THESE NUMBERS APPEAR
  A gene appearing in several pairs is counted once, under its BEST outcome,
  ranked substantive > compartment-only > placeholder > blocked. Counting a gene
  once per category would double-count it and the columns would not sum to the
  gene total. The per-category gene counts without this rule are also written
  out, as _any.csv, because they are the right numbers for "how many genes did
  the pipeline return a placeholder for at least once".

  Tier is a property of the gene for tier 1 and of the gene-paper pair for tiers
  2 and 3, so a gene can hold more than one tier. Genes are assigned to their
  lowest-numbered tier for the gene-level table.

Classification matches judge_dashboard_v2.R exactly. If that script's regexes
change, change them here too.

Run:  py gene_level_counts.py
"""
import os
import re

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
UC = os.path.join(REPO, "Results", "04_User_Comment_Application")
LS = os.path.join(REPO, "Results", "03_Commercial_vs_Fine_tuned_large_scale")
OUT = HERE

GUARD = re.compile(r"no relevant gene info|cannot be recommended|not applicable|no supported pd", re.I)
PLACE = re.compile(r"^\s*(hypothetical protein|conserved protein|protein)\s*(,\s*(conserved|putative|unknown function))?\s*$", re.I)
# The compartment word must be followed directly by "protein", optionally via
# "membrane". Kept identical to judge_dashboard_v2.R; see the note there for why the
# earlier [\w\- ]* wildcard was wrong.
COMP = re.compile(r"^\s*(mitochondrial|nuclear|nuclear-encoded mitochondrial|cytoplasmic|membrane|exported|secreted)([ -](inner |outer )?membrane)?\s+protein\s*(,\s*(conserved|putative))?\s*$", re.I)

RANK = ["substantive description", "compartment-only string",
        "placeholder string", "blocked by pipeline guardrail"]


def classify(d):
    d = "" if pd.isna(d) else str(d)
    if GUARD.search(d):
        return "blocked by pipeline guardrail"
    if PLACE.match(d):
        return "placeholder string"
    if COMP.match(d):
        return "compartment-only string"
    return "substantive description"


def load():
    scope = pd.read_csv(os.path.join(UC, "04_1_Scope", "scope_tiers.tsv"), sep="\t", dtype=str)
    status = pd.read_csv(os.path.join(UC, "04_2_Results", "pipeline_status_by_pair.tsv"), sep="\t", dtype=str)
    rows = pd.read_csv(os.path.join(UC, "04_2_Results", "PD_rows_user_comments.csv"), dtype=str, low_memory=False)

    desc = rows[(rows.PD_type == "RPD") & rows.description.notna() &
                (rows.description.str.strip() != "")].copy()
    desc["gene_id"] = desc.gene_ID.str.strip()
    desc["pmid"] = desc.pmid.str.strip()
    desc = desc.drop_duplicates(["gene_id", "pmid"])[["gene_id", "pmid", "description"]]

    sc = scope[["gene_id", "pmid", "tier"]].drop_duplicates(["gene_id", "pmid"])
    p = (status[status.outcome.isin(["recommended_pd", "guardrail_blocked"])]
         .merge(desc, on=["gene_id", "pmid"], how="left")
         .merge(sc, on=["gene_id", "pmid"], how="left"))
    p = p[p.tier.notna()].copy()
    p["category"] = [("blocked by pipeline guardrail" if o == "guardrail_blocked" else classify(d))
                     for o, d in zip(p.outcome, p.description)]
    return scope, p


def main():
    scope, p = load()
    rank = {c: i for i, c in enumerate(RANK)}

    # --- scope, in both units ------------------------------------------------
    sc_tier = (scope.groupby("tier")
               .agg(pairs_in_scope=("gene_id", "size"),
                    genes_in_scope=("gene_id", "nunique")).reset_index())

    # --- processed, in both units -------------------------------------------
    pr_tier = (p.groupby("tier")
               .agg(pairs_processed=("gene_id", "size"),
                    genes_processed=("gene_id", "nunique")).reset_index())

    # --- best outcome per gene, within tier ---------------------------------
    p["rk"] = p.category.map(rank)
    best = (p.sort_values("rk").drop_duplicates(["tier", "gene_id"])
            .groupby(["tier", "category"]).gene_id.nunique().unstack(fill_value=0))
    best = best.reindex(columns=RANK, fill_value=0)

    pairs = pd.crosstab(p.tier, p.category).reindex(columns=RANK, fill_value=0)

    # --- genes in ANY pair of that category (columns will not sum) ----------
    any_cat = (p.groupby(["tier", "category"]).gene_id.nunique()
               .unstack(fill_value=0).reindex(columns=RANK, fill_value=0))

    # --- the headline, deduplicated across tiers too -------------------------
    g_best = p.sort_values("rk").drop_duplicates("gene_id")
    headline = g_best.category.value_counts().reindex(RANK, fill_value=0)

    # --- the editor's table --------------------------------------------------
    tbl = sc_tier.merge(pr_tier, on="tier", how="left")
    tbl["pairs_substantive"] = tbl.tier.map(pairs["substantive description"]).fillna(0).astype(int)
    tbl["genes_substantive"] = tbl.tier.map(best["substantive description"]).fillna(0).astype(int)
    tbl["genes_per_pair"] = (tbl.genes_processed / tbl.pairs_processed).round(3)
    tbl.to_csv(os.path.join(OUT, "gene_level_counts.csv"), index=False)

    pairs.to_csv(os.path.join(OUT, "gene_level_by_category_pairs.csv"))
    best.to_csv(os.path.join(OUT, "gene_level_by_category_genes_best.csv"))
    any_cat.to_csv(os.path.join(OUT, "gene_level_by_category_genes_any.csv"))

    pd.set_option("display.width", 200)
    print("SCOPE AND PROCESSED, BOTH UNITS")
    print(tbl.to_string(index=False))
    print()
    print("PAIRS by tier and output category")
    print(pairs.to_string())
    print()
    print("GENES by tier and output category, best outcome per gene (columns sum to the gene total)")
    print(best.to_string())
    print()
    print("GENES in at least one pair of that category (columns do NOT sum)")
    print(any_cat.to_string())
    print()
    print("ALL TIERS, each gene once under its best outcome")
    print(headline.to_string())
    print()
    print("distinct genes processed, all tiers: %d from %d pairs" % (p.gene_id.nunique(), len(p)))

    # --- large-scale validation set, for the same note in Table 1 -----------
    f = os.path.join(LS, "LARGE_SCALE_WITH_SUPP", "analysis_set_RPD.csv")
    if os.path.exists(f):
        a = pd.read_csv(f, low_memory=False)
        print()
        print("LARGE-SCALE VALIDATION SET")
        print("  pairs %d  genes %d  publications %d"
              % (len(a), a.gene_ID.nunique(), a.pmid.nunique()))
        g = (a.assign(gold=a.tier_class.str.startswith("Gold"))
             .groupby("gene_ID").gold.any())
        print("  genes with at least one Gold description: %d (%.1f%% of genes)"
              % (g.sum(), 100 * g.mean()))

    print("\nTables written to %s" % OUT)


if __name__ == "__main__":
    main()
