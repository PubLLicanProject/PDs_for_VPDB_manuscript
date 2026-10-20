"""
Summary statistics for the null-baseline paragraph in the Results.

The published sentence was computed on an earlier matched set (n = 3,982) whose
provenance is unrecoverable, while Supplementary Figure 2E, F has been built all
along on 8,593 matched and 9,998 random pairs. This recomputes the matched side
on the set the figure actually shows, so the prose and the panels agree.

The random side is recomputed too, to confirm it is unchanged.

Inputs   ../03_Commercial_vs_Fine_tuned_large_scale/PD_rows_all_models_full_scored_for_plots.csv
         biomedbert_null_pairs_B_llm_vs_gold_scored2.csv
Run from 00_Scoring_method_comparison:  py null_baseline_stats.py
"""
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MATCHED = os.path.join(HERE, "..", "03_Commercial_vs_Fine_tuned_large_scale",
                       "PD_rows_all_models_full_scored_for_plots.csv")
RANDOM = os.path.join(HERE, "biomedbert_null_pairs_B_llm_vs_gold_scored2.csv")

m = pd.read_csv(MATCHED, low_memory=False)
matched = pd.DataFrame({"BioMedBERT": m.SemSim_RPD_embed1_cosine,
                        "Levenshtein": m.SemSim_RPD_levenshtein,
                        "Jaccard": m.SemSim_RPD_jaccard})

r = pd.read_csv(RANDOM)
squish = lambda s: s.astype(str).str.lower().str.replace(r"\s+", " ", regex=True).str.strip()
r = r[(r.gene_a != r.gene_b) & (squish(r.text_a) != squish(r.text_b))]
random = pd.DataFrame({"BioMedBERT": r.cosine_score,
                       "Levenshtein": r.levenshtein,
                       "Jaccard": r.jaccard})

print("%-12s %-9s %6s %6s %6s %7s" % ("", "pool", "n", "mean", "SD", "p95"))
print("-" * 52)
for name, df in (("matched", matched), ("random", random)):
    for metric in ("BioMedBERT", "Levenshtein", "Jaccard"):
        v = df[metric].dropna()
        print("%-12s %-9s %6d %6.3f %6.3f %7.3f"
              % (metric, name, len(v), v.mean(), v.std(), v.quantile(0.95)))
