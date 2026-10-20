# JT verification batch, 100 examples

A blinded hand check of 100 LLM labels in `../low_scorers_review_annotated.csv`,
covering the labels behind Figure 3C and 3D.

| Script | |
|---|---|
| `../build_JT_verification_batch.py` | draws the stratified, shuffled, blinded batch |
| `../score_JT_verification.py` | scores the graded batch against the LLM labels, weighted and unweighted |

**The batch files (graded sheet, answer key, strata table, gene-symbol cache) and the
scorer's outputs are not in this repository.** The builder also reads
`merged_gaf.tsv`, which is not distributed, so neither script runs from a clone.

## Columns graded

| Column | Checks |
|---|---|
| `JT_failure_type` | Figure 3D failure type |
| `JT_agreement` | Figure 3D Yes/Review/No |
| `JT_llm_level` | Figure 3C, generated PD level |
| `JT_curated_level` | Figure 3C, curated PD level |

## Sample

Drawn from the 2,475-row review set, restricted to the 1,810 rows whose gene carries
a VEuPathDB symbol (`merged_gaf.tsv` column 2, `DB_Object_Symbol`). Every cell with
fewer than 10 members is taken whole.

| Failure type | Agreement | With a symbol | Drawn | Weight |
|---|---|---|---|---|
| symbol_collapse | No | 18 | 18 | 1.00 |
| llm_no_content | No | 37 | 10 | 3.70 |
| llm_no_content | Review | 1 | 1 | 1.00 |
| llm_no_content | Yes | 4 | 4 | 1.00 |
| llm_too_terse | Review | 2 | 2 | 1.00 |
| llm_too_terse | Yes | 56 | 10 | 5.60 |
| nomenclature_divergence | No | 8 | 8 | 1.00 |
| nomenclature_divergence | Review | 34 | 10 | 3.40 |
| nomenclature_divergence | Yes | 912 | 15 | 60.80 |
| shared_symbol_reframed | No | 2 | 2 | 1.00 |
| shared_symbol_reframed | Review | 5 | 5 | 1.00 |
| shared_symbol_reframed | Yes | 731 | 15 | 48.73 |

The grading sheet carries no LLM label, metric, tier or stratum; rows are shuffled
and `row_id` is assigned after shuffling.

## Result

100 of 100 graded. Agreement as printed by the scorer:

| | Unweighted | Weighted |
|---|---|---|
| failure type, as graded | 68.0% | 66.1% |
| failure type, naming categories merged | 81.0% | 91.0% |
| generated PD level, as graded | 73.0% | 70.7% |
| generated PD level, `author_suggested` set aside | 78.5% | 82.4% |
| generated PD level, + function levels merged | 89.2% | 98.5% |
| curated PD level, as graded | 67.0% | 61.7% |
| curated PD level, + both adjustments | 81.0% | 70.5% |
| agreement (Yes/Review/No) | 74.0% | 93.9% |

All 18 `symbol_collapse` rows are in the sample.
