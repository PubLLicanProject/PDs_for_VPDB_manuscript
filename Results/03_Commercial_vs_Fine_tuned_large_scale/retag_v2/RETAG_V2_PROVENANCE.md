# Tier-change tagging, v2: provenance

Record of why the tagging was re-run and under what conditions. This file is
not part of the prompt. The prompt is `RETAG_V2_PROMPT.md`, read from disk and
sent verbatim by `retag_v2_run.py`, so the text behind the published labels is
recoverable exactly. v1 could not offer that (Supplementary Methods S7).

## Why it was re-run

The v1 taxonomy (Table S17) put eight mutually exclusive categories on one
axis. Two of them could both be true of the same pair, and
`nomenclature_style_swap` asserted both a form ("canonical family nomenclature
replaced by a functional, complex or localisation paraphrase") and a
consequence ("no information change") that do not follow from each other.

A blind re-grading of 100 triples agreed with the v1 tags on 94.9% of the
weighted frame on the correctness axis and 94.7% on direction, but on only
31.4% of that one class (`blind_check/BLIND_CHECK_FINDINGS.md`). The
disagreement was confined to that boundary.

v2 therefore asks two independent questions, so overlap is impossible and no
precedence rule is needed. `exchange` is new: where each PD holds something the
other lacks, v1 had to force the pair into gain or loss.

## Conditions

Model is `claude-opus-5`, the same model that produced the v1 tags,
deliberately: the only things that differ between the rounds are the prompt and
the blinding, so a change in the labels cannot be attributed to a change of
model.

Frame is the same 1,056 unique text triples as v1, built by the same collapse
as `blind_check/build_blind_sample.py`, so the rounds are comparable triple for
triple.

## Blinding

Not shown to the model: which system produced which description, which
description scored better, the similarity scores, the assigned quality tiers,
the tier transition, whether the pair came from the supplementary-material
comparison or the fine-tuned comparison, and the v1 tag and note.

PD_1 and PD_2 are in a randomised order (seed 20261022, PD_1 holds arm B on 514
of 1,056 rows), the case ids are opaque and the two comparisons are interleaved
so neither the id nor the row order encodes the comparison. The mapping is in
`retag_v2_blinding_key.csv`, which the analysis reads and the model never sees.

This removes the circularity recorded against v1, where the tagger could see
the arm names and the tier transition and so knew which description the metrics
had preferred before labelling it.

## Known limits of the labels

Information is added specificity, not added accuracy. The tagger cannot consult
the publication, so a confabulated detail counts as a gain (Rule 5). The
fine-tuned arm's confabulated FZC expansions, found by hand, are gains under
this prompt and are correctly so; the manuscript must say that the gain counts
measure specificity.

`different_entity` is a floor rather than an estimate, since the tagger can
only reach it where the curated PD is specific enough to adjudicate, and many
curated PDs are themselves generic or carry a putative qualifier.

## Development history

Kept here rather than in `RETAG_V2_RESULTS.md`, which reports the experiment
as run. Nothing below is a published result.

### The prompt was corrected once, mid-work

Two worked examples instructed `information: none` whenever identity is
`different_entity` or `refusal`, contradicting the prompt's own statement that
the three questions are independent. The human re-grading rejected that reading
in 17 of 19 such cases, and it is wrong on its face: a refusal paired with a
real description is a total loss of information, which is the signal the
supplementary-material claim rests on.

Rule 7 was added and the two examples rewritten. The 88 rows whose identity was
`different_entity` or `refusal` were re-classified under the final prompt. The
remaining 960 were not, on the ground that the correction governs only what to
answer once identity has failed and so cannot reach a same-entity row. The
as-run text is kept as `RETAG_V2_PROMPT_asrun_2026-10-22.md` and every row names
its own prompt in `retag_v2_tags.csv`.

That containment argument was checked. A sample of same-entity rows was
re-classified under both the final and the original prompt, and the movement
was the same either way, so the observed differences are the model's own
variability rather than the correction reaching rows it should not. The check
rests on 66 rows and two replicates, which is enough to support the containment
argument and not enough to quote a reproducibility rate. It is not reported.

### Refusal direction

Of the 17 refusal triples, the refusing side is identifiable from the text in
every case and no non-refusal triple matches the same pattern, so the direction
is derived rather than asked for. Where the correctness field flags the
non-refusing description as doubtful the direction reverses, on the reasoning
that a refusal is a correct report of insufficient evidence while a wrong name
discards that and asserts something false. Two triples reverse, both the
fine-tuned model answering where the commercial pipeline had declined. Rows are
marked `derived_refusal` or `derived_refusal_hallucination` in
`information_source`; the raw model replies in `retag_v2_tags.csv` are
untouched.

### An hypothesis that was tested and refuted

The first blind grading produced a weaker fine-tuned asymmetry, 1.9:1 against
the 7.2:1 published, and many of its notes read as preference statements rather
than descriptions of what moved. The hypothesis was that the first pass had
answered "which description is better" instead of "what changed". It was tested
by re-grading the same cases under the v2 rules, and it is refuted: the human
still answers directionally in 17 of the 19 disputed cases. The disagreement is
a genuine difference about whether a gene symbol carries the meaning of its
expansion, and is reported as such.

### Comparison with the original labels

Of the 92 triples the original tagging called `different_entity`, the
re-classification confirms 54, reclassifies 38 as the same protein described
differently, and finds 17 the original missed, 15 of which it had recorded as
an information change or a style swap. Both directions of error are present, so
the original count was not a simple undercount.
