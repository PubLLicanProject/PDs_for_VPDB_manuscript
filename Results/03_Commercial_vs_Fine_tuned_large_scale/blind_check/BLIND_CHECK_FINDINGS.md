# Blind re-check of the tier-change tags: what it found

Graded 21 October 2026. 99 of the 100 sampled triples carry a label (C055 is
blank). Arms were presented as A and B in a randomised order, 52 of 100
reversed, with no tier, score, arm name or LLM label visible. Run
`analyse_blind_check.py` for the agreement figures and
`reweight_blind_check.py` for what they imply for the published counts.

## Headline

| Reading | Unweighted | Weighted to 1,056 triples |
|---|---|---|
| All eight categories | 51.5% | 47.6% |
| Two no-change classes merged | 55.6% | 51.9% |
| Correctness axis only | 86.9% | **94.9%** |
| Direction, where both raters saw a change | 88.0% | **94.7%** |

Cohen's kappa on the eight-way comparison is 0.427.

## The disagreement is one boundary, not general unreliability

Every substantial disagreement sits on the line between
`nomenclature_style_swap` and `information_gain` / `information_loss`. The LLM
called 21 cases no-change that the grader called an information change;
7 went the other way. Nothing else moves: on the correctness axis, which asks
only whether the two arms name the same protein, name different proteins, or
leak pipeline text, the two raters agree on 94.9% of the weighted frame. Where
both agreed that information changed, they agreed on which arm held it in
94.7% of the weighted frame, with 3 outright direction flips in 25 cases.

## The cause is a contradiction in the rubric

`nomenclature_style_swap` is defined in Table S17 as

> Same entity, but canonical family nomenclature replaced by a functional,
> complex or localisation paraphrase. No information change.

with the worked example `cullin-1` against
`SCF ubiquitin ligase complex subunit CUL1`.

Those two sentences pull against each other. A functional, complex or
localisation paraphrase states something the canonical family name does not
state, so the clause "no information change" holds only if that content counts
as recoverable by a reader who already knows the family. The tagger followed
the definition and its example; the grader applied the more literal standard
that a stated function is information. Both are defensible and the rubric
does not adjudicate between them, which is why the eight-way figure is low.

Representative cases, all graded as an information change and all tagged
`nomenclature_style_swap`:

| Case | Arm A | Arm B |
|---|---|---|
| C028 | WD repeat domain 82 homolog | transcription termination factor Wdr82 |
| C076 | FTS/HOOK/FHIP complex component FTS | Fused Toes ortholog FTS |
| C013 | sporozoite maturation factor AP2-SP3 | ApiAP2 transcription factor AP2-SP3 |
| C047 | DNA replication licensing factor Cdc6 | cell division control protein 6 CDC6 |

Each is the same shape as the rubric's own `cullin-1` example.

Four of the grader's 51 directional labels say in their note that a no-change
class also applied (C025, C046, C047, C062). The sheet allowed one label per
row, so the overlap could only be recorded in prose. That is a defect in the
instrument, not in either rater.

## What it means for the published claims

**Safe.** Nothing on the correctness axis moves. The `different_entity`
claims, the only ones asserting that an arm is wrong, re-estimate to 20
triples for the supplementary comparison against 26 tagged, and 49 against 67
for the fine-tuned comparison, both well within sampling error. Direction
holds in both comparisons.

**Understated, not overstated.** Re-estimating prevalence from the grader's
labels moves triples into the directional classes in both comparisons:
supplementary `information_gain` 171 tagged against 273 re-estimated
(95% CI 201 to 344), fine-tuned `information_loss` 143 against 169
(95% CI 103 to 234). Every directional count in Table S5 is a lower bound on
the grader's standard.

**Needs softening.** Two things should not be stated as firmly as they are.

1. The asymmetry shrinks. Under the tags, fine-tuned loss outnumbers gain
   7.2 to 1 (143 against 20); under the re-estimate it is 1.9 to 1 (169
   against 87). The direction survives, the magnitude does not. The
   supplementary comparison moves the same way, 2.6 to 1 down to 1.7 to 1.
2. The Table S5 note reads "Nomenclature convention splits almost
   symmetrically, as it should." The symmetry is partly an artefact of a class
   that absorbed cases belonging elsewhere, so it is not evidence of a
   well-behaved taxonomy.

**Untouched.** This exercise covers only the tier-change tagging
(1,056 triples, `claude-opus-5`, Table S17). The Bronze failure-type
classification (2,475 descriptions, `claude-opus-4-8`, Tables S9 to S11,
Figure 3C and 3D) is a separate exercise with its own verification at 93.9%
and 91.0%, and none of the above bears on it or on the central claim that the
similarity metrics track phrasing convention.

## Recommended disclosure

Report the correctness-axis and direction figures as the validation, state the
eight-way figure alongside it, and say plainly that the
`nomenclature_style_swap` boundary did not reproduce and why. A blind check
that locates a definitional defect is a more useful result than one that
returns a high number, provided the defect is reported rather than smoothed
over by re-grading against the tagger's labels.
