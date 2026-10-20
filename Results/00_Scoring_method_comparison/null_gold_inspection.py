"""
What are the 207 randomly paired PDs that the decision tree would call Gold?

The null baseline pairs each generated PD with the curated PD of an unrelated
gene and runs the deployed tree over the result. 207 of 9,998 reach Gold. The
obvious benign explanation is that those are cases where the two genes genuinely
share a description, so the "wrong" curated PD is not wrong at all. This script
tests that, and it is only partly true: a small minority are the same label or a
family variant of it, and the rest are different proteins that happen to be
described in the same formulaic words.

Inputs   biomedbert_null_pairs_B_llm_vs_gold_scored2.csv
Outputs  null_gold_pairs.csv - every Gold pair with the reason it got there

Run from this directory:  py null_gold_inspection.py
"""
import re

import pandas as pd

SRC = "biomedbert_null_pairs_B_llm_vs_gold_scored2.csv"
OUT = "null_gold_pairs.csv"
THR_LEV, THR_BB = 0.5493230174081238, 0.9166175127029418

# Head nouns that carry no information about which protein is meant. A pair
# sharing only one of these is a vocabulary coincidence, not an agreement.
GENERIC = ("transferase", "ase", "protein", "component", "subunit", "factor",
           "kinase")

WS = re.compile(r"\s+")
PUNCT = re.compile(r"[^a-z0-9 ]")
FAMILY_NUMBER = re.compile(r"\s+[0-9]+[a-z]?$")


def squish(s):
    """Lowercase and collapse whitespace, exactly as render_null_v2.R does.

    Punctuation is deliberately NOT removed here. Removing it would drop five
    further pairs from the pool and three from the Gold set, and the published
    counts (9,998 and 207) are built on this rule. Those punctuation-only pairs
    are reported as a category of their own instead.
    """
    return WS.sub(" ", str(s).lower()).strip()


def words(s):
    """Lowercase word sequence, punctuation out."""
    return WS.sub(" ", PUNCT.sub(" ", str(s).lower())).strip()


def drop_putative(s):
    # "putative" records how an assignment was derived, not what the protein is,
    # and the scoring disregards it on both sides, so it goes here too.
    return WS.sub(" ", re.sub(r"\bputative\b", "", s)).strip()


def head_suffix(s):
    w = s.split()[-1] if s.split() else ""
    return next((k for k in GENERIC if w.endswith(k)), None)


def main():
    d = pd.read_csv(SRC)
    d["sa"], d["sb"] = d.text_a.map(squish), d.text_b.map(squish)

    # Same exclusions as the figure: a gene paired with itself is not a null
    # draw, and an identical pair is Gold by rule rather than by chance.
    pool = d[(d.gene_a != d.gene_b) & (d.sa != d.sb)].copy()
    gold = pool[(pool.levenshtein >= THR_LEV) &
                (pool.cosine_score >= THR_BB)].copy()
    print("pool %d, pass the Levenshtein gate %d, reach Gold %d (%.1f%%)"
          % (len(pool), int((pool.levenshtein >= THR_LEV).sum()), len(gold),
             100 * len(gold) / len(pool)))

    # a and b are the comparable forms: words only, "putative" dropped.
    gold["a"] = gold.text_a.map(words).map(drop_putative)
    gold["b"] = gold.text_b.map(words).map(drop_putative)
    ta, tb = gold.a.str.split().map(set), gold.b.str.split().map(set)
    gold["token_overlap"] = [len(x & y) / len(x | y) if (x | y) else 0.0
                             for x, y in zip(ta, tb)]

    S = lambda v: pd.Series(v, index=gold.index)
    same = S([x == y for x, y in zip(gold.a, gold.b)])
    # Identical as squished text would have been excluded from the pool, so a
    # pair that is identical once punctuation goes differs only by punctuation.
    by_num = S([FAMILY_NUMBER.sub("", x) == FAMILY_NUMBER.sub("", y) and x != y
                for x, y in zip(gold.a, gold.b)])
    contained = S([(x in y or y in x) and x != y
                   for x, y in zip(gold.a, gold.b)])
    suffix_only = ((gold.token_overlap == 0) &
                   gold.a.map(head_suffix).notna() &
                   (gold.a.map(head_suffix) == gold.b.map(head_suffix)))

    FORMULAIC = "different proteins, formulaic wording"
    cats = [("identical but for stray punctuation", same),
            ("same label, different family number", by_num),
            ("one label contained in the other", contained),
            ("no shared word, same head-noun morphology", suffix_only)]
    gold["reason"] = FORMULAIC
    seen = S(False)
    print("\nwhy each of the %d reached Gold:" % len(gold))
    for lab, m in cats:
        m = m & ~seen
        seen |= m
        gold.loc[m, "reason"] = lab
        print("  %-48s %3d  (%.0f%%)" % (lab, int(m.sum()),
                                         100 * m.sum() / len(gold)))
    print("  %-48s %3d  (%.0f%%)" % (FORMULAIC, int((~seen).sum()),
                                     100 * (~seen).mean()))
    shared = int((same | by_num | contained).sum())
    print("\n  -> the same-description explanation covers %d of %d (%.0f%%);"
          % (shared, len(gold), 100 * shared / len(gold)))
    print("     the other %d are genuine lookalikes." % (len(gold) - shared))

    # How close are they, really? The question the Results sentence has to answer
    # is not "do they share a word" but "do they describe the same kind of
    # protein". A lone shared "protein" does not; a shared multi-word phrase, a
    # shared specific head noun, or one description being a refinement of the
    # other does.
    EMPTY = {"putative", "conserved", "the", "of", "and", "a"}
    keep = lambda t: [w for w in t.split() if w not in EMPTY]

    def longest_shared_phrase(x, y):
        hay = " %s " % " ".join(y)
        best = 0
        for i in range(len(x)):
            for j in range(i + 1, len(x) + 1):
                if j - i > best and " %s " % " ".join(x[i:j]) in hay:
                    best = j - i
        return best

    A, B = gold.a.map(keep), gold.b.map(keep)
    phrase = S([longest_shared_phrase(x, y) for x, y in zip(A, B)])
    head_specific = S([bool(x and y and x[-1] == y[-1] and x[-1] != "protein")
                       for x, y in zip(A, B)])
    refinement = S([" ".join(x) in " ".join(y) or " ".join(y) in " ".join(x)
                    for x, y in zip(A, B)])
    nothing = S([not (set(x) & set(y)) for x, y in zip(A, B)])
    related = head_specific | refinement | (phrase >= 2)

    print("")
    print("how alike the two descriptions actually are:")
    for lab, m in [("same protein class, or one a refinement of the other", related),
                   ("  same specific head noun, not merely 'protein'", head_specific),
                   ("  one description contained in the other", refinement),
                   ("  share a phrase of two or more words", phrase >= 2),
                   ("share only an isolated generic word", ~related & ~nothing),
                   ("share no wording at all", nothing)]:
        print("  %-52s %3d (%.0f%%)" % (lab, int(m.sum()), 100 * m.mean()))
    gold["relatedness"] = pd.Series(
        ["same class or a refinement" if r else
         ("no shared wording" if n else "an isolated generic word only")
         for r, n in zip(related, nothing)], index=gold.index)

    head_same = gold.a.str.split().str[-1] == gold.b.str.split().str[-1]
    print("\nwhat the lookalikes have in common:")
    print("  the word 'protein' in both labels     %3d"
          % sum("protein" in x and "protein" in y for x, y in zip(ta, tb)))
    print("  the same head noun                    %3d" % int(head_same.sum()))
    print("  no shared word at all                 %3d"
          % int((gold.token_overlap == 0).sum()))
    print("  median token overlap                 %.2f" % gold.token_overlap.median())
    print("\nlength is not the driver: median words %.0f and %.0f in the Gold pairs,"
          % (gold.text_a.astype(str).str.split().str.len().median(),
             gold.text_b.astype(str).str.split().str.len().median()))
    print("  against %.0f and %.0f across the whole pool."
          % (pool.text_a.astype(str).str.split().str.len().median(),
             pool.text_b.astype(str).str.split().str.len().median()))

    cols = ["gene_a", "text_a", "gene_b", "text_b", "levenshtein",
            "cosine_score", "jaccard", "token_overlap", "reason", "relatedness"]
    gold[cols].sort_values(["reason", "token_overlap"],
                           ascending=[True, False]).to_csv(OUT, index=False)
    print("\nwrote %s" % OUT)


if __name__ == "__main__":
    main()
