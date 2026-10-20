"""
Token usage, wall-clock time and API cost per pipeline stage, from the status JSONs.

WHY
  Methods states that every step writes token usage and wall-clock time, and the
  paper's motivation is curator capacity, but no cost or throughput figure
  appears anywhere. This reads the usage records the pipeline already wrote.

FOUR USAGE SCHEMAS ARE PRESENT AND THEY ARE NOT INTERCHANGEABLE
  A. Anthropic direct, with prompt caching:
       input_tokens, output_tokens, cache_creation_input_tokens, cache_read_input_tokens
     Cache writes are billed at 1.25x the input rate and cache reads at 0.10x, so
     treating either as ordinary input tokens is wrong in both directions. Most
     Stage 1 calls are of this kind, and their `input_tokens` is around 50
     because the paper text is in the cache-write field, not the input field.
     Reading only input_tokens makes Stage 1 look almost free.
  B. Anthropic direct, no caching: input_tokens, output_tokens.
  C. OpenRouter: prompt_tokens, completion_tokens AND a `cost` field carrying the
     amount actually billed. Where `cost` is present it is used verbatim, in
     preference to anything recomputed from token counts.
  D. evaluateUserCommentAlignment: comment_count only. Not an LLM call. Excluded
     from cost, reported separately so its absence is deliberate rather than an
     oversight.

  A further 580 leaves carry `usage: null`. These are calls that failed before a
  usage record came back. They are counted as calls of unknown cost and reported,
  never silently dropped or treated as zero-cost successes.

TWO API ROUTES, BOTH OF THEM THE REAL PIPELINE
  Calls went out over two routes, and the split is NOT deployed against
  development: 2,297 user-comment pairs and all 463 set-expansion pairs ran over
  OpenRouter, the rest direct. Both are the deployed pipeline on Sonnet 4 or 4.5.
  The route matters only for how reliable the cost figure is. OpenRouter reports
  the amount actually billed, so that cost is exact. Anthropic-direct cost is
  reconstructed from token counts at list price, so it ignores any discount and
  is an upper bound. The headline pools both; the route split is reported so the
  provenance of each half is visible.

WHAT IS STILL NOT CAPTURED
  Retries that the pipeline absorbed internally without writing a status leaf.
  That makes the deployed figures a lower bound by an unknown but small margin.

Run:  py extract_costs.py
"""
import json
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = HERE

OUT_ROOT = r"C:\Users\jtzve\Desktop\VPDB_AI_gene_paper_summary\out"

# Deployed pipeline runs. One directory is one run, and a pair processed in two
# runs genuinely cost money twice, so these are NOT deduplicated against each
# other except for byte-identical records (see main()).
RUNS = {
    "User comments":          "user_comment_evaluation",
    "Curated, noSUPP":        "summaries",
    "Curated, withSUPP":      "VPDB_PD_supplementary_rerun",
    "Curated, verify re-run": "VPDB_PD_verify_reverify",
    "Curated, set expansion": "VPDB_PD_set_expansion",
    # 7,510 of this directory's 7,678 records are byte-identical duplicates of
    # records in summaries/. It is a summary cache, not a run, and it holds
    # getGeneSummary almost exclusively. Reading it as a run is what made Stage 1
    # appear to have 13,244 calls against 5,695 for Stages 2 and 3. It is listed
    # so the overlap is visible in the output, and the duplicates are removed.
    "Curated, summary cache": "cache",
}
RUNS = {k: os.path.join(OUT_ROOT, v) for k, v in RUNS.items()}

# Excluded on purpose: test/, test2/, test3/, summary_test/, supplementary_eval/,
# opus55_test/, sonnet46_test/, sonnet55_test/, model_comparison_2026_10/,
# guardrail_examples/, wiht_vs_without_supplementary_comaprison/. Development
# probes and model comparisons, not production runs.

# USD per million tokens: input, output, cache write, cache read.
# Anthropic list prices for the Sonnet tier at the time of the run; cache write is
# 1.25x input and cache read 0.10x input.
RATE = {"in": 3.0, "out": 15.0, "cache_write": 3.75, "cache_read": 0.30}

STAGE_LABEL = {
    "getGeneSummary": "1 Information extraction",
    "verifyGeneSummary": "1b Summary verification (not deployed)",
    "generatePDs": "2 Candidate generation",
    "verifyPDs": "3 Verification and ranking",
    "selectPD": "3b Selection (not deployed)",
}
STAGE_ORDER = list(STAGE_LABEL.values())

# Stages that are bookkeeping rather than LLM calls.
NON_LLM = {"evaluateUserCommentAlignment"}


def parse_usage(u, model):
    """-> dict of tokens and usd, or None if there is no usable usage record."""
    if not isinstance(u, dict):
        return None

    # Schema C: OpenRouter. Trust its own `cost`.
    if "cost" in u or "prompt_tokens" in u:
        pin = u.get("prompt_tokens") or 0
        pout = u.get("completion_tokens") or 0
        det = u.get("prompt_tokens_details") or {}
        cached = det.get("cached_tokens") or 0
        written = det.get("cache_write_tokens") or 0
        cost = u.get("cost")
        if cost is None:
            cost = pin / 1e6 * RATE["in"] + pout / 1e6 * RATE["out"]
            exact = False
        else:
            exact = True
        return dict(input_tokens=pin, output_tokens=pout, cache_read=cached,
                    cache_write=written, usd=float(cost), billed_exact=exact,
                    schema="openrouter")

    # Schemas A and B: Anthropic direct.
    if "input_tokens" in u or "output_tokens" in u:
        pin = u.get("input_tokens") or 0
        pout = u.get("output_tokens") or 0
        cw = u.get("cache_creation_input_tokens") or 0
        cr = u.get("cache_read_input_tokens") or 0
        usd = (pin / 1e6 * RATE["in"] + pout / 1e6 * RATE["out"] +
               cw / 1e6 * RATE["cache_write"] + cr / 1e6 * RATE["cache_read"])
        return dict(input_tokens=pin, output_tokens=pout, cache_read=cr,
                    cache_write=cw, usd=usd, billed_exact=False,
                    schema="anthropic_cached" if (cw or cr) else "anthropic")

    # Schema from a single early leaf: input/output/total.
    if "input" in u and "output" in u:
        pin, pout = u.get("input") or 0, u.get("output") or 0
        return dict(input_tokens=pin, output_tokens=pout, cache_read=0, cache_write=0,
                    usd=pin / 1e6 * RATE["in"] + pout / 1e6 * RATE["out"],
                    billed_exact=False, schema="anthropic")

    return None


def walk(path, run):
    try:
        with open(path, "r", encoding="utf-8") as fh:
            doc = json.load(fh)
    except (ValueError, OSError) as exc:
        print("  unreadable, skipped: %s (%s)" % (os.path.basename(path), exc))
        return
    if not isinstance(doc, dict):
        return
    pmid = os.path.splitext(os.path.basename(path))[0]
    for stage, genes in doc.items():
        if not isinstance(genes, dict):
            continue
        for gene, models in genes.items():
            if not isinstance(models, dict):
                continue
            for model, leaf in models.items():
                if not isinstance(leaf, dict):
                    continue
                parsed = parse_usage(leaf.get("usage"), model)
                base = dict(
                    run=run, pmid=pmid, gene=gene, stage_raw=stage,
                    stage=STAGE_LABEL.get(stage, stage), model=model,
                    is_llm=stage not in NON_LLM,
                    success=bool(leaf.get("success")),
                    seconds=leaf.get("seconds") or 0.0,
                )
                if parsed is None:
                    if stage in NON_LLM or "usage" not in leaf:
                        base.update(schema="none", usd=float("nan"))
                    else:
                        base.update(schema="null_usage", usd=float("nan"))
                    base.update(input_tokens=0, output_tokens=0, cache_read=0,
                                cache_write=0, billed_exact=False)
                else:
                    base.update(parsed)
                base["route"] = ("OpenRouter (billed cost)" if "/" in model
                                 else "Anthropic direct (list price)")
                yield base


def summarise(g):
    return pd.Series({
        "calls": len(g),
        "failed": int((~g.success).sum()),
        "median_in": g.input_tokens.median(),
        "median_cache_write": g.cache_write.median(),
        "median_cache_read": g.cache_read.median(),
        "median_out": g.output_tokens.median(),
        "median_usd": g.usd.median(),
        "mean_usd": g.usd.mean(),
        "p90_usd": g.usd.quantile(0.90),
        "total_usd": g.usd.sum(),
        "median_seconds": g.seconds.median(),
        "total_hours": g.seconds.sum() / 3600.0,
    })


def main():
    recs = []
    for run, d in RUNS.items():
        if not os.path.isdir(d):
            print("MISSING directory, skipped: %s" % d)
            continue
        # Recursive: supplementary_rerun, verify_reverify and set_expansion keep
        # every status file under cache/ or shards/, with nothing at the top
        # level, so a non-recursive listing silently reads them as empty.
        files = []
        for root, _dirs, names in os.walk(d):
            files += [os.path.join(root, n) for n in names if n.lower().endswith(".json")]
        print("%-32s %4d status files" % (run, len(files)))
        for f in files:
            recs.extend(walk(f, run))

    df = pd.DataFrame(recs)
    if df.empty:
        print("No records found.")
        return

    # Byte-identical records for the same call, surfacing in more than one
    # directory, are one billed call. Two genuine runs of the same pair differ in
    # token counts because the input differs, so they survive this. A genuine
    # re-run that happened to produce identical token counts would be wrongly
    # collapsed; that is accepted, and it can only make the total smaller.
    before = len(df)
    df = df.drop_duplicates(["pmid", "gene", "stage_raw", "model", "input_tokens",
                             "output_tokens", "cache_write", "cache_read"]).copy()
    print("\ndeduplicated %s records identical across directories (one billed call each)"
          % format(before - len(df), ","))

    df.to_csv(os.path.join(OUT, "cost_calls.csv"), index=False)
    pd.set_option("display.width", 240)

    print("\n%s leaves total" % format(len(df), ","))
    print("\nby usage schema:")
    print(df.schema.value_counts().to_string())
    print("\nnon-LLM bookkeeping leaves excluded from cost: %d (%s)"
          % ((~df.is_llm).sum(), ", ".join(sorted(df.loc[~df.is_llm, "stage_raw"].unique()))))

    nulls = df[df.schema == "null_usage"]
    print("LLM calls with usage: null, cost unknown: %d (%.1f%% of LLM calls), "
          "of which %d failed"
          % (len(nulls), 100 * len(nulls) / max(df.is_llm.sum(), 1),
             int((~nulls.success).sum())))

    llm = df[df.is_llm & df.usd.notna()].copy()
    print("\nLLM calls with a costable usage record: %s" % format(len(llm), ","))
    print("of which billed cost reported by the provider: %d" % int(llm.billed_exact.sum()))

    print("\n============= THE PAPER'S FIGURE, BOTH API ROUTES POOLED =============")
    dep = llm

    by_stage = dep.groupby("stage").apply(summarise, include_groups=False)
    order = [s for s in STAGE_ORDER if s in by_stage.index]
    order += [s for s in by_stage.index if s not in order]
    by_stage = by_stage.loc[order]
    by_stage.to_csv(os.path.join(OUT, "cost_by_stage.csv"))
    print("\nPER STAGE")
    print(by_stage.round(4).to_string())

    per_pair = dep.groupby(["run", "pmid", "gene"]).usd.sum()
    print("\nPER GENE-PAPER PAIR")
    for run, g in dep.groupby("run"):
        pp = g.groupby(["pmid", "gene"]).usd.sum()
        print("  %-32s %5d pairs  total $%7.2f  median $%.4f  mean $%.4f  p90 $%.4f"
              % (run, len(pp), g.usd.sum(), pp.median(), pp.mean(), pp.quantile(0.90)))
    print("  %-32s %5d pairs  total $%7.2f  median $%.4f  mean $%.4f  p90 $%.4f"
          % ("ALL", len(per_pair), dep.usd.sum(), per_pair.median(),
             per_pair.mean(), per_pair.quantile(0.90)))
    per_pair.rename("usd").reset_index().to_csv(
        os.path.join(OUT, "cost_per_pair.csv"), index=False)

    # A pair processed in several runs appears several times above. These are the
    # two figures the paper needs: what one pass costs, and what the study cost.
    uniq = dep.groupby(["pmid", "gene"]).usd.sum()
    print("\n  DISTINCT gene-paper pairs touched: %s, at $%.4f each on average"
          % (format(len(uniq), ","), uniq.mean()))
    print("  SINGLE PASS, the user-comment run (one pass, no re-runs):")
    uc = dep[dep.run == "User comments"]
    uc_pairs = uc.groupby(["pmid", "gene"]).usd.sum()
    print("    %s attempted pairs, $%.2f, median $%.4f, mean $%.4f per pair"
          % (format(len(uc_pairs), ","), uc.usd.sum(), uc_pairs.median(), uc_pairs.mean()))
    print("    per description actually produced (5,320 RPDs): $%.4f"
          % (uc.usd.sum() / 5320))
    print("  TOTAL STUDY SPEND across every production run: $%.2f" % dep.usd.sum())

    print("\n  API time summed over calls: %.0f hours (not elapsed run time, which was parallel)"
          % (dep.seconds.sum() / 3600.0))
    print("  median seconds per pair: %.1f"
          % dep.groupby(["run", "pmid", "gene"]).seconds.sum().median())
    f = dep[~dep.success]
    print("  spent on calls that did not succeed: $%.2f of $%.2f (%.1f%%)"
          % (f.usd.sum(), dep.usd.sum(), 100 * f.usd.sum() / dep.usd.sum()))
    cached = dep[dep.schema == "anthropic_cached"]
    if len(cached):
        naive = ((cached.input_tokens + cached.cache_write + cached.cache_read) / 1e6 * RATE["in"]
                 + cached.output_tokens / 1e6 * RATE["out"]).sum()
        print("  prompt caching saved $%.2f against the same tokens at the input rate "
              "(%.0f%% of %d cached calls)" % (naive - cached.usd.sum(),
                                               100 * len(cached) / len(dep), len(cached)))

    print("\n==================== BY API ROUTE ====================")
    print("  OpenRouter cost is provider-billed and exact. Anthropic-direct cost is")
    print("  reconstructed from token counts at list price, so it is an upper bound.")
    print(llm.groupby("route").apply(
        lambda g: pd.Series({"calls": len(g),
                             "pairs": g.groupby(["run", "pmid", "gene"]).ngroups,
                             "total_usd": round(g.usd.sum(), 2),
                             "median_usd_per_call": round(g.usd.median(), 4)}),
        include_groups=False).to_string())
    print("\n  by model:")
    print(llm.groupby("model").usd.agg(["size", "sum"]).round(2).to_string())

    llm.groupby(["route", "run", "stage"]).apply(summarise, include_groups=False).to_csv(
        os.path.join(OUT, "cost_by_route_run_stage.csv"))

    print("\nWritten: cost_calls.csv, cost_by_stage.csv, "
          "cost_per_pair.csv, cost_by_route_run_stage.csv")


if __name__ == "__main__":
    main()
