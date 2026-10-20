"""
Per-pair pipeline outcome for the user-comment run, from the status JSONs.

WHY THIS EXISTS
---------------
PD_rows_user_comments.csv only contains pairs that produced a description. Pairs
the pipeline declined to describe leave no row there at all, so the guardrail is
invisible in the results tables. The decision is only recoverable from the status
JSONs, which live in the generation-pipeline repository.

THE GUARDRAIL SIGNATURE
-----------------------
There is no structured "blocked" flag. The pipeline blocks a pair by simply not
running PD generation for it: `getGeneSummary` succeeds and writes bullet points,
and no `generatePDs` node is ever created for that gene. That signature is exact
and is what this script matches. Everything else with no recommended description
is a technical failure, not a decision, and is labelled separately so the two are
never conflated.

Outcomes written:
    recommended_pd      a recommended description was produced
    guardrail_blocked   summary succeeded, PD generation deliberately not attempted
    summary_failed      getGeneSummary returned success = false
    pd_failed           generatePDs ran but errored or returned nothing

Run:  py extract_pipeline_status.py
"""
import csv
import io
import json
import os
import glob
import collections

# Status JSONs for the user-comment run. Override with the environment variable
# rather than editing this path.
STATUS_DIR = os.environ.get(
    "PD_USER_COMMENT_STATUS",
    r"C:\Users\jtzve\Desktop\VPDB_AI_gene_paper_summary\out\user_comment_evaluation")

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                   "pipeline_status_by_pair.tsv")


def leaves(node):
    """Yield the per-model dicts under a step -> gene node, skipping gene_ID."""
    for model, value in (node or {}).items():
        if model != "gene_ID" and isinstance(value, dict):
            yield value


def has_recommended_pd(verify_node):
    for leaf in leaves(verify_node):
        data = leaf.get("data")
        if isinstance(data, dict) and (data.get("RPD") or {}).get("description"):
            return True
    return False


def summary_succeeded(summary_node):
    if not summary_node:
        return False
    return any(leaf.get("success") is not False for leaf in leaves(summary_node))


def main():
    files = sorted(glob.glob(os.path.join(STATUS_DIR, "*.json")))
    if not files:
        raise SystemExit("No status JSONs under %s" % STATUS_DIR)

    rows = []
    for path in files:
        pmid = os.path.splitext(os.path.basename(path))[0]
        try:
            with io.open(path, encoding="utf-8") as fh:
                doc = json.load(fh)
        except Exception as exc:                      # noqa: BLE001
            print("  unreadable, skipped: %s (%s)" % (os.path.basename(path), exc))
            continue

        genes = {g for step in doc for g in doc[step] if g != "gene_ID"}
        for gene in genes:
            verify = doc.get("verifyPDs", {}).get(gene, {})
            generate = doc.get("generatePDs", {}).get(gene, {})
            summary = doc.get("getGeneSummary", {}).get(gene, {})

            if has_recommended_pd(verify):
                outcome = "recommended_pd"
            elif not generate:
                # No PD generation was ever attempted for this gene.
                outcome = "guardrail_blocked" if summary_succeeded(summary) else "summary_failed"
            else:
                outcome = "pd_failed"
            rows.append({"gene_id": gene, "pmid": pmid, "outcome": outcome})

    rows.sort(key=lambda r: (r["pmid"], r["gene_id"]))
    with io.open(OUT, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["gene_id", "pmid", "outcome"],
                                delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    tally = collections.Counter(r["outcome"] for r in rows)
    print("status files : %d" % len(files))
    print("pairs        : %d" % len(rows))
    for key in ("recommended_pd", "guardrail_blocked", "summary_failed", "pd_failed"):
        print("   %-18s %5d" % (key, tally[key]))
    print("wrote %s" % OUT)


if __name__ == "__main__":
    main()
