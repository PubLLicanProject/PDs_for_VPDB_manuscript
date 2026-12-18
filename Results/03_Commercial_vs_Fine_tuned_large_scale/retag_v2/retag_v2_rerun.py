"""Re-run the rows the corrected prompt can change, and prove the rest cannot.

RETAG_V2_PROMPT.md was corrected after the main run. Worked examples 6 and 7
had instructed `information: none` whenever identity is different_entity or
refusal, which contradicts the prompt's own statement that the three questions
are independent, and which a human re-grading rejected in 17 of 19 such cases.
Rule 7 now states the correct treatment, including the exception where a
refusal is paired with a description naming the wrong protein.

The correction governs only what to answer once identity has failed. It does
not touch the identity definitions or any rule bearing on a same-entity pair,
so rows the first run called same_entity cannot be affected by it.

TARGET  every row whose first-run identity was different_entity or refusal.
        These are re-tagged and their labels replace the originals.
CONTROL a seeded random sample of same_entity rows, re-tagged under the same
        corrected prompt purely to test the claim above. Their labels are
        reported, never merged. If the control does not come back stable, the
        partial re-run is not safe and the whole frame needs re-running.

The merged tags file records, per row, which prompt produced it.

Usage
  py retag_v2_rerun.py submit
  py retag_v2_rerun.py collect
  py retag_v2_rerun.py merge
"""
import collections
import csv
import io
import json
import os
import random
import sys
import time

import anthropic

import retag_v2_run as base

HERE = os.path.dirname(os.path.abspath(__file__))
TAGS = os.path.join(HERE, "retag_v2_tags.csv")
INPUTS = os.path.join(HERE, "retag_v2_inputs.csv")
RAW = os.path.join(HERE, "retag_v2_rerun_raw.jsonl")
OUT = os.path.join(HERE, "retag_v2_rerun_tags.csv")
BATCH_ID = os.path.join(HERE, "retag_v2_rerun_batch_id.txt")
ASRUN = "RETAG_V2_PROMPT_asrun_2026-10-22.md"
CORRECTED = "RETAG_V2_PROMPT.md"

CONTROL_N = 100
CONTROL_SEED = 20261022


CONTROL_IDS = os.path.join(HERE, "retag_v2_control_ids.txt")
TARGET_IDS = os.path.join(HERE, "retag_v2_target_ids.txt")


def selection():
    """Target and control sets, pinned to disk on first use.

    They must not be re-derived from retag_v2_tags.csv, because `merge`
    rewrites that file: a later call would then draw from a changed
    population and silently compare a different sample. Found the hard way;
    the first baseline run overlapped the control by only 66 of 100 rows.
    """
    tags = {r["case_id"]: r for r in base.rd(TAGS)}
    if os.path.isfile(CONTROL_IDS) and os.path.isfile(TARGET_IDS):
        rdids = lambda p: [x.strip() for x in io.open(p, encoding="utf-8")
                           if x.strip()]
        return tags, rdids(TARGET_IDS), rdids(CONTROL_IDS)
    target = sorted(c for c, r in tags.items()
                    if r["identity"] in ("different_entity", "refusal"))
    same = sorted(c for c, r in tags.items() if r["identity"] == "same_entity")
    control = sorted(random.Random(CONTROL_SEED).sample(same, CONTROL_N))
    for path, ids in ((TARGET_IDS, target), (CONTROL_IDS, control)):
        io.open(path, "w", encoding="utf-8").write("
".join(ids) + "
")
    return tags, target, control


def cmd_submit():
    tags, target, control = selection()
    rows = {r["case_id"]: r for r in base.rd(INPUTS)}
    ids = target + control
    client = anthropic.Anthropic()
    reqs = [{"custom_id": c, "params": base.params(rows[c])} for c in ids]
    batch = client.messages.batches.create(requests=reqs)
    io.open(BATCH_ID, "w", encoding="utf-8").write(batch.id)
    print("target  %d rows (different_entity or refusal)" % len(target))
    print("control %d rows (same_entity, seed %d)" % (len(control), CONTROL_SEED))
    print("submitted %d requests, batch %s" % (len(reqs), batch.id))


def cmd_collect():
    if not os.path.isfile(BATCH_ID):
        sys.exit("no batch id; run `submit` first.")
    bid = io.open(BATCH_ID, encoding="utf-8").read().strip()
    client = anthropic.Anthropic()
    while True:
        b = client.messages.batches.retrieve(bid)
        if b.processing_status == "ended":
            break
        print("%s  processing=%s succeeded=%s"
              % (b.processing_status, b.request_counts.processing,
                 b.request_counts.succeeded))
        time.sleep(30)
    print("batch ended: succeeded=%s errored=%s"
          % (b.request_counts.succeeded, b.request_counts.errored))

    recs = []
    with io.open(RAW, "w", encoding="utf-8") as fh:
        for res in client.messages.batches.results(bid):
            cid = res.custom_id
            if res.result.type != "succeeded":
                recs.append((cid, None, res.result.type))
                continue
            txt = base.text_of(res.result.message)
            p, err = base.parse(txt)
            recs.append((cid, p, err))
            fh.write(json.dumps({"case_id": cid, "reply": txt}) + "\n")
    ok = [(c, p) for c, p, _ in recs if p]
    with io.open(OUT, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["case_id", "identity", "information", "correctness_likely",
                    "note", "model", "prompt"])
        for c, p in sorted(ok):
            w.writerow([c, p["identity"], p["information"],
                        p["correctness_likely"], p["note"], base.MODEL, CORRECTED])
    print("validated %d of %d -> %s" % (len(ok), len(recs), os.path.basename(OUT)))


def cmd_merge():
    tags, target, control = selection()
    new = {r["case_id"]: r for r in base.rd(OUT)}
    tset, cset = set(target), set(control)

    # ---- control first: the re-run is only safe if these are stable
    print("-" * 74)
    print("CONTROL: %d same_entity rows re-tagged under the corrected prompt" % len(cset))
    print("-" * 74)
    seen = [c for c in control if c in new]
    agree = {f: 0 for f in ("identity", "information", "correctness_likely")}
    drift = []
    for c in seen:
        o, n = tags[c], new[c]
        same_all = True
        for f in agree:
            if o[f] == n[f]:
                agree[f] += 1
            else:
                same_all = False
        if not same_all:
            drift.append((c, o, n))
    for f, k in agree.items():
        print("  %-20s %3d of %3d unchanged (%.1f%%)"
              % (f, k, len(seen), 100.0 * k / len(seen) if seen else 0))
    whole = len(seen) - len(drift)
    print("  all three fields   %3d of %3d unchanged (%.1f%%)"
          % (whole, len(seen), 100.0 * whole / len(seen) if seen else 0))
    if drift:
        print("\n  rows that moved (first run -> corrected prompt):")
        for c, o, n in drift[:15]:
            print("    %s  %s/%s/%s  ->  %s/%s/%s"
                  % (c, o["identity"], o["information"], o["correctness_likely"],
                     n["identity"], n["information"], n["correctness_likely"]))
    print("\n  Control rows are NOT merged. They exist to test whether the")
    print("  correction reaches rows it should not. Judge the partial re-run")
    print("  on the figures above before quoting the merged table.")

    # ---- merge the target rows only
    merged, replaced = [], 0
    for cid, r in tags.items():
        if cid in tset and cid in new:
            n = dict(new[cid])
            n["prompt"] = CORRECTED
            merged.append(n)
            replaced += 1
        else:
            r = dict(r)
            r["prompt"] = ASRUN
            merged.append(r)
    with io.open(TAGS, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["case_id", "identity", "information",
                                           "correctness_likely", "note",
                                           "model", "prompt"])
        w.writeheader()
        for r in sorted(merged, key=lambda x: x["case_id"]):
            w.writerow(r)
    print("\n" + "-" * 74)
    print("MERGED: %d of %d target rows replaced; %d rows kept from the first run"
          % (replaced, len(tset), len(merged) - replaced))
    print("-" * 74)
    moved = collections.Counter(
        (tags[c]["identity"], new[c]["identity"]) for c in target if c in new
        and tags[c]["identity"] != new[c]["identity"])
    if moved:
        print("  identity changed on re-tagging (old -> new):")
        for (a, b), n in moved.most_common():
            print("    %-18s -> %-18s %3d" % (a, b, n))
    info = collections.Counter(new[c]["information"] for c in target if c in new)
    print("  information now assigned to the target rows: %s" % dict(info))
    print("\n  every row records its own prompt in the `prompt` column")
    print("  now run: py retag_v2_analyse.py")


BASE_OUT = os.path.join(HERE, "retag_v2_baseline_tags.csv")
BASE_ID = os.path.join(HERE, "retag_v2_baseline_batch_id.txt")


def cmd_baseline():
    """Re-run the SAME control rows under the AS-RUN prompt.

    Drift here is pure run-to-run nondeterminism, because nothing about the
    request changed. It is the floor against which the corrected-prompt
    control must be read: if the two drift rates match, the correction did
    not reach the same-entity rows and the partial re-run is sound.
    """
    _, _, control = selection()
    rows = {r["case_id"]: r for r in base.rd(INPUTS)}
    base.PROMPT = os.path.join(HERE, ASRUN)        # send the original text
    client = anthropic.Anthropic()
    reqs = [{"custom_id": c, "params": base.params(rows[c])} for c in control]
    batch = client.messages.batches.create(requests=reqs)
    io.open(BASE_ID, "w", encoding="utf-8").write(batch.id)
    print("baseline: %d control rows under %s" % (len(reqs), ASRUN))
    print("batch %s" % batch.id)


def cmd_baseline_collect():
    bid = io.open(BASE_ID, encoding="utf-8").read().strip()
    client = anthropic.Anthropic()
    while True:
        b = client.messages.batches.retrieve(bid)
        if b.processing_status == "ended":
            break
        time.sleep(30)
    recs = {}
    for res in client.messages.batches.results(bid):
        if res.result.type == "succeeded":
            p, _ = base.parse(base.text_of(res.result.message))
            if p:
                recs[res.custom_id] = p
    with io.open(BASE_OUT, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["case_id", "identity", "information", "correctness_likely",
                    "note", "model", "prompt"])
        for c in sorted(recs):
            p = recs[c]
            w.writerow([c, p["identity"], p["information"],
                        p["correctness_likely"], p["note"], base.MODEL, ASRUN])

    orig = {r["case_id"]: r for r in base.rd(TAGS)}
    corr = {r["case_id"]: r for r in base.rd(OUT)}
    fields = ("identity", "information", "correctness_likely")
    print("-" * 74)
    print("IS THE CONTROL DRIFT THE CORRECTION, OR JUST NONDETERMINISM?")
    print("-" * 74)
    print("  %-22s %-24s %s" % ("", "same prompt (floor)", "corrected prompt"))
    ids = [c for c in recs if c in orig and c in corr]
    for f in fields:
        a = sum(1 for c in ids if orig[c][f] == recs[c][f])
        b2 = sum(1 for c in ids if orig[c][f] == corr[c][f])
        print("  %-22s %3d of %3d (%5.1f%%)      %3d of %3d (%5.1f%%)"
              % (f, a, len(ids), 100.0 * a / len(ids),
                 b2, len(ids), 100.0 * b2 / len(ids)))
    a = sum(1 for c in ids if all(orig[c][f] == recs[c][f] for f in fields))
    b2 = sum(1 for c in ids if all(orig[c][f] == corr[c][f] for f in fields))
    print("  %-22s %3d of %3d (%5.1f%%)      %3d of %3d (%5.1f%%)"
          % ("all three", a, len(ids), 100.0 * a / len(ids),
             b2, len(ids), 100.0 * b2 / len(ids)))
    print()
    print("  If the two columns are close, the drift is the model, not the")
    print("  correction, and the partial re-run is sound. If the corrected")
    print("  column is clearly worse, re-run the whole frame.")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd not in ("submit", "collect", "merge", "baseline", "baseline_collect"):
        sys.exit(__doc__)
    if cmd != "merge":
        base.load_key()
    {"submit": cmd_submit, "collect": cmd_collect, "merge": cmd_merge,
     "baseline": cmd_baseline, "baseline_collect": cmd_baseline_collect}[cmd]()
