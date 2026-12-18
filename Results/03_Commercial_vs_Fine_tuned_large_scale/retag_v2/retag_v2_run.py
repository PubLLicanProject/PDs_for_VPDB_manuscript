"""Run the v2 re-tagging over the 1,048 blinded triples.

The system prompt is RETAG_V2_PROMPT.md, read from disk with its
[JSON_SCHEMA] placeholder filled, so the prompt behind the published labels is
recoverable. That is the gap the v1 round could not close (Supplementary
Methods S7). Why it was re-run, and under what conditions, is in
RETAG_V2_PROVENANCE.md, which is not sent to the model.

Model is claude-opus-5, the same model that did the v1 tagging, deliberately:
the only things that change between the two rounds are the prompt and the
blinding, so a difference in the labels cannot be put down to a model change.

The installed anthropic SDK (0.74.x) has no output_config, so structured
outputs are unavailable. The reply is constrained to a bare JSON object by the
prompt and every field is validated against its enum here; anything that
fails validation is recorded and re-run by the `retry` command rather than
silently dropped.

Usage
  py retag_v2_run.py test [n]   n rows (default 3) synchronously, prints them
  py retag_v2_run.py submit     create the batch over all rows
  py retag_v2_run.py collect    poll, then write the raw replies and the tags
  py retag_v2_run.py retry      re-run only the rows that failed validation

Requires ANTHROPIC_API_KEY. It is read from the environment, or from the .env
of the pipeline repository if one is reachable.
"""
import csv
import io
import json
import os
import sys
import time

import anthropic

MODEL = "claude-opus-5"
MAX_TOKENS = 4000

HERE = os.path.dirname(os.path.abspath(__file__))
PROMPT = os.path.join(HERE, "RETAG_V2_PROMPT.md")
INPUTS = os.path.join(HERE, "retag_v2_inputs.csv")
RAW = os.path.join(HERE, "retag_v2_raw.jsonl")
TAGS = os.path.join(HERE, "retag_v2_tags.csv")
BATCH_ID = os.path.join(HERE, "retag_v2_batch_id.txt")

IDENTITY = {"same_entity", "different_entity", "refusal", "other"}
INFORMATION = {"none", "gain_pd2", "loss_pd2", "exchange"}
CORRECTNESS = {"both_plausible", "pd1_doubtful", "pd2_doubtful", "cannot_tell"}

SCHEMA = {
    "type": "object",
    "required": ["identity", "information", "correctness_likely", "note"],
    "properties": {
        "identity": {
            "type": "string",
            "enum": ["same_entity", "different_entity", "refusal", "other"],
            "description": "Whether the two PDs name the same protein.",
        },
        "information": {
            "type": "string",
            "enum": ["none", "gain_pd2", "loss_pd2", "exchange"],
            "description": "How information content changes from PD_1 to PD_2.",
        },
        "correctness_likely": {
            "type": "string",
            "enum": ["both_plausible", "pd1_doubtful", "pd2_doubtful",
                     "cannot_tell"],
            "description": "Whether either PD states something that looks wrong.",
        },
        "note": {
            "type": "string",
            "description": "One clause, per Rule 7. May be empty where Rule 7 allows.",
        },
    },
}

USER_PROMPT = ("Please classify the following pair of product descriptions for "
               "[GENE] ([ORGANISM]).\n\n"
               "curated_PD: [CURATED_PD]\n"
               "PD_1: [PD_1]\n"
               "PD_2: [PD_2]")


def load_key():
    if os.getenv("ANTHROPIC_API_KEY"):
        return
    candidates = [
        os.path.join(HERE, "..", "..", "..", "..", "VPDB_AI_gene_paper_summary"),
        os.path.join(os.path.expanduser("~"), "Desktop", "VPDB_AI_gene_paper_summary"),
    ]
    for up in candidates:
        p = os.path.join(os.path.abspath(up), ".env")
        if not os.path.isfile(p):
            continue
        for line in io.open(p, encoding="utf-8", errors="replace"):
            if line.strip().startswith("ANTHROPIC_API_KEY="):
                os.environ["ANTHROPIC_API_KEY"] = line.split("=", 1)[1].strip()
                print("read ANTHROPIC_API_KEY from %s" % p)
                return
    sys.exit("ANTHROPIC_API_KEY is not set and no .env was found.")


def rd(p):
    with io.open(p, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def replace_placeholders(text, replacements):
    """Fill [PLACEHOLDER] tokens, as pipeline/prompts.py does."""
    for ph, val in replacements.items():
        if not isinstance(val, str):
            val = json.dumps(val, indent=2)
        text = text.replace("[%s]" % ph, val)
    return text


def system_prompt():
    return replace_placeholders(io.open(PROMPT, encoding="utf-8").read(),
                                {"JSON_SCHEMA": SCHEMA})


def user_prompt(r):
    return replace_placeholders(USER_PROMPT, {
        "GENE": r["gene"], "ORGANISM": r["organism"],
        "CURATED_PD": r["curated_PD"], "PD_1": r["PD_1"], "PD_2": r["PD_2"]})


def params(r):
    return {
        "model": MODEL,
        "max_tokens": MAX_TOKENS,
        "system": [{"type": "text", "text": system_prompt(),
                    "cache_control": {"type": "ephemeral"}}],
        "messages": [{"role": "user", "content": user_prompt(r)}],
    }


def parse(text):
    """Pull the JSON object out of a reply and validate every field."""
    t = (text or "").strip()
    if t.startswith("```"):
        parts = t.split("```")
        t = parts[1] if len(parts) > 1 else t
        if t.lower().startswith("json"):
            t = t[4:]
    i, j = t.find("{"), t.rfind("}")
    if i < 0 or j <= i:
        return None, "no JSON object in reply"
    try:
        d = json.loads(t[i:j + 1])
    except ValueError as exc:
        return None, "bad JSON: %s" % exc
    ident = str(d.get("identity", "")).strip()
    info = str(d.get("information", "")).strip()
    if ident not in IDENTITY:
        return None, "identity not in enum: %r" % ident
    if info not in INFORMATION:
        return None, "information not in enum: %r" % info
    corr = str(d.get("correctness_likely", "")).strip()
    if corr not in CORRECTNESS:
        return None, "correctness_likely not in enum: %r" % corr
    return {"identity": ident, "information": info, "correctness_likely": corr,
            "note": str(d.get("note", "") or "").strip()}, ""


def text_of(msg):
    return next((b.text for b in msg.content if b.type == "text"), "")


def usage_of(msg):
    u = msg.usage
    cached = getattr(u, "cache_read_input_tokens", 0) or 0
    written = getattr(u, "cache_creation_input_tokens", 0) or 0
    return {"input": (u.input_tokens or 0) + cached + written,
            "output": u.output_tokens or 0}


def write_tags(records):
    """records: list of (case_id, parsed_or_None, error, usage_or_None)"""
    ok = [r for r in records if r[1]]
    bad = [r for r in records if not r[1]]
    with io.open(TAGS, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["case_id", "identity", "information", "correctness_likely",
                    "note", "model", "prompt"])
        for cid, p, _, _ in sorted(ok, key=lambda x: x[0]):
            w.writerow([cid, p["identity"], p["information"],
                        p["correctness_likely"], p["note"], MODEL,
                        "RETAG_V2_PROMPT.md"])
    print("\nvalidated %d of %d rows -> %s"
          % (len(ok), len(records), os.path.basename(TAGS)))
    if bad:
        print("FAILED validation on %d rows (run `retry`):" % len(bad))
        for cid, _, err, _ in sorted(bad, key=lambda x: x[0])[:20]:
            print("   %s  %s" % (cid, err))
    tot_in = sum((u or {}).get("input", 0) for _, _, _, u in records)
    tot_out = sum((u or {}).get("output", 0) for _, _, _, u in records)
    print("tokens: {:,} in, {:,} out  (batch pricing is half the standard rate)"
          .format(tot_in, tot_out))


def cmd_test(n):
    rows = rd(INPUTS)[:n]
    client = anthropic.Anthropic()
    for r in rows:
        msg = client.messages.create(**params(r))
        txt = text_of(msg)
        p, err = parse(txt)
        print("-" * 70)
        print("%s  %s  (%s)" % (r["case_id"], r["gene"], r["organism"]))
        print("  curated : %s" % r["curated_PD"])
        print("  PD_1    : %s" % r["PD_1"])
        print("  PD_2    : %s" % r["PD_2"])
        if p:
            print("  -> identity=%s  information=%s  correctness=%s"
                  % (p["identity"], p["information"], p["correctness_likely"]))
            print("     note: %s" % p["note"])
        else:
            print("  -> FAILED: %s" % err)
            print("     raw: %s" % txt[:300])
        print("     tokens: %s" % usage_of(msg))


def cmd_submit():
    rows = rd(INPUTS)
    client = anthropic.Anthropic()
    reqs = [{"custom_id": r["case_id"], "params": params(r)} for r in rows]
    batch = client.messages.batches.create(requests=reqs)
    io.open(BATCH_ID, "w", encoding="utf-8").write(batch.id)
    print("submitted %d requests" % len(reqs))
    print("batch id: %s  (saved to %s)" % (batch.id, os.path.basename(BATCH_ID)))
    print("now run: py retag_v2_run.py collect")


def cmd_collect():
    if not os.path.isfile(BATCH_ID):
        sys.exit("no %s; run `submit` first." % os.path.basename(BATCH_ID))
    bid = io.open(BATCH_ID, encoding="utf-8").read().strip()
    client = anthropic.Anthropic()
    while True:
        b = client.messages.batches.retrieve(bid)
        if b.processing_status == "ended":
            break
        c = b.request_counts
        print("%s  processing=%s succeeded=%s errored=%s"
              % (b.processing_status, c.processing, c.succeeded, c.errored))
        time.sleep(60)
    print("batch ended: succeeded=%s errored=%s expired=%s"
          % (b.request_counts.succeeded, b.request_counts.errored,
             b.request_counts.expired))

    records = []
    with io.open(RAW, "w", encoding="utf-8") as fh:
        for res in client.messages.batches.results(bid):
            cid = res.custom_id
            if res.result.type != "succeeded":
                records.append((cid, None, "batch result: %s" % res.result.type, None))
                fh.write(json.dumps({"case_id": cid, "status": res.result.type}) + "\n")
                continue
            msg = res.result.message
            txt = text_of(msg)
            p, err = parse(txt)
            records.append((cid, p, err, usage_of(msg)))
            fh.write(json.dumps({"case_id": cid, "status": "succeeded", "reply": txt,
                                 "model": msg.model, "usage": usage_of(msg)}) + "\n")
    print("raw replies -> %s" % os.path.basename(RAW))
    write_tags(records)


def cmd_retry():
    """Re-run, synchronously, every input row that has no validated tag."""
    kept = []
    if os.path.isfile(TAGS):
        kept = [(x["case_id"], {"identity": x["identity"],
                                "information": x["information"],
                                "correctness_likely": x["correctness_likely"],
                                "note": x["note"]}, "", None) for x in rd(TAGS)]
    done = {c for c, _, _, _ in kept}
    todo = [r for r in rd(INPUTS) if r["case_id"] not in done]
    if not todo:
        print("nothing to retry: every row has a validated tag.")
        return
    print("retrying %d rows synchronously" % len(todo))
    client = anthropic.Anthropic()
    fixed = []
    for r in todo:
        msg = client.messages.create(**params(r))
        p, err = parse(text_of(msg))
        fixed.append((r["case_id"], p, err, usage_of(msg)))
        print("   %s  %s" % (r["case_id"], "ok" if p else "STILL FAILING: %s" % err))
    write_tags(kept + fixed)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd not in ("test", "submit", "collect", "retry"):
        sys.exit(__doc__)
    load_key()
    if cmd == "test":
        cmd_test(int(sys.argv[2]) if len(sys.argv) > 2 else 3)
    elif cmd == "submit":
        cmd_submit()
    elif cmd == "collect":
        cmd_collect()
    elif cmd == "retry":
        cmd_retry()
