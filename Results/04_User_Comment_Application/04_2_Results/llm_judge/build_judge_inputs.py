"""Assemble the LLM-judge input package for the high-priority user-comment PD batch."""
import csv, io, os, random, re, sys, collections

csv.field_size_limit(10_000_000)
# Paths are relative to this script's own location so the repo is portable.
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.abspath(os.path.join(HERE, ".."))
SCOPE = os.path.abspath(os.path.join(RES, "..", "04_1_Scope"))
OUT = os.environ.get("JUDGE_OUT") or os.path.join(RES, "llm_judge")
os.makedirs(OUT, exist_ok=True)

NEW_MODEL = "anthropic/claude-sonnet-4.5"
N_SAMPLE = 200
N_EXEMPLARS = 25
SEED = 20260813


def read_delim(path, delim):
    with io.open(path, encoding="utf-8-sig", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter=delim))


# ---- 1. the generated descriptions from the new priority batch -------------------
pd_rows = read_delim(os.path.join(RES, "PD_rows_user_comments.csv"), ",")
new = [r for r in pd_rows if r["model"] == NEW_MODEL and r["PD_type"] == "RPD"]
alts = collections.Counter((r["gene_ID"], r["pmid"]) for r in pd_rows
                           if r["model"] == NEW_MODEL and r["PD_type"] == "APD")
print("new-batch RPDs:", len(new))

# ---- 2. gene/paper context: what the description would replace -------------------
batch = read_delim(os.path.join(RES, "batch_needs_description_outstanding.tsv"), "\t")
bkey = {(r["gene_id"], r["pmid"]): r for r in batch}
print("batch context rows:", len(batch))

# ---- 3. the user comment itself: the evidence a curator would read ---------------
comments = read_delim(os.path.join(SCOPE, "all_user_comments_with_pmid_fetched.tsv"), "\t")
ckey = {r["Comment ID"]: r for r in comments}
# fall back to gene-keyed lookup where the comment id does not resolve
cgene = collections.defaultdict(list)
for r in comments:
    cgene[r["Gene ID"]].append(r)
print("comments:", len(comments))

merged, no_ctx = [], 0
for r in new:
    ctx = bkey.get((r["gene_ID"], r["pmid"]))
    if ctx is None:
        no_ctx += 1
        continue
    cm = ckey.get(ctx.get("comment_id", ""))
    if cm is None:
        cands = [c for c in cgene.get(r["gene_ID"], []) if r["pmid"] in (c.get("PubMed IDs") or "")]
        cm = cands[0] if cands else None
    merged.append(dict(
        gene_id=r["gene_ID"], pmid=r["pmid"],
        database=ctx.get("database", ""), organism=ctx.get("organism", ""),
        genus=ctx.get("genus", ""),
        pd_state=ctx.get("pd_state", ""),
        existing_product=ctx.get("existing_product", ""),
        existing_evidence=ctx.get("existing_evidence", ""),
        comment_headline=(cm or ctx).get("Headline", ctx.get("comment_headline", "")),
        comment_content=re.sub(r"\s+", " ", (cm or {}).get("Content", "") or "").strip(),
        generated_PD=r["description"],
        pd_evidence_code=r.get("evidence_code", ""),
        pd_code_reason=re.sub(r"\s+", " ", r.get("code_reason", "") or "").strip(),
        verification_status=r.get("verification_status", ""),
        audit_status=r.get("audit_status", ""),
        n_alternatives=alts.get((r["gene_ID"], r["pmid"]), 0),
    ))
print("merged with context:", len(merged), " unmatched (dropped):", no_ctx)

# ---- 4. stratified sample: proportional by database, floor of 5 where available ---
random.seed(SEED)
by_db = collections.defaultdict(list)
for r in merged:
    by_db[r["database"] or "unknown"].append(r)
quota = {}
for db, rs in by_db.items():
    quota[db] = min(len(rs), max(5, round(N_SAMPLE * len(rs) / len(merged))))
# trim/grow to hit N_SAMPLE, adjusting the largest strata
while sum(quota.values()) != N_SAMPLE:
    diff = N_SAMPLE - sum(quota.values())
    db = max(quota, key=lambda d: quota[d] if diff < 0 else len(by_db[d]) - quota[d])
    if diff < 0 and quota[db] <= 5:
        break
    quota[db] += 1 if diff > 0 else -1

sample = []
for db, rs in sorted(by_db.items()):
    picked = random.sample(rs, quota[db])
    sample.extend(picked)
random.shuffle(sample)
for i, r in enumerate(sample, 1):
    r["judge_id"] = "J%03d" % i

# ---- 5. style exemplars, per organism --------------------------------------------
# The panel must reflect the FULL curatorial vocabulary. "hypothetical protein" is
# itself a legitimate curated product description, so uninformative curated PDs are
# retained and sampled alongside informative ones. An earlier version filtered them
# out entirely (0 of 947 exemplars were placeholders), which hid from the judge that
# declining to assert is a valid curatorial answer and framed placeholder output as
# failure throughout the first run.
gp = read_delim(os.path.join(SCOPE, "gene_current_PD.tsv"), "\t")
inf_by_org = collections.defaultdict(set)
uninf_by_org = collections.defaultdict(set)
for r in gp:
    prod = (r.get("product") or "").strip()
    org = (r.get("pd_organism") or "").strip()
    if not (prod and org and len(prod) > 3):
        continue
    if (r.get("uninformative") or "").strip().upper() in ("TRUE", "1"):
        uninf_by_org[org].add(prod)
    else:
        inf_by_org[org].add(prod)

orgs = sorted({r["organism"] for r in sample})
exemplars = []
for org in orgs:
    pool = sorted(inf_by_org.get(org, ()))
    if len(pool) < N_EXEMPLARS:  # fall back to the genus
        gkey = org.split(" ")[0]
        pool = sorted({p for o, ps in inf_by_org.items() if o.startswith(gkey) for p in ps})
    if not pool:  # last resort: any organism sharing the same component database
        dbs = {r["database"] for r in sample if r["organism"] == org}
        sibs = {r["organism"] for r in sample if r["database"] in dbs}
        pool = sorted({q for o in sibs for q in inf_by_org.get(o, ())})
    if not pool:
        continue
    # reserve a share of slots for uninformative curated PDs, roughly matching their
    # real prevalence for this organism, capped so they never dominate the panel
    upool = sorted(uninf_by_org.get(org, ()))
    if not upool:
        gkey = org.split(" ")[0]
        upool = sorted({q for o, ps in uninf_by_org.items() if o.startswith(gkey) for q in ps})
    n_u = 0
    if upool:
        share = float(len(upool)) / max(1, len(upool) + len(pool))
        n_u = max(1, min(int(round(N_EXEMPLARS * share)), N_EXEMPLARS // 3, len(upool)))
    for p in random.sample(pool, min(N_EXEMPLARS - n_u, len(pool))):
        exemplars.append(dict(organism=org, curated_product=p, informative="yes"))
    for p in (random.sample(upool, n_u) if n_u else []):
        exemplars.append(dict(organism=org, curated_product=p, informative="no"))

# ---- 6. write ---------------------------------------------------------------------
SFIELDS = ["judge_id", "gene_id", "pmid", "database", "organism", "pd_state",
           "existing_product", "existing_evidence", "comment_headline", "comment_content",
           "generated_PD", "pd_evidence_code", "pd_code_reason", "verification_status",
           "audit_status", "n_alternatives"]


def write(path, fields, rows, delim="\t"):
    with io.open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter=delim,
                           extrasaction="ignore", quoting=csv.QUOTE_MINIMAL)
        w.writeheader()
        w.writerows(rows)
    print("wrote", path, len(rows), "rows")


write(os.path.join(OUT, "judge_sample.tsv"), SFIELDS, sample)
write(os.path.join(OUT, "style_exemplars.tsv"), ["organism", "curated_product", "informative"], exemplars)
write(os.path.join(OUT, "judge_population.tsv"), SFIELDS[1:], merged)

print("\nsample by database:")
for db, n in sorted(collections.Counter(r["database"] for r in sample).items()):
    print("   %-14s %3d   (population %d)" % (db, n, len(by_db[db])))
print("\nsample pd_state:", dict(collections.Counter(r["pd_state"] for r in sample)))
print("exemplar organisms:", len({e["organism"] for e in exemplars}), "of", len(orgs))
missing = [o for o in orgs if o not in {e["organism"] for e in exemplars}]
if missing:
    print("no exemplars for:", missing)
print("sample rows with empty comment_content:",
      sum(1 for r in sample if not r["comment_content"]))
