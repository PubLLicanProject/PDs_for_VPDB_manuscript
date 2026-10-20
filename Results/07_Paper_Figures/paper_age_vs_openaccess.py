"""
Publication year against open-access availability, for the curated corpus.

WHY (Tony's request)
  The open-access check removes 41% of curated gene-paper pairs. If those
  publications are mostly old, the constraint is a historical artefact of when
  PubMed Central deposition became routine rather than a standing limit on the
  method, and it will shrink on its own. That is a materially different claim
  from "half the literature is unreachable", so it is worth measuring.

HOW
  Publication years are not stored anywhere locally, so they are fetched from
  NCBI esummary in batches of 200 and cached to pubmed_years.csv. Delete that
  file to re-fetch. Rate limited to 3 requests per second, which is the
  unauthenticated NCBI limit.

Run:  py paper_age_vs_openaccess.py
"""
import json
import os
import re
import time
import urllib.error
import urllib.request

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
PRE = os.path.join(HERE, "..", "03_Commercial_vs_Fine_tuned_large_scale",
                   "all_PDs_with_PMID_2026_preprocessed.csv")
CACHE = os.path.join(HERE, "pubmed_years.csv")
URL = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
       "?db=pubmed&retmode=json&id=%s")
BATCH = 200


def fetch_years(pmids):
    out = {}
    for i in range(0, len(pmids), BATCH):
        chunk = pmids[i:i + BATCH]
        try:
            with urllib.request.urlopen(URL % ",".join(chunk), timeout=60) as fh:
                res = json.load(fh).get("result", {})
        except (urllib.error.URLError, ValueError, TimeoutError) as exc:
            print("  batch %d failed (%s), skipped" % (i // BATCH, exc))
            time.sleep(1.0)
            continue
        for p in chunk:
            rec = res.get(p) or {}
            date = rec.get("pubdate") or rec.get("epubdate") or ""
            m = re.match(r"(\d{4})", str(date))
            if m:
                out[p] = int(m.group(1))
        done = min(i + BATCH, len(pmids))
        if (i // BATCH) % 10 == 0 or done == len(pmids):
            print("  %d / %d PMIDs" % (done, len(pmids)))
        time.sleep(0.34)
    return out


def main():
    d = pd.read_csv(PRE, low_memory=False, dtype={"pmid_CLEAN": str})
    d["pmid"] = d.pmid_CLEAN.str.strip()
    pmids = sorted(p for p in d.pmid.dropna().unique() if p.isdigit())
    print("%d distinct PMIDs across %d rows" % (len(pmids), len(d)))

    years = {}
    if os.path.exists(CACHE):
        c = pd.read_csv(CACHE, dtype={"pmid": str})
        years = dict(zip(c.pmid, c.year))
        print("cached: %d" % len(years))
    todo = [p for p in pmids if p not in years]
    if todo:
        print("fetching %d from NCBI" % len(todo))
        years.update(fetch_years(todo))
        (pd.DataFrame({"pmid": list(years), "year": list(years.values())})
         .to_csv(CACHE, index=False))

    d["year"] = d.pmid.map(years)
    d["open_access"] = d.paper_available.astype(str).str.lower().eq("true")
    k = d[d.year.notna()].copy()
    k["year"] = k.year.astype(int)
    print("\nyear resolved for %d of %d rows (%.1f%%)"
          % (len(k), len(d), 100 * len(k) / len(d)))

    print("\nMEDIAN YEAR")
    print("  failed the open-access check: %d  (IQR %d-%d, n = %s)"
          % (k.loc[~k.open_access, "year"].median(),
             k.loc[~k.open_access, "year"].quantile(.25),
             k.loc[~k.open_access, "year"].quantile(.75),
             format((~k.open_access).sum(), ",")))
    print("  passed:                       %d  (IQR %d-%d, n = %s)"
          % (k.loc[k.open_access, "year"].median(),
             k.loc[k.open_access, "year"].quantile(.25),
             k.loc[k.open_access, "year"].quantile(.75),
             format(k.open_access.sum(), ",")))

    # PMC deposition became routine with the 2008 NIH public access mandate.
    for cut in (2005, 2008, 2010, 2015):
        pre = k[k.year < cut]
        post = k[k.year >= cut]
        print("\n  published before %d: %s rows, %.1f%% failed the OA check"
              % (cut, format(len(pre), ","), 100 * (~pre.open_access).mean()))
        print("  published %d or later: %s rows, %.1f%% failed"
              % (cut, format(len(post), ","), 100 * (~post.open_access).mean()))

    tbl = (k.groupby(pd.cut(k.year, [0, 1995, 2000, 2005, 2008, 2012, 2016, 2020, 2030],
                            labels=["<1996", "1996-2000", "2001-2005", "2006-2008",
                                    "2009-2012", "2013-2016", "2017-2020", "2021+"]),
                     observed=True)
           .agg(rows=("open_access", "size"),
                failed_oa=("open_access", lambda s: int((~s).sum())))
           .assign(pct_failed=lambda t: (100 * t.failed_oa / t.rows).round(1)))
    print("\nBY PERIOD")
    print(tbl.to_string())
    tbl.to_csv(os.path.join(HERE, "openaccess_by_period.csv"))
    k[["pmid", "year", "open_access"]].drop_duplicates("pmid").to_csv(
        os.path.join(HERE, "paper_year_openaccess.csv"), index=False)
    print("\nWritten: openaccess_by_period.csv, paper_year_openaccess.csv, pubmed_years.csv")


if __name__ == "__main__":
    main()
