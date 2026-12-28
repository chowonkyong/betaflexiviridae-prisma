#!/usr/bin/env python3
"""Audit: recompute headline numbers from the data tables and compare
with summary_numbers.json and the manuscript text. Exit 1 on any failure.
This replaces the legacy `check` step, which had no results summary to
audit and therefore always exited 1.
"""
import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
S = json.loads((ROOT / "data" / "summary_numbers.json").read_text(encoding="utf-8"))
raw = pd.read_csv(ROOT / "data" / "betaflexiviridae_raw_20261225.tsv.gz",
                  sep="\t", dtype=str, keep_default_na=False)
inc = pd.read_csv(
    ROOT / "data" / "betaflexiviridae_included_stratified_20261225.tsv.gz",
    sep="\t", dtype=str, keep_default_na=False)
exc = pd.read_csv(ROOT / "data" / "betaflexiviridae_excluded_20261225.tsv.gz",
                  sep="\t", dtype=str, keep_default_na=False)
md = (ROOT / "Betaflexiviridae_PRISMA_manuscript.md").read_text(encoding="utf-8")

failures = []


def check(name, got, want):
    ok = got == want
    print(f"{'PASS' if ok else 'FAIL'}  {name}: data={got} summary={want}")
    if not ok:
        failures.append(name)


check("identified", len(raw), S["identified"])
check("included", len(inc), S["included"])
check("excluded", len(exc), S["excluded_total"])
check("identified = included + excluded", len(inc) + len(exc), len(raw))
lengths = pd.to_numeric(inc["seq_length"], errors="coerce")
check("complete-like", int(lengths.between(5800, 9600).sum()), S["complete_like"])
check("partial", int((lengths < 5800).sum()), S["partial"])
check("outliers", int((lengths > 9600).sum()), S["outliers"])
paired = inc[(inc["sample_country"] != "") & (inc["submitter_country"] != "")]
check("paired", len(paired), S["paired_n"])
check("mismatch",
      int((paired["sample_country"] != paired["submitter_country"]).sum()),
      S["mismatch_n"])
check("korea", int((inc["sample_country"] == "South Korea").sum()),
      S["korea"]["n"])
kor = inc[inc["sample_country"] == "South Korea"]
kor_len = pd.to_numeric(kor["seq_length"], errors="coerce")
check("korea complete-like", int(kor_len.between(5800, 9600).sum()),
      S["korea"]["complete_like_n"])
check("korea complete-like pct",
      round(100 * S["korea"]["complete_like_n"] / S["korea"]["n"], 2),
      S["korea"]["complete_like_pct"])
other = inc[(inc["sample_country"] != "") &
            (inc["sample_country"] != "South Korea")]
check("other-country records", len(other),
      S["korea"]["other_sample_country_n"])
check("other-country complete-like",
      int(pd.to_numeric(other["seq_length"], errors="coerce")
          .between(5800, 9600).sum()),
      S["korea"]["other_sample_country_complete_like_n"])
missing = inc[inc["sample_country"] == ""]
check("missing-country records", len(missing),
      S["korea"]["missing_sample_country_n"])
check("missing-country complete-like",
      int(pd.to_numeric(missing["seq_length"], errors="coerce")
          .between(5800, 9600).sum()),
      S["korea"]["missing_sample_country_complete_like_n"])
check("genera", int(inc["genus"].nunique()), S["n_genera"])
check("organism labels", int(inc["organism"].nunique()),
      S["n_organism_labels"])
check("duplicate accession versions in included",
      int(inc.duplicated(subset=["accession_version"]).sum()), 0)
# v3: no patent-division record may remain included; country-audit
# denominator parts must sum to the included cohort.
check("PAT division records in included",
      int((inc["division"] == "PAT").sum()), 0)
check("patent exclusions", int((exc["prisma_status"] == "Patent_sequence").sum()),
      S["excluded"].get("Patent_sequence", 0))
ca = S["country_audit"]
check("country audit parts sum to included",
      ca["paired_n"] + ca["sample_country_only_n"]
      + ca["submitter_country_only_n"] + ca["neither_country_n"],
      S["included"])

for token in [f"{S['identified']:,}", f"{S['included']:,}",
              f"{S['complete_like']:,}", f"{S['mismatch_n']:,}",
              "not MSL verified", "[AUTHOR QUERY", "[REF:", "*in silico*"]:
    ok = token in md
    print(f"{'PASS' if ok else 'FAIL'}  manuscript contains {token!r}")
    if not ok:
        failures.append(f"manuscript token {token}")
# v2 review fixes: table captions appear in numeric order; Figure 6C is
# explicitly global, not the South Korea cohort; Korea contrast present.
positions = [md.find(f"**Table {i}.**") for i in range(1, 5)]
ok = all(x >= 0 for x in positions) and positions == sorted(positions)
print(f"{'PASS' if ok else 'FAIL'}  table captions in order 1-2-3-4 {positions}")
if not ok:
    failures.append("table caption order")
for token in ["not the South Korea cohort",
              f"{S['korea']['complete_like_pct']:.1f}%",
              f"{S['korea']['other_sample_country_complete_like_pct']:.1f}%",
              f"{S['canada_audit']['missing_sample_complete_like_pct']:.1f}%"]:
    ok = token in md
    print(f"{'PASS' if ok else 'FAIL'}  manuscript contains {token!r}")
    if not ok:
        failures.append(f"v2 token {token}")
for legacy in ["16,571", "16,341", "12.21%"]:
    ok = legacy not in md
    print(f"{'PASS' if ok else 'FAIL'}  manuscript free of legacy fallback {legacy}")
    if not ok:
        failures.append(f"legacy number {legacy}")


# ---- v4 checks ----
import numpy as np
from scipy import stats as _stats
inc["seq_length_n"] = pd.to_numeric(inc["seq_length"], errors="coerce")
inc["cl"] = inc["seq_length_n"].between(5800, 9600)
_named = inc[inc["genus"].map(inc["genus"].value_counts()) >= 30]
_named = _named[_named["genus"] != "Unclassified_or_other"]
_ct = pd.crosstab(_named["genus"], _named["cl"])
_chi2, _p, _dof, _ = _stats.chi2_contingency(_ct)
check("v4 chi2 df (named genera >=30, excl. Unclassified/other)", int(_dof),
      S["genus_complete_chi2"]["dof"])
check("v4 chi2 value", round(float(_chi2), 1), S["genus_complete_chi2"]["chi2"])
check("v4 Cramer's V", round(float(np.sqrt(_chi2 / len(_named))), 3),
      S["genus_complete_chi2"]["cramers_v"])
for _lo in (5400, 5600, 5800, 6000):
    _row = [r for r in S["threshold_sensitivity"]
            if r["lower_bound_nt"] == _lo][0]
    check(f"v4 threshold {_lo} complete-like",
          int(inc["seq_length_n"].between(_lo, 9600).sum()),
          _row["complete_like_n"])
check("v4 Korea submitter cohort",
      int((inc["submitter_country"] == "South Korea").sum()),
      S["korea_submitter"]["n"])
check("v4 China sample / Korea submitter",
      int(((inc["sample_country"] == "China")
           & (inc["submitter_country"] == "South Korea")).sum()),
      S["korea_submitter"]["china_sample_n"])
check("v4 Canada submitter", int((inc["submitter_country"] == "Canada").sum()),
      S["canada_audit"]["submitter_n"])
check("v4 Canada submitter missing sample country",
      int(((inc["submitter_country"] == "Canada")
           & (inc["sample_country"] == "")).sum()),
      S["canada_audit"]["missing_sample_country_n"])
_yc = pd.to_numeric(inc["year_collected"], errors="coerce")
check("v4 earliest collection year", int(_yc.min()),
      S["earliest_collection"]["year"])
check("v4 records in earliest collection year",
      int((_yc == _yc.min()).sum()),
      S["earliest_collection"]["n_in_earliest_year"])
_be = S["batch_exclusion"]
check("v4 mismatch excluding largest pair",
      S["mismatch_n"] - _be["largest_pair_n"],
      _be["mismatch_excluding_largest_pair_n"])
for _absent in ["Earlier pipelines", "Earlier fallback", "Any year present",
                "any year for"]:
    ok = _absent not in md
    print(f"{'PASS' if ok else 'FAIL'}  manuscript free of {_absent!r}")
    if not ok:
        failures.append(f"v4 absent {_absent}")
for _token in ["Cramér's V = 0.12", "degrees of freedom = 9", "MZ296928.1",
               "57.9%", "62.1%", "18.4%", "10.54%",
               f"{_be['cluster_bootstrap']['ci95_pct'][0]:.2f} to "
               f"{_be['cluster_bootstrap']['ci95_pct'][1]:.2f}%"]:
    ok = _token in md
    print(f"{'PASS' if ok else 'FAIL'}  manuscript contains {_token!r}")
    if not ok:
        failures.append(f"v4 token {_token}")

for i in range(1, 7):
    for ext in ("png", "pdf"):
        p = ROOT / "figures" / f"Figure{i}.{ext}"
        ok = p.exists() and p.stat().st_size > 10000
        print(f"{'PASS' if ok else 'FAIL'}  {p.name} exists ({p.stat().st_size if p.exists() else 0} bytes)")
        if not ok:
            failures.append(str(p))
for name in ["Betaflexiviridae_PRISMA_manuscript.docx",
             "tables/Betaflexiviridae_PRISMA_main_tables.xlsx",
             "tables/Betaflexiviridae_PRISMA_supplementary_tables.xlsx"]:
    p = ROOT / name
    ok = p.exists() and p.stat().st_size > 1000
    print(f"{'PASS' if ok else 'FAIL'}  {name} exists")
    if not ok:
        failures.append(name)

if failures:
    print(f"\nAUDIT FAILED: {failures}")
    sys.exit(1)
print("\nAUDIT PASSED")
