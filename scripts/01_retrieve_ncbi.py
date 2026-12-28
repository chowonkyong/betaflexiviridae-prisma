#!/usr/bin/env python3
"""Retrieve Betaflexiviridae metadata from NCBI nuccore via E-utilities.

Retrieval date: 2026-12-25 (run date recorded in the output JSON sidecar).
Metadata only: esummary (true sequence length, title, dates) plus
efetch GBSeq XML truncated to bases 1-1 (source qualifiers, taxonomy,
references incl. Direct Submission affiliation). No sequences are stored.

Rate limit: one request every 0.4 s (NCBI allows 3/s without an API key).
Email/tool parameters are sent with every request, as NCBI requires.
"""
import json
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "Betaflexiviridae_PRISMA"
EMAIL = "wonkyong@gmail.com"  # placeholder used by the legacy pipeline; see README author query
TERM = "Betaflexiviridae[Organism]"
BATCH = 200
OUT_DIR = Path(__file__).resolve().parent.parent / "data"
RAW_TSV = OUT_DIR / "betaflexiviridae_raw_20261225.tsv"
META_JSON = OUT_DIR / "retrieval_metadata_20261225.json"


def request(endpoint, params, post=False):
    params = {**params, "tool": TOOL, "email": EMAIL}
    data = urllib.parse.urlencode(params).encode() if post else None
    url = BASE + endpoint + ("" if post else "?" + urllib.parse.urlencode(params))
    req = urllib.request.Request(url, data=data,
                                 headers={"User-Agent": f"{TOOL}/1.0 ({EMAIL})"})
    last = None
    for attempt in range(6):
        try:
            with urllib.request.urlopen(req, timeout=120) as resp:
                return resp.read()
        except Exception as exc:  # noqa: BLE001 - retry with backoff, then fail loud
            last = exc
            wait = min(2 ** attempt * 1.5, 30)
            print(f"  retry {attempt + 1}/6 after {wait:.0f}s: {exc}", file=sys.stderr)
            time.sleep(wait)
    raise RuntimeError(f"E-utilities request failed: {endpoint}") from last


def clean(s):
    return re.sub(r"[\t\r\n]+", " ", str(s or "")).strip()


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    # 1. esearch: all UIDs
    first = json.loads(request("esearch.fcgi", {
        "db": "nuccore", "term": TERM, "retmax": 0, "retmode": "json",
        "usehistory": "y"}))
    total = int(first["esearchresult"]["count"])
    webenv = first["esearchresult"]["webenv"]
    query_key = first["esearchresult"]["querykey"]
    print(f"esearch count: {total}")
    ids = []
    for start in range(0, total, 5000):
        time.sleep(0.4)
        res = json.loads(request("esearch.fcgi", {
            "db": "nuccore", "term": TERM, "retstart": start, "retmax": 5000,
            "retmode": "json", "WebEnv": webenv, "query_key": query_key}))
        ids.extend(res["esearchresult"]["idlist"])
        print(f"  ids {len(ids)}/{total}")
    assert len(ids) == total, f"ID count {len(ids)} != esearch count {total}"
    assert len(set(ids)) == len(ids), "duplicate UIDs from esearch"

    rows = []
    for i in range(0, len(ids), BATCH):
        batch = ids[i:i + BATCH]
        id_str = ",".join(batch)
        # 2a. esummary: true length, title, organism, taxid, dates
        time.sleep(0.4)
        summ = json.loads(request("esummary.fcgi", {
            "db": "nuccore", "id": id_str, "retmode": "json", "version": "2.0"},
            post=True))["result"]
        # 2b. efetch GBSeq XML, bases 1-1 only (metadata; length from esummary)
        time.sleep(0.4)
        xml_bytes = request("efetch.fcgi", {
            "db": "nuccore", "id": id_str, "rettype": "gb", "retmode": "xml",
            "seq_start": 1, "seq_stop": 1}, post=True)
        root = ET.fromstring(xml_bytes)
        gb_by_gi = {}
        for gb in root.iter("GBSeq"):
            gi = ""
            for sid in gb.iter("GBSeqid"):
                if sid.text and sid.text.startswith("gi|"):
                    gi = sid.text.split("|")[1]
            gb_by_gi[gi] = gb
        missing = [u for u in batch if u not in gb_by_gi]
        if missing:
            raise RuntimeError(f"efetch missing {len(missing)} UIDs in batch at {i}: {missing[:5]}")

        for uid in batch:
            s = summ[uid]
            gb = gb_by_gi[uid]

            def gtext(tag):
                el = gb.find(tag)
                return clean(el.text) if el is not None and el.text else ""

            # source feature qualifiers
            quals = {}
            for feat in gb.iter("GBFeature"):
                key = feat.findtext("GBFeature_key", "")
                if key != "source":
                    continue
                for q in feat.iter("GBQualifier"):
                    name = q.findtext("GBQualifier_name", "")
                    val = clean(q.findtext("GBQualifier_value", ""))
                    if name and val:
                        quals.setdefault(name, []).append(val)
            # references: direct-submission affiliation + other titles
            direct_affil, direct_date, ref_titles, ref_journals = "", "", [], []
            for ref in gb.iter("GBReference"):
                title = clean(ref.findtext("GBReference_title", ""))
                journal = clean(ref.findtext("GBReference_journal", ""))
                if title.lower() == "direct submission" or journal.lower().startswith("submitted"):
                    m = re.match(r"Submitted \(([^)]*)\)\s*(.*)", journal)
                    if m:
                        direct_date, direct_affil = clean(m.group(1)), clean(m.group(2))
                    else:
                        direct_affil = journal
                else:
                    if title:
                        ref_titles.append(title)
                    if journal:
                        ref_journals.append(journal)
            rows.append({
                "uid": uid,
                "accession_version": clean(s.get("accessionversion", "")),
                "accession": gtext("GBSeq_primary-accession"),
                "seq_length": int(s.get("slen", 0)),
                "organism": clean(s.get("organism", "")) or gtext("GBSeq_organism"),
                "taxid": str(s.get("taxid", "")),
                "taxonomy": gtext("GBSeq_taxonomy"),
                "definition": clean(s.get("title", "")) or gtext("GBSeq_definition"),
                "mol_type": gtext("GBSeq_moltype"),
                "division": gtext("GBSeq_division"),
                "host": " ; ".join(quals.get("host", [])),
                "isolation_source": " ; ".join(quals.get("isolation_source", [])),
                "geo_loc_name": " ; ".join(quals.get("geo_loc_name", [])),
                "country_qualifier": " ; ".join(quals.get("country", [])),
                "collection_date": " ; ".join(quals.get("collection_date", [])),
                "isolate": " ; ".join(quals.get("isolate", [])),
                "clone": " ; ".join(quals.get("clone", [])),
                "segment": " ; ".join(quals.get("segment", [])),
                "create_date": clean(s.get("createdate", "")),
                "update_date": clean(s.get("updatedate", "")),
                "direct_submission_date": direct_date,
                "submitter_affiliation": direct_affil,
                "reference_titles": " || ".join(ref_titles),
                "reference_journals": " || ".join(ref_journals),
            })
        print(f"  fetched {len(rows)}/{total}")

    assert len(rows) == total
    cols = list(rows[0].keys())
    with RAW_TSV.open("w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(clean(r[c]) for c in cols) + "\n")
    META_JSON.write_text(json.dumps({
        "retrieval_date": "2026-12-25",
        "database": "NCBI nuccore via E-utilities (esearch/esummary/efetch GBSeq XML, bases 1-1)",
        "search_term": TERM,
        "esearch_count": total,
        "records_written": len(rows),
        "email_parameter": EMAIL,
        "tool_parameter": TOOL,
        "sequences_stored": False,
    }, indent=2), encoding="utf-8")
    print(f"Wrote {RAW_TSV} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
