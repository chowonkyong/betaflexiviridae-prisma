#!/usr/bin/env python3
"""PRISMA screening, stratification, figures and tables for Betaflexiviridae.

Input : data/betaflexiviridae_raw_20261225.tsv (from 01_retrieve_ncbi.py)
Output: data/*_stratified.tsv.gz, data/summary_numbers.json,
        figures/Figure1..6.{png,pdf}, tables/*.xlsx

Every number in the manuscript is recomputed here from the raw TSV and
written to summary_numbers.json; the manuscript script reads only that file.
Rules follow the legacy pipeline (prisma_betaflexiviridae.py) with
documented changes (v3: patent detection by GenBank division PAT and
patent-number patterns, and the common country-parsing rule shared with
the Bromoviridae PRISMA manuscript; v4: chi-square restricted to named
genera with Cramer's V, batch cluster bootstrap for the discordance
proportion, complete-like lower-bound and genus-specific threshold
sensitivity, South Korea submitter cohort and Canada submitter audit,
earliest collection-year record check, and removal of the tautological
"any year present" completeness item):
  1. Submitter country comes ONLY from the Direct Submission affiliation
     address. A country merely mentioned in a reference title/journal is
     kept in a separate fallback column and never enters the primary
     mismatch rate (the legacy regex over reference text conflated the two).
  2. The legacy ICTV binomial map is NOT applied to headline counts,
     because it was never checked against the ICTV Master Species List
     (MSL) and contains suspect entries. Organism labels are reported
     as deposited; binomial-form names are labelled
     "binomial-form, not MSL-verified". Legacy-map coverage is reported
     in the supplement for comparison only.
"""
import gzip
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
DATA, FIGS, TABLES = ROOT / "data", ROOT / "figures", ROOT / "tables"
for d in (DATA, FIGS, TABLES):
    d.mkdir(parents=True, exist_ok=True)

MIN_LEN, TYP_MIN, TYP_MAX = 200, 5800, 9600
KNOWN_GENERA = ["Capillovirus", "Carlavirus", "Chordovirus", "Citrivirus",
                "Foveavirus", "Prunevirus", "Robigovirus", "Tepovirus",
                "Trichovirus", "Vitivirus"]
NOISE_REGEX = re.compile(
    r"(?:synthetic construct|cloning vector|expression vector|"
    r"\bvector\b|unclassified|environmental sample|metagenome)", re.I)
# Patent records (v3): GenBank division PAT is authoritative; patent-number
# patterns in definition/reference journal catch any record whose division
# field is absent or miscoded. The v2 rule (word "patent" in organism/
# definition/taxonomy only) missed 49 included PAT records.
PATENT_DEF_REGEX = re.compile(
    r"patent|^[A-Z]{2}\s?\d{4,}.*-[A-Z]\d?\s?[/:]", re.I)
PATENT_JOURNAL_REGEX = re.compile(r"(^|\|)\s*[A-Z]{2}\d{6,}-[A-Z]")
BINOMIAL_REGEX = re.compile(r"^[A-Z][a-z]+virus\s+[a-z][a-z0-9\-]+$")

# Legacy map copied from prisma_betaflexiviridae.py stratify step.
# NOT MSL-verified; used only for the supplementary coverage comparison.
LEGACY_ICTV_MAP = {
    "apple stem grooving virus": "Capillovirus mali",
    "apple chlorotic leaf spot virus": "Trichovirus mali",
    "apple mosaic / chlorotic leaf spot complex": "Trichovirus mali",
    "citrus tatter leaf virus": "Capillovirus citri",
    "grapevine virus a": "Vitivirus vitis",
    "grapevine virus b": "Vitivirus bivitidis",
    "grapevine virus d": "Vitivirus tertiumvitis",
    "grapevine virus e": "Vitivirus quartumvitis",
    "grapevine virus f": "Vitivirus quintumvitis",
    "grapevine virus g": "Vitivirus sextumvitis",
    "grapevine virus h": "Vitivirus septimumvitis",
    "grapevine virus i": "Vitivirus octavumvitis",
    "grapevine virus l": "Vitivirus duodecimumvitis",
    "grapevine virus t": "Foveavirus tafae",
    "grapevine pinot gris virus": "Trichovirus pinoti",
    "grapevine berry inner necrosis virus": "Trichovirus necrosis",
    "grapevine rupestris stem pitting-associated virus": "Foveavirus rupestris",
    "apple green crinkle associated virus": "Foveavirus mali",
    "cherry green ring mottle virus": "Robigovirus pruni",
    "cherry necrotic rusty mottle virus": "Robigovirus cerasi",
    "cowpea mild mottle virus": "Carlavirus vignae",
    "chrysanthemum virus b": "Carlavirus chrysanthemi",
    "garlic latent virus": "Carlavirus latentallii",
    "garlic common latent virus": "Carlavirus latensallii",
    "shallot latent virus": "Carlavirus allii",
    "nerine latent virus": "Carlavirus nerinis",
    "sweet potato chlorotic fleck virus": "Carlavirus ipomoeae",
    "pea streak virus": "Carlavirus pisi",
    "potato virus m": "Carlavirus solani",
    "potato virus s": "Carlavirus ssolani",
    "lily symptomless virus": "Carlavirus lilii",
    "actinidia virus a": "Vitivirus actinidiae",
    "actinidia virus b": "Vitivirus bactinidiae",
    "citrus leaf blotch virus": "Citrivirus citri",
    "peach mosaic virus": "Trichovirus persicae",
    "cherry virus a": "Capillovirus cerasi",
    "hop latent virus": "Carlavirus humuli",
    "hop mosaic virus": "Carlavirus humulimosaic",
    "blueberry scorch virus": "Carlavirus vaccinii",
    "banana mild mosaic virus": "Robigovirus musae",
}
SUSPECT_LEGACY = {  # flagged in PRISMA_BETAFLEXIVIRIDAE_NOTES.md section 5
    "grapevine virus l", "grapevine virus t", "actinidia virus b",
    "hop mosaic virus", "apple mosaic / chlorotic leaf spot complex"}

COUNTRY_ALIASES = {
    "usa": "United States", "u.s.a.": "United States", "u.s.": "United States",
    "us": "United States", "u s a": "United States",
    "united states of america": "United States",
    "uk": "United Kingdom", "u.k.": "United Kingdom", "u k": "United Kingdom",
    "england": "United Kingdom", "scotland": "United Kingdom",
    "wales": "United Kingdom", "great britain": "United Kingdom",
    "korea": "South Korea", "republic of korea": "South Korea",
    "korea, republic of": "South Korea", "south korea": "South Korea",
    "north korea": "North Korea",
    "p.r. china": "China", "people's republic of china": "China",
    "turkiye": "Turkey", "türkiye": "Turkey",
    "the netherlands": "Netherlands", "holland": "Netherlands",
    "nederland": "Netherlands",
    "czechia": "Czech Republic", "viet nam": "Vietnam",
    "russian federation": "Russia", "iran (islamic republic of)": "Iran",
    "taiwan, province of china": "Taiwan",
    "brasil": "Brazil", "espana": "Spain", "españa": "Spain",
    "espanya": "Spain", "italia": "Italy", "polska": "Poland",
    "saudia arabia": "Saudi Arabia", "macedonia": "North Macedonia",
    "réunion": "Reunion",
}
COUNTRIES = sorted(set([
    "Afghanistan","Albania","Algeria","Angola","Antarctica","Argentina",
    "Armenia","Australia","Austria","Azerbaijan","Bangladesh","Belarus",
    "Belgium","Benin","Bhutan","Bolivia","Bosnia and Herzegovina",
    "Botswana","Brazil","Bulgaria","Burundi","Cambodia","Cameroon",
    "Canada","Central African Republic","Chile","China","Colombia",
    "Costa Rica","Cote d'Ivoire","Croatia","Cuba","Cyprus",
    "Czech Republic","Democratic Republic of the Congo","Denmark",
    "Dominican Republic","East Timor","Ecuador","Egypt","Estonia",
    "Ethiopia","Finland","France","French Polynesia","Georgia","Germany",
    "Ghana","Greece","Guadeloupe","Guatemala","Honduras","Hong Kong",
    "Hungary","Iceland","India","Indonesia","Iran","Iraq","Ireland",
    "Israel","Italy","Jamaica","Japan","Jordan","Kazakhstan","Kenya",
    "Kosovo","Kuwait","Kyrgyzstan","Laos","Latvia","Lebanon","Liberia",
    "Libya","Lithuania","Luxembourg","Madagascar","Malawi","Malaysia",
    "Malta","Mauritius","Mexico","Moldova","Mongolia","Montenegro",
    "Morocco","Mozambique","Myanmar","Namibia","Nepal","Netherlands",
    "New Zealand","Nicaragua","Niger","Nigeria","North Korea",
    "North Macedonia","Norway","Oman","Pakistan","Palestine","Panama",
    "Papua New Guinea","Paraguay","Peru","Philippines","Poland",
    "Portugal","Puerto Rico","Qatar","Reunion","Romania","Russia",
    "Rwanda","Saudi Arabia","Senegal","Serbia","Sierra Leone","Singapore",
    "Slovakia","Slovenia","South Africa","South Korea","Spain","Sri Lanka",
    "Sudan","Suriname","Sweden","Switzerland","Syria","Taiwan","Tanzania",
    "Thailand","Tonga","Trinidad and Tobago","Tunisia","Turkey",
    "Turkmenistan","Uganda","Ukraine","United Arab Emirates",
    "United Kingdom","United States","Uruguay","Uzbekistan","Venezuela",
    "Vietnam","Yemen","Zambia","Zimbabwe",
    "USA","U.S.A.","U.S.","US","U S A","UK","U.K.","U K","England",
    "Scotland","Wales","Korea","Republic of Korea","Czechia","Türkiye",
    "Turkiye","Viet Nam","Russian Federation","P.R. China","Brasil",
    "Espana","España","Espanya","Italia","Polska","Nederland",
    "Saudia Arabia","Macedonia","Réunion",
]), key=len, reverse=True)
COUNTRY_PATTERNS = [(c, re.compile(r"(?<![A-Za-z])" + re.escape(c) + r"(?![A-Za-z])", re.I))
                    for c in COUNTRIES]
def canon_country(name):
    s = re.sub(r"\s+", " ", str(name or "")).strip().strip(",")
    if not s or s.lower() in {"na","n/a","none","unknown","not applicable","not provided","missing"}:
        return ""
    return COUNTRY_ALIASES.get(s.lower(), s)
def country_from_affiliation(text):
    best, best_end = "", -1
    for name, pat in COUNTRY_PATTERNS:
        for m in pat.finditer(text or ""):
            if m.end() > best_end or (m.end() == best_end and len(name) > len(best)):
                best, best_end = name, m.end()
    return canon_country(best)
def country_mentioned(text):
    best, best_start = "", 10**9
    for name, pat in COUNTRY_PATTERNS:
        m = pat.search(text or "")
        if m and m.start() < best_start:
            best, best_start = name, m.start()
    return canon_country(best)


HOST_KEYWORD_RULES = [  # (regex on lowercased host, unified host)
    (r"^prunus persica\b", "Prunus persica"),
    (r"^prunus avium\b", "Prunus avium"),
    (r"^prunus cerasus\b", "Prunus cerasus"),
    (r"^prunus domestica\b", "Prunus domestica"),
    (r"^prunus armeniaca\b", "Prunus armeniaca"),
    (r"^prunus dulcis\b", "Prunus dulcis"),
    (r"^prunus mume\b", "Prunus mume"),
    (r"^pyrus communis\b", "Pyrus communis"),
    (r"^pyrus pyrifolia\b", "Pyrus pyrifolia"),
    (r"^pyrus bretschneideri\b", "Pyrus bretschneideri"),
    (r"^malus domestica\b|^malus sylvestris\b", "Malus domestica"),
    (r"^vitis vinifera\b", "Vitis vinifera"),
    (r"^solanum tuberosum\b", "Solanum tuberosum"),
    (r"^solanum lycopersicum\b", "Solanum lycopersicum"),
    (r"^allium sativum\b", "Allium sativum"),
    (r"^allium cepa\b", "Allium cepa"),
    (r"^glycine max\b", "Glycine max"),
    (r"\bgrapevine\b|\bgrape\b|^vitis\b", "Vitis vinifera"),
    (r"\bapple\b|^malus\b", "Malus domestica"),
    (r"\bpear\b|^pyrus\b", "Pyrus spp."),
    (r"\bpeach\b|\bnectarine\b", "Prunus persica"),
    (r"\bplum\b|\bprune\b", "Prunus domestica"),
    (r"\bsweet cherry\b|\bcherry\b", "Prunus avium"),
    (r"\bapricot\b", "Prunus armeniaca"),
    (r"\balmond\b", "Prunus dulcis"),
    (r"^prunus\b", "Prunus spp."),
    (r"\bpotato\b", "Solanum tuberosum"),
    (r"\btomato\b", "Solanum lycopersicum"),
    (r"\bgarlic\b", "Allium sativum"),
    (r"\bonion\b|\bshallot\b", "Allium cepa"),
    (r"\blily\b|^lilium\b", "Lilium spp."),
    (r"\bblueberry\b|^vaccinium\b", "Vaccinium spp."),
    (r"\braspberry\b|\bblackberry\b|^rubus\b", "Rubus spp."),
    (r"\bstrawberry\b|^fragaria\b", "Fragaria spp."),
    (r"\bbanana\b|^musa\b", "Musa spp."),
    (r"\bhop\b|^humulus\b", "Humulus lupulus"),
    (r"\bcitrus\b|^citrus\b", "Citrus spp."),
    (r"\bchrysanthemum\b", "Chrysanthemum spp."),
    (r"\bcowpea\b|^vigna\b", "Vigna spp."),
    (r"\bpea\b|^pisum\b", "Pisum sativum"),
    (r"\bsweet potato\b|^ipomoea\b", "Ipomoea batatas"),
    (r"\bcarrot\b|^daucus\b", "Daucus carota"),
    (r"\bpepper\b|^capsicum\b", "Capsicum spp."),
    (r"\bcucumber\b|\bmelon\b|^cucumis\b", "Cucumis spp."),
    (r"\bkiwifruit\b|\bkiwi\b|^actinidia\b", "Actinidia spp."),
    (r"\bfig\b|^ficus\b", "Ficus carica"),
    (r"\bpersimmon\b|^diospyros\b", "Diospyros kaki"),
    (r"\bwalnut\b|^juglans\b", "Juglans spp."),
    (r"\bhazelnut\b|^corylus\b", "Corylus spp."),
    (r"\bpistachio\b|^pistacia\b", "Pistacia vera"),
    (r"\bsoybean\b|^glycine\b", "Glycine max"),
    (r"\bmaize\b|\bcorn\b|^zea\b", "Zea mays"),
    (r"\bwheat\b|^triticum\b", "Triticum aestivum"),
    (r"\bbarley\b|^hordeum\b", "Hordeum vulgare"),
    (r"\brice\b|^oryza\b", "Oryza sativa"),
    (r"\btulip\b|^tulipa\b", "Tulipa spp."),
    (r"\borchid\b", "Orchidaceae"),
    (r"\bnerine\b", "Nerine spp."),
    (r"\balstroemeria\b", "Alstroemeria spp."),
    (r"\bcarnation\b|^dianthus\b", "Dianthus spp."),
    (r"\brose\b|^rosa\b", "Rosa spp."),
    (r"\bhydrangea\b", "Hydrangea spp."),
    (r"\bcamellia\b", "Camellia spp."),
    (r"\btea\b|^camellia sinensis\b", "Camellia sinensis"),
    (r"\bcoffee\b|^coffea\b", "Coffea spp."),
    (r"\bcacao\b|^theobroma\b", "Theobroma cacao"),
    (r"\bavocado\b|^persea\b", "Persea americana"),
    (r"\bmango\b|^mangifera\b", "Mangifera indica"),
    (r"\bpapaya\b|^carica\b", "Carica papaya"),
    (r"\bpassion ?fruit\b|^passiflora\b", "Passiflora spp."),
    (r"\bblackcurrant\b|\bredcurrant\b|^ribes\b", "Ribes spp."),
    (r"\bgooseberry\b", "Ribes spp."),
    (r"\bcranberry\b", "Vaccinium spp."),
    (r"\belderberry\b|^sambucus\b", "Sambucus spp."),
    (r"\bhoneysuckle\b|^lonicera\b", "Lonicera spp."),
]


def unify_host(raw):
    h = str(raw or "").split(";")[0].strip()
    if not h or h.lower() in {"na", "n/a", "none", "unknown", "not provided"}:
        return "", "missing"
    low = re.sub(r"\s+", " ", h.lower())
    low = re.sub(r"\s+(cultivar|cv\.?|var\.?|subsp\.?).*$", "", low)
    for pat, unified in HOST_KEYWORD_RULES:
        if re.search(pat, low):
            return unified, "keyword_rule"
    m = re.match(r"^([A-Za-z]+)\s+([a-z][a-z\-]+|spp?\.)\b", h)
    if m and m.group(1).lower() not in {"unknown", "unidentified"}:
        return f"{m.group(1).capitalize()} {m.group(2).lower()}", "binomial_as_deposited"
    return h, "unmapped_as_deposited"


def year_of(text):
    m = re.search(r"\b(19\d\d|20\d\d)\b", str(text or ""))
    if m and 1900 <= int(m.group(1)) <= 2026:
        return int(m.group(1))
    return np.nan


def pct(n, d):
    return round(100.0 * n / d, 2) if d else 0.0


def wilson(k, n):
    if not n:
        return [0.0, 0.0]
    lo, hi = stats.binomtest(k, n).proportion_ci(method="wilson")
    return [round(100 * lo, 2), round(100 * hi, 2)]


# ---------------------------------------------------------------- load/filter
raw = pd.read_csv(DATA / "betaflexiviridae_raw_20261225.tsv", sep="\t",
                  dtype=str, keep_default_na=False)
raw["seq_length"] = pd.to_numeric(raw["seq_length"], errors="coerce").fillna(0).astype(int)
identified = len(raw)

raw["_dup"] = raw.duplicated(subset=["accession_version"], keep="first")
raw["_non_target"] = ~raw["taxonomy"].str.contains("Betaflexiviridae", case=False)
noise_text = raw["organism"] + " | " + raw["definition"] + " | " + raw["taxonomy"]
raw["_patent"] = ((raw["division"] == "PAT")
                  | raw["definition"].str.contains(PATENT_DEF_REGEX)
                  | raw["reference_journals"].str.contains(PATENT_JOURNAL_REGEX))
raw["_noise"] = noise_text.str.contains(NOISE_REGEX)
raw["_noise_term"] = noise_text.str.extract(
    r"(synthetic construct|cloning vector|expression vector|"
    r"vector|unclassified|environmental sample|metagenome)",
    flags=re.I, expand=False).str.lower().fillna("")
raw["_short"] = raw["seq_length"] < MIN_LEN


def reason(r):
    if r["_dup"]:
        return "Duplicate_accession_version"
    if r["_non_target"]:
        return "Non_Betaflexiviridae_taxonomy"
    if r["_patent"]:
        return "Patent_sequence"
    if r["_noise"]:
        return "Synthetic_vector_unclassified_noise"
    if r["_short"]:
        return f"Sequence_length_lt_{MIN_LEN}nt"
    return "Included"


raw["prisma_status"] = raw.apply(reason, axis=1)
excl = raw[raw["prisma_status"] != "Included"]["prisma_status"].value_counts().to_dict()
df = raw[raw["prisma_status"] == "Included"].copy().reset_index(drop=True)
n = len(df)
noise_breakdown = (raw[raw["prisma_status"] ==
                       "Synthetic_vector_unclassified_noise"]["_noise_term"]
                   .value_counts().to_dict())

# ---------------------------------------------------------------- stratify
def genus_of(taxonomy, organism):
    parts = [p.strip() for p in taxonomy.split(";")]
    for g in KNOWN_GENERA:
        if g in parts:
            return g
    for p in parts:
        if re.match(r"^[A-Z][a-z]+virus$", p):
            return p
    first = organism.strip().split(" ")[0] if organism.strip() else ""
    return first if re.match(r"^[A-Z][a-z]+virus$", first) else "Unclassified_or_other"


df["genus"] = [genus_of(t, o) for t, o in zip(df["taxonomy"], df["organism"])]
df["taxonomy_terminal"] = df["taxonomy"].str.split(";").str[-1].str.strip()
df["organism_binomial_form"] = df["organism"].str.match(BINOMIAL_REGEX)
df["terminal_binomial_form"] = df["taxonomy_terminal"].str.match(BINOMIAL_REGEX)
df["legacy_map_name"] = df["organism"].str.lower().str.strip().map(LEGACY_ICTV_MAP).fillna("")
df["legacy_map_suspect"] = df["organism"].str.lower().str.strip().isin(SUSPECT_LEGACY)


def stratum(length, definition):
    if TYP_MIN <= length <= TYP_MAX:
        if re.search(r"\bcomplete (genome|sequence)\b", definition, re.I):
            return "Complete-like (annotated complete)"
        return "Complete-like (size range only)"
    if length > TYP_MAX:
        return "Length outlier (>9,600 nt)"
    return "Partial (<5,800 nt)"


df["genome_stratum"] = [stratum(l, d) for l, d in zip(df["seq_length"], df["definition"])]
df["is_complete_like"] = df["seq_length"].between(TYP_MIN, TYP_MAX)

host_pairs = [unify_host(h) for h in df["host"]]
df["host_unified"] = [p[0] for p in host_pairs]
df["host_mapping_status"] = [p[1] for p in host_pairs]


def sample_country(geo, country_q):
    for raw_val in (geo, country_q):
        s = str(raw_val or "").split(";")[0].strip()
        if s:
            c = canon_country(s.split(":")[0])
            if c:
                return c
    return ""


df["sample_country"] = [sample_country(g, c) for g, c in
                        zip(df["geo_loc_name"], df["country_qualifier"])]
df["submitter_country"] = df["submitter_affiliation"].map(country_from_affiliation)
df["submitter_country_source"] = np.where(
    df["submitter_country"] != "", "direct_submission_affiliation", "missing")
df["ref_mention_country"] = (df["reference_titles"] + " || " +
                             df["reference_journals"]).map(country_mentioned)

df["year_collected"] = df["collection_date"].map(year_of)
df["year_created"] = df["create_date"].map(year_of)
df["year_analysis"] = df["year_collected"].fillna(df["year_created"])
df["year_source"] = np.where(df["year_collected"].notna(), "collection_date",
                             np.where(df["year_created"].notna(), "create_date", "missing"))

for col, src in [("has_host", "host_unified"), ("has_sample_country", "sample_country"),
                 ("has_submitter_country", "submitter_country"),
                 ("has_ref_mention_country", "ref_mention_country")]:
    df[col] = df[src] != ""
df["has_collection_date"] = df["year_collected"].notna()
df["has_year"] = df["year_analysis"].notna()
df["has_affiliation_text"] = df["submitter_affiliation"] != ""

paired = df[df["has_sample_country"] & df["has_submitter_country"]]
mismatch = paired[paired["sample_country"] != paired["submitter_country"]]
# fallback-inclusive variant (legacy-style): submitter = affiliation if
# present, else country mentioned in reference title/journal
df["submitter_country_fallback"] = np.where(
    df["submitter_country"] != "", df["submitter_country"], df["ref_mention_country"])
paired_fb = df[(df["sample_country"] != "") & (df["submitter_country_fallback"] != "")]
mismatch_fb = paired_fb[paired_fb["sample_country"] != paired_fb["submitter_country_fallback"]]

korea = df[df["sample_country"] == "South Korea"]
korea_paired = korea[korea["has_submitter_country"]]
other_country = df[(df["sample_country"] != "") &
                   (df["sample_country"] != "South Korea")]
missing_country = df[df["sample_country"] == ""]

# ---------------------------------------------------------------- summaries
def vc(series, top=None):
    counts = series[series != ""].value_counts()
    if top:
        counts = counts.head(top)
    return [{"name": str(k), "n": int(v), "pct_of_included": pct(int(v), n)}
            for k, v in counts.items()]


genus_rows = []
for g, sub in df.groupby("genus"):
    genus_rows.append({
        "genus": g, "n": int(len(sub)), "pct": pct(len(sub), n),
        "complete_like_n": int(sub["is_complete_like"].sum()),
        "complete_like_pct_within_genus": pct(int(sub["is_complete_like"].sum()), len(sub)),
        "partial_n": int((sub["seq_length"] < TYP_MIN).sum()),
        "outlier_n": int((sub["seq_length"] > TYP_MAX).sum()),
        "median_length": float(sub["seq_length"].median()),
        "n_organism_labels": int(sub["organism"].nunique()),
        "top_organism": sub["organism"].value_counts().index[0],
        "top_organism_n": int(sub["organism"].value_counts().iloc[0]),
    })
genus_rows.sort(key=lambda r: -r["n"])

strata_counts = df["genome_stratum"].value_counts().to_dict()
complete_like = int(df["is_complete_like"].sum())
partial = int((df["seq_length"] < TYP_MIN).sum())
outliers = int((df["seq_length"] > TYP_MAX).sum())
assert complete_like + partial + outliers == n

# genus x complete-like chi-square (v4: named genera with >=30 records;
# Unclassified/other is not a genus and is excluded, so df = 9)
big = df[df["genus"].isin([r["genus"] for r in genus_rows
                           if r["n"] >= 30
                           and r["genus"] != "Unclassified_or_other"])]
ct = pd.crosstab(big["genus"], big["is_complete_like"])
chi2, chi2_p, chi2_dof, _ = stats.chi2_contingency(ct)
cramers_v = float(np.sqrt(chi2 / len(big)))  # 2-column table

# ---- v4: batch structure / independence sensitivity ----
# A submission batch is proxied by Direct Submission affiliation +
# submission date. Records arrive in batches, so record-level Wilson
# intervals and chi-square p values are descriptive only; a cluster
# bootstrap resampling whole batches gives the batch-aware interval.
def batch_key(frame):
    return (frame["submitter_affiliation"].str.strip().str.lower()
            + " | " + frame["direct_submission_date"].str.strip())


def cluster_bootstrap(frame, outcome_col, n_boot=10000, seed=20261225):
    agg = (frame.groupby(batch_key(frame))
           .agg(n=(outcome_col, "size"), k=(outcome_col, "sum")).values)
    rng = np.random.default_rng(seed)
    props = []
    for start in range(0, n_boot, 1000):
        idx = rng.integers(0, len(agg), size=(min(1000, n_boot - start),
                                              len(agg)))
        props.append(agg[idx, 1].sum(axis=1) / agg[idx, 0].sum(axis=1))
    props = np.concatenate(props) * 100
    return {"n_batches": int(len(agg)), "n_boot": int(n_boot),
            "seed": seed, "mean_pct": round(float(props.mean()), 2),
            "ci95_pct": [round(float(x), 2)
                         for x in np.percentile(props, [2.5, 97.5])]}


paired_b = paired.copy()
paired_b["is_mismatch"] = (paired_b["sample_country"]
                           != paired_b["submitter_country"])
mismatch_boot = cluster_bootstrap(paired_b, "is_mismatch")
korea_b = korea.copy()
korea_boot = cluster_bootstrap(korea_b, "is_complete_like")
# largest discordant pair exclusion (common format across the family
# audits: rate and Wilson CI after removing the largest pair)
pair_counts = (mismatch.groupby(["sample_country", "submitter_country"])
               .size().sort_values(ascending=False))
(largest_pair_sample, largest_pair_submitter), largest_pair_n = \
    pair_counts.index[0], int(pair_counts.iloc[0])
excl_pair_k = int(len(mismatch) - largest_pair_n)
excl_pair_n = int(len(paired) - largest_pair_n)
batch_exclusion = {
    "largest_pair_sample_country": largest_pair_sample,
    "largest_pair_submitter_country": largest_pair_submitter,
    "largest_pair_n": largest_pair_n,
    "largest_pair_pct_of_mismatch": pct(largest_pair_n, len(mismatch)),
    "mismatch_excluding_largest_pair_n": excl_pair_k,
    "paired_excluding_largest_pair_n": excl_pair_n,
    "mismatch_excluding_largest_pair_pct": pct(excl_pair_k, excl_pair_n),
    "mismatch_excluding_largest_pair_wilson95": wilson(excl_pair_k,
                                                       excl_pair_n),
    "cluster_bootstrap": mismatch_boot,
    "korea_complete_like_cluster_bootstrap": korea_boot,
}

# ---- v4: complete-like lower-bound sensitivity ----
threshold_sensitivity = []
for lo in (5400, 5600, 5800, 6000):
    k_lo = int(df["seq_length"].between(lo, TYP_MAX).sum())
    threshold_sensitivity.append(
        {"lower_bound_nt": lo, "complete_like_n": k_lo,
         "complete_like_pct": pct(k_lo, n)})
band_5400 = df[df["seq_length"].between(5400, TYP_MIN - 1)]
band_top = band_5400["organism"].value_counts()
# genus-specific alternative: 0.85 x median length of records whose
# definition states a complete genome (not "nearly complete"), for
# named genera with >=10 such records; 5,800 nt otherwise.
ann_cg = df[df["definition"].str.contains(r"(?<!nearly )complete genome",
                                          case=False, regex=True)]
genus_thresholds = {}
for g, sub in ann_cg.groupby("genus"):
    if g != "Unclassified_or_other" and len(sub) >= 10:
        genus_thresholds[g] = round(0.85 * float(sub["seq_length"].median()))
df["_genus_thr"] = df["genus"].map(genus_thresholds).fillna(TYP_MIN)
df["_cl_genus_thr"] = ((df["seq_length"] >= df["_genus_thr"])
                       & (df["seq_length"] <= TYP_MAX))
genus_thr_rows = []
for r in genus_rows:
    sub = df[df["genus"] == r["genus"]]
    genus_thr_rows.append({
        "genus": r["genus"], "records": int(len(sub)),
        "annotated_complete_genome_n": int((ann_cg["genus"] == r["genus"]).sum()),
        "annotated_complete_genome_median_nt": (
            float(ann_cg.loc[ann_cg["genus"] == r["genus"], "seq_length"]
                  .median()) if (ann_cg["genus"] == r["genus"]).any() else None),
        "genus_specific_lower_bound_nt": int(genus_thresholds.get(
            r["genus"], TYP_MIN)),
        "complete_like_5800_n": r["complete_like_n"],
        "complete_like_5800_pct": r["complete_like_pct_within_genus"],
        "complete_like_genus_thr_n": int(sub["_cl_genus_thr"].sum()),
        "complete_like_genus_thr_pct": pct(int(sub["_cl_genus_thr"].sum()),
                                           len(sub)),
    })
korea_genus_thr = korea.copy()
korea_genus_thr["_thr"] = korea_genus_thr["genus"].map(
    genus_thresholds).fillna(TYP_MIN)
genus_threshold_sensitivity = {
    "rule": "0.85 x median annotated complete genome length per named "
            "genus (>=10 such records), else 5,800 nt; upper bound 9,600 nt",
    "complete_like_n": int(df["_cl_genus_thr"].sum()),
    "complete_like_pct": pct(int(df["_cl_genus_thr"].sum()), n),
    "korea_complete_like_n": int(((korea_genus_thr["seq_length"]
                                   >= korea_genus_thr["_thr"])
                                  & (korea_genus_thr["seq_length"]
                                     <= TYP_MAX)).sum()),
    "korea_complete_like_pct": pct(int(((korea_genus_thr["seq_length"]
                                         >= korea_genus_thr["_thr"])
                                        & (korea_genus_thr["seq_length"]
                                           <= TYP_MAX)).sum()), len(korea)),
    "band_5400_5799_n": int(len(band_5400)),
    "band_5400_5799_top_organism": str(band_top.index[0]),
    "band_5400_5799_top_organism_n": int(band_top.iloc[0]),
    "band_5600_5799_n": int(df["seq_length"].between(5600, TYP_MIN - 1).sum()),
    "annotated_complete_genome_n": int(len(ann_cg)),
    "annotated_complete_genome_below_5800_n": int(
        (ann_cg["seq_length"] < TYP_MIN).sum()),
}

# ---- v4: South Korea submitter cohort (complement of sample cohort) ----
sk_sub = df[df["submitter_country"] == "South Korea"]
sk_china = sk_sub[sk_sub["sample_country"] == "China"]
sk_china_batch = (sk_china.groupby(batch_key(sk_china)).size()
                  .sort_values(ascending=False))
korea_submitter = {
    "n": int(len(sk_sub)), "pct_of_included": pct(len(sk_sub), n),
    "complete_like_n": int(sk_sub["is_complete_like"].sum()),
    "complete_like_pct": pct(int(sk_sub["is_complete_like"].sum()),
                             len(sk_sub)),
    "sample_countries": vc(sk_sub["sample_country"], 20),
    "missing_sample_country_n": int((sk_sub["sample_country"] == "").sum()),
    "both_sample_and_submitter_korea_n": int(
        ((df["sample_country"] == "South Korea")
         & (df["submitter_country"] == "South Korea")).sum()),
    "paired_n": int((sk_sub["sample_country"] != "").sum()),
    "mismatch_n": int(((sk_sub["sample_country"] != "")
                       & (sk_sub["sample_country"] != "South Korea")).sum()),
    "china_sample_n": int(len(sk_china)),
    "china_sample_complete_like_n": int(sk_china["is_complete_like"].sum()),
    "china_sample_organisms": vc(sk_china["organism"], 10),
    "china_sample_top_host": vc(sk_china["host_unified"], 1),
    "china_sample_largest_batch_n": int(sk_china_batch.iloc[0]),
    "genera": vc(sk_sub["genus"], 10),
    "organisms": vc(sk_sub["organism"], 15),
}

# ---- v4: Canada submitter audit (1,001 submitter vs 378 sample) ----
can_sub = df[df["submitter_country"] == "Canada"]
can_missing = can_sub[can_sub["sample_country"] == ""]
can_paired = can_sub[can_sub["sample_country"] != ""]
canada_audit = {
    "submitter_n": int(len(can_sub)),
    "sample_n": int((df["sample_country"] == "Canada").sum()),
    "both_n": int(((df["sample_country"] == "Canada")
                   & (df["submitter_country"] == "Canada")).sum()),
    "missing_sample_country_n": int(len(can_missing)),
    "missing_sample_country_pct_of_submitter": pct(len(can_missing),
                                                   len(can_sub)),
    "missing_sample_complete_like_n": int(can_missing["is_complete_like"].sum()),
    "missing_sample_complete_like_pct": pct(
        int(can_missing["is_complete_like"].sum()), len(can_missing)),
    "paired_n": int(len(can_paired)),
    "mismatch_n": int((can_paired["sample_country"] != "Canada").sum()),
    "complete_like_n": int(can_sub["is_complete_like"].sum()),
    "complete_like_pct": pct(int(can_sub["is_complete_like"].sum()),
                             len(can_sub)),
    "cfia_affiliation_n": int(can_sub["submitter_affiliation"]
                              .str.contains("Canadian Food Inspection Agency"
                                            "|^Cfia,", case=False,
                                            regex=True).sum()),
    "missing_sample_cfia_n": int(can_missing["submitter_affiliation"]
                                 .str.contains("Canadian Food Inspection "
                                               "Agency|^Cfia,", case=False,
                                               regex=True).sum()),
    "share_of_all_missing_sample_country_pct": pct(
        len(can_missing), int((df["sample_country"] == "").sum())),
    "organisms": vc(can_sub["organism"], 10),
    "sample_countries": vc(can_sub["sample_country"], 10),
}

# ---- v4: earliest collection-year record check (1928) ----
coll = df[df["year_collected"].notna()].copy()
coll["year_collected"] = coll["year_collected"].astype(int)
earliest = coll.nsmallest(2, "year_collected")
earliest_collection = {
    "year": int(earliest.iloc[0]["year_collected"]),
    "accession_version": str(earliest.iloc[0]["accession_version"]),
    "organism": str(earliest.iloc[0]["organism"]),
    "collection_date": str(earliest.iloc[0]["collection_date"]),
    "sample_country": str(earliest.iloc[0]["sample_country"]),
    "host": str(earliest.iloc[0]["host"]),
    "seq_length": int(earliest.iloc[0]["seq_length"]),
    "create_date": str(earliest.iloc[0]["create_date"]),
    "n_in_earliest_year": int((coll["year_collected"]
                               == earliest.iloc[0]["year_collected"]).sum()),
    "second_earliest_year": int(earliest.iloc[1]["year_collected"]),
    "median_collection_year": float(coll["year_collected"].median()),
    "pre_1990_n": int((coll["year_collected"] < 1990).sum()),
}

year_coll = df["year_collected"].dropna().astype(int).value_counts().sort_index()
year_crea = df["year_created"].dropna().astype(int).value_counts().sort_index()
mismatch_pairs = (mismatch.groupby(["sample_country", "submitter_country"]).size()
                  .sort_values(ascending=False).head(15))
top_organisms = []
for org, sub in df.groupby("organism"):
    top_organisms.append({
        "organism": org, "genus": sub["genus"].mode().iloc[0], "n": int(len(sub)),
        "pct": pct(len(sub), n),
        "complete_like_n": int(sub["is_complete_like"].sum()),
        "complete_like_pct": pct(int(sub["is_complete_like"].sum()), len(sub)),
        "median_length": float(sub["seq_length"].median()),
        "top_host": (sub.loc[sub["host_unified"] != "", "host_unified"]
                     .value_counts().index[0] if (sub["host_unified"] != "").any() else ""),
        "top_sample_country": (sub.loc[sub["sample_country"] != "", "sample_country"]
                               .value_counts().index[0]
                               if (sub["sample_country"] != "").any() else ""),
        "taxonomy_terminal": sub["taxonomy_terminal"].mode().iloc[0],
    })
top_organisms.sort(key=lambda r: -r["n"])

summary = {
    "retrieval_date": "2026-12-25",
    "search_term": "Betaflexiviridae[Organism]",
    "identified": int(identified),
    "excluded": {k: int(v) for k, v in excl.items()},
    "excluded_total": int(identified - n),
    "noise_term_breakdown": {k: int(v) for k, v in noise_breakdown.items()},
    "included": int(n),
    "complete_like": complete_like, "complete_like_pct": pct(complete_like, n),
    "annotated_complete": int(strata_counts.get("Complete-like (annotated complete)", 0)),
    "size_range_only": int(strata_counts.get("Complete-like (size range only)", 0)),
    "partial": partial, "partial_pct": pct(partial, n),
    "outliers": outliers, "outliers_pct": pct(outliers, n),
    "median_length_all": float(df["seq_length"].median()),
    "median_length_complete_like": float(df.loc[df["is_complete_like"], "seq_length"].median()),
    "median_length_partial": float(df.loc[df["seq_length"] < TYP_MIN, "seq_length"].median()),
    "length_min": int(df["seq_length"].min()), "length_max": int(df["seq_length"].max()),
    "n_genera": int(df["genus"].nunique()),
    "n_named_genera": int(df.loc[df["genus"] != "Unclassified_or_other", "genus"].nunique()),
    "unclassified_genus_n": int((df["genus"] == "Unclassified_or_other").sum()),
    "terminal_genus_only_n": int((df["taxonomy_terminal"] == df["genus"]).sum()),
    "legacy_vs_terminal_disagree_n": int(((df["legacy_map_name"] != "") &
        df["terminal_binomial_form"] &
        (df["legacy_map_name"] != df["taxonomy_terminal"])).sum()),
    "legacy_vs_terminal_compared_n": int(((df["legacy_map_name"] != "") &
        df["terminal_binomial_form"]).sum()),
    "legacy_suspect_detail": [
        {"organism": str(org), "legacy_name": str(sub["legacy_map_name"].iloc[0]),
         "taxonomy_terminal": str(sub["taxonomy_terminal"].mode().iloc[0]),
         "n": int(len(sub))}
        for org, sub in df[df["legacy_map_suspect"]].groupby("organism")],
    "genera": genus_rows,
    "n_organism_labels": int(df["organism"].nunique()),
    "n_taxonomy_terminal_labels": int(df["taxonomy_terminal"].nunique()),
    "organism_binomial_form_n": int(df["organism_binomial_form"].sum()),
    "organism_binomial_form_pct": pct(int(df["organism_binomial_form"].sum()), n),
    "terminal_binomial_form_n": int(df["terminal_binomial_form"].sum()),
    "terminal_binomial_form_pct": pct(int(df["terminal_binomial_form"].sum()), n),
    "legacy_map_covered_n": int((df["legacy_map_name"] != "").sum()),
    "legacy_map_covered_pct": pct(int((df["legacy_map_name"] != "").sum()), n),
    "legacy_map_suspect_n": int(df["legacy_map_suspect"].sum()),
    "top_organisms": top_organisms[:20],
    "top_hosts": vc(df["host_unified"], 20),
    "n_hosts": int(df.loc[df["host_unified"] != "", "host_unified"].nunique()),
    "top_sample_countries": vc(df["sample_country"], 20),
    "n_sample_countries": int(df.loc[df["sample_country"] != "", "sample_country"].nunique()),
    "top_submitter_countries": vc(df["submitter_country"], 20),
    "n_submitter_countries": int(df.loc[df["submitter_country"] != "",
                                        "submitter_country"].nunique()),
    # v4: "has_year" (collection year, else create year) is 100% by
    # construction because every record has a create date; it is not a
    # completeness item and is reported only as year_source_counts.
    "completeness": {c: {"n": int(df[c].sum()), "pct": pct(int(df[c].sum()), n)}
                     for c in ["has_host", "has_sample_country", "has_submitter_country",
                               "has_collection_date", "has_affiliation_text",
                               "has_ref_mention_country"]},
    "year_source_counts": df["year_source"].value_counts().to_dict(),
    "year_collected_range": [int(year_coll.index.min()), int(year_coll.index.max())],
    "year_created_range": [int(year_crea.index.min()), int(year_crea.index.max())],
    "paired_n": int(len(paired)), "mismatch_n": int(len(mismatch)),
    "mismatch_pct": pct(len(mismatch), len(paired)),
    "mismatch_wilson95": wilson(len(mismatch), len(paired)),
    "paired_fallback_n": int(len(paired_fb)),
    "mismatch_fallback_n": int(len(mismatch_fb)),
    "mismatch_fallback_pct": pct(len(mismatch_fb), len(paired_fb)),
    "mismatch_pairs_top": [{"sample_country": a, "submitter_country": b, "n": int(v)}
                           for (a, b), v in mismatch_pairs.items()],
    # Common country-audit format (shared with Bromoviridae PRISMA v3):
    # denominator is paired records only; missingness is itemised.
    "country_audit": {
        "included_n": int(n),
        "sample_country_present_n": int(df["has_sample_country"].sum()),
        "submitter_country_present_n": int(df["has_submitter_country"].sum()),
        "paired_n": int(len(paired)),
        "sample_country_only_n": int((df["has_sample_country"]
                                      & ~df["has_submitter_country"]).sum()),
        "submitter_country_only_n": int((~df["has_sample_country"]
                                         & df["has_submitter_country"]).sum()),
        "neither_country_n": int((~df["has_sample_country"]
                                  & ~df["has_submitter_country"]).sum()),
        "mismatch_n": int(len(mismatch)),
        "mismatch_pct_of_paired": pct(len(mismatch), len(paired)),
        "mismatch_wilson95": wilson(len(mismatch), len(paired)),
        "reference_mention_sensitivity": "performed",
        "paired_fallback_n": int(len(paired_fb)),
        "mismatch_fallback_n": int(len(mismatch_fb)),
        "mismatch_fallback_pct_of_paired": pct(len(mismatch_fb), len(paired_fb)),
    },
    "korea": {
        "n": int(len(korea)), "pct_of_included": pct(len(korea), n),
        "complete_like_n": int(korea["is_complete_like"].sum()),
        "complete_like_pct": pct(int(korea["is_complete_like"].sum()),
                                 len(korea)),
        "complete_like_wilson95": wilson(
            int(korea["is_complete_like"].sum()), len(korea)),
        "partial_n": int((korea["seq_length"] < TYP_MIN).sum()),
        "partial_pct": pct(int((korea["seq_length"] < TYP_MIN).sum()),
                           len(korea)),
        "other_sample_country_n": int(len(other_country)),
        "other_sample_country_complete_like_n":
            int(other_country["is_complete_like"].sum()),
        "other_sample_country_complete_like_pct":
            pct(int(other_country["is_complete_like"].sum()),
                len(other_country)),
        "missing_sample_country_n": int(len(missing_country)),
        "missing_sample_country_complete_like_n":
            int(missing_country["is_complete_like"].sum()),
        "missing_sample_country_complete_like_pct":
            pct(int(missing_country["is_complete_like"].sum()),
                len(missing_country)),
        "genera": vc(korea["genus"], 10) if len(korea) else [],
        "organisms": vc(korea["organism"], 15) if len(korea) else [],
        "hosts": vc(korea["host_unified"], 10) if len(korea) else [],
        "submitter_countries": vc(korea["submitter_country"], 10) if len(korea) else [],
        "paired_n": int(len(korea_paired)),
        "mismatch_n": int((korea_paired["sample_country"] !=
                           korea_paired["submitter_country"]).sum()),
        "year_range": ([int(korea["year_analysis"].min()), int(korea["year_analysis"].max())]
                       if korea["year_analysis"].notna().any() else []),
    },
    "genus_complete_chi2": {"chi2": round(float(chi2), 1), "dof": int(chi2_dof),
                            "p": float(chi2_p),
                            "cramers_v": round(cramers_v, 3),
                            "n_records": int(len(big)),
                            "genera": sorted(ct.index.tolist()),
                            "excluded": "Unclassified/other and named genera "
                                        "with fewer than 30 records"},
    "batch_exclusion": batch_exclusion,
    "threshold_sensitivity": threshold_sensitivity,
    "genus_threshold_sensitivity": genus_threshold_sensitivity,
    "korea_submitter": korea_submitter,
    "canada_audit": canada_audit,
    "earliest_collection": earliest_collection,
    "legacy_fallback_numbers": {"identified": 16571, "included": 16341,
                                "complete_like": 4312, "partial": 12021,
                                "mismatch": "1,274/10,433 = 12.21%"},
}
(DATA / "summary_numbers.json").write_text(
    json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

out_cols = [c for c in df.columns if not c.startswith("_")]
with gzip.open(DATA / "betaflexiviridae_included_stratified_20261225.tsv.gz",
               "wt", encoding="utf-8") as fh:
    df[out_cols].to_csv(fh, sep="\t", index=False)
with gzip.open(DATA / "betaflexiviridae_raw_20261225.tsv.gz", "wt", encoding="utf-8") as fh:
    raw[[c for c in raw.columns if not c.startswith("_")]].to_csv(fh, sep="\t", index=False)
excluded_df = raw[raw["prisma_status"] != "Included"]
with gzip.open(DATA / "betaflexiviridae_excluded_20261225.tsv.gz", "wt",
               encoding="utf-8") as fh:
    excluded_df[[c for c in excluded_df.columns if not c.startswith("_")]].to_csv(
        fh, sep="\t", index=False)

# ---------------------------------------------------------------- figures
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10,
    "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "legend.fontsize": 8, "axes.spines.top": False, "axes.spines.right": False,
})
PALETTE = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9",
           "#D55E00", "#F0E442", "#000000", "#7F7F7F", "#9467BD", "#8C564B"]


def panel(ax, label, title):
    ax.set_title(title, loc="left", pad=10, fontweight="bold")
    ax.text(-0.02, 1.04, label, transform=ax.transAxes, fontsize=13,
            fontweight="bold", va="bottom", ha="right")


def save(fig, name):
    fig.tight_layout()
    fig.savefig(FIGS / f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGS / f"{name}.pdf", bbox_inches="tight")
    plt.close(fig)
    print("figure", name)


def hbar(ax, labels, values, color=PALETTE[0], xlabel="Records", suffix=""):
    y = np.arange(len(labels))[::-1]
    ax.barh(y, values, color=color, height=0.68)
    ax.set_yticks(y, labels)
    ax.set_xlabel(xlabel)
    for yi, v in zip(y, values):
        ax.text(v, yi, f" {v:,}{suffix}", va="center", fontsize=8)
    ax.set_xlim(0, max(values) * 1.18 if values else 1)


def disp_genus(g):
    return "Unclassified/other" if g == "Unclassified_or_other" else g


# Figure 1: PRISMA flow + length stratification
fig, axes = plt.subplots(1, 3, figsize=(13, 4.2),
                         gridspec_kw={"width_ratios": [1.15, 1.5, 1]})
ax = axes[0]
panel(ax, "A", "PRISMA flow")
ax.axis("off")
steps = [(f"Identified\n{identified:,}", PALETTE[0]),
         (f"Excluded\n{identified - n:,}", PALETTE[5]),
         (f"Included\n{n:,}", PALETTE[2])]
for i, (txt, col) in enumerate(steps):
    y = 0.87 - i * 0.30
    ax.add_patch(plt.Rectangle((0.12, y - 0.11), 0.76, 0.22, facecolor=col,
                               alpha=0.85, edgecolor="none"))
    ax.text(0.5, y, txt, ha="center", va="center", color="white",
            fontweight="bold", fontsize=10)
    if i < 2:
        ax.annotate("", xy=(0.5, y - 0.185), xytext=(0.5, y - 0.11),
                    arrowprops=dict(arrowstyle="->", lw=1.5))
ax.set_xlim(0, 1); ax.set_ylim(0, 1)
_excl_labels = {"Sequence_length_lt_200nt": "Length <200 nt",
                "Patent_sequence": "Patent sequence",
                "Synthetic_vector_unclassified_noise":
                "Synthetic/vector/unclassified noise",
                "Duplicate_accession_version": "Duplicate accession",
                "Non_Betaflexiviridae_taxonomy": "Non-Betaflexiviridae taxonomy"}
ax.text(0.5, 0.06, "Exclusions:\n" + "\n".join(
    f"{_excl_labels.get(k, k)}: {v:,}" for k, v in excl.items()),
    ha="center", va="top", fontsize=7.5)

ax = axes[1]
panel(ax, "B", "Sequence length distribution")
bins = np.concatenate([[200, 500, 1000, 2000, 3000, 4000, 5000],
                       np.arange(5800, 9801, 400), [20000]])
hist, edges = np.histogram(df["seq_length"], bins=bins)
centers = (edges[:-1] + edges[1:]) / 2
colors = [PALETTE[1] if e <= TYP_MIN else PALETTE[0] if s < TYP_MAX else PALETTE[5]
          for s, e in zip(edges[:-1], edges[1:])]
ax.bar(centers, hist, width=np.diff(edges) * 0.9, color=colors)
ax.axvspan(TYP_MIN, TYP_MAX, color=PALETTE[0], alpha=0.08)
ax.set_xlabel("Sequence length (nt)")
ax.set_ylabel("Records")
ax.set_xlim(0, 12000)

ax = axes[2]
panel(ax, "C", "Genome-length strata")
labels = ["Partial\n(<5,800 nt)", "Complete-like\n(5,800–9,600 nt)",
          "Outlier\n(>9,600 nt)"]
vals = [partial, complete_like, outliers]
ax.bar(labels, vals, color=[PALETTE[1], PALETTE[0], PALETTE[5]])
ax.set_ylabel("Records")
for i, v in enumerate(vals):
    ax.text(i, v, f"{v:,}\n({pct(v, n):.1f}%)", ha="center", va="bottom", fontsize=8)
ax.set_ylim(0, max(vals) * 1.22)
ax.tick_params(axis="x", labelsize=7.5)
save(fig, "Figure1")

# Figure 2: genus / organism composition
fig, axes = plt.subplots(1, 3, figsize=(13, 4.6),
                         gridspec_kw={"width_ratios": [1.25, 1, 1.35]})
ax = axes[0]
panel(ax, "A", "Records by genus")
hbar(ax, [disp_genus(r["genus"]) for r in genus_rows], [r["n"] for r in genus_rows])
ax = axes[1]
panel(ax, "B", "Complete-like share by genus")
rows_b = [r for r in genus_rows if r["n"] >= 30
          and r["genus"] != "Unclassified_or_other"]
y = np.arange(len(rows_b))[::-1]
ax.barh(y, [r["complete_like_pct_within_genus"] for r in rows_b],
        color=PALETTE[2], height=0.68)
ax.set_yticks(y, [disp_genus(r["genus"]) for r in rows_b])
ax.set_xlabel("Complete-like records within genus (%)")
ax.set_xlim(0, 100)
for yi, r in zip(y, rows_b):
    ax.text(r["complete_like_pct_within_genus"], yi,
            f" {r['complete_like_pct_within_genus']:.1f}%", va="center", fontsize=8)
ax = axes[2]
panel(ax, "C", "Top organism labels (as deposited)")
top15 = top_organisms[:15]
hbar(ax, [r["organism"] for r in top15], [r["n"] for r in top15],
     color=PALETTE[3])
ax.tick_params(axis="y", labelsize=7.5)
save(fig, "Figure2")

# Figure 3: metadata completeness + years
fig, axes = plt.subplots(1, 3, figsize=(13, 4.2),
                         gridspec_kw={"width_ratios": [1.2, 1.6, 1]})
ax = axes[0]
panel(ax, "A", "Metadata completeness")
comp_items = [("Host", "has_host"), ("Sample country", "has_sample_country"),
              ("Submitter country\n(affiliation)", "has_submitter_country"),
              ("Collection date", "has_collection_date")]
vals = [summary["completeness"][k]["pct"] for _, k in comp_items]
hbar(ax, [a for a, _ in comp_items], vals, color=PALETTE[0],
     xlabel="Included records (%)", suffix="%")
ax.set_xlim(0, 118)
ax = axes[1]
panel(ax, "B", "Records by year")
years = sorted(set(year_coll.index) | set(year_crea.index))
years = [y for y in years if y >= 1990]
ax.bar(years, [year_coll.get(y, 0) for y in years], color=PALETTE[1],
       label="Collection year", width=0.9)
ax.plot(years, [year_crea.get(y, 0) for y in years], color=PALETTE[0],
        lw=2, marker="o", ms=3, label="GenBank create year")
ax.set_xlabel("Year"); ax.set_ylabel("Records"); ax.legend(frameon=False)
ax = axes[2]
panel(ax, "C", "Name form (not MSL-verified)")
labels = ["Organism\nbinomial-form", "Taxonomy\nbinomial-form",
          "Legacy map\ncovered"]
vals = [summary["organism_binomial_form_pct"],
        summary["terminal_binomial_form_pct"],
        summary["legacy_map_covered_pct"]]
ax.bar(labels, vals, color=[PALETTE[3], PALETTE[0], "#7F7F7F"])
ax.set_ylabel("Included records (%)"); ax.set_ylim(0, 118)
for i, v in enumerate(vals):
    ax.text(i, v, f"{v:.1f}%", ha="center", va="bottom", fontsize=8)
ax.tick_params(axis="x", labelsize=7.5)
save(fig, "Figure3")

# Figure 4: hosts
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6),
                         gridspec_kw={"width_ratios": [1.4, 1]})
ax = axes[0]
panel(ax, "A", "Top unified hosts")
th = summary["top_hosts"][:15]
hbar(ax, [r["name"] for r in th], [r["n"] for r in th], color=PALETTE[2])
for lbl in ax.get_yticklabels():
    lbl.set_style("italic")
ax = axes[1]
panel(ax, "B", "Host × complete-like share (top hosts)")
host_rows = []
for r in th[:10]:
    sub = df[df["host_unified"] == r["name"]]
    host_rows.append((r["name"], pct(int(sub["is_complete_like"].sum()), len(sub))))
y = np.arange(len(host_rows))[::-1]
ax.barh(y, [v for _, v in host_rows], color=PALETTE[1], height=0.68)
ax.set_yticks(y, [h for h, _ in host_rows])
for lbl in ax.get_yticklabels():
    lbl.set_style("italic")
ax.set_xlabel("Complete-like records within host (%)")
ax.set_xlim(0, 100)
save(fig, "Figure4")

# Figure 5: countries + mismatch
fig, axes = plt.subplots(1, 3, figsize=(13, 4.6),
                         gridspec_kw={"width_ratios": [1.2, 1.2, 1.1]})
ax = axes[0]
panel(ax, "A", "Top sample countries")
tc = summary["top_sample_countries"][:12]
hbar(ax, [r["name"] for r in tc], [r["n"] for r in tc], color=PALETTE[0])
ax = axes[1]
panel(ax, "B", "Top submitter countries (affiliation)")
ts = summary["top_submitter_countries"][:12]
hbar(ax, [r["name"] for r in ts], [r["n"] for r in ts], color=PALETTE[4])
ax = axes[2]
panel(ax, "C", "Sample vs submitter country")
cats = ["Match", "Mismatch"]
vals = [len(paired) - len(mismatch), len(mismatch)]
ax.bar(cats, vals, color=[PALETTE[2], PALETTE[5]])
ax.set_ylabel("Paired records")
for i, v in enumerate(vals):
    ax.text(i, v, f"{v:,}\n({pct(v, len(paired)):.1f}%)", ha="center",
            va="bottom", fontsize=8)
ax.set_ylim(0, max(vals) * 1.25)
ax.set_title(f"Sample vs submitter country (n={len(paired):,} paired)",
             loc="left", pad=10, fontweight="bold")
save(fig, "Figure5")

# Figure 6: A,B South Korea cohort; C all included records (global)
fig, axes = plt.subplots(1, 3, figsize=(13, 4.4),
                         gridspec_kw={"width_ratios": [1.25, 1, 1.35]})
ax = axes[0]
panel(ax, "A", "South Korea sample cohort: organism labels")
ko = summary["korea"]["organisms"][:12]
if ko:
    hbar(ax, [r["name"] for r in ko], [r["n"] for r in ko], color=PALETTE[5])
    ax.tick_params(axis="y", labelsize=7.5)
ax = axes[1]
panel(ax, "B", "South Korea cohort: genera")
kg = summary["korea"]["genera"]
if kg:
    hbar(ax, [disp_genus(r["name"]) for r in kg], [r["n"] for r in kg], color=PALETTE[1])
ax = axes[2]
panel(ax, "C", "All included records: cumulative totals")
for i, r in enumerate(top_organisms[:5]):
    sub = df[df["organism"] == r["organism"]]
    yc = sub["year_created"].dropna().astype(int).value_counts().sort_index()
    ax.plot(yc.index, yc.cumsum().values, lw=2, color=PALETTE[i],
            label=r["organism"])
ax.set_xlabel("GenBank create year"); ax.set_ylabel("Cumulative records")
ax.set_ylim(0, 2650)
ax.legend(frameon=False, fontsize=7, loc="upper left")
save(fig, "Figure6")

# ---------------------------------------------------------------- tables
def style_sheet(ws, widths):
    from openpyxl.styles import Alignment, Font, PatternFill
    hdr_fill = PatternFill("solid", fgColor="0072B2")
    for cell in ws[1]:
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = hdr_fill
        cell.alignment = Alignment(horizontal="center", vertical="center",
                                   wrap_text=True)
    ws.row_dimensions[1].height = 32
    ws.freeze_panes = "A2"
    for i, w in enumerate(widths, start=1):
        from openpyxl.utils import get_column_letter
        ws.column_dimensions[get_column_letter(i)].width = w


t1 = pd.DataFrame([
    ["Identified (Betaflexiviridae[Organism], NCBI nuccore, 2026-12-25)", identified, ""],
    ["Excluded: duplicate accession version", excl.get("Duplicate_accession_version", 0), ""],
    ["Excluded: non-Betaflexiviridae taxonomy", excl.get("Non_Betaflexiviridae_taxonomy", 0), ""],
    ["Excluded: patent sequence (division PAT or patent number)",
     excl.get("Patent_sequence", 0), ""],
    ["Excluded: synthetic/vector/unclassified/environmental/metagenome noise",
     excl.get("Synthetic_vector_unclassified_noise", 0),
     "; ".join(f"{k}: {v}" for k, v in noise_breakdown.items())],
    ["Excluded: sequence length <200 nt", excl.get(f"Sequence_length_lt_{MIN_LEN}nt", 0), ""],
    ["Included", n, ""],
    ["Complete-like (5,800–9,600 nt)", complete_like, f"{pct(complete_like, n):.2f}% of included"],
    ["  of which annotated complete genome/sequence", summary["annotated_complete"], ""],
    ["  of which size range only", summary["size_range_only"], ""],
    ["Partial (<5,800 nt)", partial, f"{pct(partial, n):.2f}% of included"],
    ["Length outlier (>9,600 nt)", outliers, f"{pct(outliers, n):.2f}% of included"],
], columns=["Stage / stratum", "Records", "Note"])

t2 = pd.DataFrame(genus_rows)[["genus", "n", "pct", "complete_like_n",
                               "complete_like_pct_within_genus", "partial_n",
                               "outlier_n", "median_length", "n_organism_labels",
                               "top_organism", "top_organism_n"]]
t2["genus"] = t2["genus"].replace({"Unclassified_or_other": "Unclassified/other"})
t2.columns = ["Genus", "Records", "% of included", "Complete-like",
              "Complete-like % within genus", "Partial", "Outliers",
              "Median length (nt)", "Organism labels", "Top organism label",
              "Top organism records"]

t4 = pd.DataFrame([
    ["Host present", summary["completeness"]["has_host"]["n"],
     summary["completeness"]["has_host"]["pct"]],
    ["Sample country present", summary["completeness"]["has_sample_country"]["n"],
     summary["completeness"]["has_sample_country"]["pct"]],
    ["Submitter country present (Direct Submission affiliation)",
     summary["completeness"]["has_submitter_country"]["n"],
     summary["completeness"]["has_submitter_country"]["pct"]],
    ["Affiliation text present (any)", summary["completeness"]["has_affiliation_text"]["n"],
     summary["completeness"]["has_affiliation_text"]["pct"]],
    ["Collection date present", summary["completeness"]["has_collection_date"]["n"],
     summary["completeness"]["has_collection_date"]["pct"]],
    ["Analysis year source: collection date",
     summary["year_source_counts"].get("collection_date", 0),
     pct(summary["year_source_counts"].get("collection_date", 0), n)],
    ["Analysis year source: create date substituted",
     summary["year_source_counts"].get("create_date", 0),
     pct(summary["year_source_counts"].get("create_date", 0), n)],
    ["Paired sample and submitter country (comparison denominator)",
     len(paired), pct(len(paired), n)],
    ["Excluded from comparison: sample country only",
     summary["country_audit"]["sample_country_only_n"],
     pct(summary["country_audit"]["sample_country_only_n"], n)],
    ["Excluded from comparison: submitter country only",
     summary["country_audit"]["submitter_country_only_n"],
     pct(summary["country_audit"]["submitter_country_only_n"], n)],
    ["Excluded from comparison: neither country",
     summary["country_audit"]["neither_country_n"],
     pct(summary["country_audit"]["neither_country_n"], n)],
    ["Country mismatch (primary)", len(mismatch),
     f"{summary['mismatch_pct']:.2f}% of paired (95% CI "
     f"{summary['mismatch_wilson95'][0]:.2f}–{summary['mismatch_wilson95'][1]:.2f})"],
    ["Country mismatch excluding largest discordant pair "
     f"({largest_pair_sample} sample, {largest_pair_submitter} submitter, "
     f"{largest_pair_n} records)",
     excl_pair_k,
     f"{batch_exclusion['mismatch_excluding_largest_pair_pct']:.2f}% of "
     f"{excl_pair_n} paired (95% CI "
     f"{batch_exclusion['mismatch_excluding_largest_pair_wilson95'][0]:.2f}–"
     f"{batch_exclusion['mismatch_excluding_largest_pair_wilson95'][1]:.2f})"],
    ["Country mismatch cluster bootstrap 95% CI (batch = affiliation + "
     "submission date)", len(mismatch),
     f"{mismatch_boot['ci95_pct'][0]:.2f}–{mismatch_boot['ci95_pct'][1]:.2f}% "
     f"({mismatch_boot['n_batches']} batches, "
     f"{mismatch_boot['n_boot']} resamples)"],
    ["Reference mention fallback sensitivity: paired", len(paired_fb),
     pct(len(paired_fb), n)],
    ["Reference mention fallback sensitivity: country mismatch",
     len(mismatch_fb), f"{summary['mismatch_fallback_pct']:.2f}% of paired"],
], columns=["Metadata / audit item", "Records", "% of included (unless stated)"])

t3 = pd.DataFrame(top_organisms[:15])[["organism", "genus", "n", "pct",
                                       "complete_like_n", "complete_like_pct",
                                       "median_length", "top_host",
                                       "top_sample_country", "taxonomy_terminal"]]
t3.columns = ["Organism label (as deposited)", "Genus", "Records", "% of included",
              "Complete-like", "Complete-like %", "Median length (nt)",
              "Top unified host", "Top sample country",
              "Taxonomy terminal label (not MSL-verified)"]

with pd.ExcelWriter(TABLES / "Betaflexiviridae_PRISMA_main_tables.xlsx",
                    engine="openpyxl") as xw:
    for name, frame in [("Table1_PRISMA_strata", t1), ("Table2_genera", t2),
                        ("Table3_top_organisms", t3),
                        ("Table4_metadata_audit", t4)]:
        frame.to_excel(xw, sheet_name=name, index=False)
        style_sheet(xw.sheets[name], [46] + [16] * (len(frame.columns) - 1))

supp = {
    "S1_top_organisms_50": pd.DataFrame(top_organisms[:50]),
    "S2_top_hosts_50": pd.DataFrame(vc(df["host_unified"], 50)),
    "S3_sample_countries": pd.DataFrame(vc(df["sample_country"])),
    "S4_submitter_countries": pd.DataFrame(vc(df["submitter_country"])),
    "S5_mismatch_pairs": pd.DataFrame(summary["mismatch_pairs_top"]),
    "S6_korea_organisms": pd.DataFrame(summary["korea"]["organisms"]),
    "S7_length_outliers": df[df["seq_length"] > TYP_MAX][
        ["accession_version", "organism", "genus", "seq_length",
         "host_unified", "sample_country", "submitter_country", "definition"]],
    "S8_excluded_summary": pd.DataFrame(
        [{"reason": k, "records": v} for k, v in excl.items()] +
        [{"reason": f"noise term: {k}", "records": v}
         for k, v in noise_breakdown.items()]),
    "S9_legacy_map_coverage": pd.DataFrame([
        {"organism_label": k, "legacy_mapped_name_not_MSL_verified": v,
         "suspect_flag": k in SUSPECT_LEGACY,
         "records": int((df["organism"].str.lower().str.strip() == k).sum()),
         "taxonomy_terminal_mode": (
             df.loc[df["organism"].str.lower().str.strip() == k,
                    "taxonomy_terminal"].mode().iloc[0]
             if (df["organism"].str.lower().str.strip() == k).any() else "")}
        for k, v in LEGACY_ICTV_MAP.items()]).sort_values("records", ascending=False),
    "S10_year_counts": pd.DataFrame({
        "year": sorted(set(year_coll.index) | set(year_crea.index))}).assign(
        collection_year_records=lambda d: d["year"].map(year_coll).fillna(0).astype(int),
        create_year_records=lambda d: d["year"].map(year_crea).fillna(0).astype(int),
        analysis_year_records=lambda d: d["year"].map(
            df["year_analysis"].dropna().astype(int).value_counts()
        ).fillna(0).astype(int)),
    "S11_genus_by_stratum": pd.crosstab(df["genus"], df["genome_stratum"]).reset_index(),
    "S12_completeness_by_genus": df.groupby("genus")[
        ["has_host", "has_sample_country", "has_submitter_country",
         "has_collection_date"]].mean().mul(100).round(2).reset_index(),
    "S13_threshold_sensitivity": pd.DataFrame(threshold_sensitivity),
    "S14_genus_thresholds": pd.DataFrame(genus_thr_rows),
    "S15_submitter_cohorts": pd.DataFrame([
        {"cohort": "South Korea submitter", "records": korea_submitter["n"],
         "complete_like": korea_submitter["complete_like_n"],
         "complete_like_pct": korea_submitter["complete_like_pct"],
         "missing_sample_country": korea_submitter["missing_sample_country_n"],
         "note": f"China sample {korea_submitter['china_sample_n']}; "
                 f"both sample and submitter South Korea "
                 f"{korea_submitter['both_sample_and_submitter_korea_n']}"},
        {"cohort": "Canada submitter", "records": canada_audit["submitter_n"],
         "complete_like": canada_audit["complete_like_n"],
         "complete_like_pct": canada_audit["complete_like_pct"],
         "missing_sample_country": canada_audit["missing_sample_country_n"],
         "note": f"Canada sample {canada_audit['sample_n']}; both Canada "
                 f"{canada_audit['both_n']}; CFIA affiliation "
                 f"{canada_audit['cfia_affiliation_n']}"},
    ]),
}
with pd.ExcelWriter(TABLES / "Betaflexiviridae_PRISMA_supplementary_tables.xlsx",
                    engine="openpyxl") as xw:
    for name, frame in supp.items():
        frame.to_excel(xw, sheet_name=name[:31], index=False)
        style_sheet(xw.sheets[name[:31]], [40] + [18] * (len(frame.columns) - 1))

print(json.dumps({k: summary[k] for k in
                  ["identified", "excluded", "included", "complete_like",
                   "partial", "outliers", "paired_n", "mismatch_n",
                   "mismatch_pct", "paired_fallback_n",
                   "mismatch_fallback_pct"]}, indent=2))
print("Korea:", summary["korea"]["n"], "| genera:", summary["n_genera"],
      "| organism labels:", summary["n_organism_labels"])
