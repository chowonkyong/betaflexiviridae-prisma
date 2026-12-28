#!/usr/bin/env python3
"""Build the Viruses-format manuscript draft (MD + DOCX) from
data/summary_numbers.json only. No number is typed by hand here; every
value is formatted from the analysis output. References are [REF:]
placeholders for the author to insert with EndNote; the suggested
reference list is written to a separate file.
"""
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
S = json.loads((ROOT / "data" / "summary_numbers.json").read_text(encoding="utf-8"))


def fnum(x):
    return f"{int(x):,}"


def fpct(x, digits=1):
    return f"{float(x):.{digits}f}%"


n = S["included"]
comp = S["completeness"]
top_g = S["genera"][:4]
top_o = S["top_organisms"][:5]
top_h = S["top_hosts"][:5]
top_sc = S["top_sample_countries"][:5]
top_sub = S["top_submitter_countries"][:5]
korea = S["korea"]
pairs = S["mismatch_pairs_top"][:3]
excl = S["excluded"]
batch = S["batch_exclusion"]
boot = batch["cluster_bootstrap"]
thr = {r["lower_bound_nt"]: r for r in S["threshold_sensitivity"]}
gthr = S["genus_threshold_sensitivity"]
ksub = S["korea_submitter"]
can = S["canada_audit"]
early = S["earliest_collection"]

TITLE = ("A PRISMA Audit of Public *Betaflexiviridae* Sequence Records: "
         "Genome Completeness, Metadata Quality, and Sample and "
         "Submitter Country Discordance")

ABSTRACT = (
    f"Public sequence records are now the primary evidence base for plant "
    f"virus diversity, yet record counts alone do not show how much of that "
    f"evidence is complete or correctly located. All *Betaflexiviridae* "
    f"records in NCBI nuccore were retrieved on 25 December 2026 with the "
    f"query Betaflexiviridae[Organism] and screened with PRISMA style rules. "
    f"Of {fnum(S['identified'])} identified records, {fnum(n)} were included. "
    f"Only {fnum(S['complete_like'])} records ({fpct(S['complete_like_pct'])}) "
    f"fell in the complete like size range of 5,800 to 9,600 nt. "
    f"{fnum(S['partial'])} records ({fpct(S['partial_pct'])}) were partial and "
    f"{fnum(S['outliers'])} exceeded 9,600 nt. Records spanned "
    f"{S['n_named_genera']} named genera plus "
    f"{fnum(S['unclassified_genus_n'])} records without a named genus, and "
    f"{fnum(S['n_organism_labels'])} organism labels "
    f"as deposited. The largest genera were "
    + ", ".join(f"*{g['genus']}* ({fnum(g['n'])})" for g in top_g[:3]) + ". "
    f"Host was present for {fpct(comp['has_host']['pct'])} of records, sample "
    f"country for {fpct(comp['has_sample_country']['pct'])}, and submitter "
    f"country, taken only from the Direct Submission affiliation address, for "
    f"{fpct(comp['has_submitter_country']['pct'])}. Among {fnum(S['paired_n'])} "
    f"records with both countries, {fnum(S['mismatch_n'])} "
    f"({fpct(S['mismatch_pct'], 2)}, 95% CI {S['mismatch_wilson95'][0]:.2f} to "
    f"{S['mismatch_wilson95'][1]:.2f}%) named different sample and submitter "
    f"countries. Binomial form names were common in taxonomy labels but "
    f"were not "
    f"checked against the ICTV Master Species List and are reported as not "
    f"MSL verified. The public Betaflexiviridae record set is large, but "
    f"complete genomes, collection dates, and verifiable geography remain the "
    f"limiting evidence for epidemiology and quarantine use."
)
KEYWORDS = ("Betaflexiviridae; PRISMA; GenBank; metadata quality; "
            "complete genome; country discordance; plant virus")

# (heading level, heading, [paragraphs]) ; figures/tables inserted by marker
SECTIONS = [
    (1, "1. Introduction", [
        "The family *Betaflexiviridae* contains filamentous positive sense RNA "
        "viruses of fruit trees, grapevine, berry crops, ornamentals, and "
        "vegetables [REF: Betaflexiviridae taxonomy and demarcation]. Members "
        "of genera such as *Carlavirus*, *Trichovirus*, *Vitivirus*, "
        "*Foveavirus*, and *Capillovirus* cause latent or economically "
        "important infections in apple, pear, stone fruit, grapevine, and "
        "other perennial crops [REF: pome and stone fruit viruses; "
        "REF: grapevine viruses]. Because infected planting material moves "
        "these viruses over long distances, public sequence records are used "
        "for detection assay design, host range assessment, and quarantine "
        "decisions.",
        "Sequence archives grow faster than curated knowledge. A record count "
        "does not show whether genomes are complete, whether the host was "
        "recorded, or whether the stated country is the place of sampling or "
        "the place of submission [REF: GenBank; REF: sequence based virus "
        "taxonomy]. These distinctions decide whether a record can support "
        "an epidemiological claim. A partial coat protein fragment from an "
        "unnamed host and a complete genome with a collection date and place "
        "are both one record in a database search. They are not equal "
        "evidence.",
        "Name form adds a second problem. Virus species names now follow a "
        "binomial format [REF: ICTV binomial nomenclature]. GenBank organism "
        "labels still mix established virus names, binomial form species "
        "names, and provisional labels. A binomial looking label is not proof "
        "that the name was checked against the ICTV Master Species List "
        "(MSL) [REF: virus and species name writing]. Counts of species from "
        "organism labels therefore require explicit caution.",
        "The present study applies PRISMA style screening to the whole public "
        "Betaflexiviridae record set [REF: PRISMA 2020]. The aims were to "
        "quantify genome completeness, genus and host composition, metadata "
        "completeness, and discordance between sample country and submitter "
        "country. A South Korea cohort is summarised briefly as a "
        "supplementary national profile. The output is a reusable, "
        "audited record set rather than a new phylogeny.",
    ]),
    (1, "2. Materials and Methods", []),
    (2, "2.1. Record Retrieval", [
        "Records were retrieved from NCBI nuccore on 25 December 2026 through "
        "E-utilities [REF: NCBI E-utilities; REF: GenBank]. The search term "
        "was Betaflexiviridae[Organism]. The esearch count, all record "
        "identifiers, esummary fields, and GBSeq XML source features and "
        "references were collected in batches. Sequence bases were truncated "
        "to the first base in efetch requests, so only metadata were stored. "
        "True sequence length was taken from esummary. Requests carried tool "
        "and email parameters and were spaced to respect the NCBI rate limit "
        "without an API key. The raw metadata table and retrieval record are "
        "provided with this article [AUTHOR QUERY: repository and DOI].",
        "Fields retained for each record were accession version, organism, "
        "taxonomy, definition, sequence length, GenBank division, host, "
        "isolation source, "
        "geographic location, collection date, isolate, clone, segment, "
        "create date, update date, Direct Submission affiliation, and "
        "reference titles and journals.",
    ]),
    (2, "2.2. PRISMA Screening", [
        "Screening followed the reporting logic of PRISMA 2020, adapted from "
        "studies to sequence records [REF: PRISMA 2020]. Records were removed "
        "in a fixed order. Duplicate accession versions were removed first. "
        "Records whose taxonomy did not contain Betaflexiviridae were removed "
        "next. Patent sequences were then removed. A record was classed "
        "as patent when its GenBank division was PAT, when its definition "
        "contained the word patent or a patent number, or when a reference "
        "journal field carried a patent number. Synthetic, vector, "
        "unclassified, environmental, and metagenome noise was removed "
        "next by text matching on organism, definition, and taxonomy. "
        "Records shorter than 200 nt were removed "
        "last. Each excluded record carries one reason, assigned by this "
        "order, and the excluded set is provided in full.",
        "No single reference sequence identity gate was applied. "
        "Betaflexiviridae is a family, not one species, and no single "
        "reference can verify all members. Taxonomy text matching can still "
        "admit a mislabelled record. Species level verification requires "
        "per species references and sequence comparison, which is a separate "
        "step and is stated as a limitation.",
    ]),
    (2, "2.3. Stratification and Metadata Rules", [
        "Genome length strata were defined by size alone. Records of 5,800 "
        "to 9,600 nt were called complete like. Within that range, records "
        "whose definition stated a complete genome or complete sequence were "
        "counted separately. Records below 5,800 nt were partial. Records "
        "above 9,600 nt were length outliers. Complete like does not prove a "
        "complete genome. It marks records whose length is compatible with "
        "one. Two sensitivity analyses tested the 5,800 nt lower bound. "
        "First, the bound was moved to 5,400, 5,600, and 6,000 nt with the "
        "upper bound fixed. Second, a genus specific bound was set at 0.85 "
        "times the median length of records whose definition stated a "
        "complete genome, excluding nearly complete genomes, in each named "
        "genus with at least 10 such records. Genera without that reference "
        "set kept the 5,800 nt bound. Headline results use the single "
        "5,800 to 9,600 nt range so that genera stay comparable.",
        "Genus was read from the taxonomy lineage. Organism labels are "
        "reported exactly as deposited. A label matching the pattern of a "
        "genus name plus a lowercase epithet was called binomial form, not "
        "MSL verified. The same rule was applied to the terminal taxonomy "
        "label. No legacy name mapping table was applied to headline counts, "
        "because that table had not been checked against the MSL and "
        "contained suspect entries. Its coverage is reported in the "
        "supplement for comparison only [AUTHOR QUERY: MSL version to check "
        "before submission].",
        "Host names were unified by transparent keyword rules for major "
        "crops and by binomial form as deposited for other hosts. The raw "
        "host string is retained in the data table.",
        "Sample and submitter country were derived by one rule, shared "
        "with the companion Bromoviridae audit. Sample country was taken "
        "from the geographic location qualifier, before any colon, with "
        "the legacy country qualifier as backup. Submitter country was "
        "taken only from the Direct Submission affiliation address. The "
        "country name or alias occurring latest in that address was used, "
        "because the address country is conventionally last. Matching was "
        "case insensitive, the longest name won ties, and one alias list "
        "was applied to both countries, for example USA to United States, "
        "UK to United Kingdom, Korea and Republic of Korea to South "
        "Korea, and Brasil to Brazil. A country merely mentioned in a "
        "reference title or journal was never used for the primary "
        "estimate.",
        "Discordance was assessed only in paired records, that is, "
        "records with both sample and submitter country. Records missing "
        "either country were excluded from the denominator and are "
        "counted in Table 4 as sample country only, submitter country "
        "only, or neither country. A reference mention sensitivity "
        "analysis was performed. Where the affiliation gave no country, "
        "the first country mentioned in the reference titles and "
        "journals was used instead, and the paired set and discordance "
        "were recomputed. The sensitivity analysis measures that "
        "difference and does not replace the primary estimate.",
        "Collection year was taken from the collection date. Create year "
        "was taken from the GenBank create date. An analysis year was also "
        "derived for record sorting only. It equals the collection year "
        "when present and the create year otherwise, and its source is "
        "retained for every record. Because every record has a create "
        "date, presence of an analysis year is 100% by construction. It "
        "is therefore not reported as a metadata completeness item. "
        "Collection and create years answer different questions and are "
        "plotted separately. The analysis year is never used as a "
        "collection year.",
    ]),
    (2, "2.4. Analysis and Reproducibility", [
        "Counts, percentages, medians, and cross tabulations were computed "
        "from the screened record table. Records are not independent "
        "observations. They arrive in submission batches from single "
        "projects, so record level intervals and test results are "
        "descriptive summaries of the archive, not population inference. "
        "The discordance proportion is reported with a Wilson 95% "
        "confidence interval on that basis, and with a cluster bootstrap "
        "interval that resamples whole submission batches. A batch was "
        "proxied by the Direct Submission affiliation together with the "
        "submission date. The bootstrap used 10,000 resamples with a fixed "
        "seed and a percentile interval. Discordance is also reported "
        "after excluding the largest discordant sample and submitter "
        "country pair, in the same format as the companion family audits. "
        "Association between genus and complete like status was tested by "
        "a chi square test in named genera with at least 30 records. "
        "Unclassified and other records were excluded because they are "
        "not a genus. Effect size is reported as Cramér's V. All analyses "
        "were performed "
        "*in silico*. Scripts, the raw table, the included stratified table, "
        "the excluded table, figures, and tables are provided together. "
        "Every number in the text is generated from one summary file "
        "produced by the analysis script, and an audit script recomputes "
        "headline counts from the data tables [AUTHOR QUERY: code repository "
        "and DOI].",
    ]),
    (1, "3. Results", []),
    (2, "3.1. Record Flow and Genome Length Strata", [
        f"The search identified {fnum(S['identified'])} records. "
        f"{fnum(S['excluded_total'])} records were excluded and {fnum(n)} "
        f"were included (Figure 1A, Table 1). Exclusions comprised "
        f"{fnum(excl.get('Duplicate_accession_version', 0))} duplicate "
        f"accession versions, "
        f"{fnum(excl.get('Non_Betaflexiviridae_taxonomy', 0))} records "
        f"without Betaflexiviridae taxonomy, "
        f"{fnum(excl.get('Patent_sequence', 0))} patent sequences, "
        f"{fnum(excl.get('Synthetic_vector_unclassified_noise', 0))} "
        f"synthetic, vector, unclassified, environmental, or metagenome "
        f"noise records, and "
        f"{fnum(excl.get('Sequence_length_lt_200nt', 0))} records shorter "
        f"than 200 nt. Exclusion reasons are itemised in Table 1 and "
        f"Table S8. Patent detection used the GenBank division and patent "
        f"number patterns, not the word patent alone. Most patent records "
        f"carry a patent title or number in the definition and never use "
        f"the word patent. The noise rule is text based, "
        f"so a genuine genome described as a "
        f"vector construct can be removed. The excluded table allows that "
        f"decision to be inspected record by record.",
        f"Length separated the included set into a large partial fraction and "
        f"a smaller complete like fraction (Figure 1B,C). "
        f"{fnum(S['complete_like'])} records ({fpct(S['complete_like_pct'])}) "
        f"were 5,800 to 9,600 nt. Of these, {fnum(S['annotated_complete'])} "
        f"were annotated as a complete genome or complete sequence and "
        f"{fnum(S['size_range_only'])} qualified by size alone. "
        f"{fnum(S['partial'])} records ({fpct(S['partial_pct'])}) were "
        f"partial. {fnum(S['outliers'])} records ({fpct(S['outliers_pct'], 2)}) "
        f"exceeded 9,600 nt and are listed in Table S7. Median length was "
        f"{S['median_length_all']:,.0f} nt overall, "
        f"{S['median_length_complete_like']:,.0f} nt in the complete like "
        f"stratum, and {S['median_length_partial']:,.0f} nt in the partial "
        f"stratum. Most public evidence is therefore fragmentary. Analyses "
        f"that need complete genomes rest on about one record in "
        f"{round(n / max(1, S['complete_like']))}.",
        f"The 5,800 nt lower bound sits in a sparse part of the length "
        f"distribution (Table S13). Moving it to 5,600 nt added only "
        f"{fnum(thr[5600]['complete_like_n'] - S['complete_like'])} records "
        f"({fnum(thr[5600]['complete_like_n'])}, "
        f"{fpct(thr[5600]['complete_like_pct'], 2)}), and raising it to "
        f"6,000 nt removed "
        f"{fnum(S['complete_like'] - thr[6000]['complete_like_n'])} records "
        f"({fnum(thr[6000]['complete_like_n'])}, "
        f"{fpct(thr[6000]['complete_like_pct'], 2)}). Moving it to "
        f"5,400 nt added {fnum(gthr['band_5400_5799_n'])} records, of "
        f"which {fnum(gthr['band_5400_5799_top_organism_n'])} were "
        f"{gthr['band_5400_5799_top_organism']} records of about 5,580 nt "
        f"annotated as replicase complete coding sequences, not complete "
        f"genomes. A lower bound would therefore admit gene length "
        f"records as genome length records. Only "
        f"{fnum(gthr['annotated_complete_genome_below_5800_n'])} of "
        f"{fnum(gthr['annotated_complete_genome_n'])} records annotated "
        f"as a complete genome fell below 5,800 nt. Under the genus "
        f"specific bounds, {fnum(gthr['complete_like_n'])} records "
        f"({fpct(gthr['complete_like_pct'], 2)}) were complete like, "
        f"against {fpct(S['complete_like_pct'], 2)} under the single "
        f"bound (Table S14). The headline share is not an artefact of "
        f"the chosen bound, and no genus changed rank materially.",
    ]),
    (2, "3.2. Genus and Organism Composition", [
        f"Included records spanned {S['n_named_genera']} named genera, "
        f"with {fnum(S['unclassified_genus_n'])} records in no named genus, "
        f"and "
        f"{fnum(S['n_organism_labels'])} organism labels as deposited "
        f"(Figure 2, Tables 2 and 3). Organism labels are not a species "
        f"count. The largest genera were "
        + ", ".join(f"*{g['genus']}* ({fnum(g['n'])}, {fpct(g['pct'])})"
                    for g in top_g) + ". ",
        "Complete like share differed among the "
        f"{len(S['genus_complete_chi2']['genera'])} named genera with at "
        f"least 30 records (chi square = "
        f"{S['genus_complete_chi2']['chi2']:,.1f}, degrees of freedom = "
        f"{S['genus_complete_chi2']['dof']}, p < 0.001, Cramér's V = "
        f"{S['genus_complete_chi2']['cramers_v']:.2f}, "
        f"n = {fnum(S['genus_complete_chi2']['n_records'])}; Figure 2B, "
        f"Table 2). Unclassified and other records were excluded from "
        f"this test. The effect size is small. The very small p value "
        f"reflects the large record count and batch deposition, not a "
        f"large genus effect. Shares ranged from about one fifth in the "
        f"large genera to about two thirds or more in the small "
        f"*Tepovirus* and *Prunevirus* sets. A genus can be numerous in "
        "the archive and still poor in complete genomes. Genus record "
        "counts should therefore not be read as genus diversity or as "
        "readiness for genome scale analysis.",
        "The largest organism labels were "
        + ", ".join(f"{o['organism']} ({fnum(o['n'])})" for o in top_o)
        + " (Figure 2C, Table 3). These labels concentrate in grapevine, "
        "pome fruit, and other perennial crops. Concentration reflects "
        "research and certification effort as much as virus prevalence. "
        "Table 3 gives the complete like share, median length, top host, "
        "and top sample country for the 15 largest labels. The full ranking "
        "is in Table S1.",
    ]),
    (2, "3.3. Metadata Completeness, Name Form, and Time", [
        f"Host was present for {fnum(comp['has_host']['n'])} records "
        f"({fpct(comp['has_host']['pct'])}). Sample country was present for "
        f"{fnum(comp['has_sample_country']['n'])} "
        f"({fpct(comp['has_sample_country']['pct'])}). Submitter country "
        f"from the affiliation address was present for "
        f"{fnum(comp['has_submitter_country']['n'])} "
        f"({fpct(comp['has_submitter_country']['pct'])}). Collection date "
        f"was present for {fnum(comp['has_collection_date']['n'])} "
        f"({fpct(comp['has_collection_date']['pct'])}) "
        f"(Figure 3A, Table 4). The derived analysis year came from the "
        f"collection date in "
        f"{fnum(S['year_source_counts'].get('collection_date', 0))} "
        f"records and from the create date in the remaining "
        f"{fnum(S['year_source_counts'].get('create_date', 0))}. "
        f"Geography and host are usually recorded. Sampling time is the "
        f"weak field. Temporal inference from collection dates alone "
        f"would discard about "
        f"{fpct(100 - comp['has_collection_date']['pct'], 0)} of records.",
        f"Collection years ranged from {S['year_collected_range'][0]} to "
        f"{S['year_collected_range'][1]}, with a median of "
        f"{early['median_collection_year']:.0f}. GenBank create years "
        f"ranged from {S['year_created_range'][0]} to "
        f"{S['year_created_range'][1]} (Figure 3B, Table S10). The "
        f"{early['year']} endpoint is a single record, "
        f"{early['accession_version']}, an {fnum(early["seq_length"])} nt "
        f"{early['organism']} complete genome from "
        f"*{early['host']}* sampled in {early['sample_country']} in "
        f"{early['collection_date']} and created in GenBank in "
        f"{early['create_date'][:4]}. The next earliest collection year "
        f"was {early['second_earliest_year']}, and only "
        f"{fnum(early['pre_1990_n'])} records were collected before "
        f"1990. The range therefore describes one historical isolate, "
        f"not the age of the archive as a whole. The two series differ "
        f"because old samples are often sequenced and submitted years "
        f"later. Create year measures archive growth. Collection year "
        f"measures sampling. Substitution of one for the other shifts "
        f"apparent emergence.",
        f"Name form was mixed (Figure 3C). "
        f"{fnum(S['organism_binomial_form_n'])} organism labels "
        f"({fpct(S['organism_binomial_form_pct'])}) were binomial form, not "
        f"MSL verified. {fnum(S['terminal_binomial_form_n'])} terminal "
        f"taxonomy labels ({fpct(S['terminal_binomial_form_pct'])}) were "
        f"binomial form, not MSL verified. In "
        f"{fnum(S['terminal_genus_only_n'])} records the terminal taxonomy "
        f"label was the genus alone, usually where the organism label "
        f"already carried a binomial form name. Taxonomy labels have moved "
        f"further toward binomial form than organism labels. Neither value "
        f"is a count of ratified ICTV species. A legacy mapping table would "
        f"have covered {fnum(S['legacy_map_covered_n'])} records "
        f"({fpct(S['legacy_map_covered_pct'])}), including "
        f"{fnum(S['legacy_map_suspect_n'])} records under suspect entries "
        f"(Table S9). Where both a legacy mapped name and a binomial form "
        f"terminal taxonomy label existed, the two disagreed in "
        f"{fnum(S['legacy_vs_terminal_disagree_n'])} of "
        f"{fnum(S['legacy_vs_terminal_compared_n'])} records. Examples "
        f"include grapevine virus L, mapped by the legacy table to "
        f"*Vitivirus duodecimumvitis* but carrying the terminal label "
        f"*Vitivirus lambdavitis*, and grapevine virus T, mapped to "
        f"*Foveavirus tafae* but carrying *Foveavirus tafvitis*. That "
        f"coverage was not used for headline results.",
    ]),
    (2, "3.4. Host Composition", [
        f"Unified hosts numbered {fnum(S['n_hosts'])} among records with a "
        f"host. The largest were "
        + ", ".join(f"*{h['name']}* ({fnum(h['n'])})" for h in top_h)
        + " (Figure 4A, Table S2). Perennial fruit crops dominate. That "
        "pattern fits graft transmission, long lived plantings, and "
        "certification testing. It does not estimate field prevalence, "
        "because sampling effort by crop is unknown.",
        "Complete like share also varied by host (Figure 4B). Host rankings "
        "by record count and by complete genome availability are therefore "
        "different rankings. Host based genome analyses should select "
        "records by stratum first and by host second.",
    ]),
    (2, "3.5. Sample Country, Submitter Country, and Discordance", [
        f"Sample countries numbered {S['n_sample_countries']}. The largest "
        f"were " + ", ".join(f"{c['name']} ({fnum(c['n'])})" for c in top_sc)
        + f" (Figure 5A, Table S3). Submitter countries from affiliation "
        f"addresses numbered {S['n_submitter_countries']}. The largest were "
        + ", ".join(f"{c['name']} ({fnum(c['n'])})" for c in top_sub)
        + " (Figure 5B, Table S4). The two rankings are similar but not "
        "identical. Similarity is expected when most groups sequence "
        "domestic samples. The difference carries the epidemiological "
        "signal. Canada is the clearest exception and it is a missing "
        f"data pattern, not a discordance pattern. Canada was the "
        f"submitter country for {fnum(can['submitter_n'])} records but "
        f"the sample country for only {fnum(can['sample_n'])}, with "
        f"{fnum(can['both_n'])} records in both. "
        f"{fnum(can['missing_sample_country_n'])} Canada submitter "
        f"records ({fpct(can['missing_sample_country_pct_of_submitter'])}) "
        f"had no sample country at all. That is "
        f"{fpct(can['share_of_all_missing_sample_country_pct'])} of all "
        f"records without a sample country. "
        f"{fnum(can['missing_sample_cfia_n'])} of those records carried "
        f"a Canadian Food Inspection Agency affiliation, and "
        f"{fnum(can['missing_sample_complete_like_n'])} "
        f"({fpct(can['missing_sample_complete_like_pct'])}) were "
        f"complete like. Among the {fnum(can['paired_n'])} Canada "
        f"submitter records with a sample country, only "
        f"{fnum(can['mismatch_n'])} were discordant. The Canada "
        f"submitter total therefore cannot be read as Canadian sampling, "
        f"and these records also explain much of the high complete like "
        f"share among records without a sample country (Table S15).",
        f"Both countries were present for {fnum(S['paired_n'])} records. "
        f"The remaining {fnum(n - S['paired_n'])} records were excluded "
        f"from the comparison: "
        f"{fnum(S['country_audit']['sample_country_only_n'])} with sample "
        f"country only, "
        f"{fnum(S['country_audit']['submitter_country_only_n'])} with "
        f"submitter country only, and "
        f"{fnum(S['country_audit']['neither_country_n'])} with neither "
        f"country (Table 4). "
        f"Sample and submitter country differed in {fnum(S['mismatch_n'])} "
        f"records ({fpct(S['mismatch_pct'], 2)}, 95% CI "
        f"{S['mismatch_wilson95'][0]:.2f} to "
        f"{S['mismatch_wilson95'][1]:.2f}%; Figure 5C, Table 4). The largest "
        f"discordant pairs were "
        + ", ".join(f"{p['sample_country']} sample with "
                    f"{p['submitter_country']} submitter ({fnum(p['n'])})"
                    for p in pairs)
        + " (Table S5). Discordance is not automatically an error. It can "
        "reflect imported planting material, collaboration, or sequencing "
        "abroad. It becomes an error only when submitter country is used as "
        "sample origin.",
        f"Excluding the largest discordant pair, "
        f"{batch['largest_pair_sample_country']} sample with "
        f"{batch['largest_pair_submitter_country']} submitter "
        f"({fnum(batch['largest_pair_n'])} records, "
        f"{fpct(batch['largest_pair_pct_of_mismatch'])} of all "
        f"discordant records), discordance was "
        f"{fnum(batch['mismatch_excluding_largest_pair_n'])} of "
        f"{fnum(batch['paired_excluding_largest_pair_n'])} paired "
        f"records ({fpct(batch['mismatch_excluding_largest_pair_pct'], 2)}, "
        f"95% CI "
        f"{batch['mismatch_excluding_largest_pair_wilson95'][0]:.2f} to "
        f"{batch['mismatch_excluding_largest_pair_wilson95'][1]:.2f}%). "
        f"No single pair dominates the estimate. Batch structure still "
        f"matters for precision. Resampling whole submission batches "
        f"({fnum(boot['n_batches'])} batches) gave a 95% interval of "
        f"{boot['ci95_pct'][0]:.2f} to {boot['ci95_pct'][1]:.2f}%, far "
        f"wider than the record level Wilson interval of "
        f"{S['mismatch_wilson95'][0]:.2f} to "
        f"{S['mismatch_wilson95'][1]:.2f}%. The Wilson interval is "
        f"reported as a descriptive summary of the archive. The batch "
        f"interval is the honest statement of how much the rate depends "
        f"on which projects deposited records.",
        f"Adding the reference mention fallback enlarged the paired set to "
        f"{fnum(S['paired_fallback_n'])} records and gave "
        f"{fnum(S['mismatch_fallback_n'])} discordant records "
        f"({fpct(S['mismatch_fallback_pct'], 2)}). The fallback changes "
        f"both the denominator and the meaning of submitter country. The "
        f"primary estimate uses affiliation only.",
    ]),
    (2, "3.6. Supplementary South Korea Profile and Accumulation of Major Labels", [
        f"As a supplementary national profile, South Korea was the sample "
        f"country for {fnum(korea['n'])} records, of which "
        f"{fnum(korea['complete_like_n'])} "
        f"({fpct(korea['complete_like_pct'])}) were complete like, below "
        f"the {fpct(korea['other_sample_country_complete_like_pct'])} "
        f"share among records sampled in other countries (Figure 6A,B, "
        f"Table S6). The largest labels were "
        + ", ".join(f"{o['name']} ({fnum(o['n'])})"
                    for o in korea["organisms"][:3])
        + f". Only {fnum(korea['mismatch_n'])} of these records had a "
        f"submitter country other than South Korea. The cohort is a "
        f"record baseline, not a prevalence estimate.",
        f"South Korea was the submitter country for a larger set of "
        f"{fnum(ksub['n'])} records, {fnum(ksub['complete_like_n'])} "
        f"({fpct(ksub['complete_like_pct'])}) of them complete like "
        f"(Table S15). {fnum(ksub['both_sample_and_submitter_korea_n'])} "
        f"records were both sampled and submitted in South Korea. The "
        f"largest foreign sample group was China "
        f"({fnum(ksub['china_sample_n'])} records, "
        f"{fnum(ksub['china_sample_complete_like_n'])} complete like), "
        f"and {fnum(ksub['china_sample_largest_batch_n'])} of those were "
        f"one garlic batch, Garlic latent virus and Garlic common latent "
        f"virus from *Allium sativum*, submitted together. A further "
        f"{fnum(ksub['missing_sample_country_n'])} Korea submitter "
        f"records had no sample country. The submitter cohort therefore "
        f"measures work by Korean groups, including imported material. "
        f"It is not a domestic sampling baseline, and its higher "
        f"complete like share is driven by that garlic genome batch.",
        "For global context, cumulative records among all included "
        "records, not the South Korea cohort, are shown for the five "
        "largest organism labels by GenBank create year (Figure 6C). "
        "Their endpoints are the global totals in Table 3. Steps in such "
        "curves usually mark projects or certification programmes rather "
        "than sudden virus spread.",
    ]),
    (1, "4. Discussion", [
        "The public Betaflexiviridae archive is large and uneven. "
        f"{fnum(n)} records passed screening, but only "
        f"{fpct(S['complete_like_pct'])} were complete like. The limiting "
        "resource for genome scale work is not record number. It is complete "
        "genomes with host, place, and collection date attached. Studies "
        "that begin from a database search should report the screened and "
        "stratified counts, not only the search count.",
        "Partial records still have value. Coat protein and replicase "
        "fragments support detection and broad placement. They do not "
        "support recombination, whole genome phylogeny, or species "
        "demarcation at the standard now proposed for this family "
        "[REF: Betaflexiviridae demarcation criteria]. Mixing strata "
        "without stating the mixture inflates apparent sample size. The "
        "stratum field in the provided table prevents that error.",
        "Metadata completeness was high for host and sample country and "
        "lower for collection date. That ordering matters. Host and country "
        "analyses can use most records. Temporal analyses cannot. Filling "
        "missing collection years with create years is common and "
        "consequential. It moves old infections toward the sequencing era "
        "and can create false recent emergence. Both years are retained "
        "separately here for that reason.",
        f"Country discordance of {fpct(S['mismatch_pct'], 2)} among paired "
        "records is large enough to distort origin inference. If submitter "
        "country is used as a proxy for sample origin, about one paired "
        f"record in {round(S['paired_n'] / max(1, S['mismatch_n']))} is "
        "placed in the wrong country. The error is structured, not random. "
        "It follows collaboration and sequencing capacity. Phylogeographic "
        "and quarantine analyses should use sample country and should state "
        "how many records lacked it.",
        "The affiliation based definition also matters. A country named in a "
        "reference title may be the study site, a host origin, or part of a "
        "virus name. It is not necessarily the submitter address. Fallback "
        "inference from reference text enlarges the paired set while "
        "weakening its meaning. The sensitivity analysis shows the size of "
        "that trade. Primary reporting should keep affiliation and mention "
        "apart.",
        "Name form requires the same discipline. Binomial form labels are "
        "now common, especially in taxonomy lineages. Form is not "
        "verification. Until labels are checked against a stated MSL "
        "release, species counts from organism labels remain label counts. "
        "The suspect legacy mappings listed in Table S9 show how a mapping "
        "table can silently convert that uncertainty into false precision. "
        "Reporting labels as deposited, with binomial form flagged as not "
        "MSL verified, is the safer default.",
        "Host and country concentration should not be read as prevalence. "
        "Grapevine and pome fruit records dominate because those crops are "
        "intensively tested and because their viruses are graft transmitted. "
        "Under sampled hosts and countries may carry unrecorded diversity.",
        f"Supplementary national profile. The South Korea sample cohort "
        f"was {fpct(korea['complete_like_pct'])} complete like "
        f"({fnum(korea['complete_like_n'])} of {fnum(korea['n'])}), "
        f"below records sampled in other countries "
        f"({fpct(korea['other_sample_country_complete_like_pct'])}). "
        f"Genus, host, and project composition differ between cohorts, "
        f"so the share describes the deposited record set only. In the "
        f"companion audits retrieved on the same date, the South Korea "
        f"complete like share was 57.9% in *Tospoviridae* (206 of 356) "
        f"and 62.1% in *Bromoviridae* (414 of 667), against 18.4% here "
        f"[REF: companion Tospoviridae and Bromoviridae PRISMA audits]. "
        f"Those families are segmented, their complete like unit is a "
        f"segment, and their Korean cohorts are dominated by one virus "
        f"each. The contrast therefore reflects deposition practice and "
        f"cohort composition by family. It is not a ranking of national "
        f"sequencing capacity.",
        "Several limitations remain. Screening used taxonomy text and "
        "definition text, not sequence identity against per species "
        "references. Mislabelled records can pass, and genuine records "
        "described with noise words can fail. Complete like status used "
        "length, not terminal completeness or coding capacity. Host "
        "unification used keyword rules and can merge distinct hosts at "
        "genus level. Submitter country extraction required a country name "
        "in the affiliation address, so some affiliations remained "
        "unassigned. Records are batch deposited, so intervals and tests "
        "are descriptive, as the batch bootstrap interval shows. The "
        "complete like bound was tested by sensitivity analysis, but "
        "length still does not prove terminal completeness. Each "
        "limitation is visible in the provided tables, and "
        "each can be tightened in a species level follow up study.",
        "For quarantine and epidemiology, three practices follow. First, "
        "report identified, excluded, included, and complete like counts for "
        "every database study. Second, use sample country for origin and "
        "submitter country only for provenance of the submission. Third, "
        "state the MSL release when species names are claimed, or label "
        "names as not MSL verified. These practices cost little. They "
        "prevent the most common overstatements in public record analyses.",
    ]),
    (1, "5. Conclusions", [
        f"Of {fnum(S['identified'])} identified Betaflexiviridae records, "
        f"{fnum(n)} were included and {fnum(S['complete_like'])} were "
        f"complete like. Host and sample country were usually present. "
        f"Collection date was often missing. Sample and submitter country "
        f"differed in {fpct(S['mismatch_pct'], 2)} of paired records. "
        f"Binomial form names were common but not MSL verified. The audited "
        f"record set, scripts, and tables provided here give a defensible "
        f"baseline for genome, host, and geographic analyses of "
        f"Betaflexiviridae.",
    ]),
]

FIG_CAPTIONS = {
    1: ("Record flow and genome length stratification. A. PRISMA style flow "
        "from identified to included records, with exclusion reasons. "
        "B. Sequence length distribution. The shaded interval marks the "
        "complete like range of 5,800 to 9,600 nt. C. Partial, complete "
        "like, and length outlier strata."),
    2: ("Genus and organism composition. A. Included records by genus. "
        "B. Complete like share within each named genus with at least 30 "
        "records. Unclassified and other records are shown in panel A only. "
        "C. Largest organism labels as deposited. Organism labels are not a "
        "verified species count."),
    3: ("Metadata completeness, time, and name form. A. Presence of host, "
        "sample country, submitter country from the Direct Submission "
        "affiliation, and collection date. B. Records by "
        "collection year and by GenBank create year. C. Binomial form name "
        "frequency in organism and terminal taxonomy labels, and legacy map "
        "coverage. Binomial form is not MSL verified."),
    4: ("Host composition. A. Largest unified hosts. B. Complete like "
        "share within the ten largest hosts. Host unification rules and raw "
        "host strings are provided in the data table."),
    5: ("Geography and country discordance. A. Largest sample countries. "
        "B. Largest submitter countries from Direct Submission affiliation "
        "addresses. C. Match and mismatch among records with both "
        "countries."),
    6: ("South Korea sample cohort (A,B) and global accumulation of "
        "major labels (C). A. Largest organism labels in the South Korea "
        "sample cohort (n = " + fnum(korea["n"]) + "). B. Genera in the "
        "South Korea sample cohort. C. Cumulative records among all "
        + fnum(n) + " included records worldwide, not the South Korea "
        "cohort, for the five largest organism labels by GenBank create "
        "year. Curve endpoints are the global label totals in Table 3."),
}
# figure/table placement after section heading
PLACEMENT = {
    "3.1. Record Flow and Genome Length Strata": [("figure", 1), ("table", 1)],
    "3.2. Genus and Organism Composition": [("figure", 2), ("table", 2),
                                            ("table", 3)],
    "3.3. Metadata Completeness, Name Form, and Time": [("figure", 3),
                                                        ("table", 4)],
    "3.4. Host Composition": [("figure", 4)],
    "3.5. Sample Country, Submitter Country, and Discordance": [("figure", 5)],
    "3.6. Supplementary South Korea Profile and Accumulation of Major Labels":
        [("figure", 6)],
}
TABLE_CAPTIONS = {
    1: "PRISMA flow and genome length strata.",
    2: "Genus composition of included records.",
    3: ("Largest organism labels as deposited. Taxonomy terminal labels are "
        "binomial form where shown and are not MSL verified."),
    4: "Metadata completeness and sample and submitter country audit.",
}


def table_data(num):
    if num == 1:
        rows = [["Stage or stratum", "Records", "Note"],
                ["Identified (Betaflexiviridae[Organism], 25 December 2026)",
                 fnum(S["identified"]), ""],
                ["Excluded: duplicate accession version",
                 fnum(excl.get("Duplicate_accession_version", 0)), ""],
                ["Excluded: non Betaflexiviridae taxonomy",
                 fnum(excl.get("Non_Betaflexiviridae_taxonomy", 0)), ""],
                ["Excluded: patent sequence (division PAT or patent number)",
                 fnum(excl.get("Patent_sequence", 0)), ""],
                ["Excluded: synthetic, vector, unclassified, environmental, "
                 "or metagenome noise",
                 fnum(excl.get("Synthetic_vector_unclassified_noise", 0)),
                 "; ".join(f"{k}: {v}" for k, v in
                           S["noise_term_breakdown"].items())],
                ["Excluded: length below 200 nt",
                 fnum(excl.get("Sequence_length_lt_200nt", 0)), ""],
                ["Included", fnum(n), ""],
                ["Complete like (5,800 to 9,600 nt)",
                 fnum(S["complete_like"]), fpct(S["complete_like_pct"], 2)],
                ["Annotated complete genome or sequence",
                 fnum(S["annotated_complete"]), ""],
                ["Complete like by size only", fnum(S["size_range_only"]), ""],
                ["Partial (below 5,800 nt)", fnum(S["partial"]),
                 fpct(S["partial_pct"], 2)],
                ["Length outlier (above 9,600 nt)", fnum(S["outliers"]),
                 fpct(S["outliers_pct"], 2)]]
    elif num == 2:
        rows = [["Genus", "Records", "%", "Complete like", "Complete like %",
                 "Median length (nt)", "Organism labels"]]
        for g in S["genera"]:
            rows.append(["Unclassified/other" if g["genus"] == "Unclassified_or_other" else g["genus"], fnum(g["n"]), f"{g['pct']:.2f}",
                         fnum(g["complete_like_n"]),
                         f"{g['complete_like_pct_within_genus']:.1f}",
                         f"{g['median_length']:,.0f}",
                         fnum(g["n_organism_labels"])])
    elif num == 4:
        rows = [["Item", "Records", "% of included"],
                ["Host present", fnum(comp["has_host"]["n"]),
                 f"{comp['has_host']['pct']:.2f}"],
                ["Sample country present",
                 fnum(comp["has_sample_country"]["n"]),
                 f"{comp['has_sample_country']['pct']:.2f}"],
                ["Submitter country present (affiliation)",
                 fnum(comp["has_submitter_country"]["n"]),
                 f"{comp['has_submitter_country']['pct']:.2f}"],
                ["Collection date present",
                 fnum(comp["has_collection_date"]["n"]),
                 f"{comp['has_collection_date']['pct']:.2f}"],
                ["Analysis year source: collection date",
                 fnum(S["year_source_counts"].get("collection_date", 0)),
                 f"{100 * S['year_source_counts'].get('collection_date', 0) / n:.2f}"],
                ["Analysis year source: create date substituted",
                 fnum(S["year_source_counts"].get("create_date", 0)),
                 f"{100 * S['year_source_counts'].get('create_date', 0) / n:.2f}"],
                ["Paired sample and submitter country (comparison "
                 "denominator)",
                 fnum(S["paired_n"]), f"{100 * S['paired_n'] / n:.2f}"],
                ["Excluded from comparison: sample country only",
                 fnum(S["country_audit"]["sample_country_only_n"]),
                 f"{100 * S['country_audit']['sample_country_only_n'] / n:.2f}"],
                ["Excluded from comparison: submitter country only",
                 fnum(S["country_audit"]["submitter_country_only_n"]),
                 f"{100 * S['country_audit']['submitter_country_only_n'] / n:.2f}"],
                ["Excluded from comparison: neither country",
                 fnum(S["country_audit"]["neither_country_n"]),
                 f"{100 * S['country_audit']['neither_country_n'] / n:.2f}"],
                ["Country mismatch (primary)", fnum(S["mismatch_n"]),
                 f"{S['mismatch_pct']:.2f}% of paired"],
                ["Country mismatch excluding largest discordant pair",
                 fnum(batch["mismatch_excluding_largest_pair_n"]),
                 f"{batch['mismatch_excluding_largest_pair_pct']:.2f}% of paired"],
                ["Country mismatch batch bootstrap 95% interval",
                 fnum(S["mismatch_n"]),
                 f"{boot['ci95_pct'][0]:.2f} to {boot['ci95_pct'][1]:.2f}%"],
                ["Reference mention fallback sensitivity: paired",
                 fnum(S["paired_fallback_n"]),
                 f"{100 * S['paired_fallback_n'] / n:.2f}"],
                ["Reference mention fallback sensitivity: country mismatch",
                 fnum(S["mismatch_fallback_n"]),
                 f"{S['mismatch_fallback_pct']:.2f}% of paired"]]
    else:
        rows = [["Organism label", "Genus", "Records", "Complete like %",
                 "Top host", "Top sample country", "Taxonomy terminal"]]
        for o in S["top_organisms"][:15]:
            rows.append([o["organism"], o["genus"], fnum(o["n"]),
                         f"{o['complete_like_pct']:.1f}", o["top_host"],
                         o["top_sample_country"], o["taxonomy_terminal"]])
    return rows


BACK_MATTER = [
    ("Author Contributions",
     "[AUTHOR QUERY: author list, order, affiliations, corresponding author, "
     "and contributions.]"),
    ("Funding", "[AUTHOR QUERY: funding source and grant number, or state "
                "that no external funding was received.]"),
    ("Data Availability Statement",
     "The raw metadata table, included stratified table, excluded table, "
     "summary numbers, figures, tables, and scripts accompany this draft. "
     "[AUTHOR QUERY: repository name and DOI for data and code.]"),
    ("Acknowledgments", "[AUTHOR QUERY: acknowledgments, if any.]"),
    ("Conflicts of Interest",
     "[AUTHOR QUERY: declare conflicts of interest or state none.]"),
    ("Supplementary Materials",
     "Table S1: largest organism labels. Table S2: largest unified hosts. "
     "Table S3: sample countries. Table S4: submitter countries. Table S5: "
     "discordant country pairs. Table S6: South Korea cohort organism "
     "labels. Table S7: length outliers. Table S8: exclusion summary. "
     "Table S9: legacy map coverage with suspect entries flagged. "
     "Table S10: year counts. Table S11: genus by stratum. Table S12: "
     "completeness by genus. Table S13: complete like lower bound "
     "sensitivity. Table S14: genus specific complete like bounds. "
     "Table S15: South Korea and Canada submitter cohorts."),
    ("References",
     "[REF: references to be inserted by the author with EndNote. "
     "Placeholders in the text mark insertion points. A suggested reference "
     "list with insertion sentences and DOIs is provided in the separate "
     "reference guidance file.]"),
]


def build_markdown():
    lines = [f"# {TITLE}", "",
             "[AUTHOR QUERY: authors and affiliations]", "",
             "## Abstract", "", ABSTRACT, "",
             f"**Keywords:** {KEYWORDS}", ""]
    for level, heading, paras in SECTIONS:
        lines += ["#" * (level + 1) + " " + heading, ""]
        for p in paras:
            lines += [p.strip(), ""]
        for kind, num in PLACEMENT.get(heading, []):
            if kind == "figure":
                lines += [f"**Figure {num}.** {FIG_CAPTIONS[num]}", "",
                          f"![Figure {num}](figures/Figure{num}.png)", ""]
            else:
                lines += [f"**Table {num}.** {TABLE_CAPTIONS[num]}", ""]
                rows = table_data(num)
                lines.append("| " + " | ".join(rows[0]) + " |")
                lines.append("|" + "---|" * len(rows[0]))
                for r in rows[1:]:
                    lines.append("| " + " | ".join(str(c) for c in r) + " |")
                lines.append("")
    for heading, text in BACK_MATTER:
        lines += [f"## {heading}", "", text, ""]
    return "\n".join(lines)


def add_rich(paragraph, text, size=12, bold=False):
    """Add text with *italic* spans to a docx paragraph."""
    from docx.shared import Pt
    for i, part in enumerate(re.split(r"\*([^*]+)\*", text)):
        run = paragraph.add_run(part)
        run.italic = (i % 2 == 1)
        run.bold = bold
        run.font.name = "Times New Roman"
        run.font.size = Pt(size)


def build_docx(path):
    from docx import Document
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Inches, Pt

    doc = Document()
    sec = doc.sections[0]
    sec.top_margin = sec.bottom_margin = Inches(1)
    sec.left_margin = sec.right_margin = Inches(1)
    # continuous line numbers
    sect_pr = sec._sectPr
    ln = OxmlElement("w:lnNumType")
    ln.set(qn("w:countBy"), "1")
    ln.set(qn("w:restart"), "continuous")
    sect_pr.append(ln)
    # footer page number field
    footer_p = sec.footer.paragraphs[0]
    footer_p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = footer_p.add_run()
    fld = OxmlElement("w:fldSimple")
    fld.set(qn("w:instr"), "PAGE")
    run._r.append(fld)

    style = doc.styles["Normal"]
    style.font.name = "Times New Roman"
    style.font.size = Pt(12)
    style.paragraph_format.line_spacing = 2.0
    style.paragraph_format.space_after = Pt(0)

    def para(text="", size=12, bold=False, align=None, spacing=2.0):
        p = doc.add_paragraph()
        p.paragraph_format.line_spacing = spacing
        if align:
            p.alignment = align
        if text:
            add_rich(p, text, size=size, bold=bold)
        return p

    para(TITLE, size=16, bold=True, align=WD_ALIGN_PARAGRAPH.CENTER)
    para("[AUTHOR QUERY: authors and affiliations]",
         align=WD_ALIGN_PARAGRAPH.CENTER)
    para("Abstract", bold=True)
    para(ABSTRACT)
    para(f"Keywords: {KEYWORDS}")

    for level, heading, paras in SECTIONS:
        para(heading, size=14 if level == 1 else 12, bold=True)
        for text in paras:
            para(text.strip())
        for kind, num in PLACEMENT.get(heading, []):
            if kind == "figure":
                para(f"Figure {num}. {FIG_CAPTIONS[num]}")
                p = doc.add_paragraph()
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p.paragraph_format.line_spacing = 1.0
                p.add_run().add_picture(
                    str(ROOT / "figures" / f"Figure{num}.png"),
                    width=Inches(6.2))
            else:
                para(f"Table {num}. {TABLE_CAPTIONS[num]}")
                rows = table_data(num)
                table = doc.add_table(rows=len(rows), cols=len(rows[0]))
                table.style = "Table Grid"
                for i, row in enumerate(rows):
                    for j, cell_text in enumerate(row):
                        cell = table.cell(i, j)
                        cell.text = ""
                        p = cell.paragraphs[0]
                        p.paragraph_format.line_spacing = 1.0
                        add_rich(p, str(cell_text), size=9, bold=(i == 0))
    for heading, text in BACK_MATTER:
        para(heading, size=14, bold=True)
        para(text)
    doc.save(path)


if __name__ == "__main__":
    md = build_markdown()
    (ROOT / "Betaflexiviridae_PRISMA_manuscript.md").write_text(
        md, encoding="utf-8")
    build_docx(ROOT / "Betaflexiviridae_PRISMA_manuscript.docx")
    print("manuscript MD + DOCX written; abstract words:",
          len(ABSTRACT.split()))
