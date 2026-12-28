# A PRISMA-style check of public Betaflexiviridae sequence records

Data and code for the PRISMA-style check of NCBI Betaflexiviridae sequence
records retrieved on 25 December 2026, with ICTV MSL41 species assignment
added on 28 December 2026.

## Key numbers

- Identified records: 16,581; included records: 16,302
- Complete-like records (5,800-9,600 nt): 4,311 (26.44%)
- Sample and submitter country differed in 1,699 of 15,065 paired records (11.28%)
- ICTV MSL41 species assigned: 15,659 records (96.06%) across 159 species;
  643 records (3.94%) left unassigned rather than merged without evidence
- South Korea sample records: 441

## Contents

- `data/` record-level raw, included (with ICTV assignment) and excluded
  tables (TSV), ICTV mapping and audit tables, summary numbers. The two
  largest tables are split into `*.partNN.tsv` files, each with the header
  row; concatenate the data rows to restore them, for example:
  `head -1 data/betaflexiviridae_raw_20261225.tsv.part01.tsv > raw.tsv && tail -n +2 -q data/betaflexiviridae_raw_20261225.tsv.part*.tsv >> raw.tsv`
- `scripts/` retrieval, analysis, manuscript, numeric audit and ICTV
  species audit scripts, in numbered order.
- `tables/` main and supplementary tables as CSV (one file per sheet).
- Figures 1-6 (PNG/PDF) and Excel tables are in the Zenodo archive;
  `scripts/02_analyze_figures_tables.py` regenerates them.

## Licence

Code: MIT License (see LICENSE). Data and figures: CC-BY-4.0.

## Authors and funding

Hoseong Choi, Bong Choon Lee and Won Kyong Cho (corresponding).
Supported by Korea Basic Science Institute grant 2022R1A6C101B724.

Please cite the Zenodo DOI of the release used, with the manuscript once published.
