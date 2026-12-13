# APOE, PSEN1 and PSEN2 genotype–phenotype study in Alzheimer's disease

Individual participant data (IPD) systematic review of published *PSEN1* and *PSEN2* variant carriers with Alzheimer's disease. The study tests whether age at onset and atypical clinical features depend on the gene, the structural region of the variant and the *APOE* genotype, and re-classifies the reported variants with ACMG/AMP criteria.

Reporting follows PRISMA 2020 and PRISMA-IPD.

## Hypotheses

| | Hypothesis |
|---|---|
| H1 | A large share of the variance in age at onset is explained by the gene and the position of the variant in the protein. |
| H2 | *APOE* ε4 lowers and ε2 raises the age at onset in presenilin variant carriers. |
| H3 | The frequency of atypical neurological features differs by variant position. |
| H4 | Some variants reported as pathogenic fall into a different class under current ACMG/AMP criteria. |

## Repository layout

```
data/
  search/        search exports of 2026-12-13, screening set (CSV + RIS for Rayyan)
  extraction/    extraction_template.csv and data_dictionary.csv
  reference/     PSEN1/PSEN2 topology from UniProtKB (P49768, P49810)
  analysis/      created by notebook 02 (analysis dataset, log of web queries)
notebooks/
  00_start_here.ipynb             one-time Colab setup and checks
  01_search_and_screening.ipynb   PRISMA counts, reviewer agreement
  02_variant_processing.ipynb     residue check, structural region, VariantValidator, ClinVar, gnomAD
  03_statistics.ipynb             mixed models for H1-H4 (R code via rpy2)
scripts/
  run_search.py      reproduces the PubMed and Europe PMC searches
  variant_tools.py   helper functions used by notebook 02
tests/
  test_variant_tools.py
```

## Literature search (2026-12-13)

| Step | Records |
|---|---|
| PubMed | 2007 |
| Europe PMC | 2112 |
| Duplicates removed (PMID/DOI) | 1618 |
| Unique records | 2501 |
| Excluded automatically (preprints, theses, patents) | 127 |
| Title/abstract screening | 2374 |

The exact queries are in `scripts/run_search.py`. Re-running the script later returns more records; the files in `data/search/` are the ones used in the thesis.

## Workflow

1. **Screening** – two independent reviewers screen `data/search/screening_set.ris` in Rayyan (or fill the decision columns of `screening_set.csv`). Notebook 01 reports agreement and PRISMA counts.
2. **Extraction** – fill `MyDrive/Alzheimer-/extraction.csv` (created by notebook 00 from `data/extraction/extraction_template.csv`) as described in `data_dictionary.csv`. Values that are not reported are coded `NR`, never estimated. Every row records where in the paper its values come from.
3. **Variant processing** – notebook 02. Rows whose reported reference residue does not match UniProt, or whose change cannot be parsed (e.g. exon deletions), are listed for manual review and are not passed to the analysis automatically.
4. **Statistics** – notebook 03.

## Running on Google Colab

Start with notebook 00: it explains the one-time setup (a read-only GitHub token stored in Colab Secrets as `GITHUB_TOKEN`, because the repository is private) and creates the project folder `MyDrive/Alzheimer-` in Google Drive.

| Notebook | Purpose | Open |
|---|---|---|
| 00 | One-time setup and checks | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Sajjadeslamkhah/Alzheimer-/blob/main/notebooks/00_start_here.ipynb) |
| 01 | Search records, PRISMA counts, reviewer agreement | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Sajjadeslamkhah/Alzheimer-/blob/main/notebooks/01_search_and_screening.ipynb) |
| 02 | Variant processing, analysis dataset | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Sajjadeslamkhah/Alzheimer-/blob/main/notebooks/02_variant_processing.ipynb) |
| 03 | Mixed models for H1–H4 (R via rpy2) | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Sajjadeslamkhah/Alzheimer-/blob/main/notebooks/03_statistics.ipynb) |

All notebooks use the standard Python runtime. Inputs that you fill (the extraction sheet) and all outputs are kept in `MyDrive/Alzheimer-`, so nothing is lost when a Colab session ends.

To run the tests locally:

```
pip install -r requirements.txt
python -m pytest -q tests
```

## Data sources

PubMed (NCBI E-utilities), Europe PMC REST API, UniProtKB, VariantValidator, ClinVar, gnomAD and the Alzforum Mutations Database. Only published, de-identified data are used.

## ClinVar background summary (thesis section 2.3.4)

`scripts/clinvar_summary.py` queries ClinVar (NCBI E-utilities) for *PSEN1*, *PSEN2* and *APOE*,
groups germline classifications, maps PSEN missense variants to UniProt topology and tests
membrane-helix enrichment (exact binomial test). The raw query of 13 Dec 2026 is kept in
`data/clinvar/`, so the thesis numbers can be reproduced exactly:

```
python scripts/clinvar_summary.py --raw data/clinvar/clinvar_raw_2026-12-13.json
```

Thesis figures (Turkish labels) are in `figures/thesis/`.
