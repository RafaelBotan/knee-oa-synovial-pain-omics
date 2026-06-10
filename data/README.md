# Data Directory

## Structure

- `raw/` — Downloaded GEO files (not tracked by git)
- `processed/` — Processed R objects and tables
- `checksums.md5` — MD5 checksums of all raw input files
- `test/` — Small test datasets for CI smoke tests

## Datasets

| Directory | GEO Accession | Type | Contents |
|---|---|---|---|
| `raw/GSE99662/` | GSE99662 | RNA-seq | Gene counts matrix, Series Matrix |
| `raw/GSE283079/` | GSE283079 | RNA-seq | Gene counts matrix |
| `raw/GSE176223/` | GSE176223 | RNA-seq | Counts + TMM-normalized |
| `raw/GSE176308/` | GSE176308 | scRNA-seq | MTX/TSV (Cell Ranger output) |
| `raw/GSE79258/` | GSE79258 | Microarray | Series Matrix (LOWESS normalized) |
| `raw/GSE157364/` | GSE157364 | RNA-seq | Excel (All_Counts + DEG results) |
| `raw/GSE89408/` | GSE89408 | RNA-seq | Gene counts matrix |
| `raw/GSE140785/` | GSE140785 | Microarray | Series Matrix (processed) |
| `raw/GSE143514/` | GSE143514 | RNA-seq | mRNA + miRNA raw counts |

## Checksums

All raw files are checksummed with MD5 at download time.
Verify with: `Rscript -e "source('R/utils.R'); verify_checksums()"`

## Data Availability

All datasets are publicly available from NCBI GEO (https://www.ncbi.nlm.nih.gov/geo/).
No novel datasets were generated in this study.
