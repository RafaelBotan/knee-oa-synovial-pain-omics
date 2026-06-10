# knee-facet-pain-omics

Analysis code for: **A fibroblast-associated synovial pain program in knee osteoarthritis is selectively reversed by autologous conditioned plasma**

Submitted to **PLOS ONE** (March 2026).

## Datasets

| GEO | Tissue | N | Role |
|---|---|---|---|
| GSE99662 | Knee synovium (high/low pain) | 10 | Discovery |
| GSE176308 | Knee synovium scRNA-seq | 4,086 cells | Cellular localization |
| GSE157364 | Fibroblasts + macrophages (ACP) | 32 | Mechanism matching |
| GSE89408 | Synovium (OA vs healthy) | 50 | Disease dissociation |
| GSE283079 | Knee synovium (OA subtypes) | 41 | Biological contextualization |
| GSE176223 | Knee synovium (paired sites) | 23 | Portability test (supplement) |
| GSE79258 | Facet joint cartilage miRNA | 4 | miRNA bridge (supplement) |
| GSE143514 | Knee synovium (paired mRNA+miRNA) | 8 | miRNA filter (supplement) |

## Scripts

Run sequentially. All scripts use seed `20260312`.

### Core pipeline

| # | Script | Description |
|---|---|---|
| 00 | `00_install_packages.R` | Install R/Bioconductor dependencies |
| 01 | `01_download_and_checksum.R` | Download GEO data with MD5 verification |
| 02 | `02_qc_preprocess.R` | QC and preprocessing for all datasets |
| 03 | `03_discovery_deseq2.R` | DESeq2 + lfcShrink(apeglm) on GSE99662 |
| 03b | `03b_enrichment_preranked.R` | Preranked fgsea: GO BP, Reactome |
| 03c | `03c_enrichment_kegg_hallmark.R` | Preranked fgsea: KEGG, Hallmark |
| 04 | `04_scrnaseq_localization.R` | Seurat pipeline for GSE176308 |
| 04b | `04b_scrnaseq_pseudobulk.R` | Published subset mapping + pseudo-bulk |
| 05 | `05_acp_mechanism.R` | ACP reversal analysis (~donor + treatment) |
| 06 | `06_disease_dissociation.R` | GSE89408 OA-vs-healthy fgsea |
| 07 | `07_pathotype_continuous.R` | GSE283079 continuous correlation analysis |

### Supplementary

| # | Script | Description |
|---|---|---|
| S1 | `S1_gse176223_portability.R` | Paired model portability test |
| S2 | `S2_wgcna_supportive.R` | WGCNA on GSE283079 (external traits) |
| S3 | `S3_mirna_bridge.R` | miR-181a-5p / miR-4454 facet bridge |

## Requirements

- R 4.5.2, Bioconductor 3.22
- Key packages: DESeq2, limma, edgeR, fgsea, GSVA, Seurat, WGCNA, msigdbr

## Reproduction

```bash
Rscript scripts/00_install_packages.R
Rscript scripts/01_download_and_checksum.R
Rscript scripts/02_qc_preprocess.R
Rscript scripts/03_discovery_deseq2.R
Rscript scripts/03b_enrichment_preranked.R
Rscript scripts/03c_enrichment_kegg_hallmark.R
Rscript scripts/04_scrnaseq_localization.R
Rscript scripts/04b_scrnaseq_pseudobulk.R
Rscript scripts/05_acp_mechanism.R
Rscript scripts/06_disease_dissociation.R
Rscript scripts/07_pathotype_continuous.R
```

## AI Disclosure

This project was developed with assistance from AI tools:

- **Claude (Anthropic, Opus 4.6)** — code generation, pipeline architecture, statistical review
- **AI reviewer system** — iterative editorial critique and study design refinement

All AI-generated code was reviewed, validated, and executed by the authors. AI tools were used as assistants; all scientific decisions, interpretations, and claims are the responsibility of the authors.

Per ICMJE guidelines, AI tools do not meet authorship criteria and are disclosed here as methodology aids.

## License

MIT
