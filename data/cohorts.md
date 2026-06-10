# Cohort Descriptions

All data are publicly available from NCBI GEO. Downloaded via `scripts/01_download_and_checksum.R`.

---

## Core Datasets

### GSE99662 — Discovery
- **Role:** Derive pain-associated transcriptomic program
- **Tissue:** Knee OA synovium
- **Design:** 5 high-pain vs 5 low-pain patients (VAS-stratified)
- **Platform:** RNA-seq (Illumina HiSeq 2500)
- **Samples:** 10
- **Reference:** Bratus-Neuenschwander et al. (2018) *Genes*
- **URL:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE99662

### GSE176308 — Cellular Localization
- **Role:** Localize pain program to fibroblast subsets via scRNA-seq
- **Tissue:** Knee OA synovium (3 patients: endstage painful, early painful, non-painful)
- **Platform:** 10X Genomics Chromium (scRNA-seq)
- **Cells:** 4,086 fibroblasts retained (78 macrophage-like removed)
- **Reference:** Nanus et al. (2021) *EBioMedicine*
- **URL:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176308

### GSE157364 — Mechanism Matching (ACP)
- **Role:** Test selective reversal by autologous conditioned plasma
- **Tissue:** Primary synovial fibroblasts and macrophages (in vitro)
- **Design:** 4 donors x 4 treatments (FBS, ACP, TNF, ACP+TNF) x 2 cell types
- **Platform:** RNA-seq (Illumina NovaSeq 6000)
- **Samples:** 32
- **Primary contrast:** ACP+TNF vs TNF with donor blocking (~donor + treatment)
- **Reference:** Zahir et al. (2021) *Scientific Reports*
- **URL:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157364
- **Note:** ACP = autologous conditioned plasma (leukocyte-poor PRP variant)

### GSE89408 — Disease Dissociation
- **Role:** Demonstrate pain program is NOT a generic OA-vs-healthy signature
- **Tissue:** Knee synovium (OA vs healthy controls)
- **Design:** 28 OA vs 22 Normal
- **Platform:** RNA-seq
- **Samples:** 50
- **Reference:** Woetzel et al. (2014) *Arthritis Research & Therapy*
- **URL:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89408

### GSE283079 — Pathotype Contextualization
- **Role:** Map pain program to inflammatory/fibrotic synovial axes (continuous)
- **Tissue:** Knee OA synovium (inflammatory vs fibrotic subtypes)
- **Design:** 36 OA + 5 non-OA
- **Platform:** RNA-seq
- **Samples:** 41
- **Analysis:** Continuous ssGSEA scores (no binary classification in primary analysis)
- **Reference:** Miyahara et al. (2025) *JCI Insight*
- **URL:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283079

---

## Supplementary Datasets

### GSE176223 — Portability Test
- **Role:** Test pain program in paired within-knee site-specific pain model
- **Tissue:** Knee synovium (painful vs non-painful sites, same patient)
- **Design:** Paired model (~patient + pain_binary), stratified by OA stage
- **Samples:** 23
- **Reference:** Nanus et al. (2021) *EBioMedicine*
- **URL:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176223

### GSE79258 — Facet miRNA Bridge
- **Role:** Exploratory miRNA convergence (facet joint)
- **Tissue:** Lumbar facet joint cartilage (OA vs LDH)
- **Platform:** miRNA microarray (2-color, GPL21599)
- **Samples:** 4 arrays
- **Focus miRNAs:** miR-181a-5p (padj=0.039), miR-4454 (padj=0.022)
- **URL:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE79258

### GSE143514 — miRNA-mRNA Filter
- **Role:** Paired mRNA+miRNA for target plausibility filtering
- **Tissue:** Knee OA synovium
- **Samples:** 8
- **URL:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143514
