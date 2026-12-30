# MST1 and diabetic retinopathy: transcriptomic and genetic analyses

Analysis code accompanying the manuscript *Transcriptomic and genetic analyses of the early diabetic mouse retina nominate the circulating MSP axis as a candidate protective target* (prepared for *Molecular and Cellular Endocrinology*; manuscript reference EXG-D-26-02518 after journal transfer).

The repository contains the analysis scripts for the NHANES survey-weighted models, two-sample Mendelian randomization (MR) and colocalization, bulk and single-cell transcriptomics of the GSE313176 mouse retina dataset, CellChat communication analysis, and the scripts that assemble Tables S11, S16, S25–S27 and Figures 1–8 from result CSV tables.

## Repository structure

```
.
├── nhanes/
│   ├── preprocess_cohort.py            # Merge NHANES cycles and construct the diabetic cohort (DIQ080)
│   ├── merge_covariates.py             # Merge additional covariates and retinal photography grades (OPXRET)
│   └── survey_models.R                 # Survey-weighted logistic models with MICE and complete-case photo models
├── mr_colocalization/
│   ├── config.R                        # Outcome metadata, sample sizes and LD reference paths
│   ├── gene_level_mr.R                 # cis-eQTL instrument selection, LD clumping, harmonisation and TwoSampleMR
│   ├── run_gene_level_mr.R             # Runs gene_level_mr.R with FinnGen DM_RETINOPATHY (release R13) as outcome
│   ├── colocalization_screen.R         # coloc.abf screen on MR candidate genes
│   ├── coloc_prior_grid.R              # coloc prior sensitivity grid and MST1 neighbouring cis-eQTL analysis
│   └── coloc_susie.R                   # coloc-SuSiE with 1000 Genomes EUR LD matrix
├── transcriptome/
│   ├── bulk_preprocess.R               # Bulk RNA-seq count preprocessing and DESeq2 object construction
│   ├── bulk_de.R                       # Designs A (combined), B (stratified) and C (tissue-by-condition interaction)
│   ├── composition_adjusted_de.R       # Cell-fraction-adjusted bulk differential expression
│   ├── single_cell_preprocess.R        # Seurat QC, integration, clustering and cell-type annotation
│   ├── export_single_cell_metadata.R   # Export UMAP coordinates and cell-type proportion summaries
│   ├── scissor.R                       # Scissor integration of bulk phenotype with single-cell profiles
│   ├── wgcna.R                         # WGCNA co-expression modules and module-trait correlations
│   ├── go_enrichment.R                 # GO over-representation and gene-set enrichment analysis
│   ├── tf_enrichment.R                 # Offline hypergeometric TF target enrichment and online enrichR query
│   ├── gsva.R                          # GSVA pathway scores on technical cell pools (descriptive)
│   ├── cellchat.R                      # CellChat network inference for control and diabetic groups
│   ├── cellchat_directionality.R       # Müller glia incoming/outgoing interaction summaries
│   └── cellchat_circle_plots.R         # Circle network plots used in Figure 5
├── tables_figures/
│   ├── extract_scissor_regional.py     # Read Scissor RDS output (pure-Python XDR parser) and extract MST1 regional SNPs
│   ├── prepare_tables.py               # Build Tables S11, S25, S26 and S27 from primary model outputs
│   └── build_figures.py                # Reproduce Figures 1–8 as PNG and 300-dpi LZW TIFF from CSV tables
├── metadata/
│   └── candidate_genes_metabolic.csv   # Candidate gene list (1,351 genes) screened in gene-level MR
├── requirements.txt                    # Python package versions used to generate tables and figures
└── LICENSE
```

## Data sources

No raw data files or pre-generated figure images are bundled in this repository. Obtain the public datasets from their primary repositories and place them under `PROJECT_ROOT` as described below.

| Dataset | Source | Expected location under `PROJECT_ROOT` | Notes |
| --- | --- | --- | --- |
| NHANES 1999–March 2020 XPT files | CDC/NCHS: https://wwwn.cdc.gov/nchs/nhanes/ | `2_Data/1_NHANES/diq_1999_2020/raw_xpt/` (core cohort files); `2_Data/1_NHANES/extra_xpt/` (additional covariates and OPXRET_D / OPXRET_E retinal photography files) | Place SAS Transport (`.XPT`) files downloaded manually from CDC into these folders. Final analytic sample: n = 7,197 (age >= 40 years with diabetes, excluding gestational diabetes). |
| Mouse retinal RNA-seq GSE313176 | NCBI GEO: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313176 | `2_Data/3_GSE313176/Raw/` (bulk count tables `GSM*.txt.gz`); `2_Data/3_GSE313176/scRNA/w_sample/` and `2_Data/3_GSE313176/scRNA/stz_sample/` (single-cell matrix, features and barcodes) | 33 bulk samples (18 whole retina, 15 endothelial-enriched) and 3-month single-cell samples from one control and one diabetic animal (16,575 cells after QC). |
| eQTLGen whole-blood cis-eQTLs | https://www.eqtlgen.org/ | `2_Data/2_MR/2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz` | n = 31,684; positions (`SNPPos`, `GenePos`) are GRCh37. |
| FinnGen GWAS for diabetic retinopathy | https://www.finngen.fi/en/access_results | `2_Data/2_MR/finngen_R13/finngen_R13_DM_RETINOPATHY.gz` | Endpoint `DM_RETINOPATHY`, FinnGen data freeze R13 (15,353 cases / 88,091 controls); positions (`pos`) are GRCh38. `R13` in filenames refers to the FinnGen data release. |
| 1000 Genomes EUR LD reference | Standard PLINK binary LD reference panel | `2_Data/2_MR/LD_Reference/LDREF/1000G.EUR.*` and `LDREF/` prefix | Used for LD clumping (PLINK fallback to distance pruning if `ld_clump` is unavailable) and coloc-SuSiE. |
| Enrichr ENCODE/ChEA consensus TF library | https://maayanlab.cloud/Enrichr/dataset-statistics | Download `ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X` gene-set library text and save as `reference/Enrichr_ENCODE_ChEA_Consensus_TFs_from_ChIP-X.gmt` (or set `GMT_PATH`) | Needed only for the offline hypergeometric TF enrichment step in `transcriptome/tf_enrichment.R`. |

Processed result CSVs from the pipeline are also distributed separately in the project's full result tables archive. Scripts accept environment variables (listed below) if these CSVs are placed in a separate results folder instead of re-running every R step.

## Software requirements

- **R** (version 4.5.3 used in the study) with packages: `survey`, `mice`, `TwoSampleMR`, `ieugwasr`, `MendelianRandomization`, `coloc`, `susieR`, `data.table`, `dplyr`, `DESeq2`, `apeglm`, `Seurat` (v5), `LargeScissor`, `WGCNA`, `clusterProfiler`, `org.Mm.eg.db`, `GSVA`, `limma`, `enrichR`, `CellChat` (2.2). LD clumping calls `ieugwasr::ld_clump` with local PLINK (`Sys.which("plink")`) against the 1000 Genomes EUR PLINK reference; if unavailable, it falls back to retaining the most significant SNP per 1 Mb position bin (`floor(pos / 1e6)`). Running R scripts appends a `sessionInfo()` file alongside outputs so exact package versions on the re-running machine are recorded.
- **Python** (3.9.6 tested):

  ```bash
  python3 -m pip install -r requirements.txt
  ```

## How to run

Run commands from the cloned repository root. Set `PROJECT_ROOT` to the working directory containing `2_Data/` and `3_Results/` (it can be the repository root itself if data are placed there).

```bash
export PROJECT_ROOT=/path/to/analysis_workdir
export MR_ANALYSIS_ROOT="$PROJECT_ROOT"
```

### 1. NHANES analysis

Place CDC `.XPT` files into `2_Data/1_NHANES/diq_1999_2020/raw_xpt/` and `2_Data/1_NHANES/extra_xpt/`, then run:

```bash
python3 nhanes/preprocess_cohort.py
python3 nhanes/merge_covariates.py
Rscript nhanes/survey_models.R
```

Outputs are written to `NHANES_RESULTS_DIR` (default `$PROJECT_ROOT/3_Results/1_NHANES_Analysis/models`). Self-reported DR models use MICE (m = 10, maxit = 10, seed = 42) and all share n = 7,197; photographic DR sensitivity models are complete-case.

### 2. Mendelian randomization and colocalization

```bash
Rscript mr_colocalization/run_gene_level_mr.R
Rscript mr_colocalization/colocalization_screen.R
Rscript mr_colocalization/coloc_prior_grid.R
Rscript mr_colocalization/coloc_susie.R
```

MR instrument selection uses eQTLGen cis-eQTLs at P < 5e-8 (`IV_P_THRESHOLD`) and `ld_clump` with `clump_r2 = 0.001` and `clump_kb = 10,000` (`IV_CLUMP_R2`, `IV_CLUMP_KB` in `gene_level_mr.R`); if local PLINK clumping fails, the fallback retains the lowest-P SNP in each 1 Mb position bin. The candidate gene list defaults to `metadata/candidate_genes_metabolic.csv` from the repository root (`CANDIDATE_GENE_FILE` overrides). MR estimates are computed with `TwoSampleMR::mr()` using inverse-variance weighted (multiplicative random effects), MR-Egger, weighted median and weighted mode estimators; `tables_figures/prepare_tables.py` recomputes exact MR-Egger intercept/slope standard errors and t-based P values from `01_harmonised_all.csv` and cross-checks slopes against `01_gene_mr_results.csv`.

### 3. Bulk and single-cell transcriptomics

```bash
Rscript transcriptome/bulk_preprocess.R
Rscript transcriptome/bulk_de.R
Rscript transcriptome/composition_adjusted_de.R
Rscript transcriptome/single_cell_preprocess.R
Rscript transcriptome/export_single_cell_metadata.R
Rscript transcriptome/wgcna.R
Rscript transcriptome/go_enrichment.R
Rscript transcriptome/scissor.R
Rscript transcriptome/cellchat.R
Rscript transcriptome/cellchat_directionality.R
Rscript transcriptome/cellchat_circle_plots.R
Rscript transcriptome/gsva.R
Rscript transcriptome/tf_enrichment.R
```

### 4. Supplementary tables and main figures

```bash
python3 tables_figures/extract_scissor_regional.py
python3 tables_figures/prepare_tables.py
python3 tables_figures/build_figures.py
```

- `extract_scissor_regional.py` parses `06_scissor_result.rds` directly in pure Python, tabulates observed Scissor-positive counts by cell type (Table A06 source: `Scissor_observed_by_celltype.csv`), and extracts the 432 shared MST1 variants from eQTLGen and FinnGen gz files (`MST1_coloc_shared432_regional.csv` and `Table_S16_MST1_lead_snps.csv`).
- `prepare_tables.py` builds `Table_S11_MR_per_gene_report.csv`, `Table_S25_bulk_stratification_summary.csv`, `Table_S26_key_genes_by_stratum.csv` and `Table_S27_NHANES_sample_sizes.csv`. Set `POWER_CSV` to `03_power_by_gene.csv` (also provided in the full result tables archive) to populate MR power columns.
- `build_figures.py` writes Figures 1–8 to `FIGURE_OUTPUT_DIR` (default `$PROJECT_ROOT/figures`), using the WGCNA dendrogram `05_dendrogram.png` produced by `wgcna.R` and the two circle plots produced by `cellchat_circle_plots.R`.

## Environment variables

| Variable | Default | Purpose |
| --- | --- | --- |
| `PROJECT_ROOT` | Current working directory | Root containing `2_Data/` and `3_Results/` |
| `NHANES_RAW_XPT_DIR` / `NHANES_EXTRA_XPT_DIR` | Under `2_Data/1_NHANES/` | Raw XPT input folders for NHANES scripts |
| `NHANES_RESULTS_DIR` | `$PROJECT_ROOT/3_Results/1_NHANES_Analysis/models` | NHANES covariate and model CSV directory |
| `MR_RESULTS_DIR` | `$PROJECT_ROOT/3_Results/3_MR_Analysis/gene_level_mr` | Primary TwoSampleMR CSV outputs |
| `POWER_CSV` | `$PROJECT_ROOT/3_Results/3_MR_Analysis/03_power_analysis_R13/03_power_by_gene.csv` | Per-gene MR power table for S11 |
| `COLOC_RESULTS_DIR` | `$PROJECT_ROOT/3_Results/3_MR_Analysis/colocalization` | Colocalization CSV outputs/inputs |
| `DECONV_FRACTIONS_CSV` | `$PROJECT_ROOT/3_Results/3_GSE313176_Transcriptome/05_deconvolution/05_deconv_cell_fractions.csv` | Sample cell-fraction estimates for composition-adjusted DE |
| `SCRNA_META_DIR` / `SCRNA_META_CSV` | Single-cell preprocess folder under `3_Results` | Directory / CSV for `cell_umap_metadata.csv` |
| `TABLE_OUTPUT_DIR` | `$PROJECT_ROOT/supplementary_tables` | Output folder for S11/S16/S25–S27 and Scissor/region CSVs |
| `FIGURE_OUTPUT_DIR` | `$PROJECT_ROOT/figures` | Output folder for main figure PNG/TIFF files |
| `GMT_PATH` | `reference/Enrichr_...gmt` | Path to the Enrichr GMT library |

## Analytical conventions and scope

- **Genome coordinate builds**: eQTLGen positions (`eqtl_pos`) are GRCh37 and FinnGen positions (`gwas_pos`) are GRCh38. Regional panels of Figure 7 plot on the GRCh38 axis and Table S16 reports both builds explicitly. The two MST1 lead variants (`rs140746667` and `rs34071734`) are separated by 309,200 bp on both builds. The shared-variant colocalization window rule filters each source's positions within +/-500 kb of the GRCh37 `GenePos` (49,724,157) before intersecting rsIDs, giving 432 shared variants.
- **Single-cell and GSVA scope**: the 3-month single-cell experiment comprises one animal per condition (5 technical cell pools per group for GSVA). Cell-type proportion changes and GSVA scores are descriptive; differential-expression and Scissor P values are not treated as independent animal-level replication.
- **Unassigned cells**: 260 cells are labeled `Unassigned` in `cell_umap_metadata.csv` (the same 260 cells labeled `RGC` in the initial module-score label table); they are excluded from cell-type-specific proportions.
