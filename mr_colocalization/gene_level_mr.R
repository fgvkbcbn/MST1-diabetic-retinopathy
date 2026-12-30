if (!exists("PROJECT_ROOT")) {
  PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())
}

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(ieugwasr)
  library(data.table)
  library(dplyr)
  library(MendelianRandomization)
})

set.seed(42)

GWAS_DATA_DIR <- file.path(PROJECT_ROOT, "2_Data", "2_MR")
if (!exists("RESULTS_DIR")) RESULTS_DIR <- file.path(PROJECT_ROOT, "3_Results", "3_MR_Analysis", "gene_level_mr")
if (!exists("FIGURES_DIR")) FIGURES_DIR <- file.path(PROJECT_ROOT, "4_Figures", "3_MR_Analysis", "gene_level_mr")
LD_REF_PREFIX <- file.path(GWAS_DATA_DIR, "LD_Reference", "LDREF", "1000G.EUR")

if (!exists("IV_CLUMP_R2")) IV_CLUMP_R2 <- 0.001
if (!exists("IV_CLUMP_KB")) IV_CLUMP_KB <- 10000
if (!exists("IV_P_THRESHOLD")) IV_P_THRESHOLD <- 5e-8

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

CANDIDATE_GENE_FILE <- Sys.getenv("CANDIDATE_GENE_FILE", file.path(PROJECT_ROOT, "metadata", "candidate_genes_metabolic.csv"))
if (!file.exists(CANDIDATE_GENE_FILE)) CANDIDATE_GENE_FILE <- file.path(getwd(), "metadata", "candidate_genes_metabolic.csv")
if (!file.exists(CANDIDATE_GENE_FILE)) CANDIDATE_GENE_FILE <- file.path(PROJECT_ROOT, "2_Data", "candidate_genes_metabolic.csv")
if (!file.exists(CANDIDATE_GENE_FILE)) stop("Candidate gene file not found: ", CANDIDATE_GENE_FILE)
gene_df <- read.csv(CANDIDATE_GENE_FILE, stringsAsFactors = FALSE)
gene_df$source <- gene_df$pathway
gene_df <- unique(gene_df[, c("gene_symbol", "source")])
cat(sprintf("[INFO] Total candidate genes: %d across %d risk factor groups (source: %s)\n",
            nrow(gene_df), length(unique(gene_df$source)), basename(CANDIDATE_GENE_FILE)))

eqtl_file <- file.path(GWAS_DATA_DIR,
  "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz")

if (!file.exists(eqtl_file)) stop("eQTLGen file not found: ", eqtl_file)

cat("[1/5] Loading eQTLGen...\n")
eqtl_all <- fread(eqtl_file, header = TRUE, showProgress = TRUE)
cat(sprintf("  Loaded %d eQTL associations\n", nrow(eqtl_all)))

eqtl_all <- eqtl_all[eqtl_all$GeneSymbol %in% gene_df$gene_symbol, ]
cat(sprintf("  Filtered to %d eQTLs for candidate genes\n", nrow(eqtl_all)))

if (!exists("PRIMARY_OUTCOME")) PRIMARY_OUTCOME <- Sys.getenv("MR_OUTCOME_KEY", "DM_RETINOPATHY")
if (!exists("OUTCOMES")) {
  OUTCOMES <- list(
    DM_RETINOPATHY = list(
      file = file.path(GWAS_DATA_DIR, "finngen_R12_DM_RETINOPATHY.gz"),
      name = "Diabetic retinopathy", short_name = "DR",
      ncase = 14142, ncontrol = 82287, ntotal = 96429,
      phenotype = "DM_RETINOPATHY", role = "primary"
    )
  )
}
outcome_cfg <- OUTCOMES[[PRIMARY_OUTCOME]]
if (is.null(outcome_cfg)) stop("Outcome not configured: ", PRIMARY_OUTCOME)

dr_file <- outcome_cfg$file
cat(sprintf("[2/5] Loading outcome GWAS (%s)...\n", PRIMARY_OUTCOME))
dr_gwas <- fread(dr_file, header = TRUE, showProgress = TRUE)
cat(sprintf("  Loaded %d SNPs\n", nrow(dr_gwas)))

setnames(dr_gwas, old = "#chrom", new = "chrom", skip_absent = TRUE)
dr_gwas[, SNP := rsids]
dr_gwas[, beta.outcome := beta]
dr_gwas[, se.outcome := sebeta]
dr_gwas[, pval.outcome := pval]
dr_gwas[, effect_allele.outcome := alt]
dr_gwas[, other_allele.outcome := ref]
dr_gwas[, eaf.outcome := af_alt]

cat("[3/5] Building TwoSampleMR exposure datasets per gene...\n")

gene_pos <- unique(eqtl_all[, .(GeneSymbol, GeneChr, GenePos)])
setnames(gene_pos, c("gene_symbol", "gene_chr", "gene_pos"))

all_mr_results <- data.frame()
all_exposure_dat <- list()
all_harmonised <- list()

genes_with_eqtl <- character()

for (i in seq_len(nrow(gene_df))) {
  gene_sym <- gene_df$gene_symbol[i]
  src      <- gene_df$source[i]

  gpos <- gene_pos[gene_symbol == gene_sym]
  if (nrow(gpos) == 0) {
    cat(sprintf("  [%3d/%d] %-12s — no position info, skipping\n", i, nrow(gene_df), gene_sym))
    next
  }
  gene_chr  <- gpos$gene_chr[1]
  gene_pos_bp <- gpos$gene_pos[1]

  cis_eqtl <- eqtl_all[
    GeneSymbol == gene_sym &
    SNPChr == gene_chr &
    abs(SNPPos - gene_pos_bp) <= 1e6 &
    Pvalue < IV_P_THRESHOLD
  ]

  if (nrow(cis_eqtl) == 0) {
    next
  }

  n_samples <- cis_eqtl$NrSamples[1]
  se_est <- 1 / sqrt(n_samples)
  cis_eqtl[, beta.exposure := Zscore * se_est]

  exposure_dat <- data.frame(
    SNP            = cis_eqtl$SNP,
    beta.exposure  = cis_eqtl$beta.exposure,
    se.exposure    = se_est,
    pval.exposure  = cis_eqtl$Pvalue,
    effect_allele.exposure = cis_eqtl$AssessedAllele,
    other_allele.exposure   = cis_eqtl$OtherAllele,
    eaf.exposure   = NA_real_,
    samplesize.exposure = n_samples,
    chr.exposure   = cis_eqtl$SNPChr,
    pos.exposure   = cis_eqtl$SNPPos,
    id.exposure    = gene_sym,
    exposure       = gene_sym,
    units.exposure = "SD",
    mr_keep.exposure = TRUE,
    pval_origin.exposure = "reported",
    data_source.exposure  = "eQTLGen",
    stringsAsFactors = FALSE
  )

  exposure_dat_clumped <- tryCatch({

    ieugwasr::ld_clump(
      exposure_dat,
      clump_kb = IV_CLUMP_KB, clump_r2 = IV_CLUMP_R2, clump_p = IV_P_THRESHOLD,
      bfile = LD_REF_PREFIX,
      plink_bin = Sys.which("plink")
    )
  }, error = function(e1) {

    exposure_dat %>% arrange(pval.exposure) %>%
      group_by(chr.exposure, pos_bin = floor(pos.exposure / 1e6)) %>%
      slice(1) %>% ungroup() %>% select(-pos_bin) %>%
      as.data.frame()
  })

  n_clumped <- nrow(exposure_dat_clumped)
  if (n_clumped < 1) next

  outcome_snps <- exposure_dat_clumped$SNP
  outcome_dat <- dr_gwas[SNP %in% outcome_snps]

  if (nrow(outcome_dat) == 0) {
    cat(sprintf("  [%3d/%d] %-12s — no matching outcome SNPs\n", i, nrow(gene_df), gene_sym))
    next
  }

  outcome_dat[, outcome := outcome_cfg$name]
  outcome_dat[, id.outcome := outcome_cfg$phenotype]
  outcome_dat[, ncase.outcome := outcome_cfg$ncase]
  outcome_dat[, ncontrol.outcome := outcome_cfg$ncontrol]
  outcome_dat[, samplesize.outcome := outcome_cfg$ntotal]
  outcome_dat[, mr_keep.outcome := TRUE]
  outcome_dat[, pval_origin.outcome := "reported"]
  outcome_dat[, data_source.outcome := if (!is.null(outcome_cfg$data_source)) outcome_cfg$data_source else "finngen"]

  setnames(outcome_dat,
    old = c("SNP", "beta.outcome", "se.outcome", "pval.outcome",
            "effect_allele.outcome", "other_allele.outcome", "eaf.outcome"),
    new = c("SNP", "beta.outcome", "se.outcome", "pval.outcome",
            "effect_allele.outcome", "other_allele.outcome", "eaf.outcome"),
    skip_absent = TRUE
  )

  harm <- tryCatch({
    TwoSampleMR::harmonise_data(exposure_dat_clumped, outcome_dat)
  }, error = function(e) {
    cat(sprintf("  [%3d/%d] %-12s — harmonisation failed: %s\n",
                i, nrow(gene_df), gene_sym, e$message))
    return(NULL)
  })

  if (is.null(harm) || nrow(harm) == 0) next

  mr_res <- tryCatch({
    TwoSampleMR::mr(harm, method_list = c(
      "mr_ivw", "mr_egger_regression",
      "mr_weighted_median", "mr_weighted_mode"
    ))
  }, error = function(e) {
    cat(sprintf("  [%3d/%d] %-12s — MR failed: %s\n",
                i, nrow(gene_df), gene_sym, e$message))
    return(NULL)
  })

  if (is.null(mr_res) || nrow(mr_res) == 0) next

  mr_res$gene      <- gene_sym
  mr_res$source    <- src
  mr_res$n_snps    <- nrow(harm)
  mr_res$n_eqtl_total <- nrow(cis_eqtl)
  mr_res$n_clumped <- n_clumped

  all_mr_results <- rbind(all_mr_results, mr_res)
  all_exposure_dat[[gene_sym]] <- exposure_dat_clumped
  all_harmonised[[gene_sym]]   <- harm
  genes_with_eqtl <- c(genes_with_eqtl, gene_sym)

  if (nrow(mr_res) > 0) {
    ivw_row <- mr_res[mr_res$method == "Inverse variance weighted", ]
    if (nrow(ivw_row) > 0 && !is.na(ivw_row$pval[1])) {
      cat(sprintf("  [%3d/%d] %-12s | %s | %d SNPs | IVW OR=%.3f P=%s\n",
        i, nrow(gene_df), gene_sym, src,
        nrow(harm),
        exp(ivw_row$b[1]),
        formatC(ivw_row$pval[1], format="e", digits=2)))
    } else {
      cat(sprintf("  [%3d/%d] %-12s | %s | %d SNPs | MR OK\n",
        i, nrow(gene_df), gene_sym, src, nrow(harm)))
    }
  }
}

cat(sprintf("\n[INFO] Genes with usable eQTL instruments: %d / %d\n",
            length(genes_with_eqtl), nrow(gene_df)))

cat("[4/5] Saving MR results...\n")

if (nrow(all_mr_results) > 0) {
  write.csv(all_mr_results, file.path(RESULTS_DIR, "01_gene_mr_results.csv"), row.names = FALSE)

  summary_rows <- lapply(genes_with_eqtl, function(g) {
    sub <- all_mr_results[all_mr_results$gene == g, ]
    ivw <- sub[sub$method == "Inverse variance weighted", ]
    egg <- sub[sub$method == "MR Egger", ]
    wm  <- sub[sub$method == "Weighted median", ]
    data.frame(
      gene          = g,
      source        = sub$source[1],
      n_snps        = sub$n_snps[1],
      n_eqtl_total  = sub$n_eqtl_total[1],
      n_clumped     = sub$n_clumped[1],
      ivw_b         = if(nrow(ivw)>0) ivw$b[1] else NA,
      ivw_se        = if(nrow(ivw)>0) ivw$se[1] else NA,
      ivw_pval      = if(nrow(ivw)>0) ivw$pval[1] else NA,
      ivw_or        = if(nrow(ivw)>0) exp(ivw$b[1]) else NA,
      egger_b       = if(nrow(egg)>0) egg$b[1] else NA,
      egger_se      = if(nrow(egg)>0) egg$se[1] else NA,
      egger_pval    = if(nrow(egg)>0) egg$pval[1] else NA,
      wmedian_b     = if(nrow(wm)>0) wm$b[1] else NA,
      wmedian_se    = if(nrow(wm)>0) wm$se[1] else NA,
      wmedian_pval  = if(nrow(wm)>0) wm$pval[1] else NA,
      stringsAsFactors = FALSE
    )
  })
  mr_summary <- do.call(rbind, summary_rows)

  mr_summary$ivw_padj <- p.adjust(mr_summary$ivw_pval, method = "BH")
  mr_summary$significant_05 <- mr_summary$ivw_padj < 0.05
  mr_summary$significant_10 <- mr_summary$ivw_padj < 0.10

  write.csv(mr_summary, file.path(RESULTS_DIR, "01_gene_mr_summary.csv"), row.names = FALSE)

  stats_df <- data.frame(
    Total_candidate_genes  = nrow(gene_df),
    Genes_with_eQTL        = length(genes_with_eqtl),
    Genes_with_significant = sum(mr_summary$significant_05, na.rm = TRUE),
    Genes_with_suggestive  = sum(mr_summary$significant_10, na.rm = TRUE),
    Median_snps            = median(mr_summary$n_snps),
    eQTL_source            = "eQTLGen (whole blood, n=31,684)",
    GWAS_source            = sprintf("%s (%s; %d cases / %d controls)", PRIMARY_OUTCOME, outcome_cfg$name, outcome_cfg$ncase, outcome_cfg$ncontrol),
    Method                 = "TwoSampleMR: IVW, MR-Egger, weighted median, weighted mode"
  )
  write.csv(stats_df, file.path(RESULTS_DIR, "01_gene_mr_summary_stats.csv"), row.names = FALSE)

  cat(sprintf("  Significant genes (FDR<0.05): %d\n", stats_df$Genes_with_significant))
  cat(sprintf("  Suggestive genes (FDR<0.10): %d\n", stats_df$Genes_with_suggestive))
}

cat("[5/5] Saving harmonised data for downstream analysis...\n")

harm_list <- all_harmonised[genes_with_eqtl]
if (length(harm_list) > 0) {
  combined_harm <- do.call(rbind, lapply(names(harm_list), function(g) {
    h <- harm_list[[g]]
    h$gene <- g
    return(h)
  }))
  write.csv(combined_harm, file.path(RESULTS_DIR, "01_harmonised_all.csv"), row.names = FALSE)
  saveRDS(all_harmonised, file.path(RESULTS_DIR, "01_harmonised_list.rds"))
  saveRDS(all_exposure_dat, file.path(RESULTS_DIR, "01_exposure_list.rds"))
}

cat("\n=============================================================\n")
cat("Gene-level MR Analysis complete!\n")
cat("=============================================================\n")
