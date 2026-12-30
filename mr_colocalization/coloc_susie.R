suppressPackageStartupMessages({
  library(coloc); library(data.table); library(dplyr)
})
ROOT <- Sys.getenv("PROJECT_ROOT", getwd())
RES  <- Sys.getenv("COLOC_RESULTS_DIR", file.path(ROOT, "3_Results", "3_MR_Analysis", "colocalization"))
SYS_DIR <- file.path(ROOT, "2_Data", "2_MR")
Sys.setenv(MR_ANALYSIS_ROOT = ROOT)
.mr_cfg <- file.path("mr_colocalization", "config.R")
if (!file.exists(.mr_cfg)) .mr_cfg <- "config.R"
source(.mr_cfg)
LD_DIR <- file.path(SYS_DIR, "LD_Reference", "LDREF")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)
set.seed(42)

cat("Loading eQTLGen (MST1 region) ...\n")
eq <- fread(file.path(SYS_DIR,
  "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"))
eq <- eq[GeneSymbol == "MST1" & SNPChr == 3 & abs(SNPPos - 49724157) <= 5e5]

cat("Loading FinnGen R13 DR GWAS (chr3 region) ...\n")
gw <- fread(OUTCOMES$DM_RETINOPATHY_R13$file)
setnames(gw, "#chrom", "chrom", skip_absent = TRUE)
gw[, SNP := rsids]
gw <- gw[chrom == 3 & abs(pos - 49724157) <= 5e5]
cat(sprintf("  eQTL SNPs %d, GWAS SNPs %d\n", nrow(eq), nrow(gw)))

common <- intersect(eq$SNP, gw$SNP)
es <- eq[SNP %in% common]; gs <- gw[SNP %in% common]
setkey(es, SNP); setkey(gs, SNP)
m <- merge(es, gs, by = "SNP", suffixes = c(".e", ".g"))
m <- m[!duplicated(SNP)]
cat(sprintf("  shared SNPs: %d\n", nrow(m)))
cat("  merged columns:", paste(names(m), collapse = ", "), "\n")

N_GWAS <- OUTCOMES$DM_RETINOPATHY_R13$ntotal
S_GWAS <- OUTCOMES$DM_RETINOPATHY_R13$ncase / N_GWAS
n_eq <- m$NrSamples[1]; if (is.na(n_eq) || n_eq < 100) n_eq <- 31684
maf <- m$af_alt; maf[is.na(maf) | maf <= 0] <- 0.01; maf[maf >= 1] <- 0.99

eqtl_effect <- m$AssessedAllele
gw_alt <- if ("alt" %in% names(m)) m$alt else NA_character_
gw_ref <- if ("ref" %in% names(m)) m$ref else NA_character_
flip <- !is.na(gw_alt) & !is.na(eqtl_effect) & eqtl_effect != gw_alt
cat(sprintf("  eQTL effect allele differs from GWAS alt at %d/%d SNPs (flipped)\n",
            sum(flip), length(flip)))
Z <- m$Zscore; Z[flip] <- -Z[flip]

bim <- fread(file.path(LD_DIR, "1000G.EUR.3.bim"))
setnames(bim, paste0("V", 1:6), c("chr", "snp", "cm", "pos", "a1", "a2"))
keep <- intersect(m$SNP, bim$snp)
cat(sprintf("  SNPs present in 1000G.EUR.3: %d / %d\n", length(keep), length(m$SNP)))

ld_file <- file.path(RES, "MST1_LD_matrix.rds")
if (length(keep) >= 20) {
  keepfile <- tempfile(fileext = ".txt")
  writeLines(keep, keepfile)
  tmp <- tempdir()
  cmd <- sprintf("plink --bfile %s --extract %s --recode A --out %s/mst1_ld --noweb --silent",
                 shQuote(file.path(LD_DIR, "1000G.EUR.3")), shQuote(keepfile), shQuote(tmp))
  cat("  Computing LD with plink ...\n")
  system(cmd, ignore.stdout = TRUE, ignore.stderr = TRUE)
  raw <- file.path(tmp, "mst1_ld.raw")
  if (file.exists(raw)) {
    X <- fread(raw)
    geno <- as.matrix(X[, 7:ncol(X)])
    storage.mode(geno) <- "numeric"

    col_ids <- sub("_.*$", "", colnames(X)[7:ncol(X)])
    R <- cor(geno, use = "pairwise.complete.obs")
    R[is.na(R)] <- 0; diag(R) <- 1
    dimnames(R) <- list(col_ids, col_ids)
    saveRDS(list(R = R, snp = col_ids), ld_file)
    cat(sprintf("  LD matrix: %d x %d\n", nrow(R), ncol(R)))
  }
}

lead_ids <- unique(c(m$SNP[which.min(m$Pvalue)], m$SNP[which.min(m$pval)]))
if (file.exists(ld_file)) {
  ld <- readRDS(ld_file)
  ix <- match(lead_ids, ld$snp)
  out <- data.table(snp = lead_ids,
                    in_LD_reference = !is.na(ix),
                    r_with_other_lead = NA_real_,
                    r2_with_other_lead = NA_real_)
  if (all(!is.na(ix)) && length(unique(ix)) == 2) {
    v <- ld$R[ix[1], ix[2]]
    out[, `:=`(r_with_other_lead = v, r2_with_other_lead = v^2)]
  }
} else {
  out <- data.table(snp = lead_ids, in_LD_reference = FALSE)
}
fwrite(out, file.path(RES, "MST1_lead_snp_LD.csv"))
cat("\n=== Lead-SNP LD ===\n"); print(as.data.frame(out))

clump <- function(dat, pcol, r2thr = 0.1) {
  d <- dat[order(get(pcol))]
  if (!file.exists(ld_file)) return(d[0])
  ld <- readRDS(ld_file)
  keep <- c()
  for (i in seq_len(nrow(d))) {
    s <- d$SNP[i]
    if (!(s %in% ld$snp)) next
    if (!length(keep)) { keep <- c(keep, s); next }
    j <- match(keep, ld$snp); k <- match(s, ld$snp)
    if (all(is.na(j)) || is.na(k)) next
    if (all(ld$R[k, j, drop = FALSE]^2 < r2thr)) keep <- c(keep, s)
  }
  d[SNP %in% keep]
}
cs_e <- clump(m[, .(SNP, Pvalue)], "Pvalue")
cs_g <- clump(m[, .(SNP, pval)], "pval")
sig <- rbind(
  data.table(trait = "MST1_eQTL", cs_e[, .(SNP, p = Pvalue)]),
  data.table(trait = "DR_GWAS", cs_g[, .(SNP, p = pval)]))
fwrite(sig, file.path(RES, "MST1_LD_clumped_signals.csv"))
cat(sprintf("\n=== LD-clumped independent signals: eQTL %d, GWAS %d ===\n",
            nrow(cs_e), nrow(cs_g)))
print(head(as.data.frame(sig), 20))

sus <- data.table(gene = "MST1", n_snps = NA_integer_, method = NA_character_,
                  PP_H4 = NA_real_, status = NA_character_, note = NA_character_)
if (file.exists(ld_file)) {
  ld <- readRDS(ld_file)
  idx <- match(ld$snp, m$SNP)
  stopifnot(all(!is.na(idx)))
  mm <- m[idx]
  ld$R <- ld$R[ld$snp, ld$snp, drop = FALSE]
  zz <- Z[idx]; mf <- maf[idx]
  varbeta_eq <- 1 / (2 * n_eq * mf * (1 - mf))
  beta_eq <- zz * sqrt(varbeta_eq)
  beta_gw <- mm$beta
  varbeta_gw <- mm$sebeta^2
  if (any(!is.finite(varbeta_gw)) || any(varbeta_gw <= 0)) varbeta_gw <- NULL
  d1 <- list(beta = beta_eq, varbeta = varbeta_eq, N = n_eq,
             type = "quant", snp = mm$SNP, MAF = mf, LD = ld$R)
  d2 <- list(beta = beta_gw, varbeta = if (is.null(varbeta_gw)) 1/(2*N_GWAS*S_GWAS*(1-S_GWAS)*mf*(1-mf)) else varbeta_gw,
             N = N_GWAS, s = S_GWAS, type = "cc", snp = mm$SNP,
             MAF = mf, LD = ld$R)
  for (prior in c("default", "giambartolomei")) {
    p12 <- if (prior == "default") 1e-5 else 1e-4 * 1e-4 * 50
    r <- tryCatch(suppressWarnings(suppressMessages(
      coloc.susie(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = p12))),
      error = function(e) { cat("  coloc.susie error:", conditionMessage(e), "\n"); NULL })
    if (!is.null(r)) {
      pp <- r$summary
      get_h4 <- function(x) {
        if (is.data.frame(x)) return(as.numeric(x[["PP.H4.abf"]][1]))
        as.numeric(x["PP.H4.abf"])
      }
      h4 <- get_h4(pp)
      cat(sprintf("  coloc-SuSiE [%s] PP.H4 = %.4f\n", prior, h4))
      sus <- rbind(sus, data.table(gene = "MST1", n_snps = nrow(mm),
        method = sprintf("coloc-SuSiE (%s p12=%.1e)", prior, p12),
        PP_H4 = h4,
        status = ifelse(h4 >= 0.8, "strong",
                 ifelse(h4 >= 0.5, "moderate",
                 ifelse(h4 >= 0.2, "weak", "no_evidence"))),
        note = "1000 Genomes EUR LD matrix; eQTL beta from eQTLGen Z-score"))
    }
  }
} else {
  sus[, note := "LD reference unavailable"]
}
fwrite(sus[!is.na(method)], file.path(RES, "MST1_coloc_susie.csv"))
cat("\n=== coloc-SuSiE ===\n"); print(as.data.frame(sus))
cat(sprintf("\nWritten to %s\n", RES))

capture.output(sessionInfo(), file = _si_f)
message("sessionInfo written to ", _si_f)
