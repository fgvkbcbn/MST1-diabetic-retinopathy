suppressPackageStartupMessages({
  library(stats)
})

args_full <- commandArgs(trailingOnly = FALSE)
file_arg  <- grep("^--file=", args_full, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
root <- Sys.getenv("PROJECT_ROOT", normalizePath(getwd(), mustWork = FALSE))

gmt_env <- Sys.getenv("GMT_PATH", unset = "")
gmt_candidates <- c(
  gmt_env,
  file.path(script_dir, "..", "reference", "Enrichr_ENCODE_ChEA_Consensus_TFs_from_ChIP-X.gmt"),
  file.path(root, "reference", "Enrichr_ENCODE_ChEA_Consensus_TFs_from_ChIP-X.gmt"),
  file.path(getwd(), "reference", "Enrichr_ENCODE_ChEA_Consensus_TFs_from_ChIP-X.gmt"),
  "Enrichr_ENCODE_ChEA_Consensus_TFs_from_ChIP-X.gmt"
)
gmt_path <- NULL
for (cand in gmt_candidates) {
  if (nzchar(cand) && file.exists(cand)) { gmt_path <- normalizePath(cand); break }
}
stopifnot(!is.null(gmt_path))

de_path <- file.path(root, "3_Results", "2_Transcriptome_Analysis", "03_bulk_de", "03_de_fullmodel.csv")
if (!file.exists(de_path)) {
  de_path <- file.path(root, "3_Results", "3_GSE313176_Transcriptome", "03_bulk_de", "03_de_fullmodel.csv")
}
de <- read.csv(de_path, stringsAsFactors = FALSE)

sym_upper <- ifelse(is.na(de$gene_symbol), "NAN", toupper(as.character(de$gene_symbol)))
expressed <- sym_upper[!is.na(de$pvalue)]
universe  <- sort(unique(expressed))
up_idx    <- which(!is.na(de$padj) & de$padj < 0.05 & !is.na(de$log2FoldChange) & de$log2FoldChange > 0.5)
up_str    <- sym_upper[up_idx]
query     <- sort(intersect(unique(up_str), universe))

stopifnot(length(universe) == 16170, length(query) == 574, sum(universe == "NAN") == 1)
cat(sprintf("Universe strings: %d (%d non-missing symbols); query strings: %d (%d non-missing symbols)\n",
            length(universe), sum(universe != "NAN"), length(query), sum(query != "NAN")))

lines <- readLines(gmt_path, warn = FALSE)
sets <- list()
for (ln in lines) {
  parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
  if (length(parts) < 3) next
  nm <- trimws(parts[1])
  gs <- unique(toupper(trimws(parts[-(1:2)])))
  gs <- gs[nchar(gs) > 0]
  sets[[nm]] <- gs
}

targets <- c("SUZ12 CHEA", "REST CHEA", "REST ENCODE", "EZH2 CHEA", "SUZ12 ENCODE", "EZH2 ENCODE")
out <- lapply(targets, function(t) {
  gs <- sets[[t]]
  tgt <- intersect(gs, universe)
  k <- length(intersect(tgt, query))
  M <- length(universe); K <- length(tgt); n <- length(query)
  p <- phyper(k - 1, K, M - K, n, lower.tail = FALSE)
  data.frame(
    gene_set = t,
    n_targets_in_library = length(gs),
    n_targets_expressed = K,
    n_query = n,
    n_overlap = k,
    expected_overlap = round(n * K / M, 2),
    fold_enrichment = round(k / max(n * K / M, 1e-12), 2),
    p_hypergeom_all_expressed_background = p,
    source = "Enrichr ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X",
    stringsAsFactors = FALSE
  )
})
tf <- do.call(rbind, out)
tf$padj_BH <- p.adjust(tf$p_hypergeom_all_expressed_background, method = "BH")

outdir <- Sys.getenv("TF_OUT_DIR", file.path(root, "3_Results", "2_Transcriptome_Analysis", "tf_enrichment"))
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write.csv(tf, file.path(outdir, "Table_S10_hypergeom_reproduced.csv"), row.names = FALSE)
print(tf[, c("gene_set", "n_targets_in_library", "n_targets_expressed", "n_overlap",
             "p_hypergeom_all_expressed_background", "padj_BH")])

universe_clean <- universe[universe != "NAN"]
query_clean    <- query[query != "NAN"]
tf_clean <- lapply(targets, function(t) {
  tgt <- intersect(sets[[t]], universe_clean)
  k <- length(intersect(tgt, query_clean))
  M <- length(universe_clean); K <- length(tgt); n <- length(query_clean)
  data.frame(gene_set = t, n_overlap = k, n_query = n, n_targets_expressed = K,
             p_hypergeom = phyper(k - 1, K, M - K, n, lower.tail = FALSE))
})
tf_clean <- do.call(rbind, tf_clean)
tf_clean$padj_BH <- p.adjust(tf_clean$p_hypergeom, method = "BH")
write.csv(tf_clean, file.path(outdir, "Table_S10_hypergeom_clean_nonmissing_573.csv"), row.names = FALSE)

if (requireNamespace("enrichR", quietly = TRUE)) {
  tryCatch({
    er <- enrichR::enrichr(query, "ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X")
    key <- "ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X"
    sub_er <- er[[key]][match(targets, er[[key]]$Term), ]
    write.csv(sub_er, file.path(outdir, "enrichR_574_query_targets.csv"), row.names = FALSE)
    cat("enrichR query completed and saved (enrichR_574_query_targets.csv).\n")
  }, error = function(e) message("enrichR online query skipped/failed (offline environment): ", conditionMessage(e)))
} else {
  message("enrichR package not installed; offline hypergeometric reproduction completed and saved.")
}

capture.output(sessionInfo(), file = file.path(outdir, "sessionInfo_tf_enrichment.txt"))
