PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())

config_file <- file.path("mr_colocalization", "config.R")
if (!file.exists(config_file)) config_file <- "config.R"
if (file.exists(config_file)) source(config_file)
if (!exists("PROJECT_ROOT")) stop("Run from the project root or source config.R first")

PRIMARY_OUTCOME <- "DM_RETINOPATHY_R13"

RESULTS_DIR <- file.path(PROJECT_ROOT, "3_Results", "3_MR_Analysis", "gene_level_mr")
FIGURES_DIR <- file.path(PROJECT_ROOT, "4_Figures", "3_MR_Analysis", "gene_level_mr")

cat("=============================================================\n")
cat("Gene-level MR with FinnGen R13 outcome\n")
cat(sprintf("  Outcome: %s\n", PRIMARY_OUTCOME))
cat("=============================================================\n")

.mr_core <- file.path("mr_colocalization", "gene_level_mr.R")
if (!file.exists(.mr_core)) .mr_core <- "gene_level_mr.R"
source(.mr_core)
