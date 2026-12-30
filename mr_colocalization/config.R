PROJECT_ROOT <- Sys.getenv("MR_ANALYSIS_ROOT", Sys.getenv("PROJECT_ROOT", unset = NA))
if (is.na(PROJECT_ROOT)) {
  cwd <- normalizePath(getwd())
  PROJECT_ROOT <- if (basename(cwd) == "3_MR_Analysis") dirname(dirname(cwd))
  else if (basename(cwd) == "1_Programs") dirname(cwd)
  else if (basename(cwd) == "DR_MR_Project") cwd
  else cwd
}

MR_ROOT <- file.path(PROJECT_ROOT, "mr_colocalization")
RESULTS_ROOT <- file.path(PROJECT_ROOT, "3_Results", "3_MR_Analysis")
FIGURES_ROOT <- file.path(PROJECT_ROOT, "4_Figures", "3_MR_Analysis")

GWAS_DATA_DIR <- file.path(PROJECT_ROOT, "2_Data", "2_MR")
LD_REF_DIR <- file.path(PROJECT_ROOT, "2_Data", "2_MR", "LD_Reference", "LDREF")
TWAS_WEIGHTS_DIR <- file.path(PROJECT_ROOT, "2_Data", "2_MR", "TWAS_Weights")

EXPOSURES <- list(
  HbA1c = list(
    id = "ieu-b-103",
    ukb_backup_id = "ukb-b-19953",
    name = "Glycated hemoglobin (HbA1c)",
    short_name = "HbA1c",
    unit = "%",
    consortium = "MAGIC",
    sample_size = 46368,
    population = "European",
    author = "Soranzo N",
    pmid = "20858683",
    year = 2010
  ),
  Creatinine = list(
    id = "ieu-a-1105",
    ukb_backup_id = "ukb-b-20175",
    name = "Serum creatinine (eGFRcrea)",
    short_name = "Creatinine",
    unit = "log ml/min/1.73 m^2",
    consortium = "CKDGen",
    sample_size = 133814,
    population = "Mixed",
    author = "Pattaro C",
    pmid = "26831199",
    year = 2015
  ),
  SBP = list(
    id = "ieu-b-38",
    ukb_backup_id = "ukb-b-13987",
    name = "Systolic blood pressure",
    short_name = "SBP",
    unit = "mmHg",
    consortium = "UKB/ICBP",
    sample_size = 757000,
    population = "European",
    sample_overlap_risk = "medium"
  ),
  DBP = list(
    id = "ieu-b-39",
    ukb_backup_id = "ukb-b-13989",
    name = "Diastolic blood pressure",
    short_name = "DBP",
    unit = "mmHg",
    consortium = "UKB/ICBP",
    sample_size = 757000,
    population = "European",
    sample_overlap_risk = "medium"
  ),
  HDL = list(
    id = "ieu-b-109",
    ukb_backup_id = "ukb-b-10760",
    name = "HDL cholesterol",
    short_name = "HDL",
    unit = "mmol/L",
    consortium = "UK Biobank",
    sample_size = 403943,
    population = "European",
    author = "Richardson T",
    pmid = "32203549",
    year = 2020
  ),
  Platelet = list(
    id = "ebi-a-GCST90002402",
    ukb_backup_id = "ukb-b-19950",
    name = "Platelet count",
    short_name = "Platelet",
    unit = "10^9/L",
    consortium = "Blood Cell Consortium",
    sample_size = 408112,
    population = "European",
    author = "Vuckovic D",
    pmid = "32888494",
    year = 2020
  )
)

OUTCOMES <- list(
  DM_RETINOPATHY = list(
    file = file.path(GWAS_DATA_DIR, "finngen_R12_DM_RETINOPATHY.gz"),
    name = "Diabetic retinopathy",
    short_name = "DR",
    ncase = 14142,
    ncontrol = 82287,
    ntotal = 96429,
    phenotype = "DM_RETINOPATHY",
    role = "primary",
    data_source = "finngen_R12"
  ),
  DM_RETINOPATHY_STRICT = list(
    file = file.path(GWAS_DATA_DIR, "finngen_R12_DM_RETINOPATHY_STRICT.gz"),
    name = "Diabetic retinopathy (strict definition)",
    short_name = "DR_strict",
    ncase = 6833,
    ncontrol = 82271,
    ntotal = 89104,
    phenotype = "DM_RETINOPATHY_STRICT",
    role = "sensitivity",
    data_source = "finngen_R12"
  ),
  DM_MACULOPATHY = list(
    file = file.path(GWAS_DATA_DIR, "finngen_R12_DM_MACULOPATHY.gz"),
    name = "Diabetic maculopathy",
    short_name = "DM_maculopathy",
    ncase = 4603,
    ncontrol = 82287,
    ntotal = 86890,
    phenotype = "DM_MACULOPATHY",
    role = "exploratory",
    data_source = "finngen_R12"
  ),
  DM_RETINOPATHY_R13 = list(
    file = file.path(GWAS_DATA_DIR, "finngen_R13", "finngen_R13_DM_RETINOPATHY.gz"),
    name = "Diabetic retinopathy (FinnGen R13)",
    short_name = "DR_R13",
    ncase = 15353,
    ncontrol = 88091,
    ntotal = 103444,
    phenotype = "DM_RETINOPATHY",
    role = "primary_larger_cohort",
    data_source = "finngen_R13"
  )
)

EQTLGEN_CIS_EQTL <- file.path(GWAS_DATA_DIR, "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz")
EQTLGEN_FILE <- EQTLGEN_CIS_EQTL
GTEX_SMR_BESD <- file.path(GWAS_DATA_DIR, "GTEx_v8_Whole_Blood_eQTL", "Whole_Blood.lite.besd")
RETINA_EQTL_FILE <- file.path(GWAS_DATA_DIR, "Retina_eQTL", "eQTL_significant_pairs_retina.txt")
FUSION_POS_FILE <- file.path(TWAS_WEIGHTS_DIR, "GTExv8.EUR.Whole_Blood.pos")
FUSION_WEIGHTS_DIR <- file.path(TWAS_WEIGHTS_DIR, "GTExv8.EUR.Whole_Blood")

EQTL_SOURCES <- list(
  eQTLGen_WholeBlood = list(
    type = "eqtlgen",
    file = EQTLGEN_CIS_EQTL,
    tissue = "Whole Blood",
    sample_size = 31684,
    description = "eQTLGen cis-eQTL (whole blood, n=31,684)",
    priority = 1
  ),
  Retina_Strunz2021 = list(
    type = "retina_eqtl",
    file = RETINA_EQTL_FILE,
    tissue = "Retina",
    sample_size = 311,
    description = "Retinal cis-eQTL (Strunz/Advani et al. 2021/2024, n=311)",
    priority = 1,
    note = "Human retina cis-eQTL summary statistics (significant variant-gene pairs). Build-38 gene/variant positions; variant IDs use hg19. Preferred over whole blood for DR colocalization."
  )
)

IEU_GWAS_TOKEN <- Sys.getenv("OPENGWAS_JWT", unset = "")

if (IEU_GWAS_TOKEN == "") {
  IEU_GWAS_TOKEN <- Sys.getenv("IEU_GWAS_TOKEN", unset = "")
}

if (IEU_GWAS_TOKEN == "") {
  token_file <- file.path(PROJECT_ROOT, ".opengwas_token")
  if (file.exists(token_file)) {
    IEU_GWAS_TOKEN <- trimws(readLines(token_file, n = 1, warn = FALSE))
  }
}

if (IEU_GWAS_TOKEN != "") {
  Sys.setenv(OPENGWAS_JWT = IEU_GWAS_TOKEN)
  message("[INFO] IEU GWAS API token configured")
} else {
  message("[WARN] OpenGWAS token not found. Set OPENGWAS_JWT env var or create .opengwas_token file in project root.")
}

IV_P_THRESHOLD <- 5e-8
IV_CLUMP_R2 <- 0.001
IV_CLUMP_KB <- 10000
IV_F_THRESHOLD <- 10
FDR_THRESHOLD <- 0.05
COLOC_PP4_STRONG <- 0.8
COLOC_PP4_MODERATE <- 0.5
COLOC_WINDOW <- 500000

DRUG_TARGETS <- list(
  CETP = list(
    gene = "CETP",
    chr = 16,
    region_start = 55525000,
    region_end = 56025000,
    exposure_id = "ieu-b-109",
    exposure_name = "HDL cholesterol",
    drug_class = "CETP inhibitor",
    description = "Cholesteryl ester transfer protein"
  ),
  HMGCR = list(
    gene = "HMGCR",
    chr = 5,
    region_start = 74625000,
    region_end = 75125000,
    exposure_id = "ieu-b-110",
    exposure_name = "LDL cholesterol",
    drug_class = "Statin",
    description = "HMG-CoA reductase"
  ),
  PCSK9 = list(
    gene = "PCSK9",
    chr = 1,
    region_start = 55025000,
    region_end = 55525000,
    exposure_id = "ieu-b-110",
    exposure_name = "LDL cholesterol",
    drug_class = "PCSK9 inhibitor",
    description = "Proprotein convertase subtilisin/kexin type 9"
  )
)
DRUG_TARGET_CLUMP_R2 <- 0.3
DRUG_TARGET_WINDOW <- 500000

SCRNA_RESULTS_DIR <- file.path(PROJECT_ROOT, "3_Results", "2_Transcriptome_Analysis", "scRNA")
HOMOLOGENE_FILE <- file.path(PROJECT_ROOT, "2_Data", "homologene_human_mouse.txt")

PRIMARY_OUTCOME <- "DM_RETINOPATHY"
