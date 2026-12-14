# ============================================================
# BVG-7003 - Assignment 3: GWAS
# Association analysis using rMVP
# Trait: Root Dry Weight Ratio (RDW_ratio)
# ============================================================

library(rMVP)
library(data.table)
library(bigmemory)

set.seed(123)

# 1. Create output directory
dir.create(
  "results/GWAS",
  recursive = TRUE,
  showWarnings = FALSE
)

# 2. Load processed datasets
geno <- readRDS(
  "data/processed/RDW_ratio_genotype_QC.rds"
)

pheno <- fread(
  "data/processed/RDW_ratio_phenotype_QC.tsv"
)

map <- fread(
  "data/processed/RDW_ratio_SNP_map.tsv"
)

covariates <- fread(
  "data/processed/RDW_ratio_covariates.tsv"
)

K <- readRDS(
  "data/processed/RDW_ratio_kinship.rds"
)

# 3. Verify sample and marker order
stopifnot(
  identical(colnames(geno), pheno$Sample),
  identical(colnames(geno), covariates$Sample),
  identical(colnames(geno), rownames(K)),
  identical(colnames(geno), colnames(K)),
  identical(rownames(geno), map$SNP),
  !anyNA(geno),
  all(is.finite(pheno$RDW_ratio)),
  all(is.finite(K))
)

# 4. Prepare rMVP input format
# Rows = SNPs; columns = individuals

geno_mvp <- as.big.matrix(
  geno,
  type = "char"
)

phe_mvp <- as.data.frame(pheno)

map_mvp <- as.data.frame(map)

names(map_mvp) <- c(
  "SNP", "Chr", "Pos", "A1", "A2"
)

# 5. Prepare PCA covariates
CV <- as.matrix(
  covariates[, .(PC1, PC2, PC3)]
)

stopifnot(all(is.finite(CV)))

# 6. Calculate significance threshold
n_snps <- nrow(geno)

alpha <- 0.05

bonferroni <- alpha / n_snps

cat("Individuals:", ncol(geno), "\n")
cat("SNPs:", n_snps, "\n")
cat("Covariates:", ncol(CV), "\n")
cat("Bonferroni threshold:", bonferroni, "\n")

# 7. Run GWAS using three models
gwas <- MVP(
  phe = phe_mvp,
  geno = geno_mvp,
  map = map_mvp,
  K = K,
  CV.GLM = CV,
  CV.MLM = CV,
  CV.FarmCPU = CV,
  method = c("GLM", "MLM", "FarmCPU"),
  vc.method = "BRENT",
  ncpus = 2,
  maxLoop = 10,
  permutation.threshold = FALSE,
  threshold = alpha,
  file.output = c("pmap", "log"),
  outpath = "results/GWAS",
  verbose = TRUE
)

# 8. Save the complete GWAS result object
saveRDS(
  gwas,
  "results/GWAS/RDW_ratio_GWAS_results.rds"
)

# 9. Save analysis parameters
parameters <- data.table(
  Parameter = c(
    "Trait",
    "Individuals",
    "SNPs",
    "Principal components",
    "Kinship method",
    "Models",
    "Alpha",
    "Bonferroni threshold",
    "rMVP version"
  ),
  Value = c(
    "RDW_ratio",
    ncol(geno),
    nrow(geno),
    3,
    "VanRaden",
    "GLM, MLM, FarmCPU",
    alpha,
    bonferroni,
    as.character(packageVersion("rMVP"))
  )
)

fwrite(
  parameters,
  "results/GWAS/GWAS_parameters.tsv",
  sep = "\t"
)

# 10. Record the analysis environment
writeLines(
  capture.output(sessionInfo()),
  "results/GWAS/sessionInfo.txt"
)

cat("\nGWAS completed successfully.\n")

str(gwas, max.level = 1)
