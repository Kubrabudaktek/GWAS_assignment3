# ============================================================
# BVG-7003 - Assignment 3: GWAS
# Test dataset preparation
# Trait: Root Dry Weight Ratio (RDW_ratio)
# ============================================================

library(data.table)

# 1. Load raw genotype and phenotype data
geno <- fread(
  "data/raw/African_SNPs.hmp.txt",
  sep = "\t",
  colClasses = "character"
)

pheno <- fread(
  "data/raw/Phenotype_African.txt",
  sep = "\t",
  na.strings = c("NA", "")
)

# 2. Record original dataset dimensions
original_snps <- nrow(geno)
geno_samples <- names(geno)[-(1:11)]
original_samples <- length(geno_samples)
original_pheno <- nrow(pheno)

setnames(pheno, "RDWi/RDWf", "RDW_ratio")
# 3. Standardize phenotype sample IDs
pheno[, Sample := trimws(Sample)]
pheno[, Sample := sub("^TGx\\s+", "", Sample)]

stopifnot(!anyDuplicated(geno_samples))
stopifnot(!anyDuplicated(pheno$Sample))

# 4. Match genotype and phenotype samples
matched_samples <- intersect(geno_samples, pheno$Sample)

# 5. Select RDW_ratio and remove missing phenotype values
pheno_test <- pheno[
  Sample %in% matched_samples & is.finite(RDW_ratio),
  .(Sample, RDW_ratio)
]

# 6. Match sample order
selected_samples <- geno_samples[
  geno_samples %in% pheno_test$Sample
]

pheno_test <- pheno_test[
  match(selected_samples, Sample)
]

# 7. Subset genotype data
selected_columns <- c(
  names(geno)[1:11],
  selected_samples
)

geno_test <- geno[, ..selected_columns]

# 8. Generate unique SNP identifiers
original_ids <- geno_test[["rs#"]]

new_ids <- paste0(
  "Chr", geno_test$chrom,
  "_", geno_test$pos
)

stopifnot(!anyDuplicated(new_ids))

snp_mapping <- data.table(
  Original_ID = original_ids,
  New_ID = new_ids,
  Chromosome = geno_test$chrom,
  Position = geno_test$pos
)

set(geno_test, j = "rs#", value = new_ids)

# 9. Verify sample order
stopifnot(
  identical(
    names(geno_test)[-(1:11)],
    pheno_test$Sample
  )
)

# 10. Create output directories
dir.create("data/test",
           recursive = TRUE,
           showWarnings = FALSE)

dir.create("results/QC",
           recursive = TRUE,
           showWarnings = FALSE)

# 11. Save test dataset
fwrite(
  geno_test,
  "data/test/RDW_ratio_genotype.hmp.txt",
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

fwrite(
  pheno_test,
  "data/test/RDW_ratio_phenotype.txt",
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

fwrite(
  snp_mapping,
  "results/QC/SNP_ID_mapping.tsv",
  sep = "\t"
)

# 12. Generate dataset summary
summary_table <- data.table(
  Metric = c(
    "Original genotype samples",
    "Original phenotype samples",
    "Matched samples",
    "Samples without phenotype records",
    "Missing RDW_ratio phenotypes",
    "Final test samples",
    "Original SNPs",
    "Test SNPs before QC",
    "Chromosomes",
    "Duplicated original SNP IDs",
    "Duplicated new SNP IDs"
  ),
  Count = c(
    original_samples,
    original_pheno,
    length(matched_samples),
    original_samples - length(matched_samples),
    length(matched_samples) - nrow(pheno_test),
    nrow(pheno_test),
    original_snps,
    nrow(geno_test),
    uniqueN(geno_test$chrom),
    sum(duplicated(original_ids)),
    sum(duplicated(new_ids))
  )
)

fwrite(
  summary_table,
  "results/QC/dataset_summary.tsv",
  sep = "\t"
)

print(summary_table)

cat("\nTest dataset generated successfully.\n")
cat("Genotype and phenotype sample order verified.\n")
