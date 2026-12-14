# ============================================================
# BVG-7003 - Assignment 3: GWAS
# Genotype encoding and quality control
# ============================================================

library(data.table)

# 1. Define QC thresholds
maf_threshold <- 0.05
snp_missing_threshold <- 0.10
sample_missing_threshold <- 0.10

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/QC", recursive = TRUE, showWarnings = FALSE)

# 2. Load the test dataset
geno <- fread(
  "data/test/RDW_ratio_genotype.hmp.txt",
  sep = "\t",
  colClasses = "character"
)

pheno <- fread(
  "data/test/RDW_ratio_phenotype.txt",
  sep = "\t"
)

samples <- names(geno)[-(1:11)]

stopifnot(identical(samples, pheno$Sample))

n_snps <- nrow(geno)
n_samples <- length(samples)

# 3. Extract alleles
allele1 <- substr(geno$alleles, 1, 1)
allele2 <- substr(geno$alleles, 3, 3)

stopifnot(
  all(grepl("^[ACGT]/[ACGT]$", geno$alleles)),
  all(allele1 != allele2)
)

# 4. Define IUPAC heterozygous genotype codes
iupac <- c(
  "AC" = "M", "CA" = "M",
  "AG" = "R", "GA" = "R",
  "AT" = "W", "TA" = "W",
  "CG" = "S", "GC" = "S",
  "CT" = "Y", "TC" = "Y",
  "GT" = "K", "TG" = "K"
)

hetero_code <- unname(
  iupac[paste0(allele1, allele2)]
)

# 5. Convert genotypes to numeric allele dosage
# 0 = homozygous for allele 1
# 1 = heterozygous
# 2 = homozygous for allele 2

dosage <- matrix(
  NA_integer_,
  nrow = n_snps,
  ncol = n_samples,
  dimnames = list(geno[["rs#"]], samples)
)

missing_codes <- c("N", "NN", "-", "--", ".", "?", "NA", "")

for (j in seq_along(samples)) {

  g <- toupper(trimws(geno[[samples[j]]]))

  missing <- is.na(g) | g %in% missing_codes

  invalid <- !missing &
    !(g == allele1 | g == allele2 | g == hetero_code)

  if (any(invalid)) {
    stop(paste("Unexpected genotype code in:", samples[j]))
  }

  dosage[which(!missing & g == allele1), j] <- 0L
  dosage[which(!missing & g == hetero_code), j] <- 1L
  dosage[which(!missing & g == allele2), j] <- 2L
}

heterozygous_calls <- sum(dosage == 1, na.rm = TRUE)
missing_calls <- sum(is.na(dosage))

# 6. Calculate sample missingness
sample_missing <- colMeans(is.na(dosage))

keep_samples <- sample_missing <= sample_missing_threshold

sample_qc <- data.table(
  Sample = samples,
  Missing_Rate = sample_missing,
  Passed_QC = keep_samples
)

fwrite(
  sample_qc,
  "results/QC/sample_QC.tsv",
  sep = "\t"
)

# Remove samples with excessive missingness
dosage <- dosage[, keep_samples, drop = FALSE]

pheno <- pheno[
  match(colnames(dosage), Sample)
]

stopifnot(ncol(dosage) > 1)

# 7. Calculate SNP missingness
snp_missing <- rowMeans(is.na(dosage))

keep_missing <- snp_missing <= snp_missing_threshold

# 8. Calculate allele frequency and MAF
# Allele frequency = allele dosage / number of observed alleles
# MAF = minimum of the two allele frequencies

allele_frequency <- rowMeans(
  dosage,
  na.rm = TRUE
) / 2

maf <- pmin(
  allele_frequency,
  1 - allele_frequency
)

keep_maf <- !is.na(maf) & maf >= maf_threshold

# 9. Combine SNP filters
keep_snps <- keep_missing & keep_maf

# 10. Generate SNP-level QC report
snp_qc <- data.table(
  SNP = geno[["rs#"]],
  Chromosome = as.integer(geno$chrom),
  Position = as.integer(geno$pos),
  Allele1 = allele1,
  Allele2 = allele2,
  Missing_Rate = snp_missing,
  Allele2_Frequency = allele_frequency,
  MAF = maf,
  Passed_QC = keep_snps
)

fwrite(
  snp_qc,
  "results/QC/SNP_QC.tsv",
  sep = "\t"
)

# 11. Filter SNPs
dosage_qc <- dosage[keep_snps, , drop = FALSE]

stopifnot(nrow(dosage_qc) > 0)

# 12. Impute remaining missing genotypes, if present
# Use the most frequent observed genotype at each SNP

imputed_calls <- sum(is.na(dosage_qc))

if (imputed_calls > 0) {

  missing_rows <- which(rowSums(is.na(dosage_qc)) > 0)

  for (i in missing_rows) {

    x <- dosage_qc[i, ]

    counts <- tabulate(
      x[!is.na(x)] + 1L,
      nbins = 3
    )

    mode_genotype <- which.max(counts) - 1L

    dosage_qc[i, is.na(x)] <- mode_genotype
  }
}

# 13. Prepare the filtered SNP map
map <- snp_qc[
  Passed_QC == TRUE,
  .(SNP, Chromosome, Position, Allele1, Allele2)
]

# 14. Validate final datasets
stopifnot(
  identical(rownames(dosage_qc), map$SNP),
  identical(colnames(dosage_qc), pheno$Sample),
  !anyNA(dosage_qc),
  !anyDuplicated(map$SNP)
)

# 15. Save processed datasets
saveRDS(
  dosage_qc,
  "data/processed/RDW_ratio_genotype_QC.rds"
)

fwrite(
  map,
  "data/processed/RDW_ratio_SNP_map.tsv",
  sep = "\t"
)

fwrite(
  pheno,
  "data/processed/RDW_ratio_phenotype_QC.tsv",
  sep = "\t"
)

# 16. Generate QC summary
qc_summary <- data.table(
  Metric = c(
    "Samples before QC",
    "Samples removed due to missingness",
    "Samples after QC",
    "SNPs before QC",
    "Missing genotype calls before QC",
    "Heterozygous calls before QC",
    "SNPs failing missingness filter",
    "Monomorphic SNPs",
    "SNPs failing MAF after missingness filter",
    "Total SNPs removed",
    "SNPs after QC",
    "Imputed genotype calls",
    "Missing genotype calls after QC",
    "SNP retention percentage",
    "SNP removal percentage"
  ),
  Value = c(
    n_samples,
    sum(!keep_samples),
    ncol(dosage_qc),
    n_snps,
    missing_calls,
    heterozygous_calls,
    sum(!keep_missing),
    sum(maf == 0, na.rm = TRUE),
    sum(keep_missing & !keep_maf),
    sum(!keep_snps),
    nrow(dosage_qc),
    imputed_calls,
    sum(is.na(dosage_qc)),
    round(100 * nrow(dosage_qc) / n_snps, 2),
    round(100 * sum(!keep_snps) / n_snps, 2)
  )
)

fwrite(
  qc_summary,
  "results/QC/QC_summary.tsv",
  sep = "\t"
)

print(qc_summary, nrows = 30)

cat("\nQuality control completed successfully.\n")

cat(
  "Final genotype matrix:",
  nrow(dosage_qc), "SNPs x",
  ncol(dosage_qc), "samples\n"
)
