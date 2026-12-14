# ============================================================
# BVG-7003 - Assignment 3: GWAS
# Population structure and genetic relatedness
# ============================================================

library(data.table)
library(ggplot2)

# 1. Create output directories
dir.create("results/PCA", recursive = TRUE, showWarnings = FALSE)
dir.create("results/kinship", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# 2. Load QC-filtered genotype and phenotype data
geno <- readRDS("data/processed/RDW_ratio_genotype_QC.rds")

pheno <- fread(
  "data/processed/RDW_ratio_phenotype_QC.tsv"
)

samples <- colnames(geno)

# Verify sample order and genotype completeness
stopifnot(
  identical(samples, pheno$Sample),
  !anyNA(geno),
  all(geno %in% c(0, 1, 2))
)

cat("Input:", nrow(geno), "SNPs x",
    ncol(geno), "samples\n")

# ============================================================
# PART A: PRINCIPAL COMPONENT ANALYSIS
# ============================================================

# 3. Perform PCA
# Rows = individuals; columns = SNPs
# Center and scale markers before PCA

pca <- prcomp(
  t(geno),
  center = TRUE,
  scale. = TRUE,
  rank. = 10
)

# 4. Calculate explained variance
variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)

variance_table <- data.table(
  PC = seq_along(variance),
  Explained_Variance = variance,
  Cumulative_Variance = cumsum(variance)
)

fwrite(
  variance_table,
  "results/PCA/PCA_explained_variance.tsv",
  sep = "\t"
)

# 5. Save the first 10 principal components
pca_scores <- as.data.table(pca$x)

pca_scores <- cbind(
  data.table(Sample = samples),
  pca_scores
)

fwrite(
  pca_scores,
  "results/PCA/PCA_scores.tsv",
  sep = "\t"
)

# 6. Save the first three PCs as GWAS covariates
covariates <- pca_scores[
  , .(Sample, PC1, PC2, PC3)
]

fwrite(
  covariates,
  "data/processed/RDW_ratio_covariates.tsv",
  sep = "\t"
)

# 7. Generate PCA scatter plot
pca_plot <- ggplot(
  pca_scores,
  aes(x = PC1, y = PC2)
) +
  geom_point(
    color = "#287D8E",
    size = 2.5,
    alpha = 0.8
  ) +
  labs(
    title = "Population structure of African soybean",
    subtitle = paste(
      ncol(geno), "accessions |",
      nrow(geno), "SNPs"
    ),
    x = sprintf("PC1 (%.2f%%)", variance[1]),
    y = sprintf("PC2 (%.2f%%)", variance[2])
  ) +
  theme_classic(base_size = 13)

ggsave(
  "results/figures/PCA_PC1_PC2.png",
  pca_plot,
  width = 7,
  height = 5.5,
  dpi = 300
)

# 8. Generate scree plot
scree_plot <- ggplot(
  variance_table[PC <= 10],
  aes(x = PC, y = Explained_Variance)
) +
  geom_col(
    fill = "#287D8E",
    width = 0.7
  ) +
  geom_line(color = "black") +
  geom_point(size = 2) +
  scale_x_continuous(breaks = 1:10) +
  labs(
    title = "PCA scree plot",
    x = "Principal component",
    y = "Explained variance (%)"
  ) +
  theme_classic(base_size = 13)

ggsave(
  "results/figures/PCA_scree_plot.png",
  scree_plot,
  width = 7,
  height = 5,
  dpi = 300
)

cat("\nPCA explained variance (%):\n")

print(variance_table[PC <= 10])

# ============================================================
# PART B: KINSHIP MATRIX - VANRADEN METHOD
# ============================================================

# 9. Calculate allele frequencies
p <- rowMeans(geno) / 2

# 10. Center the genotype matrix
Z <- sweep(
  geno,
  MARGIN = 1,
  STATS = 2 * p,
  FUN = "-"
)

# 11. Calculate the genomic relationship matrix
# K = Z'Z / [2 * sum(p * (1 - p))]

denominator <- 2 * sum(p * (1 - p))

stopifnot(denominator > 0)

K <- crossprod(Z) / denominator

rownames(K) <- samples
colnames(K) <- samples

# 12. Validate the kinship matrix
stopifnot(
  nrow(K) == length(samples),
  ncol(K) == length(samples),
  identical(rownames(K), pheno$Sample),
  identical(colnames(K), pheno$Sample),
  isSymmetric(K),
  all(is.finite(K))
)

# Check positive semidefiniteness
eigenvalues <- eigen(
  K,
  symmetric = TRUE,
  only.values = TRUE
)$values

stopifnot(min(eigenvalues) >= -1e-8)

# 13. Save kinship matrix
saveRDS(
  K,
  "data/processed/RDW_ratio_kinship.rds"
)

fwrite(
  cbind(
    data.table(Sample = samples),
    as.data.table(K)
  ),
  "results/kinship/Kinship_matrix.tsv",
  sep = "\t"
)

# 14. Generate kinship heatmap
png(
  "results/figures/Kinship_heatmap.png",
  width = 2000,
  height = 2000,
  res = 300
)

heatmap(
  K,
  symm = TRUE,
  scale = "none",
  labRow = NA,
  labCol = NA,
  col = colorRampPalette(
    c("#2166AC", "#F7F7F7", "#B2182B")
  )(100),
  main = "Genomic relationship matrix"
)

dev.off()

# 15. Generate kinship summary
kinship_summary <- data.table(
  Metric = c(
    "Number of individuals",
    "Number of SNPs",
    "Matrix rows",
    "Matrix columns",
    "Minimum kinship value",
    "Maximum kinship value",
    "Mean diagonal",
    "Mean off-diagonal",
    "Minimum eigenvalue"
  ),
  Value = c(
    length(samples),
    nrow(geno),
    nrow(K),
    ncol(K),
    min(K),
    max(K),
    mean(diag(K)),
    mean(K[upper.tri(K)]),
    min(eigenvalues)
  )
)

fwrite(
  kinship_summary,
  "results/kinship/Kinship_summary.tsv",
  sep = "\t"
)

print(kinship_summary)

cat("\nPCA and kinship analysis completed successfully.\n")
cat("Kinship matrix:", nrow(K), "x", ncol(K), "\n")
cat("Sample order verified in all datasets.\n")
