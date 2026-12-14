# ============================================================
# Candidate region identification using linkage disequilibrium
# ============================================================

library(data.table)
library(ggplot2)

dir.create(
  "results/candidate_genes",
  recursive = TRUE,
  showWarnings = FALSE
)

# 1. Load processed data
geno <- readRDS(
  "data/processed/RDW_ratio_genotype_QC.rds"
)

map <- fread(
  "data/processed/RDW_ratio_SNP_map.tsv"
)

pheno <- fread(
  "data/processed/RDW_ratio_phenotype_QC.tsv"
)

sig <- fread(
  "results/GWAS/Significant_SNPs_combined.tsv"
)

# 2. Verify marker and sample order
stopifnot(
  identical(rownames(geno), map$SNP),
  identical(colnames(geno), pheno$Sample),
  !anyNA(geno)
)

lead_snps <- unique(
  sig[Significant_FDR == TRUE, SNP]
)

stopifnot(all(lead_snps %in% map$SNP))

# 3. Define LD analysis parameters
ld_threshold <- 0.7
window <- 2000000

ld_list <- list()
region_list <- list()
group_list <- list()
phenotype_list <- list()

# 4. Calculate local LD for each significant SNP
for (snp in lead_snps) {

  i <- match(snp, map$SNP)

  chr <- map$Chromosome[i]
  pos <- map$Position[i]

  idx <- which(
    map$Chromosome == chr &
    abs(map$Position - pos) <= window
  )

  # Squared Pearson correlation between allele dosages
  r2 <- as.numeric(
    cor(
      t(geno[idx, , drop = FALSE]),
      as.numeric(geno[i, ])
    )
  )^2

  ld <- data.table(
    Lead_SNP = snp,
    SNP = map$SNP[idx],
    Chromosome = chr,
    Position = map$Position[idx],
    Distance_bp = abs(map$Position[idx] - pos),
    R2 = r2
  )

  ld[, High_LD := R2 > ld_threshold]

  ld_list[[snp]] <- ld

  high_ld <- ld[
    is.finite(R2) & High_LD == TRUE
  ]

  start <- min(high_ld$Position)
  end <- max(high_ld$Position)

  region_list[[snp]] <- data.table(
    Lead_SNP = snp,
    Chromosome = chr,
    Lead_Position = pos,
    Region_Start = start,
    Region_End = end,
    Region_Size_bp = end - start + 1,
    High_LD_SNPs = sum(high_ld$SNP != snp),
    Window_Edge = any(
      high_ld$Distance_bp >= 0.9 * window
    )
  )

  # 5. Compare phenotype distributions by genotype
  groups <- data.table(
    Sample = pheno$Sample,
    Lead_SNP = snp,
    Dosage = as.numeric(geno[i, ]),
    RDW_ratio = pheno$RDW_ratio
  )

  phenotype_list[[snp]] <- groups

  group_list[[snp]] <- groups[
    , .(
      N = .N,
      Mean = mean(RDW_ratio),
      Median = median(RDW_ratio),
      SD = sd(RDW_ratio),
      Minimum = min(RDW_ratio),
      Maximum = max(RDW_ratio)
    ),
    by = .(Lead_SNP, Dosage)
  ]

  # 6. Generate regional LD plot
  ld_plot <- ggplot(
    ld,
    aes(x = Position / 1e6, y = R2)
  ) +
    geom_point(
      aes(color = High_LD),
      size = 1.8,
      alpha = 0.8
    ) +
    geom_hline(
      yintercept = ld_threshold,
      linetype = "dashed",
      color = "red"
    ) +
    geom_vline(
      xintercept = pos / 1e6,
      linetype = "dotted"
    ) +
    scale_color_manual(
      values = c("FALSE" = "grey65",
                 "TRUE" = "#287D8E")
    ) +
    labs(
      title = paste("Regional LD:", snp),
      x = paste("Chromosome", chr, "position (Mb)"),
      y = expression(r^2),
      color = "High LD"
    ) +
    theme_classic(base_size = 13)

  ggsave(
    paste0("results/candidate_genes/LD_", snp, ".png"),
    ld_plot,
    width = 7,
    height = 4.5,
    dpi = 300
  )
}

# 7. Save results
regions <- rbindlist(region_list)

fwrite(
  regions,
  "results/candidate_genes/Candidate_regions.tsv",
  sep = "\t"
)

fwrite(
  rbindlist(ld_list),
  "results/candidate_genes/LD_results.tsv",
  sep = "\t"
)

fwrite(
  rbindlist(group_list),
  "results/candidate_genes/Genotype_group_summary.tsv",
  sep = "\t"
)

fwrite(
  rbindlist(phenotype_list),
  "results/candidate_genes/Genotype_phenotype_data.tsv",
  sep = "\t"
)

print(regions)

cat("\nLD analysis completed successfully.\n")
