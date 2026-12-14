# ============================================================
# BVG-7003 - Assignment 3: GWAS
# Manhattan plots, QQ plots and significant SNP identification
# ============================================================

library(data.table)
library(ggplot2)

# 1. Define output directories and analysis parameters
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/GWAS", recursive = TRUE, showWarnings = FALSE)

models <- c("GLM", "MLM", "FarmCPU")

alpha <- 0.05

# Load the QC-filtered SNP map
map <- fread("data/processed/RDW_ratio_SNP_map.tsv")

n_snps <- nrow(map)

threshold <- alpha / n_snps

cat("Bonferroni threshold:", threshold, "\n")

# 2. Calculate genomic coordinates for Manhattan plots

chr_map <- map[
  , .(Length = max(Position)),
  by = Chromosome
][order(Chromosome)]

chr_map[, Offset := c(0, head(cumsum(Length), -1))]

chr_map[, Center := Offset + Length / 2]

# 3. Prepare lists for model comparison

summary_list <- list()
significant_list <- list()
top_list <- list()
qq_list <- list()

model_colors <- c(
  "GLM" = "#287D8E",
  "MLM" = "#D17A22",
  "FarmCPU" = "#7953A2"
)

# 4. Process each GWAS model

for (model in models) {

  cat("\nProcessing:", model, "\n")

  input_file <- paste0(
    "results/GWAS/RDW_ratio.", model, ".csv"
  )

  res <- fread(input_file)

  p_col <- paste0("RDW_ratio.", model)

  # Validate input columns and SNP identifiers
  stopifnot(
    p_col %in% names(res),
    all(c("SNP", "Effect", "SE") %in% names(res)),
    !anyDuplicated(res$SNP),
    setequal(res$SNP, map$SNP)
  )

  # Match SNP coordinates using the original QC map
  idx <- match(res$SNP, map$SNP)

  res[, Chromosome := map$Chromosome[idx]]
  res[, Position := map$Position[idx]]
  res[, Allele1 := map$Allele1[idx]]
  res[, Allele2 := map$Allele2[idx]]

  res[, P := as.numeric(get(p_col))]

  # Identify missing or invalid p-values
  valid <- is.finite(res$P) &
    res$P >= 0 & res$P <= 1

  invalid_count <- sum(!valid)

  res <- res[valid]

  stopifnot(nrow(res) > 0)

  # Preserve original p-values; avoid log10(0) for plotting
  res[, Plot_P := pmax(P, .Machine$double.xmin)]

  res[, LogP := -log10(Plot_P)]

  res[, Significant := P <= threshold]

  res[, Bonferroni_P := p.adjust(
    P,
    method = "bonferroni",
    n = n_snps
  )]

  res[, Model := model]

  # Add cumulative genomic positions
  res[, Genome_Position :=
    Position +
    chr_map$Offset[match(Chromosome, chr_map$Chromosome)]
  ]

  res[, Chr_Group := factor(Chromosome %% 2)]

  # ==========================================================
  # PART A: MANHATTAN PLOT
  # ==========================================================

  manhattan <- ggplot(
    res,
    aes(x = Genome_Position, y = LogP)
  ) +
    geom_point(
      aes(color = Chr_Group),
      size = 0.8,
      alpha = 0.8
    ) +
    geom_point(
      data = res[Significant == TRUE],
      color = "#B2182B",
      size = 1.8
    ) +
    geom_hline(
      yintercept = -log10(threshold),
      color = "#B2182B",
      linetype = "dashed",
      linewidth = 0.7
    ) +
    scale_color_manual(
      values = c("#287D8E", "#8DA9C4"),
      guide = "none"
    ) +
    scale_x_continuous(
      breaks = chr_map$Center,
      labels = chr_map$Chromosome
    ) +
    labs(
      title = paste("RDW_ratio GWAS -", model),
      subtitle = paste(
        nrow(res), "valid SNP tests |",
        sum(res$Significant), "significant SNPs"
      ),
      x = "Chromosome",
      y = expression(-log[10](italic(P)))
    ) +
    theme_classic(base_size = 13)

  ggsave(
    paste0(
      "results/figures/Manhattan_", model, ".png"
    ),
    manhattan,
    width = 12,
    height = 5,
    dpi = 300
  )

  # ==========================================================
  # PART B: QQ PLOT AND GENOMIC INFLATION FACTOR
  # ==========================================================

  observed_p <- sort(res$Plot_P)

  expected_p <- ppoints(length(observed_p))

  qq <- data.table(
    Expected = -log10(expected_p),
    Observed = -log10(observed_p),
    Model = model
  )

  # Calculate genomic inflation from p-values
  chi_square <- qchisq(
    res$Plot_P,
    df = 1,
    lower.tail = FALSE
  )

  lambda <- median(chi_square) / qchisq(0.5, df = 1)

  qq_plot <- ggplot(
    qq,
    aes(x = Expected, y = Observed)
  ) +
    geom_abline(
      intercept = 0,
      slope = 1,
      color = "grey50",
      linetype = "dashed"
    ) +
    geom_point(
      color = model_colors[model],
      size = 1,
      alpha = 0.7
    ) +
    coord_equal() +
    labs(
      title = paste("QQ plot -", model),
      subtitle = sprintf(
        "Genomic inflation factor = %.3f", lambda
      ),
      x = expression(Expected~~-log[10](italic(P))),
      y = expression(Observed~~-log[10](italic(P)))
    ) +
    theme_classic(base_size = 13)

  ggsave(
    paste0(
      "results/figures/QQ_", model, ".png"
    ),
    qq_plot,
    width = 6,
    height = 6,
    dpi = 300
  )

  # ==========================================================
  # PART C: SIGNIFICANT AND TOP-RANKED SNPs
  # ==========================================================

  setorder(res, P)

  output_columns <- c(
    "Model", "SNP", "Chromosome", "Position",
    "Allele1", "Allele2", "Effect", "SE",
    "P", "Bonferroni_P", "Significant"
  )

  significant <- res[
    Significant == TRUE,
    ..output_columns
  ]

  top10 <- head(res[, ..output_columns], 10)

  fwrite(
    significant,
    paste0(
      "results/GWAS/Significant_SNPs_", model, ".tsv"
    ),
    sep = "\t"
  )

  fwrite(
    top10,
    paste0(
      "results/GWAS/Top10_SNPs_", model, ".tsv"
    ),
    sep = "\t"
  )

  # 5. Store results for model comparison

  summary_list[[model]] <- data.table(
    Model = model,
    Tested_SNPs = n_snps,
    Valid_P_values = nrow(res),
    Invalid_P_values = invalid_count,
    Lambda_GC = round(lambda, 4),
    Significant_SNPs = nrow(significant),
    Minimum_P = min(res$P),
    Lead_SNP = res$SNP[1],
    Lead_Chromosome = res$Chromosome[1],
    Lead_Position = res$Position[1]
  )

  significant_list[[model]] <- significant
  top_list[[model]] <- top10
  qq_list[[model]] <- qq

  cat("Lambda:", lambda, "\n")
  cat("Significant SNPs:", nrow(significant), "\n")
}

# ============================================================
# PART D: MODEL COMPARISON
# ============================================================

# 6. Save model comparison summary

model_summary <- rbindlist(summary_list)

fwrite(
  model_summary,
  "results/GWAS/Model_comparison.tsv",
  sep = "\t"
)

# 7. Combine significant SNPs from all models

all_significant <- rbindlist(significant_list)

fwrite(
  all_significant,
  "results/GWAS/All_significant_SNPs.tsv",
  sep = "\t"
)

# 8. Identify significant SNPs shared across models

overlap <- all_significant[
  , .(
    Number_of_models = uniqueN(Model),
    Models = paste(sort(unique(Model)), collapse = ", "),
    Minimum_P = min(P)
  ),
  by = .(SNP, Chromosome, Position)
]

setorder(overlap, -Number_of_models, Minimum_P)

fwrite(
  overlap,
  "results/GWAS/Significant_SNP_overlap.tsv",
  sep = "\t"
)

fwrite(
  rbindlist(top_list),
  "results/GWAS/Top10_all_models.tsv",
  sep = "\t"
)

# 9. Generate combined QQ plot

qq_all <- rbindlist(qq_list)

qq_combined <- ggplot(
  qq_all,
  aes(x = Expected, y = Observed, color = Model)
) +
  geom_abline(
    intercept = 0,
    slope = 1,
    color = "grey50",
    linetype = "dashed"
  ) +
  geom_point(size = 0.8, alpha = 0.65) +
  scale_color_manual(values = model_colors) +
  coord_equal() +
  labs(
    title = "Comparison of GWAS models",
    x = expression(Expected~~-log[10](italic(P))),
    y = expression(Observed~~-log[10](italic(P)))
  ) +
  theme_classic(base_size = 13) +
  theme(legend.position = "bottom")

ggsave(
  "results/figures/QQ_model_comparison.png",
  qq_combined,
  width = 7,
  height = 7,
  dpi = 300
)

# 10. Print final model comparison

cat("\nGWAS model comparison:\n")

print(model_summary)

cat("\nVisualization and SNP extraction completed.\n")
