# ============================================================
# BVG-7003 - Assignment 3: GWAS
# Multiple testing correction: Bonferroni and BH-FDR
# ============================================================

library(data.table)

args <- commandArgs(trailingOnly = TRUE)
trait <- if (length(args) > 0) args[1] else "RDW_ratio"

models <- c("GLM", "MLM", "FarmCPU")
summary_list <- list()
significant_list <- list()

for (model in models) {

  res <- fread(
    paste0("results/GWAS/", trait, ".", model, ".csv")
  )

  p_col <- paste0(trait, ".", model)

  stopifnot(p_col %in% names(res))

  p <- copy(res[[p_col]])

  stopifnot(is.numeric(p))

  n <- length(p)
  valid <- is.finite(p) & p >= 0 & p <= 1

  q <- rep(NA_real_, n)
  bonf <- rep(NA_real_, n)

  if (any(valid)) {
    q[valid] <- p.adjust(
      p[valid], method = "BH", n = n
    )

    bonf[valid] <- p.adjust(
      p[valid], method = "bonferroni", n = n
    )
  }

  # Calculate summary before sorting the results
  summary_list[[model]] <- data.table(
    Trait = trait,
    Model = model,
    Tested_SNPs = n,
    Valid_P_values = sum(valid),
    Invalid_P_values = sum(!valid),
    Minimum_P = if (any(valid))
      min(p[valid]) else NA_real_,
    Minimum_FDR = if (any(valid))
      min(q[valid]) else NA_real_,
    Significant_Bonferroni =
      sum(bonf <= 0.05, na.rm = TRUE),
    Significant_FDR =
      sum(q <= 0.05, na.rm = TRUE)
  )

  res[, Model := model]
  res[, P_value := p]
  res[, Valid_P_value := valid]
  res[, FDR_BH := q]
  res[, Bonferroni_P := bonf]

  res[, Significant_FDR := FDR_BH <= 0.05]
  res[, Significant_Bonferroni := Bonferroni_P <= 0.05]

  setorder(res, P_value, na.last = TRUE)

  fwrite(
    res,
    paste0("results/GWAS/FDR_results_", model, ".tsv"),
    sep = "\t", na = "NA"
  )

  fwrite(
    res[Valid_P_value == FALSE],
    paste0("results/GWAS/Invalid_P_values_", model, ".tsv"),
    sep = "\t", na = "NA"
  )

  fwrite(
    res[which(Significant_FDR == TRUE)],
    paste0("results/GWAS/FDR_significant_", model, ".tsv"),
    sep = "\t"
  )

  significant_list[[model]] <- res[
    which(Significant_FDR == TRUE |
          Significant_Bonferroni == TRUE)
  ]
}

summary_table <- rbindlist(summary_list)

fwrite(
  summary_table,
  "results/GWAS/FDR_summary.tsv",
  sep = "\t"
)

# Combine significant SNPs across models
combined <- rbindlist(
  significant_list,
  use.names = TRUE,
  fill = TRUE
)

# Remove redundant model-specific p-value columns
redundant_columns <- intersect(
  paste0(trait, ".", models),
  names(combined)
)

if (length(redundant_columns) > 0) {
  combined[, (redundant_columns) := NULL]
}

fwrite(
  combined,
  "results/GWAS/Significant_SNPs_combined.tsv",
  sep = "\t"
)

print(summary_table)

cat("\nFDR correction completed successfully.\n")
