# ============================================================
# BVG-7003 - Assignment 3: GWAS
# Candidate gene identification
# Reference annotation: Wm82.a2.v1
# ============================================================

library(data.table)

outdir <- "results/candidate_genes"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# 1. Load LD-based candidate regions
regions <- fread(
  file.path(outdir, "Candidate_regions.tsv")
)

stopifnot(nrow(regions) > 0)

# 2. Read the compressed GFF3 annotation
# Retain only gene-level features

gff_file <- "data/reference/soybean_Wm82.a2.v1.gff3.gz"

con <- gzfile(gff_file, open = "rt")

gene_chunks <- list()

repeat {
  lines <- readLines(con, n = 100000)

  if (length(lines) == 0) break

  gene_chunks[[length(gene_chunks) + 1]] <-
    lines[grepl("\tgene\t", lines, fixed = TRUE)]
}

close(con)

gene_lines <- unlist(gene_chunks, use.names = FALSE)

stopifnot(length(gene_lines) > 0)

genes <- fread(
  text = paste(gene_lines, collapse = "\n"),
  sep = "\t",
  header = FALSE,
  quote = ""
)

stopifnot(ncol(genes) == 9)

setnames(
  genes,
  c(
    "SeqID", "Source", "Feature",
    "Start", "End", "Score",
    "Strand", "Phase", "Attributes"
  )
)

# 3. Standardize chromosome identifiers
# Example: glyma.Wm82.gnm2.Gm01 -> 1

genes <- genes[grepl("Gm[0-9]+$", SeqID)]

genes[, Chromosome :=
  as.integer(sub("^.*Gm", "", SeqID))]

stopifnot(all(regions$Chromosome %in% genes$Chromosome))

# 4. Extract gene identifiers and functional annotations

extract_attribute <- function(x, key) {

  vapply(
    strsplit(x, ";", fixed = TRUE),
    function(fields) {

      prefix <- paste0(key, "=")
      hit <- fields[startsWith(fields, prefix)]

      if (length(hit) == 0) return(NA_character_)

      URLdecode(
        substring(hit[1], nchar(prefix) + 1)
      )
    },
    character(1)
  )
}

genes[, Gene_ID :=
  extract_attribute(Attributes, "Name")]

genes[, Function :=
  extract_attribute(Attributes, "Note")]

genes[, Database_ID :=
  extract_attribute(Attributes, "ID")]

genes[, Dbxref :=
  extract_attribute(Attributes, "Dbxref")]

stopifnot(!anyNA(genes$Gene_ID))

cat("Annotated genes:", nrow(genes), "\n")

# 5. Identify genes overlapping candidate regions

candidate_list <- list()
nearest_list <- list()
summary_list <- list()

for (i in seq_len(nrow(regions))) {

  region <- regions[i]

  chr <- region$Chromosome
  pos <- region$Lead_Position
  snp <- region$Lead_SNP
  region_start <- region$Region_Start
  region_end <- region$Region_End

  chr_genes <- copy(
    genes[Chromosome == chr]
  )

  # Distance from lead SNP to each gene
  # Distance = 0 when the SNP lies within the gene

  chr_genes[, Distance_to_SNP_bp :=
    pmax(Start - pos, pos - End, 0)]

  # Identify overlapping genes

  hits <- chr_genes[
    Start <= region_end &
    End >= region_start
  ]

  hits[, Lead_SNP := snp]
  hits[, Lead_Position := pos]
  hits[, Region_Start := region_start]
  hits[, Region_End := region_end]

  hits[, SNP_within_gene :=
    Start <= pos & End >= pos]

  output_cols <- c(
    "Lead_SNP", "Chromosome",
    "Lead_Position", "Region_Start",
    "Region_End", "Gene_ID",
    "Start", "End", "Strand",
    "Distance_to_SNP_bp",
    "SNP_within_gene", "Function", "Dbxref"
  )

  candidate_list[[i]] <- hits[, ..output_cols]

  # 6. Identify nearest gene(s) independently
  # Nearest genes are reported separately from LD overlaps

  nearest <- chr_genes[
    Distance_to_SNP_bp == min(Distance_to_SNP_bp)
  ]

  nearest[, Lead_SNP := snp]
  nearest[, Lead_Position := pos]

  nearest[, Overlaps_LD_region :=
    Start <= region_end &
    End >= region_start]

  nearest_list[[i]] <- nearest[
    , .(
      Lead_SNP, Chromosome, Lead_Position,
      Gene_ID, Start, End, Strand,
      Distance_to_SNP_bp,
      Overlaps_LD_region, Function
    )
  ]

  # 7. Summarize each candidate region

  summary_list[[i]] <- data.table(
    Lead_SNP = snp,
    Chromosome = chr,
    Region_Start = region_start,
    Region_End = region_end,
    Region_Size_bp = region_end - region_start + 1,
    Overlapping_Genes = uniqueN(hits$Gene_ID),
    Genes_Containing_SNP = sum(hits$SNP_within_gene),
    Nearest_Gene = paste(
      unique(nearest$Gene_ID), collapse = "; "
    ),
    Nearest_Gene_Distance_bp =
      min(nearest$Distance_to_SNP_bp)
  )
}

# 8. Combine candidate gene results

candidates <- rbindlist(candidate_list)
nearest_genes <- rbindlist(nearest_list)
summary_table <- rbindlist(summary_list)

setorder(candidates, Chromosome,
         Lead_Position, Distance_to_SNP_bp)

# 9. Save output tables

fwrite(
  candidates,
  file.path(outdir, "Candidate_genes.tsv"),
  sep = "\t",
  na = "NA"
)

fwrite(
  nearest_genes,
  file.path(outdir, "Nearest_genes.tsv"),
  sep = "\t",
  na = "NA"
)

fwrite(
  summary_table,
  file.path(outdir, "Candidate_gene_summary.tsv"),
  sep = "\t",
  na = "NA"
)

print(summary_table)

cat("\nSignificant SNPs:", nrow(regions), "\n")
cat("Unique overlapping candidate genes:",
    uniqueN(candidates$Gene_ID), "\n")

cat("\nCandidate gene identification completed.\n")
