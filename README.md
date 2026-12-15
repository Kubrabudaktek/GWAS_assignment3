# GWAS Analysis in African Soybean Using rMVP

## 1. Project Overview

This project was developed as part of Assignment 3
for the BVG-7003 course taught by Prof. Davoud Torkamaneh
at Université Laval.

The objective is to conduct a genome-wide association
study (GWAS) in African soybean using the rMVP package
and provide a reproducible, step-by-step analysis workflow.

Root dry weight ratio (RDW ratio) was selected as the
phenotypic trait for association analysis.

The workflow covers:

- Dataset preparation
- Genotype quality control
- Population structure and kinship analysis
- GWAS using GLM, MLM and FarmCPU
- Manhattan and QQ plot visualization
- Identification of significant SNPs
- Candidate gene identification (bonus)

## 2. Dataset Setup

The genotype and phenotype datasets used in this assignment
were obtained from the study published by Torkamaneh et al. (2020):

**Genome-wide association analyses reveal the genetic basis of
biomass accumulation under symbiotic nitrogen fixation
in African soybean.**

*Theoretical and Applied Genetics*, 133, 665-676.

- Publication: https://doi.org/10.1007/s00122-019-03499-7
- Genotype data: https://doi.org/10.6084/m9.figshare.8795081.v1
- Phenotype data: https://doi.org/10.6084/m9.figshare.8795084.v1

### 2.1. Included test data

A phenotype-specific subset was prepared by selecting RDWi/RDWf,
renamed RDW_ratio, and retaining accessions with available
genotype and phenotype information.

| Parameter | Original data | Test data |
|---|---:|---:|
| Genotype samples | 298 | 255 |
| Phenotypes | 9 | 1 |
| SNPs before QC | 78,453 | 78,453 |
| Chromosomes | 20 | 20 |

The test dataset contains:

- [Genotype file](data/test/RDW_ratio_genotype.hmp.txt)
- [Phenotype file](data/test/RDW_ratio_phenotype.txt)

The test data are derived from the cited datasets and provided
for the educational workflow required by Assignment 3.
The source metadata do not specify a general redistribution license.

### 2.2. Input file formats

The genotype file uses HapMap format, with SNP information
in the first 11 columns and accession IDs in subsequent columns.

The phenotype file contains two columns:

| Column | Description |
|---|---|
| Sample | Accession identifier |
| RDW_ratio | Root dry weight ratio |

Genotype and phenotype sample orders must be identical.

## 3. Tools and Environment Setup

### 3.1. Install R and RStudio

- R: https://cran.r-project.org/
- RStudio: https://posit.co/download/rstudio-desktop/

Verify the R installation:

    Rscript --version

RStudio is optional when running the scripts from the terminal.

If R packages must be compiled from source:

- Windows: install the appropriate Rtools version
  (https://cran.r-project.org/bin/windows/Rtools/).
- macOS: install Xcode Command Line Tools and a compatible
  GNU Fortran compiler if required
  (https://cran.r-project.org/bin/macosx/tools/).
- Linux: install the required compilers and system libraries.

The shell commands require Bash, curl and gzip.
Windows users can use Git Bash or WSL.

### 3.2. Clone the repository

    git clone https://github.com/Kubrabudaktek/GWAS_assignment3.git
    cd GWAS_assignment3

### 3.3. Install R packages

    Rscript scripts/00_install_packages.R

Required packages:

| Package | Purpose |
|---|---|
| rMVP | Genome-wide association analysis |
| data.table | Efficient data processing |
| ggplot2 | Data visualization |
| dplyr | Data manipulation |
| bigmemory | Memory-efficient genotype storage |

The software environment used for GWAS is recorded in
[sessionInfo.txt](results/GWAS/sessionInfo.txt).

## 4. Data Preprocessing

Run all commands from the repository root directory.

Create the required working directories:

    mkdir -p data/processed data/reference
    mkdir -p results/QC results/PCA results/kinship
    mkdir -p results/GWAS results/figures results/candidate_genes

### Step 1. Prepare test data

This step is optional because the prepared test data
are already included in the repository.

To regenerate the test data from the original datasets:

    mkdir -p data/raw
    curl -fL https://ndownloader.figshare.com/files/16115897 -o data/raw/African_SNPs.hmp.txt
    curl -fL https://ndownloader.figshare.com/files/16115900 -o data/raw/Phenotype_African.txt
    Rscript scripts/01_prepare_test_data.R

This script standardizes sample IDs, matches genotype and
phenotype records, removes missing phenotype observations
and generates unique chromosome-position SNP identifiers.

Users working with the included test data can skip Step 1.

### Step 2. Genotype quality control

    Rscript scripts/02_quality_control.R

Genotypes are converted into numerical allele dosages:

| Dosage | Meaning |
|---|---|
| 0 | Homozygous for allele 1 |
| 1 | Heterozygous |
| 2 | Homozygous for allele 2 |

Quality-control parameters:

| Parameter | Threshold |
|---|---|
| Minor allele frequency | MAF >= 0.05 |
| Maximum sample missingness | 10% |
| Maximum SNP missingness | 10% |
| Missing genotype handling | Modal genotype imputation |

Monomorphic and low-frequency SNPs are excluded.
No missing genotype calls were detected in the test dataset.
The original study performed genotype imputation using
BEAGLE v4.1 (Torkamaneh et al., 2020), which likely explains
the absence of missing calls.

Modal genotype imputation is retained in the workflow
to handle datasets containing missing genotypes.

#### Expected QC results

| Parameter | Result |
|---|---:|
| Accessions retained | 255 |
| SNPs before QC | 78,453 |
| Monomorphic SNPs | 12,961 |
| Total SNPs removed | 42,360 |
| SNPs after QC | 36,093 |
| SNP retention | 46.01% |
| Missing genotype calls after QC | 0 |

[Complete QC summary](results/QC/QC_summary.tsv)

### Step 3. Population structure and kinship

    Rscript scripts/03_PCA_kinship.R

PCA is performed on centered and scaled genotype dosages.
The first three principal components are retained as covariates.

A VanRaden genomic relationship matrix is calculated to
account for genetic relatedness among accessions.

| Principal component | Explained variance (%) |
|---|---:|
| PC1 | 12.32 |
| PC2 | 7.73 |
| PC3 | 5.29 |
| Total | 25.34 |

![PCA](results/figures/PCA_PC1_PC2.png)

The PCA plot indicates genetic structure within the soybean
panel, supporting the inclusion of population structure
covariates in GWAS.

[PC scree plot](results/figures/PCA_scree_plot.png) |
[Kinship heatmap](results/figures/Kinship_heatmap.png)

## 5. Running GWAS Analysis

### Step 4. Association mapping with rMVP

    Rscript scripts/04_run_GWAS.R

Three association models are used:

| Model | Population structure | Relatedness control |
|---|---|---|
| GLM | PC1-PC3 | No kinship matrix |
| MLM | PC1-PC3 | VanRaden kinship |
| FarmCPU | PC1-PC3 | Iterative pseudo-QTN modeling |

The genotype matrix is converted to a big.matrix object
before running the MVP function.

#### Loading and preparing data for rMVP

Load the required libraries and the processed genotype,
phenotype, SNP map, PCA covariates and kinship matrix:

    library(rMVP)
    library(data.table)
    library(bigmemory)

    geno <- readRDS("data/processed/RDW_ratio_genotype_QC.rds")
    pheno <- fread("data/processed/RDW_ratio_phenotype_QC.tsv")
    map <- fread("data/processed/RDW_ratio_SNP_map.tsv")
    covariates <- fread("data/processed/RDW_ratio_covariates.tsv")
    K <- readRDS("data/processed/RDW_ratio_kinship.rds")

Verify that sample and marker identifiers are in the same order:

    stopifnot(
      identical(colnames(geno), pheno$Sample),
      identical(colnames(geno), covariates$Sample),
      identical(colnames(geno), rownames(K)),
      identical(colnames(geno), colnames(K)),
      identical(rownames(geno), map$SNP),
      !anyNA(geno)
    )

Convert the input data into rMVP-compatible objects:

    geno_mvp <- as.big.matrix(geno, type = "char")
    phe_mvp <- as.data.frame(pheno)
    map_mvp <- as.data.frame(map)
    names(map_mvp) <- c("SNP", "Chr", "Pos", "A1", "A2")
    CV <- as.matrix(covariates[, .(PC1, PC2, PC3)])

The genotype matrix contains SNPs in rows and accessions
in columns, encoded as allele dosages (0, 1 or 2).
The phenotype contains sample identifiers and RDW ratio values.
The map contains SNP identifiers, chromosomes, positions
and alleles. CV contains the first three principal components.

#### Running the association models

Main rMVP implementation:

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
      threshold = 0.05,
      file.output = c("pmap", "log"),
      outpath = "results/GWAS"
    )

| Argument | Description |
|---|---|
| phe | Phenotype data and sample IDs |
| geno | Numerical genotype matrix |
| map | SNP IDs and genomic positions |
| K | Genomic relationship matrix |
| CV | PCA covariates |
| method | Association models |
| vc.method | Variance component estimation |
| ncpus | Number of CPU threads |
| maxLoop | Maximum FarmCPU iterations |
| threshold | Significance level |

Sample and marker ordering are verified before GWAS.

## 6. Visualization and Expected Results

### Step 5. Generate Manhattan and QQ plots

    Rscript scripts/05_visualization.R

The Bonferroni significance threshold is:

    0.05 / 36,093 = 1.3853e-6

#### Manhattan plots

**GLM**

![GLM Manhattan plot](results/figures/Manhattan_GLM.png)

**MLM**

![MLM Manhattan plot](results/figures/Manhattan_MLM.png)

**FarmCPU**

![FarmCPU Manhattan plot](results/figures/Manhattan_FarmCPU.png)

Each point represents a SNP.
The horizontal axis shows genomic position, and the vertical
axis shows -log10(P).
SNPs above the red Bonferroni threshold are significant.

#### QQ plot comparison

![QQ plot comparison](results/figures/QQ_model_comparison.png)

QQ plots compare observed and expected p-value distributions.
Deviation above the diagonal may reflect genuine associations
or statistical inflation. Deviation below the diagonal
indicates a more conservative distribution.

### Step 6. Multiple-testing correction

    Rscript scripts/06_FDR_correction.R RDW_ratio

Bonferroni and Benjamini-Hochberg FDR corrections are applied
separately to each GWAS model at a significance level of 0.05.

Invalid p-values are reported separately.

### Expected GWAS results

| Model | Lambda GC | Minimum P | Bonferroni SNPs | FDR SNPs |
|---|---:|---:|---:|---:|
| GLM | 1.0545 | 7.86e-8 | 1 | 1 |
| MLM | 1.0569 | 3.52e-7 | 1 | 1 |
| FarmCPU | 0.8316 | 2.16e-7 | 3 | 8 |

Four unique Bonferroni-significant SNPs and eight unique
FDR-significant SNPs were identified across the models.

## 7. Interpretation of Results

In the QQ plot, GLM and MLM follow the expected diagonal
over most of the distribution, with genomic inflation
factors of 1.0545 and 1.0569, respectively.

Their similar QQ curves suggest that the kinship matrix
provided limited additional correction beyond the three
principal components for this trait. However, this does
not demonstrate that population structure was fully controlled.

FarmCPU falls below the expected diagonal across much of
the distribution (lambda = 0.8316), indicating genomic
deflation and potentially conservative test statistics.
Its iterative inclusion of pseudo-QTNs may contribute
to this pattern (Liu et al., 2016).

Several markers show strong deviations in the upper tail,
indicating potential marker-trait associations.
SNPs identified exclusively by FarmCPU should be
interpreted with caution and independently validated.

FarmCPU generated invalid p-values for 12 markers,
which were excluded from significance assessment.

Horizontal steps in the QQ curves reflect identical or
nearly identical p-values, potentially associated with
similar genotype patterns among markers in linkage
disequilibrium.

### Significant SNPs

| SNP | Minimum FDR | Bonferroni significant |
|---|---:|---|
| Chr2_30198553 | 0.00284 | Yes |
| Chr19_39297090 | 0.00781 | Yes |
| Chr5_6903523 | 0.01324 | Yes |
| Chr18_44981200 | 0.01324 | Yes |
| Chr8_1935792 | 0.01869 | No |
| Chr17_16903711 | 0.02949 | No |
| Chr8_18400568 | 0.04028 | No |
| Chr18_27291584 | 0.04028 | No |

Chr2_30198553 was significant under FDR correction in all
three models. However, a GLM sensitivity analysis showed
that this association was sensitive to the two highest
phenotype values (see Limitations).

[Complete significant SNP results](results/GWAS/Significant_SNPs_combined.tsv)

## 8. Candidate Gene Identification (Bonus)

### Step 7. Download reference annotation

    bash scripts/07_download_reference.sh

Reference annotation: Williams 82, Wm82.a2.v1.
Source: SoyBase.

### Step 8. Linkage disequilibrium analysis

    Rscript scripts/08_LD_analysis.R

Regional LD is calculated using squared Pearson correlations
between allele dosages.

| Parameter | Value |
|---|---|
| Search window | +/- 2 Mb |
| High-LD threshold | r-squared > 0.7 |
| Lead SNPs | 8 FDR-significant SNPs |

Candidate intervals are defined by the outermost qualifying
markers, including the lead SNP.

![Regional LD](results/candidate_genes/LD_Chr18_44981200.png)

### Step 9. Identify overlapping genes

    Rscript scripts/09_candidate_genes.R

Candidate intervals are intersected with the GFF3 annotation.
A total of 180 unique overlapping genes were identified.

Selected genes of potential biological interest:

| Gene ID | Functional annotation | Evidence |
|---|---|---|
| Glyma.19G132300 | Response regulator 9 | Intragenic SNP |
| Glyma.08G227200 | Calcium/calmodulin-dependent kinase-like | Within candidate interval |
| Glyma.18G187000 | NAD(P)-binding Rossmann-fold protein | Within candidate interval |
| Glyma.02G178400 | DUF761 domain-containing protein | Nearest gene, outside interval |

Genes involved in signaling and metabolic processes may
provide hypotheses related to plant growth and symbiosis.

These positional candidates are not validated causal genes.

[Candidate regions](results/candidate_genes/Candidate_regions.tsv) |
[Candidate gene summary](results/candidate_genes/Candidate_gene_summary.tsv) |
[Complete candidate genes](results/candidate_genes/Candidate_genes.tsv) |
[Nearest genes](results/candidate_genes/Nearest_genes.tsv)

### Comparison with the original study

Torkamaneh et al. (2020) identified 25 QTLs for
symbiotic nitrogen fixation-related traits, including
15 associated with RDW ratio.

None of the published RDW ratio peak SNP coordinates
reported in Table 1 fell within the eight candidate
intervals identified in this analysis.

The chromosome 19 lead SNP (Chr19_39297090) was
approximately 642 kb from the published qtl_24 peak
(39,939,106 bp), associated with shoot dry weight
under inoculated and fertilized conditions.

However, this association involves a different phenotype,
and genomic proximity alone does not establish QTL identity.

Differences in sample selection, marker filtering,
population structure correction and statistical models
may contribute to the different GWAS results.

## 9. Reproducibility

### Run the complete workflow using the included test data

    Rscript scripts/00_install_packages.R &&
    Rscript scripts/02_quality_control.R &&
    Rscript scripts/03_PCA_kinship.R &&
    Rscript scripts/04_run_GWAS.R &&
    Rscript scripts/05_visualization.R &&
    Rscript scripts/06_FDR_correction.R RDW_ratio &&
    bash scripts/07_download_reference.sh &&
    Rscript scripts/08_LD_analysis.R &&
    Rscript scripts/09_candidate_genes.R

Step 1 is optional because the prepared test data are included.

### Repository organization

    GWAS_assignment3/
    |-- README.md
    |-- .gitignore
    |-- data/
    |   |-- test/
    |-- scripts/
    |-- results/
        |-- QC/
        |-- PCA/
        |-- kinship/
        |-- GWAS/
        |-- figures/
        |-- candidate_genes/

Only selected expected results are included in the repository.
Detailed intermediate files are regenerated by the scripts.

### Expected outputs

| Output | Expected value |
|---|---:|
| Accessions | 255 |
| SNPs after QC | 36,093 |
| Unique Bonferroni-significant SNPs | 4 |
| Unique FDR-significant SNPs | 8 |
| Overlapping candidate genes | 180 |

## 10. Limitations

RDW ratio was selected following an exploratory NDW analysis
that did not identify significant associations.

Multiple-testing correction was performed separately
for each model rather than jointly across models and traits.

The chromosome 18 candidate interval approached the LD search
window boundary. Its full extent may therefore remain unresolved.

Several significant SNPs had minor allele frequencies below
0.10. For example, Chr2_30198553 (MAF = 0.0784) was
supported by only 20 minor-allele homozygous accessions
out of 255.

Candidate genes require independent functional validation.
Small numerical differences may occur across software environments.

### Sensitivity to extreme phenotype values

A single-marker GLM sensitivity analysis was performed
for Chr2_30198553 using allele dosage and the original
three PCA covariates. The analysis was repeated after
excluding the two highest RDW ratio observations
(5.44 and 4.01), both belonging to the minor-allele
homozygous group.

| Parameter | Full dataset | Two highest values excluded |
|---|---:|---:|
| Sample size | 255 | 253 |
| Estimated allelic effect | 0.30644 | 0.11019 |
| Standard error | 0.05537 | 0.04145 |
| P-value | 7.86e-08 | 8.37e-03 |
| Bonferroni significant | Yes | No |

Excluding these two observations reduced the estimated
allelic effect by approximately 64% and resulted in the
loss of genome-wide significance under the original
Bonferroni threshold.

This finding indicates that the GLM association is
sensitive to extreme phenotype values and highlights
the importance of considering genotype group sizes
and phenotype distributions when interpreting GWAS results.

The observations were retained in the original GWAS
because extreme values do not necessarily represent
measurement errors. Sensitivity was assessed only for
the GLM association, not for MLM or FarmCPU.

#### Reproducing the sensitivity analysis

Run the following R code after data preprocessing
and PCA analysis, from the repository root:

    library(data.table)

    geno <- readRDS("data/processed/RDW_ratio_genotype_QC.rds")
    pheno <- fread("data/processed/RDW_ratio_phenotype_QC.tsv")
    pcs <- fread("data/processed/RDW_ratio_covariates.tsv")

    stopifnot(
      identical(colnames(geno), pheno$Sample),
      identical(colnames(geno), pcs$Sample)
    )

    dat <- data.frame(
      RDW_ratio = pheno$RDW_ratio,
      Dosage = as.numeric(geno["Chr2_30198553", ]),
      PC1 = pcs$PC1,
      PC2 = pcs$PC2,
      PC3 = pcs$PC3
    )

    extreme <- order(dat$RDW_ratio, decreasing = TRUE)[1:2]

    full <- lm(RDW_ratio ~ Dosage + PC1 + PC2 + PC3,
               data = dat)

    reduced <- lm(RDW_ratio ~ Dosage + PC1 + PC2 + PC3,
                  data = dat[-extreme, ])

    summary(full)$coefficients["Dosage", ]
    summary(reduced)$coefficients["Dosage", ]

The original Bonferroni threshold (0.05 / 36,093)
is retained for comparison. This exploratory analysis
does not modify the primary GWAS results.

## 11. References

1. Torkamaneh et al. (2020). Genome-wide association analyses
   reveal the genetic basis of biomass accumulation under
   symbiotic nitrogen fixation in African soybean.
   https://doi.org/10.1007/s00122-019-03499-7

2. Yin et al. (2021). rMVP: A Memory-efficient,
   Visualization-enhanced, and Parallel-accelerated Tool
   for Genome-wide Association Study.
   https://doi.org/10.1016/j.gpb.2020.10.007

3. Liu et al. (2016). Iterative Usage of Fixed and Random
   Effect Models for Powerful and Efficient Genome-Wide
   Association Studies.
   https://doi.org/10.1371/journal.pgen.1005767

4. VanRaden (2008). Efficient methods to compute genomic predictions.
   https://doi.org/10.3168/jds.2007-0980

5. Benjamini and Hochberg (1995). Controlling the false discovery rate.
   https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

6. SoyBase. Williams 82 reference genome annotation.
   https://data.soybase.org/Glycine/max/annotations/Wm82.gnm2.ann1.RVB6/
