# Genome-Wide Association Study of Root Dry Weight Ratio in African Soybean

**Author:** Kübra Budak Tek  
**Institution:** Université Laval  
**Course:** BVG-7003  
**Assignment:** Assignment 3 – Genome-Wide Association Study  
**Date:** December 2026

---

## 1. Project Overview

This project presents a reproducible genome-wide association
study (GWAS) pipeline to investigate the genetic basis of
root dry weight ratio (RDW ratio) in African soybean
(*Glycine max*) using the R package rMVP.

The analysis includes genotype and phenotype preparation,
quality control, population structure analysis, kinship
estimation, association mapping, multiple-testing correction,
linkage disequilibrium analysis, and candidate gene identification.

Three GWAS models were evaluated:

- General Linear Model (GLM)
- Mixed Linear Model (MLM)
- Fixed and Random Model Circulating Probability
  Unification (FarmCPU)

### Objectives

1. Prepare and integrate genotype and phenotype datasets.
2. Apply genotype quality control and minor allele frequency filtering.
3. Evaluate population structure and genetic relatedness.
4. Identify significant marker–trait associations.
5. Compare GWAS models using Manhattan and QQ plots.
6. Identify potential candidate genes within LD-supported regions.

## 2. Dataset and Data Availability

The genotype and phenotype datasets originate from
Torkamaneh et al. (2020), who investigated the genetic
basis of biomass accumulation under symbiotic nitrogen
fixation in African soybean.

- [Original publication](https://doi.org/10.1007/s00122-019-03499-7)
- [Figshare data repository](https://figshare.com/projects/Genome-Wide_Association_Analyses_Reveal_the_Genetic_Basis_of_Symbiotic_Nitrogen_Fixation_in_African_Soybean/65885)

### Input files

| File | Description |
|---|---|
| African_SNPs.hmp.txt | Genotype data in HapMap format |
| Phenotype_African.txt | Phenotypic measurements |
| soybean_Wm82.a2.v1.gff3.gz | Soybean reference gene annotation |

The selected phenotype was `RDWi/RDWf`, renamed
`RDW_ratio` for downstream analysis.

An exploratory analysis of nodule dry weight (NDW) was
also performed but yielded no significant associations
under Bonferroni or BH-FDR correction. RDW ratio was
subsequently selected for the final workflow.

The results should therefore be interpreted as
exploratory rather than as a prespecified single-trait
confirmatory analysis.

Original and intermediate datasets are kept locally
pending confirmation of their redistribution terms.
The source datasets remain available through Figshare.

## 3. Software Requirements

The analysis was performed using R on macOS.

| Software / Package | Version |
|---|---|
| R | 4.5.0 |
| rMVP | 1.4.6 |
| data.table | 1.18.6.1 |
| ggplot2 | 4.0.3 |
| dplyr | 1.2.1 |
| bigmemory | 4.6.6 |

Detailed software information is provided in
[sessionInfo.txt](results/GWAS/sessionInfo.txt).

## 4. Repository Structure

    GWAS_assignment3/
    ├── data/
    │   ├── raw/
    │   ├── test/
    │   ├── processed/
    │   └── reference/
    ├── scripts/
    │   ├── 00_install_packages.R
    │   ├── 01_prepare_test_data.R
    │   ├── 02_quality_control.R
    │   ├── 03_PCA_kinship.R
    │   ├── 04_run_GWAS.R
    │   ├── 05_visualization.R
    │   ├── 06_download_reference.sh
    │   ├── 07_FDR_correction.R
    │   ├── 08_LD_analysis.R
    │   └── 09_candidate_genes.R
    ├── results/
    │   ├── QC/
    │   ├── PCA/
    │   ├── kinship/
    │   ├── GWAS/
    │   ├── figures/
    │   └── candidate_genes/
    ├── .gitignore
    └── README.md

The data directories contain local inputs and generated
intermediate files and may not be present in a fresh clone.

## 5. Running the Pipeline

Run all commands from the project root directory.

### Step 0. Install required packages

    Rscript scripts/00_install_packages.R

### Step 1. Prepare the input datasets

Create the required directories:

    mkdir -p data/raw data/test data/processed data/reference
    mkdir -p results/QC results/PCA results/kinship
    mkdir -p results/GWAS results/figures results/candidate_genes

Download the original genotype and phenotype datasets
from the Figshare project and place them in `data/raw/`
using the filenames specified in Section 2.

    Rscript scripts/01_prepare_test_data.R

Sample identifiers are standardized, genotype and
phenotype records are matched, and SNP identifiers
are converted to chromosome-position identifiers.

Accessions with missing RDW ratio measurements are excluded.

### Step 2. Genotype quality control

    Rscript scripts/02_quality_control.R

The following quality-control parameters were applied:

| Parameter | Threshold |
|---|---|
| Maximum sample missingness | 10% |
| Maximum SNP missingness | 10% |
| Minimum minor allele frequency (MAF) | 0.05 |
| Genotype encoding | 0, 1, 2 |
| Missing genotype handling | Modal genotype imputation, if required |

No genotype imputation was required for this dataset.

### Step 3. Population structure and kinship

    Rscript scripts/03_PCA_kinship.R

Principal component analysis (PCA) was performed on
centered and scaled genotype dosages.

The first three principal components were retained
as covariates for association mapping.

A VanRaden genomic relationship matrix was calculated
to account for genetic relatedness.

### Step 4. Genome-wide association analysis

    Rscript scripts/04_run_GWAS.R

| Model | Population structure | Kinship correction |
|---|---|---|
| GLM | PC1–PC3 | No |
| MLM | PC1–PC3 | Yes |
| FarmCPU | PC1–PC3 | Iterative pseudo-QTN modeling |

The models were implemented using rMVP.

Two CPU threads and a maximum of 10 FarmCPU iterations
were specified.

### Step 5. Visualization

    Rscript scripts/05_visualization.R

This step generates Manhattan plots, QQ plots,
model-comparison statistics, and significant SNP tables.

The Bonferroni significance threshold is calculated as:

    P = 0.05 / 36,093 = 1.3853e-6

### Step 6. Download reference annotation

    bash scripts/06_download_reference.sh

The reference annotation corresponds to Williams 82,
version Wm82.a2.v1, obtained from SoyBase.

### Step 7. Multiple-testing correction

    Rscript scripts/07_FDR_correction.R RDW_ratio

Two multiple-testing correction methods were applied:

- Bonferroni correction at alpha = 0.05.
- Benjamini-Hochberg false discovery rate (BH-FDR) at 0.05.

Non-finite or otherwise invalid p-values were reported
separately and were not treated as valid associations.

The total number of marker tests was retained for
multiple-testing correction.

### Step 8. Regional LD analysis

    Rscript scripts/08_LD_analysis.R

Regional linkage disequilibrium was estimated as
the squared Pearson correlation between SNP allele dosages.

Candidate genomic intervals were defined using:

- Search window: +/- 2 Mb around each significant SNP.
- LD threshold: r-squared > 0.7.
- Region boundaries: minimum and maximum positions of
  qualifying markers, including the lead SNP.

Genotype-group phenotype summaries were also generated.

### Step 9. Candidate gene identification

    Rscript scripts/09_candidate_genes.R

Candidate intervals were intersected with gene features
from the Wm82.a2.v1 reference annotation.

Genes overlapping each interval were extracted together
with their physical positions and functional annotations.

Nearest genes were reported separately, including genes
outside the LD-supported intervals.

## 6. Results

### 6.1. Dataset preparation and quality control

| Parameter | Result |
|---|---:|
| Original genotype records | 298 |
| Accessions with selected phenotype | 255 |
| Chromosomes | 20 |
| SNPs before QC | 78,453 |
| Monomorphic SNPs | 12,961 |
| Total SNPs removed | 42,360 |
| SNPs retained | 36,093 |
| SNP retention rate | 46.01% |
| Missing genotype calls after QC | 0 |
| Imputed genotypes | 0 |

Detailed results:
[QC summary](results/QC/QC_summary.tsv).

### 6.2. Population structure and kinship

The first three principal components explained
25.34% of total genotypic variance.

| Principal component | Explained variance (%) |
|---|---:|
| PC1 | 12.32 |
| PC2 | 7.73 |
| PC3 | 5.29 |
| Total | 25.34 |

The PCA results indicate genetic structure within the
African soybean panel, supporting the inclusion of
population structure covariates in GWAS.

#### PCA plot

![PCA plot](results/figures/PCA_PC1_PC2.png)

#### Scree plot

![Scree plot](results/figures/PCA_scree_plot.png)

#### Genomic kinship

![Kinship heatmap](results/figures/Kinship_heatmap.png)

### 6.3. GWAS model comparison

| Model | Lambda GC | Minimum P | Bonferroni SNPs | FDR SNPs |
|---|---:|---:|---:|---:|
| GLM | 1.0545 | 7.86e-8 | 1 | 1 |
| MLM | 1.0569 | 3.52e-7 | 1 | 1 |
| FarmCPU | 0.8316 | 2.16e-7 | 3 | 8 |

Four unique SNPs were significant after Bonferroni
correction, while eight unique SNPs were significant
after BH-FDR correction across the evaluated models.

GLM and MLM exhibited genomic inflation factors close
to one. FarmCPU showed genomic deflation and returned
invalid p-values for 12 of the 36,093 markers.

#### GLM Manhattan plot

![GLM Manhattan](results/figures/Manhattan_GLM.png)

#### MLM Manhattan plot

![MLM Manhattan](results/figures/Manhattan_MLM.png)

#### FarmCPU Manhattan plot

![FarmCPU Manhattan](results/figures/Manhattan_FarmCPU.png)

The horizontal significance line represents the
Bonferroni-corrected threshold.

#### QQ plot comparison

![QQ plots](results/figures/QQ_model_comparison.png)

### 6.4. Significant marker–trait associations

| SNP | Chr | Position (bp) | Minimum FDR | Bonferroni | FDR-significant models |
|---|---:|---:|---:|---|---|
| Chr2_30198553 | 2 | 30198553 | 0.00284 | Yes | GLM, MLM, FarmCPU |
| Chr19_39297090 | 19 | 39297090 | 0.00781 | Yes | FarmCPU |
| Chr5_6903523 | 5 | 6903523 | 0.01324 | Yes | FarmCPU |
| Chr18_44981200 | 18 | 44981200 | 0.01324 | Yes | FarmCPU |
| Chr8_1935792 | 8 | 1935792 | 0.01869 | No | FarmCPU |
| Chr17_16903711 | 17 | 16903711 | 0.02949 | No | FarmCPU |
| Chr8_18400568 | 8 | 18400568 | 0.04028 | No | FarmCPU |
| Chr18_27291584 | 18 | 27291584 | 0.04028 | No | FarmCPU |

Chr2_30198553 was the most consistent association,
remaining significant under BH-FDR correction in
all three GWAS models.

This agreement represents cross-model consistency,
not independent experimental validation.

Complete results:
[Significant SNPs](results/GWAS/Significant_SNPs_combined.tsv).

### 6.5. Regional LD and candidate genes

An initial LD analysis using a +/- 1 Mb search window
identified 103 overlapping genes.

Expanding the search window to +/- 2 Mb increased the
number to 180 unique overlapping genes.

| Lead SNP | Additional high-LD SNPs | Overlapping genes |
|---|---:|---:|
| Chr2_30198553 | 0 | 0 |
| Chr19_39297090 | 0 | 1 |
| Chr5_6903523 | 1 | 3 |
| Chr18_44981200 | 54 | 110 |
| Chr8_1935792 | 2 | 6 |
| Chr17_16903711 | 0 | 0 |
| Chr8_18400568 | 17 | 60 |
| Chr18_27291584 | 0 | 0 |
| Total | | 180 |

#### Regional LD around Chr18_44981200

![Chromosome 18 LD](results/candidate_genes/LD_Chr18_44981200.png)

#### Regional LD around Chr8_18400568

![Chromosome 8 LD](results/candidate_genes/LD_Chr8_18400568.png)

### 6.6. Selected candidate genes

| Gene ID | Associated SNP | Functional annotation | Distance (bp) | Evidence |
|---|---|---|---:|---|
| Glyma.19G132300 | Chr19_39297090 | Response regulator 9 | 0 | Intragenic |
| Glyma.08G227200 | Chr8_18400568 | Calcium/calmodulin-dependent protein kinase-like | 93802 | Within LD interval |
| Glyma.02G178400 | Chr2_30198553 | DUF761 domain-containing protein | 15947 | Nearest gene, outside LD interval |
| Glyma.18G187000 | Chr18_44981200 | NAD(P)-binding Rossmann-fold protein | 241 | Within LD interval |
| Glyma.05G068200 | Chr5_6903523 | Uncharacterized protein | 0 | Intragenic |

Glyma.19G132300 and Glyma.08G227200 are of particular
biological interest because their predicted functions
are associated with signaling mechanisms that may be
relevant to plant growth and symbiosis.

These genes represent hypotheses for further investigation,
not experimentally validated causal genes.

Full candidate gene results:

- [Candidate regions](results/candidate_genes/Candidate_regions.tsv)
- [Candidate gene summary](results/candidate_genes/Candidate_gene_summary.tsv)
- [Candidate genes](results/candidate_genes/Candidate_genes.tsv)
- [Nearest genes](results/candidate_genes/Nearest_genes.tsv)

## 7. Discussion and Limitations

This analysis identified eight unique SNPs associated
with RDW ratio under model-specific BH-FDR correction.

The consistency of Chr2_30198553 across the three models
supports its prioritization for further investigation.

Candidate gene identification revealed several genes
with predicted functions related to signaling,
transcriptional regulation, and metabolism.

However, the following limitations should be considered:

- Trait selection followed an exploratory NDW analysis.
- Multiple-testing correction was performed separately
  for each GWAS model, not jointly across all models
  and explored phenotypes.
- Only 255 accessions were included in the final analysis.
- FarmCPU generated 12 invalid p-values whose numerical
  cause was not fully investigated.
- The chromosome 18 interval approached the +/- 2 Mb
  search boundary, so its full LD extent may be unresolved.
- Singleton intervals indicate that no additional
  qualifying high-LD marker was detected, rather than
  proof that the actual LD region is one base pair long.
- Genes located within LD-supported intervals are
  positional candidates and require functional validation.
- Differences in marker filtering, population structure
  correction, and model settings may explain differences
  from the original published GWAS.

## 8. Conclusion

A reproducible GWAS workflow was developed for RDW ratio
in African soybean using rMVP.

After quality control, 36,093 SNPs and 255 accessions
were retained for association analysis.

Four unique Bonferroni-significant SNPs and eight unique
BH-FDR-significant SNPs were identified. Regional LD
analysis and reference genome annotation identified
180 overlapping genes for further investigation.

These results provide a foundation for investigating
the genetic basis of root biomass-related traits
in soybean.

## 9. Expected Results and Reproducibility

A successful run using the same input datasets and
software versions should produce approximately the
following results:

| Output | Expected result |
|---|---:|
| Retained accessions | 255 |
| Retained SNPs | 36,093 |
| Bonferroni-significant unique SNPs | 4 |
| BH-FDR-significant unique SNPs | 8 |
| Unique overlapping candidate genes | 180 |

Small numerical differences may occur across R versions,
operating systems, and package versions.

## 10. References

1. Torkamaneh, D., et al. (2020). Genome-wide association
   analyses reveal the genetic basis of biomass
   accumulation under symbiotic nitrogen fixation
   in African soybean. Theoretical and Applied Genetics,
   133, 665–676.
   https://doi.org/10.1007/s00122-019-03499-7

2. Yin, L., et al. (2021). rMVP: A Memory-efficient,
   Visualization-enhanced, and Parallel-accelerated Tool
   for Genome-wide Association Study. Genomics,
   Proteomics & Bioinformatics, 19, 619–628.
   https://doi.org/10.1016/j.gpb.2020.10.007

3. Liu, X., et al. (2016). Iterative Usage of Fixed and
   Random Effect Models for Powerful and Efficient
   Genome-Wide Association Studies. PLOS Genetics.
   https://doi.org/10.1371/journal.pgen.1005767

4. VanRaden, P. M. (2008). Efficient methods to compute
   genomic predictions. Journal of Dairy Science.
   https://doi.org/10.3168/jds.2007-0980

5. Benjamini, Y., & Hochberg, Y. (1995). Controlling the
   false discovery rate: a practical and powerful
   approach to multiple testing.
   https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

6. SoyBase. Williams 82 reference gene annotation.
   [Wm82.gnm2.ann1.RVB6](https://data.soybase.org/Glycine/max/annotations/Wm82.gnm2.ann1.RVB6/)

## Acknowledgements

The original genotype and phenotype datasets were
generated by Torkamaneh et al. (2020).

This repository was developed for educational purposes
as part of the BVG-7003 course at Université Laval.

Third-party datasets and reference annotations remain
subject to their original licensing terms.
EOFcd ~/Desktop/GWAS_assignment3

cp README.md ~/Desktop/GWAS_README_backup.md

cat > README.md <<'EOF'
# Genome-Wide Association Study of Root Dry Weight Ratio in African Soybean

**Author:** Kübra Budak Tek  
**Institution:** Université Laval  
**Course:** BVG-7003  
**Assignment:** Assignment 3 – Genome-Wide Association Study  
**Date:** December 2026

---

## 1. Project Overview

This project presents a reproducible genome-wide association
study (GWAS) pipeline to investigate the genetic basis of
root dry weight ratio (RDW ratio) in African soybean
(*Glycine max*) using the R package rMVP.

The analysis includes genotype and phenotype preparation,
quality control, population structure analysis, kinship
estimation, association mapping, multiple-testing correction,
linkage disequilibrium analysis, and candidate gene identification.

Three GWAS models were evaluated:

- General Linear Model (GLM)
- Mixed Linear Model (MLM)
- Fixed and Random Model Circulating Probability
  Unification (FarmCPU)

### Objectives

1. Prepare and integrate genotype and phenotype datasets.
2. Apply genotype quality control and minor allele frequency filtering.
3. Evaluate population structure and genetic relatedness.
4. Identify significant marker–trait associations.
5. Compare GWAS models using Manhattan and QQ plots.
6. Identify potential candidate genes within LD-supported regions.

## 2. Dataset and Data Availability

The genotype and phenotype datasets originate from
Torkamaneh et al. (2020), who investigated the genetic
basis of biomass accumulation under symbiotic nitrogen
fixation in African soybean.

- [Original publication](https://doi.org/10.1007/s00122-019-03499-7)
- [Figshare data repository](https://figshare.com/projects/Genome-Wide_Association_Analyses_Reveal_the_Genetic_Basis_of_Symbiotic_Nitrogen_Fixation_in_African_Soybean/65885)

### Input files

| File | Description |
|---|---|
| African_SNPs.hmp.txt | Genotype data in HapMap format |
| Phenotype_African.txt | Phenotypic measurements |
| soybean_Wm82.a2.v1.gff3.gz | Soybean reference gene annotation |

The selected phenotype was `RDWi/RDWf`, renamed
`RDW_ratio` for downstream analysis.

An exploratory analysis of nodule dry weight (NDW) was
also performed but yielded no significant associations
under Bonferroni or BH-FDR correction. RDW ratio was
subsequently selected for the final workflow.

The results should therefore be interpreted as
exploratory rather than as a prespecified single-trait
confirmatory analysis.

Original and intermediate datasets are kept locally
pending confirmation of their redistribution terms.
The source datasets remain available through Figshare.

## 3. Software Requirements

The analysis was performed using R on macOS.

| Software / Package | Version |
|---|---|
| R | 4.5.0 |
| rMVP | 1.4.6 |
| data.table | 1.18.6.1 |
| ggplot2 | 4.0.3 |
| dplyr | 1.2.1 |
| bigmemory | 4.6.6 |

Detailed software information is provided in
[sessionInfo.txt](results/GWAS/sessionInfo.txt).

## 4. Repository Structure

    GWAS_assignment3/
    ├── data/
    │   ├── raw/
    │   ├── test/
    │   ├── processed/
    │   └── reference/
    ├── scripts/
    │   ├── 00_install_packages.R
    │   ├── 01_prepare_test_data.R
    │   ├── 02_quality_control.R
    │   ├── 03_PCA_kinship.R
    │   ├── 04_run_GWAS.R
    │   ├── 05_visualization.R
    │   ├── 06_download_reference.sh
    │   ├── 07_FDR_correction.R
    │   ├── 08_LD_analysis.R
    │   └── 09_candidate_genes.R
    ├── results/
    │   ├── QC/
    │   ├── PCA/
    │   ├── kinship/
    │   ├── GWAS/
    │   ├── figures/
    │   └── candidate_genes/
    ├── .gitignore
    └── README.md

The data directories contain local inputs and generated
intermediate files and may not be present in a fresh clone.

## 5. Running the Pipeline

Run all commands from the project root directory.

### Step 0. Install required packages

    Rscript scripts/00_install_packages.R

### Step 1. Prepare the input datasets

Create the required directories:

    mkdir -p data/raw data/test data/processed data/reference
    mkdir -p results/QC results/PCA results/kinship
    mkdir -p results/GWAS results/figures results/candidate_genes

Download the original genotype and phenotype datasets
from the Figshare project and place them in `data/raw/`
using the filenames specified in Section 2.

    Rscript scripts/01_prepare_test_data.R

Sample identifiers are standardized, genotype and
phenotype records are matched, and SNP identifiers
are converted to chromosome-position identifiers.

Accessions with missing RDW ratio measurements are excluded.

### Step 2. Genotype quality control

    Rscript scripts/02_quality_control.R

The following quality-control parameters were applied:

| Parameter | Threshold |
|---|---|
| Maximum sample missingness | 10% |
| Maximum SNP missingness | 10% |
| Minimum minor allele frequency (MAF) | 0.05 |
| Genotype encoding | 0, 1, 2 |
| Missing genotype handling | Modal genotype imputation, if required |

No genotype imputation was required for this dataset.

### Step 3. Population structure and kinship

    Rscript scripts/03_PCA_kinship.R

Principal component analysis (PCA) was performed on
centered and scaled genotype dosages.

The first three principal components were retained
as covariates for association mapping.

A VanRaden genomic relationship matrix was calculated
to account for genetic relatedness.

### Step 4. Genome-wide association analysis

    Rscript scripts/04_run_GWAS.R

| Model | Population structure | Kinship correction |
|---|---|---|
| GLM | PC1–PC3 | No |
| MLM | PC1–PC3 | Yes |
| FarmCPU | PC1–PC3 | Iterative pseudo-QTN modeling |

The models were implemented using rMVP.

Two CPU threads and a maximum of 10 FarmCPU iterations
were specified.

### Step 5. Visualization

    Rscript scripts/05_visualization.R

This step generates Manhattan plots, QQ plots,
model-comparison statistics, and significant SNP tables.

The Bonferroni significance threshold is calculated as:

    P = 0.05 / 36,093 = 1.3853e-6

### Step 6. Download reference annotation

    bash scripts/06_download_reference.sh

The reference annotation corresponds to Williams 82,
version Wm82.a2.v1, obtained from SoyBase.

### Step 7. Multiple-testing correction

    Rscript scripts/07_FDR_correction.R RDW_ratio

Two multiple-testing correction methods were applied:

- Bonferroni correction at alpha = 0.05.
- Benjamini-Hochberg false discovery rate (BH-FDR) at 0.05.

Non-finite or otherwise invalid p-values were reported
separately and were not treated as valid associations.

The total number of marker tests was retained for
multiple-testing correction.

### Step 8. Regional LD analysis

    Rscript scripts/08_LD_analysis.R

Regional linkage disequilibrium was estimated as
the squared Pearson correlation between SNP allele dosages.

Candidate genomic intervals were defined using:

- Search window: +/- 2 Mb around each significant SNP.
- LD threshold: r-squared > 0.7.
- Region boundaries: minimum and maximum positions of
  qualifying markers, including the lead SNP.

Genotype-group phenotype summaries were also generated.

### Step 9. Candidate gene identification

    Rscript scripts/09_candidate_genes.R

Candidate intervals were intersected with gene features
from the Wm82.a2.v1 reference annotation.

Genes overlapping each interval were extracted together
with their physical positions and functional annotations.

Nearest genes were reported separately, including genes
outside the LD-supported intervals.

## 6. Results

### 6.1. Dataset preparation and quality control

| Parameter | Result |
|---|---:|
| Original genotype records | 298 |
| Accessions with selected phenotype | 255 |
| Chromosomes | 20 |
| SNPs before QC | 78,453 |
| Monomorphic SNPs | 12,961 |
| Total SNPs removed | 42,360 |
| SNPs retained | 36,093 |
| SNP retention rate | 46.01% |
| Missing genotype calls after QC | 0 |
| Imputed genotypes | 0 |

Detailed results:
[QC summary](results/QC/QC_summary.tsv).

### 6.2. Population structure and kinship

The first three principal components explained
25.34% of total genotypic variance.

| Principal component | Explained variance (%) |
|---|---:|
| PC1 | 12.32 |
| PC2 | 7.73 |
| PC3 | 5.29 |
| Total | 25.34 |

The PCA results indicate genetic structure within the
African soybean panel, supporting the inclusion of
population structure covariates in GWAS.

#### PCA plot

![PCA plot](results/figures/PCA_PC1_PC2.png)

#### Scree plot

![Scree plot](results/figures/PCA_scree_plot.png)

#### Genomic kinship

![Kinship heatmap](results/figures/Kinship_heatmap.png)

### 6.3. GWAS model comparison

| Model | Lambda GC | Minimum P | Bonferroni SNPs | FDR SNPs |
|---|---:|---:|---:|---:|
| GLM | 1.0545 | 7.86e-8 | 1 | 1 |
| MLM | 1.0569 | 3.52e-7 | 1 | 1 |
| FarmCPU | 0.8316 | 2.16e-7 | 3 | 8 |

Four unique SNPs were significant after Bonferroni
correction, while eight unique SNPs were significant
after BH-FDR correction across the evaluated models.

GLM and MLM exhibited genomic inflation factors close
to one. FarmCPU showed genomic deflation and returned
invalid p-values for 12 of the 36,093 markers.

#### GLM Manhattan plot

![GLM Manhattan](results/figures/Manhattan_GLM.png)

#### MLM Manhattan plot

![MLM Manhattan](results/figures/Manhattan_MLM.png)

#### FarmCPU Manhattan plot

![FarmCPU Manhattan](results/figures/Manhattan_FarmCPU.png)

The horizontal significance line represents the
Bonferroni-corrected threshold.

#### QQ plot comparison

![QQ plots](results/figures/QQ_model_comparison.png)

### 6.4. Significant marker–trait associations

| SNP | Chr | Position (bp) | Minimum FDR | Bonferroni | FDR-significant models |
|---|---:|---:|---:|---|---|
| Chr2_30198553 | 2 | 30198553 | 0.00284 | Yes | GLM, MLM, FarmCPU |
| Chr19_39297090 | 19 | 39297090 | 0.00781 | Yes | FarmCPU |
| Chr5_6903523 | 5 | 6903523 | 0.01324 | Yes | FarmCPU |
| Chr18_44981200 | 18 | 44981200 | 0.01324 | Yes | FarmCPU |
| Chr8_1935792 | 8 | 1935792 | 0.01869 | No | FarmCPU |
| Chr17_16903711 | 17 | 16903711 | 0.02949 | No | FarmCPU |
| Chr8_18400568 | 8 | 18400568 | 0.04028 | No | FarmCPU |
| Chr18_27291584 | 18 | 27291584 | 0.04028 | No | FarmCPU |

Chr2_30198553 was the most consistent association,
remaining significant under BH-FDR correction in
all three GWAS models.

This agreement represents cross-model consistency,
not independent experimental validation.

Complete results:
[Significant SNPs](results/GWAS/Significant_SNPs_combined.tsv).

### 6.5. Regional LD and candidate genes

An initial LD analysis using a +/- 1 Mb search window
identified 103 overlapping genes.

Expanding the search window to +/- 2 Mb increased the
number to 180 unique overlapping genes.

| Lead SNP | Additional high-LD SNPs | Overlapping genes |
|---|---:|---:|
| Chr2_30198553 | 0 | 0 |
| Chr19_39297090 | 0 | 1 |
| Chr5_6903523 | 1 | 3 |
| Chr18_44981200 | 54 | 110 |
| Chr8_1935792 | 2 | 6 |
| Chr17_16903711 | 0 | 0 |
| Chr8_18400568 | 17 | 60 |
| Chr18_27291584 | 0 | 0 |
| Total | | 180 |

#### Regional LD around Chr18_44981200

![Chromosome 18 LD](results/candidate_genes/LD_Chr18_44981200.png)

#### Regional LD around Chr8_18400568

![Chromosome 8 LD](results/candidate_genes/LD_Chr8_18400568.png)

### 6.6. Selected candidate genes

| Gene ID | Associated SNP | Functional annotation | Distance (bp) | Evidence |
|---|---|---|---:|---|
| Glyma.19G132300 | Chr19_39297090 | Response regulator 9 | 0 | Intragenic |
| Glyma.08G227200 | Chr8_18400568 | Calcium/calmodulin-dependent protein kinase-like | 93802 | Within LD interval |
| Glyma.02G178400 | Chr2_30198553 | DUF761 domain-containing protein | 15947 | Nearest gene, outside LD interval |
| Glyma.18G187000 | Chr18_44981200 | NAD(P)-binding Rossmann-fold protein | 241 | Within LD interval |
| Glyma.05G068200 | Chr5_6903523 | Uncharacterized protein | 0 | Intragenic |

Glyma.19G132300 and Glyma.08G227200 are of particular
biological interest because their predicted functions
are associated with signaling mechanisms that may be
relevant to plant growth and symbiosis.

These genes represent hypotheses for further investigation,
not experimentally validated causal genes.

Full candidate gene results:

- [Candidate regions](results/candidate_genes/Candidate_regions.tsv)
- [Candidate gene summary](results/candidate_genes/Candidate_gene_summary.tsv)
- [Candidate genes](results/candidate_genes/Candidate_genes.tsv)
- [Nearest genes](results/candidate_genes/Nearest_genes.tsv)

## 7. Discussion and Limitations

This analysis identified eight unique SNPs associated
with RDW ratio under model-specific BH-FDR correction.

The consistency of Chr2_30198553 across the three models
supports its prioritization for further investigation.

Candidate gene identification revealed several genes
with predicted functions related to signaling,
transcriptional regulation, and metabolism.

However, the following limitations should be considered:

- Trait selection followed an exploratory NDW analysis.
- Multiple-testing correction was performed separately
  for each GWAS model, not jointly across all models
  and explored phenotypes.
- Only 255 accessions were included in the final analysis.
- FarmCPU generated 12 invalid p-values whose numerical
  cause was not fully investigated.
- The chromosome 18 interval approached the +/- 2 Mb
  search boundary, so its full LD extent may be unresolved.
- Singleton intervals indicate that no additional
  qualifying high-LD marker was detected, rather than
  proof that the actual LD region is one base pair long.
- Genes located within LD-supported intervals are
  positional candidates and require functional validation.
- Differences in marker filtering, population structure
  correction, and model settings may explain differences
  from the original published GWAS.

## 8. Conclusion

A reproducible GWAS workflow was developed for RDW ratio
in African soybean using rMVP.

After quality control, 36,093 SNPs and 255 accessions
were retained for association analysis.

Four unique Bonferroni-significant SNPs and eight unique
BH-FDR-significant SNPs were identified. Regional LD
analysis and reference genome annotation identified
180 overlapping genes for further investigation.

These results provide a foundation for investigating
the genetic basis of root biomass-related traits
in soybean.

## 9. Expected Results and Reproducibility

A successful run using the same input datasets and
software versions should produce approximately the
following results:

| Output | Expected result |
|---|---:|
| Retained accessions | 255 |
| Retained SNPs | 36,093 |
| Bonferroni-significant unique SNPs | 4 |
| BH-FDR-significant unique SNPs | 8 |
| Unique overlapping candidate genes | 180 |

Small numerical differences may occur across R versions,
operating systems, and package versions.

## 10. References

1. Torkamaneh, D., et al. (2020). Genome-wide association
   analyses reveal the genetic basis of biomass
   accumulation under symbiotic nitrogen fixation
   in African soybean. Theoretical and Applied Genetics,
   133, 665–676.
   https://doi.org/10.1007/s00122-019-03499-7

2. Yin, L., et al. (2021). rMVP: A Memory-efficient,
   Visualization-enhanced, and Parallel-accelerated Tool
   for Genome-wide Association Study. Genomics,
   Proteomics & Bioinformatics, 19, 619–628.
   https://doi.org/10.1016/j.gpb.2020.10.007

3. Liu, X., et al. (2016). Iterative Usage of Fixed and
   Random Effect Models for Powerful and Efficient
   Genome-Wide Association Studies. PLOS Genetics.
   https://doi.org/10.1371/journal.pgen.1005767

4. VanRaden, P. M. (2008). Efficient methods to compute
   genomic predictions. Journal of Dairy Science.
   https://doi.org/10.3168/jds.2007-0980

5. Benjamini, Y., & Hochberg, Y. (1995). Controlling the
   false discovery rate: a practical and powerful
   approach to multiple testing.
   https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

6. SoyBase. Williams 82 reference gene annotation.
   [Wm82.gnm2.ann1.RVB6](https://data.soybase.org/Glycine/max/annotations/Wm82.gnm2.ann1.RVB6/)

## Acknowledgements

The original genotype and phenotype datasets were
generated by Torkamaneh et al. (2020).

This repository was developed for educational purposes
as part of the BVG-7003 course at Université Laval.

Third-party datasets and reference annotations remain
subject to their original licensing terms.
