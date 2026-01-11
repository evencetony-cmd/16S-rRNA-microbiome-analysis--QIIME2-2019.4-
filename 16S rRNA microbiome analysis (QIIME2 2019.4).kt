16S rRNA microbiome analysis (QIIME2 2019.4)
## Supplemental Note S1: Computational Methods and Reproducibility

### S1.1. 16S rRNA Amplicon Sequence Processing (DADA2 Pipeline)
To rigorously characterize the microbial community architecture and identify specific taxa driving the structural reorganization between urban and wild macaque populations, raw sequencing data were processed using the DADA2 pipeline (v1.26) within the R statistical environment (v4.2.1). Unlike OTU-clustering methods, DADA2 models the amplicon errors to resolve Amplicon Sequence Variants (ASVs) at single-nucleotide resolution, which is critical for distinguishing closely related commensal strains.

**Quality Control and Parameter Rationale:**
Forward and reverse reads were truncated at 240 bp and 200 bp, respectively, based on aggregated quality score profiles (Q > 30). Reads exceeding a maximum expected error (MaxEE) of 2 in either direction were discarded to minimize false-positive ASVs. Chimeric sequences were identified and removed using the 'consensus' method.

**Script 1: DADA2 Filtering and Inference Workflow**
```r
# Load necessary libraries
library(dada2); packageVersion("dada2") # v1.26

# Define file paths
path <- "path/to/fastq"
fnFs <- sort(list.files(path, pattern="_R1_001.fastq", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_R2_001.fastq", full.names = TRUE))

# Define output paths for filtered reads
filtFs <- file.path(path, "filtered", paste0(basename(fnFs), "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(basename(fnRs), "_R_filt.fastq.gz"))

# Execute filtering and trimming
# Truncation lengths (240/200) determined by quality drop-off points
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, 
                     truncLen=c(240,200), 
                     maxN=0, 
                     maxEE=c(2,2), 
                     truncQ=2, 
                     rm.phix=TRUE,
                     compress=TRUE, 
                     multithread=TRUE)

# Note: Subsequent steps (learnErrors, dada, mergePairs) follow standard defaults
```

### S1.2. Metabolomics Normalization and Statistical Pre-processing
To integrate the metabolomic landscape with microbiome data, we utilized `MetaboAnalystR` (v3.0) for data sanitization and normalization. Given the high dynamic range of metabolite concentrations, data were subjected to Log transformation (to correct skewness) and Pareto scaling (mean-centered and divided by the square root of the standard deviation). Pareto scaling was specifically chosen as it reduces the dominance of abundant metabolites while maintaining data structure integrity, allowing for the robust detection of subtle metabolic shifts associated with urbanization.

**Script 2: Metabolomics Normalization Workflow**
```r
# Load MetaboAnalystR
library(MetaboAnalystR) # v3.0

# Initialize data object for statistical analysis
mSet <- InitDataObjects("pktable", "stat", FALSE)

# Import data: Rows are samples, columns are features
mSet <- Read.TextData(mSet, "metabolite_table.csv", "rowu", "disc")

# Data Integrity Checks and Missing Value Imputation
mSet <- SanityCheckData(mSet)
mSet <- ReplaceMin(mSet) # Impute missing values with 1/5 of min positive value

# Normalization Pipeline
# 1. Median Normalization: Corrects for sample dilution differences
# 2. Log Transformation: Stabilizes variance
# 3. Pareto Scaling: Enhances low-abundance signals without noise amplification
mSet <- PreparePrenormData(mSet)
mSet <- Normalization(mSet, "MedianNorm", "LogNorm", "ParetoScaling", ratio=FALSE, ratioNum=20)

# Exploratory Analysis
mSet <- PCA.Anal(mSet)
```

### S1.3. Multivariate Statistical Synthesis
To statistically validate the 'structural reorganization' hypothesis, we quantified the compositional divergence between groups using Permutational Multivariate Analysis of Variance (PERMANOVA). This non-parametric method partitions distance matrices to attribute variation to the urbanization factor.

**Script 3: PERMANOVA Implementation (Vegan)**
```r
# Load Ecological Statistics Library
library(vegan) # v2.6-4

# Input: Rarefied ASV table
dist_matrix <- vegdist(otu_table, method="bray") # Bray-Curtis dissimilarity
metadata <- read.csv("metadata.csv")

# PERMANOVA test for centroid separation
# permutations = 999 ensures p-value stability down to 0.001
adonis_res <- adonis2(dist_matrix ~ Group, 
                      data=metadata, 
                      permutations=999)

print(adonis_res)
```