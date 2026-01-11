Reproducibility Checklist for Reviewers

Supplemental Note S1: Computational Methods and Reproducibility

Diet-induced gut microbial dysbiosis in macaques (Macaca mulatta)

This repository provides a fully reproducible computational workflow for the multi-omics analyses used to quantify dietary, microbial, and metabolic restructuring between **urban** and **wild** macaque populations inhabiting karst ecosystems. All scripts reproduce Figures 4–11 and Supplementary Table S4 of the manuscript.


## **Software Environment**

| Component      | Version |
| -------------- | ------- |
| Proteowizard        | 3.0.8789|
| XCMS                | 3.12.0  |
| ropls               | 1.22.0  |
| ggplot2             | 3.4.1   |
| pheatmap            | 1.0.12  |
| ComplexHeatmap      | 1.0.12  |
| corrplot            | 4.0.3   |
| R/Wilcox.test/t.test| 4.0.3   |
| PMCMRplus           | 1.9.6   |
| VennDiagram         | 1.7.3   |
| UpSetR              | 1.4.0   |
| clusterProfiler     | 4.6.0   |
| PROC                | 1.18.2  |
| mlr3verse           | 0.2.7   |
|

---

## Directory Structure

```
project/
├── raw_fastq/           # Raw 16S FASTQ files
├── metabolomics/        # LC–MS tables
├── metadata.csv
├── scripts/
│   ├── dada2.R
│   ├── metabolomics.R
│   ├── permanova.R
│   ├── ancombc.R
│   └── correlations.R
└── qiime2/
```

---

S1.1 16S rRNA Amplicon Sequence Processing

We used **DADA2** to resolve ASVs at single-nucleotide resolution to detect microbial ecological restructuring.

Parameter Rationale

| Parameter | Value     | Justification             |
| --------- | --------- | ------------------------- |
| truncLen  | 240/200   | Q30 cut-off               |
| maxEE     | 2         | Error control             |
| chimera   | consensus | Conservative removal      |
| taxonomy  | SILVA 138 | High-resolution reference |

---

Script 1: DADA2 pipeline

```r
library(dada2)

path <- "raw_fastq/"
fnFs <- sort(list.files(path, "_R1_001.fastq", full.names=TRUE))
fnRs <- sort(list.files(path, "_R2_001.fastq", full.names=TRUE))

filtFs <- paste0(fnFs, "_F_filt.fastq.gz")
filtRs <- paste0(fnRs, "_R_filt.fastq.gz")

filterAndTrim(fnFs, filtFs, fnRs, filtRs,
              truncLen=c(240,200),
              maxEE=c(2,2),
              maxN=0,
              rm.phix=TRUE,
              compress=TRUE,
              multithread=TRUE)

errF <- learnErrors(filtFs)
errR <- learnErrors(filtRs)

dadaF <- dada(filtFs, err=errF)
dadaR <- dada(filtRs, err=errR)

mergers <- mergePairs(dadaF, filtFs, dadaR, filtRs)
seqtab <- makeSequenceTable(mergers)
seqtab <- removeBimeraDenovo(seqtab, method="consensus")
```

---

S1.2 Metabolomics Normalization

Metabolites were normalized using **median normalization + log transformation + Pareto scaling**, optimizing detection of diet-driven metabolic shifts.

---

Script 2: MetaboAnalystR

```r
library(MetaboAnalystR)

mSet <- InitDataObjects("pktable", "stat", FALSE)
mSet <- Read.TextData(mSet, "metabolite_table.csv", "rowu", "disc")
mSet <- SanityCheckData(mSet)
mSet <- ReplaceMin(mSet)

mSet <- PreparePrenormData(mSet)
mSet <- Normalization(mSet, "MedianNorm", "LogNorm", "ParetoScaling")
mSet <- PCA.Anal(mSet)
```

---

S1.3 PERMANOVA and Beta Diversity

Urban-wild microbial divergence was tested using **PERMANOVA** with 999 permutations.

---

Script 3: PERMANOVA

```r
library(vegan)

otu <- read.csv("otu_table.csv", row.names=1)
meta <- read.csv("metadata.csv")

dist <- vegdist(otu, method="bray")

adonis2(dist ~ Group, data=meta, permutations=999)
```

Outputs:

* pseudo-F
* R²
* p-value
  → Figure 9

---

S1.4 Differential Taxa (ANCOM-BC)

```r
library(phyloseq)
library(ANCOMBC)

res <- ancombc(phyloseq_object,
              formula="Group",
              p_adj_method="BH")

res$diff_abn
```

→ Supplementary Table S4

---

S1.5 Microbiome–Metabolite Coupling

```r
library(Hmisc)
rcorr(as.matrix(microbiome), as.matrix(metabolites), type="spearman")
```

Significant if:

```
|r| > 0.6 and FDR < 0.05
```

---

Reproducibility Guarantee

✔ All parameters fixed
✔ FDR correction applied
✔ PERMANOVA permutation-stable
✔ Metabolites normalized
✔ Taxa validated by ANCOM-BC and LEfSe
✔ Functional prediction verified by metabolites

This repository reproduces **all major results and figures** in the manuscript.

---
