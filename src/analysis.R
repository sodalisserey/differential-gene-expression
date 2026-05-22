# Install and load required packages
### install BiocManager
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

### list of required packages
packages <- c("tximport", "readr", "tximportData", "DESeq2", "apeglm")

### install missing packages from Bioconductor
for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE))
    BiocManager::install(pkg)}

### load packages
library(tximport)
library(readr)
library(tximportData)
library(DESeq2)
library(apeglm)


# Import Salmon output and map transcripts to genes via tx2gene
### create data frame for samples (treated and control determined via NCBI Geo)
### GEO Publication Reference ID GSE116132, cross ref with NCBI SRA
samples <- data.frame(run = c("SRR7407805", "SRR7407806", "SRR7407807", 
                              "SRR7407832", "SRR7407833", "SRR7407834"))

samples$condition <- factor(rep(c("treated","control"), each = 3))

rownames(samples) <- samples$run # rownames are now unique IDs for each sample

### specify paths to Salmon output folders in format:
### "data/sample1_trimmed.fq.gz_quant/quant.sf"
files <- file.path("data", paste0(rownames(samples), "_trimmed.fq.gz_quant"), "quant.sf")
names(files) <- rownames(samples) # adds sample ID to each file path

### specify path to tx2gene file for transcript-to-gene mapping
tx2gene <- read_csv(file.path("tx2gene.gencode.v49.csv"), show_col_types = FALSE)

### finally import Salmon data using tximport(), using ignoreAfterBar to ignore |
txi <- tximport(files, type="salmon", tx2gene=tx2gene, ignoreAfterBar = TRUE)


# Construct DESeq2 dataset from txi and sample info
### create ddstxi dataset
ddstxi <- DESeqDataSetFromTximport(txi,
                                   colData = samples,
                                   design = ~ condition)


# Conduct differential gene analysis by fitting DESeq2 model
### fit DESeq2 model to ddstxi
dds <- DESeq(ddstxi)


# View and extract results
### check results: which group contrasts/comparisons are possible
resultsNames(dds) # "condition_treated_vs_control"

### generate results specifying contrast
res <- results(dds, name="condition_treated_vs_control", alpha = 0.05)


# Shrink log fold changes to reduce noise
### conduct log fold change shrinkage specifying contrast
resLFC <- lfcShrink(dds, coef="condition_treated_vs_control", type="apeglm")

summary(resLFC)

### define significant genes with padj < 0.05 and cleaning NA
sig_genes <- subset(resLFC, !is.na(log2FoldChange) & !is.na(padj) & padj > 0 & padj < 0.05)


# Save all R objects for next steps: further analysis and visualisation
save(dds, res, resLFC, sig_genes, file = "analysis_results.RData")



