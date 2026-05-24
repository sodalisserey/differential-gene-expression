# Differential Gene Expression in Venetoclax Resistance

### _Description_
This repository contains an RNA-seq differential gene expression analysis workflow comparing parental cell lines to venetoclax-resistant cell lines. The aim of this analysis is to identify transcriptional changes associated with drug resistance and explore potential functional pathways involved in resistance mechanisms.

The raw sequencing data used in this analysis originates from publicly available RNA-seq datasets deposited in the NCBI Gene Expression Omnibus (GEO) under accession:
- GEO Series: GSE116132
- NCBI SRA accessions: SRR7407805 – SRR7407834

The workflow includes:
- QC and adapter trimming of raw reads
- Transcript-level quantification
- DESeq2 differential gene expression analysis
- Downstream visualisation
- Functional enrichment (over representation) analysis

### _Files_
#### ```raw_processing.sh```
Processes raw reads in FASTQ format by performing quality control via `FastQC` and adaptor trimming using `TrimGalore`.

#### ```quantification.sh```
Quantifies raw reads at transcript-level using `Salmon`. 

_Output: Quantifications stored in a directory named `quants` in the format `SAMPLE_NAME_trimmed.fq.gz_quant`._

#### ```src/install.R```
Performs a bulk-installation of `Bioconductor` and `CRAN` packages required for analysis.

#### ```src/analysis.R```
Imports `Salmon` quantification output and maps transcripts to genes using `tximport`. It then constructs a DESeq2 dataset and performs normalisation, low-count gene filtering and differential expression modelling.

_Output: `analysis_results.RData` containing DESeq2 results._

#### ```src/visualisation.R```
Loads `analysis_results.RData` and generates MA, volcano plots and heatmaps and chromosomal distribution barplots for top differentially expressed genes using packages including `ggplot2`, `enrichplot`, `pheatmap` and `patchwork` 

_Output: `visualisation_results.RData` containing processed DESeq2 results._

#### ```src/enrichment.R```
Loads `visualisation_results.RData` and performs gene over representation analysis (ORA) using `clusterProfiler`

### _Results_
DESeq2 Analysis <br>
<br>
<img width="1444" height="709" alt="result1" src="https://github.com/user-attachments/assets/810b9b4a-8aea-4032-aa48-68962818c4a5" />

Gene Over Representation Analysis <br>
<br>
<img width="1445" height="708" alt="result2" src="https://github.com/user-attachments/assets/6cd5c66a-8fbc-4d78-9b70-bbce500cc727" />

### _Further Work_
This workflow can be further extended to include:
- Hub gene and network analysis
- ML model construction to predict venetoclax resistance



