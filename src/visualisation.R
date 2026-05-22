# Install and load required packages
### list of required packages
bioc_packages <- c("AnnotationDbi", "org.Hs.eg.db", "clusterProfiler", 
                   "enrichplot", "TxDb.Hsapiens.UCSC.hg19.knownGene")
cran_packages <- c("ggplot2", "pheatmap", "stringr", "dplyr", "patchwork")

### install missing packages from Bioconductor
for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE))
    BiocManager::install(pkg)}

for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE))
    install.packages(pkg)}

### load packages
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(AnnotationHub)
library(clusterProfiler)
library(enrichplot)
library(DESeq2)

library(ggplot2)
library(pheatmap)
library(stringr)
library(dplyr)
library(patchwork)


# Load saved analysis results
load("analysis_results.RData")


# Visualise shrunken log_2 fold changes via MA plot
plotMA(resLFC, ylim=c(-2,2),
       xlab = "Mean of Normalised Counts",
       ylab = expression(bold(~Log[2]~Fold~Change)),
       font.lab = 2,
       colNonSig = "#c5cfa0ff",  
       colSig = "coral4")


# Process DESeq2 results
### Define sig_genes
sig <- resLFC %>%
  as.data.frame() %>%
  filter(!is.na(log2FoldChange) & !is.na(padj) & padj > 0 & padj < 0.05)

nrow(sig) # confirm number of sig genes is 5285

### add gene symbol column
sig$ensembl <- gsub("\\.\\d+$", "", rownames(sig))

gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = sig$ensembl,
                       column = "SYMBOL",
                       keytype = "ENSEMBL",
                       multiVals = "first") # if multiples match, take first

sig$symbol <- gene_symbols

### define degs (sig genes with |LFC| > 1)
deg <- sig %>%
  filter(abs(log2FoldChange) > 1) # padj = FDR corrected values


# Volcano plot
### set plotting parameters
par(mar = c(5,5,5,5), cex = 1.0, cex.main = 1.4, cex.axis = 1.4, cex.lab = 1.4)

### pick top 15 by smallest padj (highest -log10(padj))
top15_sig <- head(sig_genes[order(sig_genes$padj), ], 15)

### make plot
with(resLFC, plot(
  log2FoldChange, -log10(padj),
  pch = 19, col = "#c5cfa0ff",
  xlab = expression(bold(~Log[2]~Fold~Change)),
  ylab = expression(bold(~-Log[10]~Adjusted~P~Value)),
  ylim = c(0, 215)))

### highlight significant DEGs
with(sig_genes[abs(sig_genes$log2FoldChange) > 2, ],
     points(log2FoldChange, -log10(padj), pch = 19, col = "coral4"))

abline(v = 0, col = "gray10", lty = 3, lwd = 1.0)
abline(h = -log10(max(resLFC$pvalue[resLFC$padj < 0.05], na.rm = TRUE)), 
       col = "gray25", lty = 3, lwd =2)

### label top 15 most significant genes (highest y)
text(x = top15_sig$log2FoldChange, y = -log10(top15_sig$padj),
     labels = top15_sig$symbol, col = "black", cex = 1.0, pos = 2)


# Heatmap
### get top 20 DEGs ordered by LFC
### filter only for genes that mapped (important caveat to mention in results!)
filtered <- deg[!is.na(deg$symbol), ]

top20_deg <- head(filtered[order(abs(filtered$log2FoldChange), decreasing = TRUE), ], 20)
top20_deg_ids <- rownames(top20_deg)

### convert DESeq2 data to matrix
ntd <- normTransform(dds)
top_mat <- assay(ntd)[top20_deg_ids, ]
top_mat_centered <- t(scale(t(top_mat), center = TRUE, scale = FALSE))
rownames(top_mat_centered) <- top20_deg$symbol

pheatmap(top_mat_centered,
         cluster_rows = TRUE, cluster_cols = TRUE,
         show_rownames = TRUE, show_colnames = TRUE,
         color = colorRampPalette(c("#8fa14aff", "white", "coral4"))(50),
         border_color = NA)


# Chromosome bar plot
### create reference of hg19 human genome
txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene

### map to Entrez
deg$entrez <- mapIds(org.Hs.eg.db,
                     keys = deg$ensembl,
                     column = "ENTREZID",
                     keytype = "ENSEMBL",
                     multiVals = "first")

### get gene coordinates
coords <- genes(txdb, filter = list(gene_id = deg$entrez), single.strand.genes.only = FALSE)

### extract chromosome for each gene
chromosome <- sapply(coords, function(x) as.character(unique(seqnames(x))))

### match back to  DEG table
deg$chromosome <- chromosome[match(deg$entrez, names(coords))]

### collapse list for chromosomes (some genes map to several loci)
deg$chromosome <- sapply(deg$chromosome, function(x) paste(x, collapse = ";")) 

### create another column for main chromosome
deg$chromosome_main <- sub(";.*", "", deg$chromosome)

### clean and get rid of symbols
deg$chromosome_main <- sapply(deg$chromosome, function(x) {
  if (is.na(x)) return(NA)
  first_part <- strsplit(x, ";")[[1]][1]
  gsub("(_.*)?", "", first_part)
})

### filter for down and up regulated genes
down_deg <- deg %>%
  filter(deg$log2FoldChange < -1)

up_deg <- deg %>%
  filter(deg$log2FoldChange > 1)

### create dfs with chromosome number
down_chrom_counts <- table(down_deg$chromosome_main)
down_chrom_df <- as.data.frame(down_chrom_counts)
colnames(down_chrom_df) <- c("chromosome", "count")

up_chrom_counts <- table(up_deg$chromosome_main)
up_chrom_df <- as.data.frame(up_chrom_counts)
colnames(up_chrom_df) <- c("chromosome", "count")

### perform Chi-squared tests
down_chi <- chisq.test(down_chrom_df$count)
down_std_res <- down_chi$stdres

up_chi <- chisq.test(up_chrom_df$count)
up_std_res <- up_chi$stdres

### add standardized residuals to dataframe
down_chrom_df$std_res <- down_std_res

up_chrom_df$std_res <- up_std_res


### flag significant chromosomes
down_chrom_df <- down_chrom_df %>%
  mutate(significant = abs(down_std_res) > 3)

up_chrom_df <- up_chrom_df %>%
  mutate(significant = abs(up_std_res) > 3)

### order chromosomes
chrom_order <- c(paste0("chr", 1:22), "chrX", "chrY", "chrM")

### make bar plot, coloring significant chromosomes differently
ggplot(down_chrom_df, aes(x = factor(chromosome, levels=chrom_order),
                          y = count, fill = significant)) +
  geom_col() +
  scale_fill_manual(values = c("FALSE" = "grey80", "TRUE" = "#afbb7cff")) +
  labs(x = "Chromosome", y = "Number of downregulated genes") +
  scale_y_continuous(limits = c(0, 80))  +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggplot(up_chrom_df, aes(x = factor(chromosome, levels=chrom_order), 
                        y = count, fill = significant)) +
  geom_col() +
  scale_fill_manual(values = c("FALSE" = "grey80", "TRUE" = "#934c3fff")) +
  labs(x = "Chromosome", y = "Number of upregulated genes") +
  scale_y_continuous(limits = c(0, 80))  +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


# Gene Over Representation Analysis (ORA) via GO enrichment
### extract universe (all genes detected in results, shrunken)
universe <- sub("\\..*", "", rownames(resLFC))

### extract names of up and down regulated genes
up_names <- up_deg$ensembl
down_names <- down_deg$ensembl

### look at cellular components (CC)
ego_up_CC <- enrichGO(
  gene          = up_names,
  universe      = universe,
  OrgDb         = org.Hs.eg.db,
  ont           = "CC", 
  keyType = "ENSEMBL",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.01,
  qvalueCutoff  = 0.05,
  readable      = TRUE)

ego_down_CC <- enrichGO(
  gene          = down_names,
  universe      = universe,
  OrgDb         = org.Hs.eg.db,
  ont           = "CC",
  keyType = "ENSEMBL",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.01,
  qvalueCutoff  = 0.05,
  readable      = TRUE)

df_up_CC <- as.data.frame(ego_up_CC)
df_down_CC <- as.data.frame(ego_down_CC)

df_up_CC$Group <- "Up-Regulated"
df_down_CC$Group <- "Down-Regulated"

combined_CC <- rbind(df_up_CC, df_down_CC)

plot_MF <- combined_MF %>%
  group_by(Group) %>%
  arrange(p.adjust) %>%
  slice(1:9)

ggplot(plot_CC,
       aes(x = reorder(Description, Count),
           y = Count,
           fill = Group)) +
  geom_col(position = "dodge") +
  coord_flip() +
  scale_fill_manual(values = c("Up-Regulated" = "#934c3fff",
                               "Down-Regulated" = "#afbb7cff")) +
  labs(x = " ", y = "Gene Count", fill = " ") +
  scale_x_discrete(labels = function(x) toTitleCase(x)) +  
  guides(fill = guide_legend(reverse = TRUE)) +  
  theme_classic()

### look at molecular function (MF)
ego_up_MF <- enrichGO(
  gene          = up_names,
  universe      = universe,
  OrgDb         = org.Hs.eg.db,
  ont           = "MF", 
  keyType = "ENSEMBL",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.01,
  qvalueCutoff  = 0.05,
  readable      = TRUE)

ego_down_MF <- enrichGO(
  gene          = down_names,
  universe      = universe,
  OrgDb         = org.Hs.eg.db,
  ont           = "MF", 
  keyType = "ENSEMBL",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.01,
  qvalueCutoff  = 0.05,
  readable      = TRUE)

df_up_MF <- as.data.frame(ego_up_MF)
df_down_MF <- as.data.frame(ego_down_MF)

df_up_MF$Group <- "Up-Regulated"
df_down_MF$Group <- "Down-Regulated"

combined_MF <- rbind(df_up_MF, df_down_MF)

plot_MF <- combined_MF %>%
  group_by(Group) %>%
  arrange(p.adjust) %>%
  slice(1:9)

ggplot(plot_MF,
       aes(x = reorder(Description, Count),
           y = Count,
           fill = Group)) +
  geom_col(position = "dodge") +
  coord_flip() +
  scale_fill_manual(values = c("Up-Regulated" = "#934c3fff",
                               "Down-Regulated" = "#afbb7cff")) +
  labs(x = " ", y = "Gene Count", fill = " ") +
  scale_x_discrete(labels = function(x) toTitleCase(x)) +  
  guides(fill = guide_legend(reverse = TRUE)) +  
  theme_classic()

### look at biological processes (BP) of 100 DEGs via heatmap
### select top 100 DEGs by absolute LFC
top_deg <- head(filtered[order(abs(filtered$log2FoldChange), decreasing = TRUE), ], 300)
top_deg_ids <- top_deg$ensembl

ego_BP_top <- enrichGO(
  gene      = top_deg_ids,
  OrgDb     = org.Hs.eg.db,
  ont       = "BP",
  keyType   = "ENSEMBL",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  readable      = TRUE)

deg_list <- deg$log2FoldChange
names(deg_list) <- deg$symbol

### create heatmap
p <- heatplot(ego_BP_top, 
              foldChange = deg_list, 
              showCategory = 10)

p2 <- p + scale_y_discrete(labels = function(x) toTitleCase(x)) +
  theme(axis.text.x = element_text(color = "black", angle = 50,
                                   margin = margin(t = 18, r = 0, b = 0, l = 0)),
        axis.text.y = element_text(color = "black"),
        axis.line = element_line(color = "black")) +
  scale_fill_gradientn(colors = c("#8fa14aff", "white", "coral4"))






