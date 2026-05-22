# Load packages
library(AnnotationHub)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(stringr)
library(dplyr)
library(tools) 


# Load saved visualisation results
load("visualisation_results.RData")


# Extract universe (all genes detected in results, shrunken)
universe <- sub("\\..*", "", rownames(resLFC))

### extract names of up and down regulated genes
up_names <- up_deg$ensembl
down_names <- down_deg$ensembl

# Look at cellular components (CC)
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

# Look at molecular function (MF)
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

# Look at biological processes (BP) of 100 DEGs via heatmap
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