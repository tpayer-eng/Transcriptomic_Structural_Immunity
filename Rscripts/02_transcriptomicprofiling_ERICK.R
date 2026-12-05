# Systems Genomics Tutorial
# RNA-seq Downstream Analysis
# Author: Erick Garcia
# ---------------------------

### 3-3 Comparison of transcriptomic profiles across samples
library(ggplot2)
library(ggrepel)

load("data_ERICK.RData")

dim(expr) # 50763 annotated genes and 12 samples

avg_expr <- rowMeans(expr)

layout(matrix(1:2, nrow=1))
hist(avg_expr)
hist(log10(avg_expr + 1))

ggplot(data.frame(avg_expr), aes(x=avg_expr)) +
  geom_histogram(bins = 50) +
  scale_x_continuous(breaks = c(0,1,10,100,1000,10000,20000), trans="log1p", expand=c(0,0)) +
  scale_y_continuous(breaks = c(0,1), expand=c(0,0), trans="log1p") +
  theme_minimal()

# In how many samples each gene is detected
layout(1)
num_det <- rowSums(expr > 0)
hist(num_det)

# Define which genes are expressed
# A gene is retained if it meets at least one of two conditions:
# Condition 1: Detected in at least half of the samples
# Condition 2: Average TPM of at least 1
expressed <- rowMeans(expr > 0) >= 0.5 | rowMeans(expr) >= 1

meta_genes$expressed <- expressed

# Or completely remove
# expr_filtered <- expr[which(expressed), ]
# meta_genes_filtered <- meta_genes[which(expressed),]

# Pairwise correlation
corr_pearson <- cor(log1p(expr[meta_genes$expressed,]))
corr_spearman <- cor(expr[meta_genes$expressed,], method = "spearman")

# Hierarchical clustering
hcl_pearson <- hclust(as.dist(1 - corr_pearson))
hcl_spearman <- hclust(as.dist(1 - corr_spearman))

layout(matrix(1:2,nrow=1))
plot(hcl_pearson)
plot(hcl_spearman)

# Pearson
plot(hcl_pearson, labels = meta$Tissue) # Label samples by tissue 
plot(hcl_pearson, labels = meta$Condition) # Label samples by condition 

# Spearman
plot(hcl_spearman, labels = meta$Tissue) # Label samples by tissue 
plot(hcl_spearman, labels = meta$Condition) # Label samples by condition 
plot(hcl_spearman,
     labels = paste(meta$Tissue, meta$Condition, sep = "_")) # Label samples by both tissue and condition
plot(hcl_spearman, labels = meta$Run)

# Principal components analysis
pca <- prcomp(log1p(t(expr[meta_genes$expressed,])), center = TRUE, scale. = TRUE)
eigs <- pca$sdev^2
proportions <- eigs / sum(eigs) 
# PC1 + PC2 explain 40.64% + 11.35% = 51.99% of the variance 
# PC3 explains 10.23% of the variance

layout(1)
plot(1:length(proportions), proportions)

ggplot(data.frame(pca$x, meta)) +
  geom_point(aes(x = PC1, y = PC2, color = Condition, shape = Tissue), size = 5)

# Four-part diagnostic on SRR11256287
# Determine whether it's technical/contamination artifact (remove it) or 
# stronger biological immune infiltration (keep, and verify with a sensitivity check).

# 1. Inspect SRR11256287's metadata and correlation with every other sample
qc_corr <- data.frame(
  meta[, c("Run", "Sample.Name", "Tissue", "Condition", "cell_type", "AGE")],
  Pearson  = round(corr_pearson["SRR11256287", meta$Run], 3),
  Spearman = round(corr_spearman["SRR11256287", meta$Run], 3)
)
print(qc_corr)

# 2. Plot hierarchical clustering with Run IDs so you can see where SRR11256287 lands
full_labels <- paste(meta$Tissue, meta$Condition, meta$Run, sep = "_")
layout(matrix(1:2, nrow = 1))
plot(hcl_pearson,  labels = full_labels, main = "Pearson hclust",  cex = 0.7)
plot(hcl_spearman, labels = full_labels, main = "Spearman hclust", cex = 0.7)

# 3. Check unscaled PCA (weights genes by actual expression variance)
pca_unscaled <- prcomp(log1p(t(expr[meta_genes$expressed, ])), center = TRUE, scale. = FALSE)
prop_unscaled <- pca_unscaled$sdev^2 / sum(pca_unscaled$sdev^2)

layout(1)
ggplot(data.frame(pca_unscaled$x, meta), aes(x = PC1, y = PC2, color = Condition, shape = Tissue)) +
  geom_point(size = 4) +
  geom_text(aes(label = Run), vjust = -0.8, size = 3, show.legend = FALSE) +
  labs(
    title = "Unscaled PCA (scale. = FALSE)",
    x = sprintf("PC1 (%.1f%%)", prop_unscaled[1] * 100),
    y = sprintf("PC2 (%.1f%%)", prop_unscaled[2] * 100)
  ) +
  theme_minimal()

brain_runs <- meta$Run[meta$Tissue == "Brain"]

markers <- c(
  "Snap25", "Rbfox3", "Gfap", "Mbp",   # Brain (neurons, astrocytes, myelin)
  "Alb", "Apoa1", "Serpina1a",         # Liver (hepatocytes)
  "Cd8a", "Gzmb", "Ptprc", "Ifng",     # Infiltrating immune / CD8+ T cells
  "Hba-a1", "Hbb-bs"                   # Blood / erythrocytes
)
markers <- markers[markers %in% rownames(expr)]
round(expr[markers, brain_runs], 1)

# 4. Check total RSEM expected_count and detection rate across all 12 samples
total_counts <- sapply(meta$Run, function(s) {
  q <- read.delim(paste0("rsem/", s, "/", s, ".genes.results"))
  c(total_expected_count = sum(q$expected_count), detected_genes = sum(q$TPM > 0))
})
print(round(t(total_counts), 0))

## Removing outlier

# 1. Subset meta and expr to exclude SRR11256287 (preserving exact column order)
meta_clean <- meta[meta$Run != "SRR11256287", ]
expr_clean <- expr[, meta_clean$Run]

# 2. Re-evaluate expressed genes on the 11 clean samples
expressed_clean <- rowMeans(expr_clean > 0) >= 0.5 | rowMeans(expr_clean) >= 1
meta_genes$expressed_clean <- expressed_clean

# 3. Rerun PCA on the 11 clean samples
pca_clean <- prcomp(
  log1p(t(expr_clean[expressed_clean, ])),
  center = TRUE,
  scale. = TRUE
)

eigs_clean        <- pca_clean$sdev^2
proportions_clean <- eigs_clean / sum(eigs_clean)
print(round(proportions_clean, 4))
# PC1 (Main effect of organ) increases to 44.71%
# PC2 (Tissue × Condition Interaction Axis) increases to 11.65%
# PC3 (Main effect of infection) increases to 11.39%

# 4. Plot PC1 vs PC2 and PC1 vs PC3 with Run labels
pca_clean_df <- data.frame(pca_clean$x, meta_clean)

ggplot(pca_clean_df, aes(x = PC1, y = PC2, color = Condition, shape = Tissue)) +
  geom_point(size = 4) +
  geom_text_repel(aes(label = Run), size = 3.2, show.legend = FALSE) +
  labs(
    title = "PCA Without Outlier SRR11256287 (n = 11)",
    x = sprintf("PC1 (%.1f%%)", proportions_clean[1] * 100),
    y = sprintf("PC2 (%.1f%%)", proportions_clean[2] * 100)
  ) +
  theme_minimal()

# Save the ggplot2 PCA plot
ggsave("PC1_vs_PC2.png", width = 7, height = 5, dpi = 300)

ggplot(pca_clean_df, aes(x = PC1, y = PC3, color = Condition, shape = Tissue)) +
  geom_point(size = 4) +
  geom_text_repel(aes(label = Run), size = 3.2, show.legend = FALSE) +
  labs(
    title = "PCA Without Outlier SRR11256287 (n = 11)",
    x = sprintf("PC1 (%.1f%%)", proportions_clean[1] * 100),
    y = sprintf("PC3 (%.1f%%)", proportions_clean[3] * 100)
  ) +
  theme_minimal()

# Save the ggplot2 PCA plot
ggsave("PC1_vs_PC3.png", width = 7, height = 5, dpi = 300)

# 5. Save clean objects for Step 3-4 (DESeq2)
save(expr_clean, meta_clean, meta_genes, file = "step3_3_clean_data.RData")

# Save the Spearman hierarchical clustering dendrogram
png("Dendrogram_Spearman.png", width = 800, height = 600)
plot(hcl_spearman, labels = paste(meta$Tissue, meta$Condition, sep = "_"))
dev.off()
