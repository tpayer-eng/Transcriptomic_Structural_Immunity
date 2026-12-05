# setup ----

## paths
data_dir   <- "../data"
DEG_dir <- "../output/04_DESeq2_DEanalysis"
output_dir <- "../output/05_DEG_grouping"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

## packages
library(tidyverse)
library(gplots) # heatmap
library(viridis) # different color-scale for heatmap


# data import ----

## data
dd <- readRDS(paste0(data_dir,"/geneexprmat/cnt_tpm_meta.rds"))
counts <- dd$counts
tpm <- dd$tpm
meta <- dd$meta

## DEG 
DEG <- read.table(paste0(DEG_dir,"/DEG.tsv"),
                  sep="\t",
                  header = T)


# DEG grouping (organ-specific response to infection) ----

group <- paste(meta$organ, meta$condition, sep = "_")
avg_expr <- sapply(sort(unique(group)), function(g)
  rowMeans(tpm[, group == g]))

max_group_DEG <- setNames(colnames(avg_expr)
                          [apply(avg_expr[DEG$gene, ], 1, which.max)],
                          DEG$gene)
table(max_group_DEG)



# visualize ... ----
avg_expr_DEG_list <- tapply(names(max_group_DEG),
                            max_group_DEG,
                            function(x) avg_expr[x, , drop = FALSE])
scaled_expr_DEG_list <- lapply(avg_expr_DEG_list, function(x) t(scale(t(x))))

write.table(scaled_expr_DEG_list,
            paste0(output_dir,"/DEG_grouped.tsv"),
            sep="\t",
            row.names = F)


par(mar = c(7, 3, 3, 1))
png(paste0(output_dir,"/max_expr_profiles.png"),
    height = 1200, width = 1600, res = 200)
layout(matrix(1:2, nrow = 1))
for (g in names(scaled_expr_DEG_list))
  boxplot(scaled_expr_DEG_list[[g]],
          main = paste0(g, " (", nrow(scaled_expr_DEG_list[[g]]), ")"),
          las = 2, cex.axis = 0.8)
dev.off()


## SCC-based clustering
corr_DEG <- cor(t(avg_expr[DEG$gene, ]), method = "spearman")
hcl_DEG <- hclust(as.dist(1 - corr_DEG), method = "complete")

png(paste0(output_dir,"/clustering.png"),
    height = 1200, width = 1400, res=200)
layout(matrix(1:1))
plot(hcl_DEG, main="organ-specific gene expression responses to infection")
dev.off()


## heatmap
graphics.off()
par(mar = c(5, 4, 4, 2) + 0.1)
heatmap.2(corr_DEG,
          Rowv = as.dendrogram(hcl_DEG),
          Colv = as.dendrogram(hcl_DEG),
          trace = "none", scale = "none",
          cexRow = 0.7, cexCol = 0.7,
          margins = c(8, 8))

graphics.off()
heatmap.2(corr_DEG,
          Rowv = as.dendrogram(hcl_DEG),
          Colv = as.dendrogram(hcl_DEG),
          trace = "none", scale = "none",
          cexRow = 0.7, cexCol = 0.7,
          margins = c(8, 8),
          col = viridis(100))


## combine dendogram with heatmap
nb_clusters=3
cl_DEG <- cutree(hcl_DEG, k = nb_clusters)
table(cl_DEG)
par(mar = c(5, 4, 4, 2) + 0.1)
png(file.path(output_dir, "heatmap.png"),
    width = 1600, height = 1600, res = 200)
heatmap.2(corr_DEG,
          Rowv = as.dendrogram(hcl_DEG), Colv = as.dendrogram(hcl_DEG),
          trace = "none", scale = "none",
          col = viridis(100),
          ColSideColors = rainbow(nb_clusters)[cl_DEG],
          cexRow = 0.7, cexCol = 0.7, margins = c(8, 8),
          key = TRUE, density.info = "histogram",
          keysize = 1.5, key.title = NA, key.xlab = "Spearman correlation",
          main = "organ-specific expression changes",
          legend("topright", legend = paste("cluster", 1:nb_clusters),
                 fill = rainbow(nb_clusters), bty = "n", cex = 0.7))
dev.off()



## analyze clustered genes
avg_expr_cl_list <- tapply(names(cl_DEG), cl_DEG,
                           function(x) avg_expr[x, , drop = FALSE])
scaled_expr_cl_list <- lapply(avg_expr_cl_list, function(x) t(scale(t(x))))

cl_order <- unique(cl_DEG[hcl_DEG$order])
n_cl <- length(cl_order)

png(file.path(output_dir, "cluster_expr_profiles.png"),
    width = 400 * n_cl, height = 800, res = 200)
layout(matrix(1:n_cl, nrow = 1))
par(mar = c(7, 3, 3, 1))
for (cl in cl_order)
  boxplot(scaled_expr_cl_list[[as.character(cl)]],
          main = paste0("cluster ", cl, " (", nrow(scaled_expr_cl_list[[as.character(cl)]]), ")"),
          las = 2, cex.axis = 0.8)
dev.off()



img <- image_append(c(image_read(file.path(output_dir, "heatmap.png")),
                      image_read(file.path(output_dir, "cluster_expr_profiles.png"))))
image_write(img, file.path(output_dir, "heatmap_and_profiles.png"))





