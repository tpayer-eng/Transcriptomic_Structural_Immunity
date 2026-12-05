# setup ----

## paths
data_dir   <- "../data"
output_dir <- "../output/02_transcriptomicprofiling"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

## packages
library(tidyverse)
library(sva)
library(ggpubr)


# data import ----

## read in
dd <- readRDS(paste0(data_dir,"/geneexprmat/cnt_tpm_meta.rds"))
counts <- dd$counts
tpm <- dd$tpm
meta <- dd$meta

## verify correct import
class(counts)
dim(counts)
class(tpm)
dim(tpm)
class(meta)
dim(meta)


# data exploration ----

## graphical

### distribution of tpm
avg_tpm <- rowMeans(tpm)

png(paste0(output_dir,"/non_normality.png"),
    height = 700, width = 1200, res=100)
layout(matrix(1:2, nrow=1))
hist(avg_tpm, main = "raw")
hist(log10(avg_tpm + 1), main = "transformed",
     ylab = "")
dev.off()



ggplot(data.frame(avg_tpm), aes(x=avg_tpm)) +
  geom_histogram(bins = 50) +
  scale_x_continuous(breaks = c(0,1,10,100,1000,10000,20000), trans="log1p", expand=c(0,0)) +
  scale_y_continuous(breaks = c(0,1), expand=c(0,0), trans="log1p") +
  theme_minimal()

### feature (gene) frequency per sample
png(paste0(output_dir,"/sparsity.png"),
    height = 500, width = 800, res=100)
layout(matrix(1:1))
num_det <- rowSums(tpm > 0)
hist(num_det,
     breaks = 17,
     main = "gene expression sparsity",
     xlab = "number of samples in which the gene was detected",
     ylab = "number of genes")
dev.off()

# reasons for difference to strong biomdal distribution in tutorial
# ~50k genes in GRCm39 includes many lncRNAs, pseudogenes and Gm genes.
#   These are lowly expressed or silent, which inflates the zero bin
#   and the low-detection tail
# brain and liver endothelial cells differ strongly in their transcriptomes
#   A gene specific to one tissue is detected in at most 6 samples,
#   and one specific to a single group in at most 3.
#   This pushes genes into the middle bins instead of the 12 bin



# data wrangling ----

## subset matrix to actually* expressed genes

### create boolean mask with conditions *:feature (gene) freq/sample >= 0.5, avgtpm >=1
mask <- rowMeans(tpm > 0) >= 0.5 | rowMeans(tpm) >= 1
pca  <- prcomp(log1p(t(tpm)), center = TRUE, scale. = FALSE)


### subset gene expression matrix to actually expressed* genes                                                                
tpm <- tpm[which(mask),]


# transcriptomic profiling ----

## sample clustering based on pearson & spearman correlation

### pearson (PCC, r): assumes normal distribution, hence requires log + pseudocount transform
corr_pearson <- cor(log1p(tpm))

### spearman (SCC, rho): non-parametric, rank-based correlation
corr_spearman <- cor(tpm, method = "spearman")

### compute clusters (distance metric: 1-correlation)
hcl_pearson <- hclust(as.dist(1 - corr_pearson))
hcl_spearman <- hclust(as.dist(1 - corr_spearman))


### plot cluster dendograms 

png(paste0(output_dir,"/sample_clustering.png"),
    height = 1300, width = 1600, res = 200)
layout(matrix(1:4,nrow=2))
plot(hcl_pearson, labels = meta$condition, main = "pearson")
plot(hcl_pearson, labels = meta$organ, main = "pearson")
plot(hcl_spearman, labels = meta$condition, main = "spearman")
plot(hcl_spearman, labels = meta$organ, main = "spearman")
dev.off()


## PCA

## compute PCs and their amounts of explained variance
layout(matrix(1:1,nrow=1))
pca <- prcomp(
  log1p(t(tpm)), center = TRUE, scale. = TRUE)
eigs <- pca$sdev^2
plot(1:length(eigs), eigs)

prop_var <- pca$sdev^2 / sum(pca$sdev^2)
png(paste0(output_dir,"/PCs.png"),
    height = 700, width = 1000, res=220)
plot(seq_along(prop_var), prop_var * 100, type = "b",
     main = "PCA",
     xlab = "Principal component", ylab = "Explained variance (%)",
     xaxt = "n")
axis(1, at = seq_along(prop_var))
dev.off()


## project data onto PC/s
png(paste0(output_dir,"/PCA.png"),
    height = 900, width = 1600, res=200)
annotate_figure(top = text_grob("PCA"),
                ggarrange(
                  ggplot(data.frame(pca$x, meta)) +
                    geom_point(
                      aes(x = PC1, y = 0,
                          color = condition, shape = organ),
                      size = 5,
                      position = position_jitter(height = 0.1, width = 0, seed = 1)) +
                    scale_y_continuous(limits = c(-0.5, 0.5), breaks = NULL) +
                    labs(y = NULL)+
                    theme(legend.position="none")+
                    ggtitle(paste0("first PC (",
                                   round(prop_var[1]*100,2),
                                   "% of variance)")),
                  ggplot(data.frame(pca$x, meta)) +
                    geom_point(
                      aes(x = PC1, y = PC2,
                          color = condition, shape = organ), size = 5)+
                    ggtitle(paste0("first two PCs (",
                                   round((prop_var[1]*100
                                          +prop_var[2]*100)
                                         ,2),
                                   "% of variance)")),
                  ncol = 2,
                  widths = c(1.1,1.4)
                ))
dev.off()

 




# batch effect correction (organ as batch effect) ----
expr_combat <- ComBat_seq(counts = tpm,
                          batch = meta$organ)

corr_spearman_combat <- cor(expr_combat, method = "spearman")
hcl_spearman_combat <- hclust(as.dist(1 - corr_spearman_combat))
layout(matrix(1:2,nrow=1))
plot(hcl_spearman_combat, labels = meta$organ)
plot(hcl_spearman_combat, labels = meta$condition)

pca_combat <- prcomp(log1p(t(expr_combat)), center = TRUE, scale. = TRUE)
ggplot(data.frame(pca_combat$x, meta)) +
  geom_point(aes(x = PC1, y = PC2,
                 color = organ, shape = condition), size = 5)
# organ as explanatory variable instead of batch effect
#   yielded better clustering and dimensionality reduction

