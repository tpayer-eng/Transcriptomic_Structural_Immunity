# setup ----

## paths
data_dir   <- "../data"
manualDE_dir <- "../output/03_manual_DEanalysis"
output_dir <- "../output/04_DESeq2_DEanalysis"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

## packages
library(tidyverse)
library(tximport)
library(DESeq2)
library(pbapply)


# data import ----

## rds import
dd <- readRDS(paste0(data_dir,"/geneexprmat/cnt_tpm_meta.rds"))
counts <- dd$counts
tpm <- dd$tpm
meta <- dd$meta

## build raw (i.e. non-normalized)! count matrix
files <- file.path(data_dir, "RSEM_quantifications", meta$Run,
                   paste0(meta$Run, ".genes.results"))
names(files) <- meta$Run
stopifnot(all(file.exists(files)))

txi <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)

## RSEM can report zero effective lengths, which DESeq2 cannot use as offsets
txi$length[txi$length == 0] <- 1

meta_df <- as.data.frame(meta)
rownames(meta_df) <- meta_df$Run
stopifnot(identical(colnames(txi$counts), rownames(meta_df)))

dds <- DESeqDataSetFromTximport(txi, colData = meta_df,
                                design = ~ organ + condition)


# DESeq2 ----

## filter out genes not considered expressed
expr_mask <- rowMeans(counts > 0) >= 0.5 | rowMeans(counts) >= 1 
counts <- counts[which(expr_mask),]
dds_filtered <- dds[intersect(rownames(counts), rownames(dds)),]

## run DESeq2
dds_filtered <- DESeq(dds_filtered, test="LRT", reduced= ~ organ)
res_DESeq2 <- results(dds_filtered)


# comparison to manual DE analysis ----

## fetch manual DE results
res_manDEan <- read.table(paste0(manualDE_dir,"/manual_DE.tsv"),
                     sep = "\t",
                     header = T)


## comparison of DESeq2 to manual DE analysis

### visually 
SCC_rho <- cor(res_DESeq2$padj,
               res_manDEan %>% filter(gene %in% rownames(res_DESeq2)) %>% pull(padj),
               method="spearman", use="complete.obs")

layout(matrix(1:2, nrow=1))
plot(-log10(res_DESeq2$pvalue),
     -log10(res_manDEan %>% filter(gene %in% rownames(res_DESeq2)) %>% pull(pval)),
     xlab = "-log10(pval DESeq2)", ylab = "-log10(pval DE)", pch=16)
smoothScatter(-log10(res_DESeq2$pvalue),
              -log10(res_manDEan %>% filter(gene %in% rownames(res_DESeq2)) %>% pull(pval)),
              xlab = "-log10(pval DESeq2)", ylab = "-log10(pval DE)", pch=16)

x <- -log10(res_DESeq2$pvalue)
y <- -log10(res_manDEan %>% filter(gene %in% rownames(res_DESeq2)) %>% pull(pval))

layout(matrix(1:1))
png(paste0(output_dir,"/gaussian_vs_NBM.png"),
    height = 800, width = 900, res = 200)
smoothScatter(x, y,
              xlab = "-log10(p DESeq2)",
              ylab = "-log10(p manual DE)",
              main = "difference between methods")
legend("topleft", bty = "n",
       legend = sprintf("SCC = %.2f", SCC_rho))
dev.off()


### numerically
table(p.adjust(res_DESeq2$pvalue, method="bonferroni") < 0.1,
      res_manDEan %>% filter(gene %in% rownames(res_DESeq2)) %>% pull(padj) < 0.1)

# interpretation
# Model misfit from the organ-specific response: 
# - Both models are additive (organ + condition).
#   If the LCMV response differs between brain and liver
#   (which is the premise of the paper),
#   the residual variance is inflated.
# - Gaussian and negative binomial models are affected differently


### store DESeq2 found DEGs for subsequent analysis
DEG_DESeq2 <- as.data.frame(res_DESeq2) |> 
  tibble::rownames_to_column("gene") |> 
  mutate(padj_bonf = p.adjust(pvalue, method = "bonferroni"),
         DE = !is.na(padj_bonf) & padj_bonf < 0.1) |> 
  filter(DE==TRUE) |> 
  select(-padj, -DE)

write.table(DEG_DESeq2,
            paste0(output_dir,"/DEG.tsv"),
            sep="\t",
            row.names = FALSE)


# volcano plot
dds_add <- DESeqDataSetFromTximport(txi, colData = meta, design = ~ organ + condition)
dds_add <- DESeq(dds_add[keep, ])
res_add <- results(dds_add, name = grep("^condition_", resultsNames(dds_add), value = TRUE),
                   independentFiltering = FALSE, cooksCutoff = FALSE)


library(ggrepel)

volcano <- function(res, title, fdr = 0.05, lfc = 1, n_label = 25,
                    file = NULL) {
  d <- data.frame(gene = rownames(res), log2FC = res$log2FoldChange, padj = res$padj) |>
    dplyr::filter(!is.na(padj)) |>
    dplyr::mutate(
      DE    = padj < fdr & abs(log2FC) >= lfc,
      label = ifelse(DE & rank(padj, ties.method = "first") <= n_label, gene, NA)
    )
  
  p <- ggplot(d, aes(log2FC, -log10(padj), colour = DE, label = label)) +
    geom_point(alpha = 0.6, size = 1.2) +
    geom_text_repel(na.rm = TRUE, max.overlaps = Inf, size = 3, colour = "black") +
    geom_vline(xintercept = c(-lfc, lfc), colour = "#303030", linetype = "dashed") +
    geom_hline(yintercept = -log10(fdr),  colour = "#303030", linetype = "dashed") +
    scale_colour_manual(values = c("FALSE" = "#909090", "TRUE" = "red")) +
    labs(title = title, x = "log2 fold change", y = "-log10(adjusted p-value)") +
    theme_minimal()
  
  if (!is.null(file)) ggsave(file, p, height = 8, width = 8, dpi = 300)
  p
}

res_add_df <- as.data.frame(res_add)
res_add_df$padj <- p.adjust(res_add_df$pvalue, "BH")   # same BH as in the benchmark
volcano(res_add_df, "Shared LCMV effect (additive model, brain + liver)",
        file = file.path(output_dir, "volcano_additive.png"))

