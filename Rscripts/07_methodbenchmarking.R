# 01) SETUP -----------------------------------------------------------------------

## paths
data_dir   <- "../data"
output_dir <- "../output/07_methodbenchmarking"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

## packages ----
library(tidyverse)
library(tximport)
library(DESeq2)
library(pbapply)
library(edgeR)
library(limma)
library(UpSetR)
library(GGally)

## data import ----

## metadata
dd     <- readRDS(file.path(data_dir, "geneexprmat/cnt_tpm_meta.rds"))
meta   <- dd$meta


outlier <- "SRR11256287"
stopifnot(outlier %in% meta$Run)
meta <- meta[meta$Run != outlier, ]

rownames(meta) <- meta$Run
meta$group <- factor(
  paste(meta$organ, meta$condition, sep = "_"),
  levels = c("Brain_steady_state", "Brain_LCMVd8", # set meaningful levels for conditions
             "Liver_steady_state", "Liver_LCMVd8"))
print(levels(meta$group))

## raw count data: gene-level RSEM quantifications
files <- file.path(data_dir, "RSEM_quantifications",
                   meta$Run, paste0(meta$Run, ".genes.results"))
names(files) <- meta$Run
stopifnot(all(file.exists(files)))

txi <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)

# genes with length 0 would break the length-based offsets
txi$length[txi$length == 0] <- 1

# sanity check
stopifnot(identical(colnames(txi$counts), rownames(meta)))

# shared pre-filtering (one filter, applied to all three methods)
keep <- rowMeans(txi$counts > 0) >= 0.5 | rowMeans(txi$counts) >= 1
message(sum(keep), " of ", length(keep), " genes kept")



## design matrix (note: same for all methods) ----
design <- model.matrix(~ 0 + group, data = meta)
colnames(design) <- levels(meta$group)


# 02) ? --------------------------------------------------------------------


# if this part is not model fitting, what else is it? (section model fitting comes below)

# DESeq2 ----
dds_deseq2 <- DESeqDataSetFromTximport(txi, colData = meta, design = ~ 0 + group)
dds_deseq2 <- dds_deseq2[keep, ]

# edgeR ----
cts     <- txi$counts[keep, ]
normMat <- txi$length[keep, ]
normMat <- normMat / exp(rowMeans(log(normMat)))
normCts <- cts / normMat
eff.lib <- calcNormFactors(normCts) * colSums(normCts)
normMat <- log(sweep(normMat, 2, eff.lib, "/"))

y_edger <- DGEList(cts, group = meta$group)
y_edger <- scaleOffset(y_edger, normMat)

# limma-voom ----
y_voom <- DGEList(cts, group = meta$group)
y_voom <- calcNormFactors(y_voom)

# sanity checks
stopifnot(
  identical(rownames(dds_deseq2), rownames(cts)),
  identical(rownames(y_edger), rownames(dds_deseq2)),
  identical(rownames(y_voom), rownames(dds_deseq2)),
  identical(colnames(dds_deseq2), rownames(meta))
)


# 03) COMPARE METHODS -------------------------------------------------------------------- 

# normalization (mds plot) ----
mds_plot <- function(mat, title) {
  png(paste0(output_dir,"/mds_", gsub("[^A-Za-z]", "", title), ".png"), width = 1400, height = 1200, res = 200)
  col <- as.integer(meta$group)
  plotMDS(mat, col = col, labels = meta$group, main = title)
  dev.off()
}
mds_plot(assay(vst(dds_deseq2, blind = TRUE)), "DESeq2 (vst)")
mds_plot(cpm(y_edger, log = TRUE),             "edgeR (logCPM)")
mds_plot(y_voom$counts,                        "limma-voom (logCPM)")


# model fitting ----
# contrasts (shared by all three methods) ----
contrastmat <- makeContrasts(
  brain_LCMV_vs_healthy = Brain_LCMVd8 - Brain_steady_state,
  liver_LCMV_vs_healthy = Liver_LCMVd8 - Liver_steady_state,
  interaction           =
    (Brain_LCMVd8 - Brain_steady_state) -(Liver_LCMVd8 - Liver_steady_state),
  levels = design
)

# define helper function to store results of all methods in uniformly structured, tidy table
tidy_res <- function(gene, log2FC, stat, pvalue, method, contrast) {
  data.frame(gene = gene, method = method, contrast = contrast,
             log2FC = log2FC, stat = stat, pvalue = pvalue,
             padj_BH   = p.adjust(pvalue, "BH"),
             padj_bonf = p.adjust(pvalue, "bonferroni"),
             row.names = NULL)
}

# fit DESeq2 ----
fit_deseq2 <- DESeq(dds_deseq2)

res_deseq2 <- lapply(colnames(contrastmat), function(cn) {
  r <- results(fit_deseq2, contrast = contrastmat[, cn],
               independentFiltering = FALSE, cooksCutoff = FALSE)
  tidy_res(rownames(r), r$log2FoldChange, r$stat, r$pvalue, "DESeq2", cn)
})


# fit edgeR ----
y_edger   <- estimateDisp(y_edger, design)
fit_edger <- glmQLFit(y_edger, design)

res_edger <- lapply(colnames(contrastmat), function(cn) {
  r <- glmQLFTest(fit_edger, contrast = contrastmat[, cn])$table
  # one-df contrast: F = t^2, so signed sqrt(F) is comparable to a t/Wald statistic
  tidy_res(rownames(r), r$logFC, sign(r$logFC) * sqrt(r$F), r$PValue, "edgeR", cn)
})

# fit limma-voom ----
png(paste0(output_dir,"/limmavoom_MV_trend.png"),
    width = 1000, height = 800, res = 200)
v         <- voom(y_voom, design, plot = TRUE)
dev.off()
fit_voom  <- eBayes(contrasts.fit(lmFit(v, design), contrastmat))
res_voom <- lapply(colnames(contrastmat), function(cn) {
  r <- topTable(fit_voom, coef = cn, number = Inf, sort.by = "none")
  tidy_res(rownames(r), r$logFC, r$t, r$P.Value, "limma-voom", cn)
})

# combine results into one table ----
res_all <- do.call(rbind, c(res_deseq2, res_edger, res_voom))
head(res_all)

# sanity checks
stopifnot(!anyNA(res_all$pvalue),
          length(unique(table(res_all$method, res_all$contrast))) == 1)
table(res_all$method, res_all$contrast) 


# method benchmarking ----

# filter for statistical signifiance (BH-corrected FDR < 0.05)
fdr_cutoff <- 0.05 
res_all <- res_all |>
  mutate(DE        = padj_BH < fdr_cutoff,
         direction = case_when(!DE ~ "ns", log2FC > 0 ~ "up", TRUE ~ "down")) # incl. annotation whether up- or downregulated

# summary: number of DE genes per method and contrast
summary_tab <- res_all |>
  group_by(contrast, method) |>
  summarise(n_DE = sum(DE), up = sum(direction == "up"), down = sum(direction == "down"),
            n_DE_bonf = sum(padj_bonf < fdr_cutoff), .groups = "drop")
write.table(summary_tab,
            paste0(output_dir,"/nb_DEG_comparison.txt"),
            row.names = F, quote = F)

# results: DE gene sets per contrast and method
de_sets <- lapply(split(res_all, res_all$contrast), function(d)
  split(d$gene[d$DE], d$method[d$DE]))

# visualization of summary table (upsetplot, which ~ venn-diagram)
for (cn in names(de_sets)) {
  s <- de_sets[[cn]]
  if (sum(lengths(s) > 0) < 2) next
  png(paste0(output_dir,"/upset_", cn, ".png"), width = 1600, height = 1000, res = 200)
  print(upset(fromList(s), order.by = "freq", nsets = 3, text.scale = 1.4))
  dev.off()
}

# overlap table: genes called by all three vs. only one method
overlap_tab <- bind_rows(lapply(names(de_sets), function(cn) {
  s <- de_sets[[cn]]; all_g <- unique(unlist(s))
  n_calls <- sapply(all_g, function(g) sum(sapply(s, function(x) g %in% x)))
  data.frame(contrast = cn, union = length(all_g),
             in_all_3 = sum(n_calls == 3), in_2 = sum(n_calls == 2), in_1 = sum(n_calls == 1))
}))
print(overlap_tab)



# look at interaction contrast specifically ----
focus <- "interaction"
res_f <- dplyr::filter(res_all, contrast == focus)

# p-value histograms
png(paste0(output_dir,"pvals_hist_permethod.png"),
    height = 800, width = 1200, res = 200)
ggplot(res_f, aes(pvalue)) + geom_histogram(bins = 40) +
  facet_wrap(~ method) + theme_bw() +
  ggtitle("method benchmarking: detection readiness")
dev.off()

# pairwise scatter of log2FC and signed statistic
wide <- function(v) res_f |> select(gene, method, all_of(v)) |>
  pivot_wider(names_from = method, values_from = all_of(v))
png(paste0(output_dir,"log2FC_methodoverlap.png"),
    height = 800, width = 1200, res = 200)
GGally::ggpairs(wide("log2FC"), columns = 2:4)
dev.off()
GGally::ggpairs(wide("stat"),   columns = 2:4)

# genes called by only one method, with mean count
calls <- res_f |> filter(DE) |> count(gene, name = "n_methods")
only1 <- res_f |> filter(DE, gene %in% calls$gene[calls$n_methods == 1]) |>
  mutate(mean_count = rowMeans(counts(dds_deseq2))[gene]) |>
  select(gene, method, log2FC, padj_BH, mean_count)
