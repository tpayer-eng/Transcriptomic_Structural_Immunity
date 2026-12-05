# 01) setup ----
data_dir   <- "../data"
output_dir <- "../output/XX_methodsel_additivemodel"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

library(tidyverse)
library(tximport)
library(DESeq2)
library(edgeR)
library(limma)
library(UpSetR)
library(ggrepel)

outlier    <- "SRR11256287"
fdr_cutoff <- 0.05   # BH-adjusted p-value, used everywhere
lfc_cutoff <- 1      # |log2FC| threshold, used everywhere (set 0 to disable)


# 02) data import ----
meta <- readRDS(file.path(data_dir, "geneexprmat/cnt_tpm_meta.rds"))$meta
stopifnot(outlier %in% meta$Run)
meta <- meta[meta$Run != outlier, ]
rownames(meta) <- meta$Run

# reference levels:
# Brain and steady_state -> positive log2FC = Liver / LCMV-infected
meta$organ     <- factor(meta$organ,     levels = c("Brain", "Liver"))
meta$condition <- factor(meta$condition, levels = c("steady_state", "LCMVd8"))

files <- file.path(data_dir, "RSEM_quantifications", meta$Run,
                   paste0(meta$Run, ".genes.results"))
names(files) <- meta$Run
stopifnot(all(file.exists(files)))

txi <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)
txi$length[txi$length == 0] <- 1   # zero lengths would break length offsets
stopifnot(identical(colnames(txi$counts), rownames(meta)))



# 03) gene filtering (once, shared by all methods) ----
keep <- rowMeans(txi$counts > 0) >= 0.5 | rowMeans(txi$counts) >= 1
message(sum(keep), " of ", length(keep), " genes kept")
for (x in c("counts", "abundance", "length")) txi[[x]] <- txi[[x]][keep, ]



# 04) additive design for all three methods ----
design <- model.matrix(~ organ + condition, data = meta)
# coefficients to test: infection (main question) and organ (sanity check)
coefs <- c(infection = "conditionLCMVd8", organ = "organLiver")
stopifnot(all(coefs %in% colnames(design)))

tidy <- function(gene, log2FC, pvalue, method, effect) {
  data.frame(gene, method, effect, log2FC, pvalue,
             padj = p.adjust(pvalue, "BH"))
}

## DESeq2 (same coefficients, named by DESeq2)
dds <- DESeqDataSetFromTximport(txi, colData = meta,
                                design = ~ organ + condition)
dds <- DESeq(dds)
deseq2_names <- c(infection = "condition_LCMVd8_vs_steady_state",
                  organ     = "organ_Liver_vs_Brain")
stopifnot(all(deseq2_names %in% resultsNames(dds)))
res_deseq2 <- lapply(names(coefs), function(e) {
  r <- results(dds, name = deseq2_names[[e]],
               independentFiltering = FALSE, cooksCutoff = FALSE)
  tidy(rownames(r), r$log2FoldChange, r$pvalue, "DESeq2", e)
})

## edgeR (quasi-likelihood, with RSEM length offsets)
cts     <- txi$counts
normMat <- txi$length / exp(rowMeans(log(txi$length)))
eff.lib <- calcNormFactors(cts / normMat) * colSums(cts / normMat)
y_edger <- scaleOffset(DGEList(cts), log(sweep(normMat, 2, eff.lib, "/")))
y_edger <- estimateDisp(y_edger, design)
fit_edger <- glmQLFit(y_edger, design)
res_edger <- lapply(names(coefs), function(e) {
  r <- glmQLFTest(fit_edger, coef = coefs[[e]])$table
  tidy(rownames(r), r$logFC, r$PValue, "edgeR", e)
})

## limma-voom
y_voom   <- calcNormFactors(DGEList(cts))
fit_voom <- eBayes(lmFit(voom(y_voom, design), design))
res_voom <- lapply(names(coefs), function(e) {
  r <- topTable(fit_voom, coef = coefs[[e]], number = Inf, sort.by = "none")
  tidy(rownames(r), r$logFC, r$P.Value, "limma-voom", e)
})

res_all <- bind_rows(res_deseq2, res_edger, res_voom) |>
  mutate(DE = !is.na(padj) & padj < fdr_cutoff & abs(log2FC) >= lfc_cutoff,
         direction = case_when(!DE ~ "ns", log2FC > 0 ~ "up", TRUE ~ "down"))
stopifnot(!anyNA(res_all$pvalue))




# 05) method comparison: DEG counts + UpSet plots ----
summary_tab <- res_all |>
  group_by(effect, method) |>
  summarise(n_DE = sum(DE), up = sum(direction == "up"),
            down = sum(direction == "down"), .groups = "drop")
print(summary_tab)
write_tsv(summary_tab, file.path(output_dir, "nb_DEG_per_method.tsv"))

# slide: infection effect; backup: organ effect
for (e in names(coefs)) {
  sets <- res_all |> filter(effect == e, DE) |>
    with(split(gene, method))
  png(file.path(output_dir, paste0("upset_", e, ".png")),
      width = 1600, height = 1000, res = 200)
  print(upset(fromList(sets), order.by = "freq", nsets = 3, text.scale = 1.4))
  dev.off()
}



# 06) volcano plot: infection effect ----
volcano <- function(d, title, n_label_up = 10, n_label_down = 4) {
  n_up   <- sum(d$direction == "up")
  n_down <- sum(d$direction == "down")
  
  top_up   <- d |> filter(direction == "up")   |> slice_max(log2FC, n = n_label_up)   |> pull(gene)
  top_down <- d |> filter(direction == "down") |> slice_min(log2FC, n = n_label_down) |> pull(gene)
  d <- d |>
    filter(!is.na(padj)) |>
    mutate(direction = factor(direction, levels = c("up", "down", "ns")),
           label     = ifelse(gene %in% c(top_up, top_down), gene, NA))
  
  ggplot(d, aes(log2FC, -log10(padj), colour = direction, label = label)) +
    geom_point(alpha = 0.6, size = 1.4, stroke = 0) +
    geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff),
               linetype = "dashed", colour = "grey30", linewidth = 0.4) +
    geom_hline(yintercept = -log10(fdr_cutoff),
               linetype = "dashed", colour = "grey30", linewidth = 0.4) +
    annotate("text", x = -lfc_cutoff, y = Inf, label = paste0("-", lfc_cutoff),
             hjust = 1.1, vjust = 1.5, size = 3.5, colour = "grey30") +
    annotate("text", x =  lfc_cutoff, y = Inf, label = paste0("", lfc_cutoff),
             hjust = -0.1, vjust = 1.5, size = 3.5, colour = "grey30") +
    annotate("text", x = Inf, y = -log10(fdr_cutoff), label = paste0("", fdr_cutoff),
             hjust = 1.05, vjust = -0.6, size = 3.5, colour = "grey30") +
    geom_text_repel(na.rm = TRUE, max.overlaps = Inf, size = 3.5,
                    colour = "black", segment.colour = "grey50",
                    min.segment.length = 0, box.padding = 0.4, seed = 1) +
    scale_colour_manual(
      values = c(up = "#C0392B", down = "#2874A6", ns = "grey70"),
      labels = c(up   = paste0("up (", n_up, ")"),
                 down = paste0("down (", n_down, ")"),
                 ns   = "not significant"),
      name = NULL) +
    labs(title   = title,
         x       = "log2 fold change (LCMV / steady state)",
         y       = expression(-log[10]~"(adjusted p-value)")) +
    theme_classic(base_size = 14) +
    theme(legend.position = "top",
          plot.title   = element_text(face = "bold"))
}

res_inf <- res_all |> filter(method == "DESeq2", effect == "infection")
ggsave(file.path(output_dir, "volcano_additive_infection.png"),
       volcano(res_inf, "LCMV effect, Additive Model"),
       height = 8, width = 8, dpi = 300)




# 07) export DEG list for functional clustering analysis in DAVID ----
res_all |> filter(method == "DESeq2") |>
  write_tsv(file.path(output_dir, "DESeq2_additive_results.tsv"))
res_inf |> filter(DE) |> arrange(padj) |>
  write_tsv(file.path(output_dir, "DEG_infection_additive.tsv"))

# strip Ensembl version suffix (DAVID needs plain ENSMUSG IDs)
id <- function(x) sub("\\..*$", "", x)
writeLines(id(res_inf$gene[res_inf$direction == "up"]),   file.path(output_dir, "DAVID_up.txt"))
writeLines(id(res_inf$gene[res_inf$direction == "down"]), file.path(output_dir, "DAVID_down.txt"))
writeLines(id(res_inf$gene),                              file.path(output_dir, "DAVID_background.txt"))



# 08) create table of top functional terms ----
tab <- read.csv(paste0(output_dir,"/DAVID_functannotclusters.csv"), check.names = FALSE)


## 1) take top enriched clusters, 2) extract term from with min FDR from each cluster
top <- tab |>
  filter(Cluster <= 5) |>
  group_by(Cluster) |>
  slice_min(Benjamini, n = 1, with_ties = FALSE) |>
  ungroup() |>
  transmute(Cluster,
            enrichment_score = `Cluster Enrichment Score`,
            Category,
            term = sub("^[^~:]*[~:]", "", Term),
            Count, fold_enrichment = `Fold Enrichment`, Benjamini)
top



top_alt <- tab |>
  filter(grepl("BP|KEGG|REACTOME", Category)) |>
  group_by(Cluster) |>
  slice_min(Benjamini, n = 1, with_ties = FALSE) |>
  ungroup() |>
  slice_min(Cluster, n = 5) |>   
  transmute(Cluster,
            enrichment_score = `Cluster Enrichment Score`,
            Category,
            term = sub("^[^~:]*[~:]", "", Term),
            Count, fold_enrichment = `Fold Enrichment`, Benjamini)

top_alt

write.csv(top_alt, file.path(output_dir, "david_topterms.csv"), row.names = FALSE)


# 09) create table of downregulated top clsuters ----

## 1) take top enriched clusters, 2) extract term from with min FDR from each cluster

tab_neg <- read.csv(paste0(
  output_dir,"/DAVID_functannotclusters_neg.csv"), check.names = FALSE)

neg_top <- tab_neg |>
  filter(grepl("BP|KEGG|REACTOME", Category)) |>
  group_by(Cluster) |>
  slice_min(Benjamini, n = 1, with_ties = FALSE) |>
  ungroup() |>
  slice_min(Cluster, n = 5) |>   
  transmute(Cluster,
            enrichment_score = `Cluster Enrichment Score`,
            Category,
            term = sub("^[^~:]*[~:]", "", Term),
            Count, fold_enrichment = `Fold Enrichment`, Benjamini)

neg_top

write.csv(neg_top, file.path(output_dir, "david_negterms.csv"), row.names = FALSE)

