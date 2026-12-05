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



# DEG grouping ----

## according to condition
DEG$direction <- ifelse(DEG$log2FoldChange > 0, "up", "down")
table(DEG$direction)

