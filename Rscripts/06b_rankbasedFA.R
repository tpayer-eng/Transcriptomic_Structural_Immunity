# setup ----

## paths
data_dir   <- "../data"
DEG_grouped_dir <- "../output/05_DEG_grouping"
output_dir <- "../output/06_functionalannotation"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

## packages
library(tidyverse)


# data import ----

## data
dd <- readRDS(paste0(data_dir,"/geneexprmat/cnt_tpm_meta.rds"))
counts <- dd$counts
tpm <- dd$tpm
meta <- dd$meta

## DEG 
DEG <- read.table(paste0(DEG_grouped_dir,"/DEG_grouped.tsv"),
                  sep="\t",
                  header = T)

## only use actually expressed genes as input
mask <- rowMeans(tpm > 0) >= 0.5 | rowMeans(tpm) >= 1 
tpm <- tpm[which(mask),]




# define reference level ----

## load function DE test
DE_brainss <- DE_test(expr = tpm,
                 cond = meta$Layer == "L4",
                 ctrl = "FALSE",
                 covar = meta %>% dplyr::select(Individual)) %>%
  tibble::rownames_to_column("gene")
