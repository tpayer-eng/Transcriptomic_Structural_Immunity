# setup ----

## paths
data_dir   <- "../data"
DEG_dir <- "../output/04_DESeq2_DEanalysis"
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
DEG <- read.table(paste0(DEG_dir,"/DEG.tsv"),
                  sep="\t",
                  header = T)


# export gene lists for DAVID ----

## DE genes
DE_genes <- data.frame(c(DEG$gene))
colnames(DE_genes) <- "name"
write.table(DE_genes,
            paste0(output_dir,"/DE_genes.txt"),
            quote = F,
            row.names = F)

## BG genes
mask <- rowMeans(tpm > 0) >= 0.5 | rowMeans(tpm) >= 1 
tpm <- tpm[which(mask),]
BG_genes <- data.frame(c(rownames(tpm)))
colnames(BG_genes) <- "name"
write.table(BG_genes,
            paste0(output_dir,"/BG_genes.txt"),
            quote = F,
            row.names = F)


# perform functional annotation on DAVID page ----
## manually done
## (according to github tutorial instructions)


# analyze functional annotation ----
david_names <- read.csv(paste0(output_dir,"/david_genenames.csv"),
                       sep=",",
                       header = T)
david_names <- david_names |> 
  select(User.ID, Gene.Name, Species) |> 
  rename(Gene.Abbreviation = User.ID)
head(david_names)


topterms <- read.csv(paste0(output_dir,"/david_topterms.csv"),
                     sep=",",
                     header = T)


# and: take a look at gene-term associations (jpeg)

