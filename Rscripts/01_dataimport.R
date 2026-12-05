# setup ----

## paths (run from the scripts directory: cd /systemsgenomics_project/R/scripts)
data_dir   <- "../data"
output_dir <- "../data/geneexprmat"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

## packages
library(tidyverse)


# data import & wrangling ----

## gene expression

### generic function for extracting column from RSEM output
read_col <- function(col) {
  sapply(samples, function(sample) {
    file <- paste0(data_dir,
                   "/RSEM_quantifications/",
                   sample,
                   "/",
                   sample,
                   ".genes.results")
    quant <- read.csv(file, sep = "\t", header = TRUE)
    setNames(quant[[col]], quant$gene_id)
  })
}

### metadata
meta_full <- read.csv(paste0(data_dir,"/metadata.csv"), sep=",", header=T)

meta <- read.csv(paste0(data_dir,"/metadata.csv"), sep=",", header=T) %>%
  dplyr::select(c("Run","cell_type","condition", "organ"))

meta$condition <- factor(meta$condition, 
                            levels=c("steady_state",
                                     "LCMVd8"))

### samples
samples <- meta$Run


### tpm (for heatmaps, pca, etc)
tpm <- read_col("TPM")

### counts (for DESeq2, edgeR, etc)
counts <- round(read_col("expected_count"))


## verification of correct import
stopifnot(identical(colnames(tpm), meta$Run),
          identical(colnames(counts), meta$Run))


# export to data storage ----
saveRDS(list(counts = counts, tpm = tpm, meta = meta),
        file.path(output_dir, "cnt_tpm_meta.rds"))




