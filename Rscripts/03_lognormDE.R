# setup ----

## paths
data_dir   <- "../data"
output_dir <- "../output/03_manual_DEanalysis"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

## packages
library(tidyverse)
library(pbapply)
library(ggrepel)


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


# ANOVA ----


## statistical analysis of condition's influence on gene expression
## (anova of model using organ and model using both organ and condition as explanatory variables)
pvals <- pbapply(tpm, 1, function(e){
  dat <- data.frame(y = log1p(e),
                    meta)
  m_organ <- lm(y ~ organ, data = dat)
  m_both <- lm(y ~ organ + condition, data=dat)
  test <- anova(m_organ, m_both)
  pval <- test$Pr[2]
  return(unname(pval))
})
class(pvals)
length(pvals)

## multiple testing correction
padj <- p.adjust(pvals, method = "bonferroni")


## analyze ANOVA results

### unadjusted p-values (verification of inflated FPR by multiple testing)
(nb_genes <- dim(tpm)[1])
stopifnot(nb_genes==length(pvals))
(DE_unadjusted <- length(pvals[pvals<0.05]))
(PR_unadjusted <- round((length(pvals[pvals<0.05])/nb_genes),3))


### adjusted p-values
stopifnot(nb_genes==length(padj))
(DE_adjusted <- length(padj[padj<0.05]))
(PR_adjusted <- round((length(padj[padj<0.05])/nb_genes),3))


anova_res <- data.frame(col1 = c(nb_genes,
                               DE_unadjusted,
                               DE_adjusted),
                        col2 = c("",
                                PR_unadjusted,
                                PR_adjusted),
                        row.names = c("number of genes",
                                      "DE, unadjusted",
                                      "DE, bonferroni MT-corrected"))
colnames(anova_res) <- c("absolute", "relative")
anova_res

write.table(anova_res,
            paste0(output_dir,"/MT_FPRinflation.tsv"),
            sep = "\t")


# expression LFC ----

## calculate FC for each gene (compared against mean per organ) 
fc <- pbapply(tpm, 1, function(e){
  avg_organ <- tapply(log1p(e), meta$organ, mean)
  return(exp(max(avg_organ) - min(avg_organ)))
})
class(fc)
head(fc)

## analyze FC
stopifnot(nb_genes==length(fc))
length(unique(fc))


# combine LFC & p-val calculations ----
DE_test <- function(expr,
                    cond,
                    ctrl = NULL,
                    covar = NULL,
                    padj_method = p.adjust.methods){
  pval_fc <- data.frame(t(pbapply(expr, 1, function(e){
    dat <- data.frame(y = log1p(e),
                      cond = cond)
    if (! is.null(covar))
      dat <- data.frame(dat, covar)
    
    m1 <- lm(y ~ ., data = dat)
    m0 <- lm(y ~ . - cond, data = dat)
    test <- anova(m1, m0)
    pval <- test$Pr[2]
    
    avgs <- tapply(log1p(e), cond, mean)
    if (! is.null(ctrl) && sum(cond %in% ctrl) > 0){
      fc <- exp(max(avgs[names(avgs) != ctrl]) - avgs[ctrl])
    } else{
      fc <- exp(max(avgs) - min(avgs))
    }
    
    return(c(pval = unname(pval), fc = unname(fc)))
  })), row.names = rownames(expr))
  padj <- p.adjust(pval_fc$pval, method = padj_method)
  return(data.frame(pval_fc, "padj" = padj)[,c("pval","padj","fc")])
}

res_DE <- DE_test(expr = tpm,
                  cond = meta$condition,
                  covar = meta %>% dplyr::select(organ)) %>%
  tibble::rownames_to_column("gene")

res_DE <- res_DE |> 
  mutate(DE = padj < 0.1 & fc > 2) |> 
  mutate(DEG = ifelse(DE, gene, NA))

## store results of manual DE analysis for subsequent use
write.table(res_DE,
            paste0(output_dir,"/manual_DE.tsv"),
            sep="\t",
            row.names = FALSE)


# visualize DE genes ----

ggplot(res_DE, aes(x = log(fc), y = -log10(padj), col=DE, label=DEG)) +
  geom_point() +
  geom_text_repel() +
  geom_vline(xintercept=c(log(2), 0), col="#303030", linetype="dotted") +
  geom_hline(yintercept=-log10(0.1), col="#303030", linetype="dotted") +
  scale_color_manual(values=c("#909090", "red")) +
  ggtitle("DEG steady state vs LCMV-infected condition") +
  theme_minimal() 
ggsave(paste0(output_dir,"/DEG.png"),
       height = 8,
       width = 8,
       dpi = 300)

# interpret results ----

## DE genes
# all IFN-inducible
# H2-Q6: Non-classical MHC I gene in the Q region of the H-2 locus
# Sp100: regulates chromatin and transcription, and is part of intrinsic antiviral defense
# Stat1: TF of the JAK-STAT pathway. drives ISG expression (antigen presentation, antiviral, antiproliferative genes)
# Ighg2c: Immunoglobulin heavy constant gamma 2c, encoding the IgG2c isotype in C57BL/6 
# Ly6a: GPI-anchored surface protein, a marker of hematopoietic stem and progenitor cells; modulates TCR signaling and cell adhesion/proliferation


## non-DE genes
# majority with missing values or values outside scale range

