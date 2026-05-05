# Comparing with Glaser-Schmitt2026
# Author Hdu
# Latest update 05.05.2026

rm(list = ls())

### Set working dir ----
setwd("/home/hdu/Documents/Drosophila/")
# getwd()

### Read csv files ----

# Sex-biased gene expression list from Glaser-Schmitt2026
sbge_gs <- read.csv("./data/SexBiasMatrix_Pvalue.csv")

sbge_gs_h <- sbge_gs[, c(1, 2:7)] # head
sbge_gs_b <- sbge_gs[, c(1, 8:13)] # body

get_SB_list <- function(df) {
  genes <- df[,1]
  df <- df[, 2:7]
  
  fb <- genes[rowSums(df == 2) == ncol(df)]
  mb <- genes[rowSums(df == 3) == ncol(df)]
  
  list(fb = fb, mb = mb)
}

sbge_gs_h <- get_SB_list(sbge_gs_h)
sbge_gs_b <- get_SB_list(sbge_gs_b)


# Sex-biased gene expression list from OU analysis
OU_h_FB <- read.csv("./results/R/conserved_FB_head.csv", header = F)
# OU_h_MB <- read.csv("./results/R/conserved_MB_head.csv", header = F) # empty list

OU_b_FB <- read.csv("./results/R/conserved_FB_body.csv", header = F)
OU_b_MB <- read.csv("./results/R/conserved_MB_body.csv", header = F)

# The raw exp file
# this is to translate the gene list from OU analysis
exp_data <- read.csv2(file = "./data/Drosophila Heads and Bodies Expression/HeadsBodies_1to1_TPM.csv",
                      sep = ",")
gene_table <- exp_data[, c(6,11)] # 6: FBgn, 11: OMAgroup

# Translation
OU_h_FB <- gene_table$FBgn[match(OU_h_FB[[1]], gene_table$OMA_group)]
OU_b_FB <- gene_table$FBgn[match(OU_b_FB[[1]], gene_table$OMA_group)]
OU_b_MB <- gene_table$FBgn[match(OU_b_MB[[1]], gene_table$OMA_group)]


### Find the overlappings
compare_OU_gs <- function(OU_df, gs_df, output) {
  shared <- intersect(OU_df, gs_df)
  OU <- setdiff(OU_df, gs_df)
  gs <- setdiff(gs_df, OU_df)

  cat("Shared", length(shared), file = output, sep = ",")
  cat(",", paste(shared, collapse = ","), "\n", file = output, sep = "", append = TRUE)

  cat("OU_only", length(OU), file = output, sep = ",", append = TRUE)
  cat(",", paste(OU, collapse = ","), "\n", file = output, sep = "", append = TRUE)

  cat("gs_only", length(gs), file = output, sep = ",", append = TRUE)
  cat(",", paste(gs, collapse = ","), "\n", file = output, sep = "", append = TRUE)

}

compare_OU_gs(OU_h_FB, sbge_gs_h$fb, "results/R/comparison_head_FB.csv")
