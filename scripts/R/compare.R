# Comparing with Glaser-Schmitt2026
# Author Hdu
# Latest update 06.05.2026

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

  cat("Category", "#genes", "gene_list", file = output, sep = ",")
  cat("\n", file = output, sep = "", append = TRUE)
  
  cat("Shared", length(shared), file = output, sep = ",", append = TRUE)
  cat(",", paste(shared, collapse = ","), "\n", file = output, sep = "", append = TRUE)

  cat("OU_only", length(OU), file = output, sep = ",", append = TRUE)
  cat(",", paste(OU, collapse = ","), "\n", file = output, sep = "", append = TRUE)

  cat("gs_only", length(gs), file = output, sep = ",", append = TRUE)
  cat(",", paste(gs, collapse = ","), "\n", file = output, sep = "", append = TRUE)

}

compare_OU_gs(OU_h_FB, sbge_gs_h$fb, "results/R/comparison_head_FB.csv")
compare_OU_gs(OU_b_FB, sbge_gs_b$fb, "results/R/comparison_body_FB.csv")
compare_OU_gs(OU_b_MB, sbge_gs_b$mb, "results/R/comparison_body_MB.csv")

### All gene list
all_genes_body <- unique(c(sbge_gs_b$fb, sbge_gs_b$mb,
                     OU_b_FB, OU_b_MB))
all_genes_head <- unique(c(sbge_gs_h$fb, sbge_gs_h$mb,
                           OU_h_FB))

OU_body <- c()
gs_body <- c()
for (i  in all_genes_body) {
  if (i %in% OU_b_FB) {
    OU_body <- c(OU_body, "FB")
  } else if (i %in% OU_b_MB) {
    OU_body <- c(OU_body, "MB")
  } else {
    OU_body <- c(OU_body, "UB")
  }
  
  if (i %in% sbge_gs_b$fb) {
    gs_body <- c(gs_body, "FB")
  } else if (i %in% sbge_gs_b$mb) {
    gs_body <- c(gs_body, "MB")
  } else {
    gs_body <- c(gs_body, "UB")
  }
}
gene_list_body <- data.frame(Genes = all_genes_body,
                             OU = OU_body,
                             gs = gs_body)
gene_list_body$priority <- with(gene_list_body,
                                ifelse(OU == "FB" & gs == "FB", 1,
                                       ifelse(gs == "FB", 2,
                                              ifelse(OU == "FB", 3, 
                                                     ifelse(OU == "MB" & gs == "MB", 4,
                                                            ifelse(gs == "MB", 5,
                                                                   ifelse(OU == "MB", 6, 7))))))
)

gene_list_body <- gene_list_body[order(gene_list_body$priority), ]
write.csv(gene_list_body[,1:3], "results/R/gene_list_body.csv", row.names = FALSE)


OU_head <- c()
gs_head <- c()
for (i  in all_genes_head) {
  if (i %in% OU_h_FB) {
    OU_head <- c(OU_head, "FB")
  } else {
    OU_head <- c(OU_head, "UB")
  }
  
  if (i %in% sbge_gs_h$fb) {
    gs_head <- c(gs_head, "FB")
  } else if (i %in% sbge_gs_h$mb) {
    gs_head <- c(gs_head, "MB")
  } else {
    gs_head <- c(gs_head, "UB")
  }
}
gene_list_head <- data.frame(Genes = all_genes_head,
                             OU = OU_head,
                             gs = gs_head)
gene_list_head$priority <- with(gene_list_head,
                                ifelse(OU == "FB" & gs == "FB", 1,
                                       ifelse(gs == "FB", 2,
                                              ifelse(OU == "FB", 3, 
                                                     ifelse(OU == "MB" & gs == "MB", 4,
                                                            ifelse(gs == "MB", 5,
                                                                   ifelse(OU == "MB", 6, 7))))))
)

gene_list_head <- gene_list_head[order(gene_list_head$priority), ]
write.csv(gene_list_head[,1:3], "results/R/gene_list_head.csv", row.names = FALSE)
