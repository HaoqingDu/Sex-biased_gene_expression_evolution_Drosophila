# Comparing with Glaser-Schmitt2026
# Author Hdu
# Latest update 10.12.2026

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
OU_h_FB <- read.csv("./results/R/conserved_FB_head_BF32.csv", header = F)
OU_h_MB <- read.csv("./results/R/conserved_MB_head_BF32.csv", header = F)

OU_b_FB <- read.csv("./results/R/conserved_FB_body_BF32.csv", header = F)
OU_b_MB <- read.csv("./results/R/conserved_MB_body_BF32.csv", header = F)

# The raw exp file
# this is to translate the gene list from OU analysis
exp_data <- read.csv2(file = "./data/Drosophila Heads and Bodies Expression/HeadsBodies_1to1_TPM.csv",
                      sep = ",")
gene_table <- exp_data[, c(6, 9, 11)] # 6: FBgn, 9: GeneName_Flybase, 11: OMAgroup

# Translation
OU_h_FB <- gene_table[match(OU_h_FB[[1]], gene_table$OMA_group),]
OU_h_MB <- gene_table[match(OU_h_MB[[1]], gene_table$OMA_group),]
OU_b_FB <- gene_table[match(OU_b_FB[[1]], gene_table$OMA_group),]
OU_b_MB <- gene_table[match(OU_b_MB[[1]], gene_table$OMA_group),]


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

compare_OU_gs(OU_h_FB$FBgn, sbge_gs_h$fb, "results/R/comparison_head_FB_BF10.csv")
compare_OU_gs(OU_h_MB$FBgn, sbge_gs_h$mb, "results/R/comparison_body_FB_BF10.csv")
compare_OU_gs(OU_b_FB, sbge_gs_b$fb, "results/R/comparison_body_FB_BF10.csv")
compare_OU_gs(OU_b_MB, sbge_gs_b$mb, "results/R/comparison_body_MB_BF10.csv")

### All gene list
all_genes_body <- unique(c(sbge_gs_b$fb, sbge_gs_b$mb,
                     OU_b_FB$FBgn, OU_b_MB$FBgn))
all_genes_head <- unique(c(sbge_gs_h$fb, sbge_gs_h$mb,
                           OU_h_FB$FBgn, OU_h_MB$FBgn))
GeneName <- c()
OMA <- c()
OU_body <- c()
gs_body <- c()
for (i  in all_genes_body) {
  
  GeneName <- c(GeneName, 
                gene_table$GeneName_Flybase[gene_table$FBgn == i])
  OMA <- c(OMA, 
           gene_table$OMA_group[gene_table$FBgn == i])
  
  if (i %in% OU_b_FB$FBgn) {
    OU_body <- c(OU_body, "FB")
  } else if (i %in% OU_b_MB$FBgn) {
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
gene_list_body <- data.frame(FBgn = all_genes_body,
                             GeneName_Flybase = GeneName,
                             OMA_group = OMA,
                             OU = OU_body,
                             DEseq2 = gs_body)
gene_list_body$priority <- with(gene_list_body,
                                ifelse(OU == "FB" & DEseq2 == "FB", 1,
                                       ifelse(DEseq2 == "FB", 2,
                                              ifelse(OU == "FB", 3, 
                                                     ifelse(OU == "MB" & DEseq2 == "MB", 4,
                                                            ifelse(DEseq2 == "MB", 5,
                                                                   ifelse(OU == "MB", 6, 7))))))
)

gene_list_body <- gene_list_body[order(gene_list_body$priority), ]
write.csv(gene_list_body[,1:5], "results/R/gene_list_body_BF32.csv", row.names = FALSE)


GeneName <- c()
OMA <- c()
OU_head <- c()
gs_head <- c()
for (i  in all_genes_head) {
  
  GeneName <- c(GeneName, 
                gene_table$GeneName_Flybase[gene_table$FBgn == i])
  OMA <- c(OMA, 
           gene_table$OMA_group[gene_table$FBgn == i])
  
  if (i %in% OU_h_FB$FBgn) {
    OU_head <- c(OU_head, "FB")
  } else if (i %in% OU_h_MB$FBgn) {
    OU_head <- c(OU_head, "MB")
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
gene_list_head <- data.frame(FBgn = all_genes_head,
                             GeneName_Flybase = GeneName,
                             OMA_group = OMA,
                             OU = OU_head,
                             DEseq2 = gs_head)
gene_list_head$priority <- with(gene_list_head,
                                ifelse(OU == "FB" & DEseq2 == "FB", 1,
                                       ifelse(DEseq2 == "FB", 2,
                                              ifelse(OU == "FB", 3, 
                                                     ifelse(OU == "MB" & DEseq2 == "MB", 4,
                                                            ifelse(DEseq2 == "MB", 5,
                                                                   ifelse(OU == "MB", 6, 7))))))
)

gene_list_head <- gene_list_head[order(gene_list_head$priority), ]
write.csv(gene_list_head[,1:5], "results/R/gene_list_head_BF32.csv", row.names = FALSE)

### Sex-biased optima vs. Sex-biased expression
opt_body <- read.csv("results/R/body_SB.csv")
opt_head <- read.csv("results/R/head_SB.csv")


# Translate
if (!exists("gene_table")) {
  exp_data <- read.csv2(file = "./data/Drosophila Heads and Bodies Expression/HeadsBodies_1to1_TPM.csv",
                        sep = ",")
  gene_table <- exp_data[, c(6,11)] # 6: FBgn, 11: OMAgroup
  
}

opt_body$FBgn <- gene_table$FBgn[match(opt_body$Orth, gene_table$OMA_group)]
opt_head$FBgn <- gene_table$FBgn[match(opt_head$Orth, gene_table$OMA_group)]

opt_body <- opt_body[, c(12, 7:2)]  # only keep tip branches
colnames(opt_body)[2:7] <- c("mel_B", "sim_B", "suz_B", "ana_B", "sub_B", "imm_B")
opt_body[2:7][opt_body[2:7] == "UB"] = 1
opt_body[2:7][opt_body[2:7] == "FB"] = 2
opt_body[2:7][opt_body[2:7] == "MB"] = 3

merged_body <- merge(
  opt_body,
  sbge_gs_b,
  by = "FBgn",
  suffixes = c("_opt", "_sbge")
)

merged_body$match_count <- sapply(1:nrow(merged_body), function(i) {
  sum(
    merged_body[i, 2:7] == merged_body[i, 8:13]
  )
})

opt_head <- opt_head[, c(12, 7:2)]  # only keep tip branches
colnames(opt_head)[2:7] <- c("mel_B", "sim_B", "suz_B", "ana_B", "sub_B", "imm_B")
opt_head[2:7][opt_head[2:7] == "UB"] = 1
opt_head[2:7][opt_head[2:7] == "FB"] = 2
opt_head[2:7][opt_head[2:7] == "MB"] = 3

merged_head <- merge(
  opt_head,
  sbge_gs_h,
  by = "FBgn",
  suffixes = c("_opt", "_sbge")
)

merged_head$match_count <- sapply(1:nrow(merged_head), function(i) {
  sum(
    merged_head[i, 2:7] == merged_head[i, 8:13]
  )
})
