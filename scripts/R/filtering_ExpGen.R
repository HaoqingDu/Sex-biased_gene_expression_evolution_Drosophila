# Filtering based on Expressed genes
# Author Hdu
# Latest update 25.07.2025

# The list of expressed genes are generated using DESeq2, by Dr. Amanda Glaser-Schmitt


### Set working dir ----
setwd("/home/hdu/Documents/Drosophila/")
# getwd()


### Load packages ----
library(ggplot2)


### Load lists ----

# anaB <- read.csv(file = "./data/AnalyzedGenes_DESeq2/analyzedgenes_anaB.csv", sep = ",")
# anaB <- anaB[,c("OMA_group")]

OMA_group <- function(group) {
  filepath <- paste0("./data/AnalyzedGenes_DESeq2/analyzedgenes_", group, ".csv")
  df <- read.csv(file = filepath, sep = ",")
  df <- df[, c("OMA_group")]
}

anaB <- OMA_group("anaB")
anaH <- OMA_group("anaH")
immB <- OMA_group("immB")
immH <- OMA_group("immH")
melB <- OMA_group("melB")
melH <- OMA_group("melH")
simB <- OMA_group("simB")
simH <- OMA_group("simH")
subB <- OMA_group("subB")
subH <- OMA_group("subH")
suzB <- OMA_group("suzB")
suzH <- OMA_group("suzH")

B <- Reduce(intersect, list(anaB, immB, melB, simB, subB, suzB))
# length(B)

H <- Reduce(intersect, list(anaH, immH, melH, simH, subH, suzH))
# length(H)

write.table(B, file = "results/R/filter_list/ExpGene_B.txt", row.names = F, col.names = F)
write.table(H, file = "results/R/filter_list/ExpGene_H.txt", row.names = F, col.names = F)
