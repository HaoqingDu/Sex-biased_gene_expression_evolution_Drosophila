# Filtering Drosophila transcriptomics data
# Author Hdu
# Latest update 23.07.2025
#
# To filter the raw data
# Criteria: not less than two valid samples per species for each ortholog

### Set working dir ----

setwd("/home/hdu/Documents/Drosophila/")
# getwd()

### Load packages ----
# library()



### Load csv file ----

rawdata <- read.csv2(file = "./data/Drosophila Heads and Bodies Expression/HeadsBodies_1to1_TPM.csv",
                     sep = ",")
# head(cpm.rawdata)


### Parsing data ----

data <- rawdata
colnames(data)

# Remove unneccessary ID columns
data <- data[,-(1:10)]
colnames(data)

rownames(data) <- data[,1] # change rownames
data <- data[,-1]

# Categorize samples
samples.id <- colnames(data)
head(samples.id)

species <- substr(samples.id, start = 1, stop = 4)

sample.list <- strsplit(samples.id, "_")
sample <- matrix(unlist(sample.list), nrow = length(sample.list), byrow = T)[,1]
sexhb <- matrix(unlist(sample.list), nrow = length(sample.list), byrow = T)[,2]

filtered.list <- list(
  "BF" = c(),
  "BM" = c(),
  "HF" = c(),
  "HM" = c()
)

for (i in unique(sexhb)) { # categorize by sex+head/body
  data.subset <- data[, sexhb == i]
  sps.subset <- species[sexhb == i]
  
  for (j in 1:nrow(data.subset)) {
    data.orth <- as.numeric(data.subset[j,])
    
    data.orth <- split(data.orth, sps.subset) # separate by species
    
    skip <- FALSE
    
    for (vec in data.orth) {
      if (sum(vec != 0) < 2) {
        # stop for loop
        skip <- TRUE
        break
      }
    }
    
    if (skip) {
      next
    } else {
      filtered.list[[i]] <- c(filtered.list[[i]],
                              rownames(data.subset)[j])
    }
    
  }
  
}

write.table(filtered.list[["BF"]], file = "results/R/filter_list/filtered_BF.txt", sep = "\t",
            row.names = FALSE, col.names = FALSE, quote = FALSE)

write.table(filtered.list[["BM"]], file = "results/R/filter_list/filtered_BM.txt", sep = "\t",
            row.names = FALSE, col.names = FALSE, quote = FALSE)

write.table(filtered.list[["HF"]], file = "results/R/filter_list/filtered_HF.txt", sep = "\t",
            row.names = FALSE, col.names = FALSE, quote = FALSE)

write.table(filtered.list[["HM"]], file = "results/R/filter_list/filtered_HM.txt", sep = "\t",
            row.names = FALSE, col.names = FALSE, quote = FALSE)
