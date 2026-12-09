# Parsing Drosophila gene expression data
# Author Hdu
# Latest update 09.12.2026
#
# To transfer CPM csv file into a nex file that RevBayes can work with

### Set working dir ----

setwd("/home/hdu/Documents/Drosophila/")
# getwd()

### Load packages ----
# library()



### Load csv file ----

rawdata <- read.csv2(file = "./data/Drosophila Heads and Bodies Expression/HeadsBodies_1to1_TPM.csv",
                      sep = ",")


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

# Write species_map.txt for RevBayes
# map <- matrix(unique(sample), ncol = 1)
# map <- cbind(map, substr(map[,1], 1, 4))
# map <- cbind(map, 0)
# colnames(map) <- c("Taxon", "Species", "Age")
# 
# write.table(map, "data/species_map.txt", sep = "\t",
#             row.names = FALSE, col.names = TRUE, quote = FALSE)


for (i in 1:length(unique(sexhb))) { # categorize by sex+head/body
  data.subset <- data[, sexhb == unique(sexhb)[i]]
  
  for (j in 1:nrow(data.subset)) { # nrow(data.subset)
    nex.matrix <- as.numeric(data.subset[j,])
    nex.matrix <- matrix(nex.matrix, ncol = 1)
    
    # log-transform the data
    nex.matrix_log <- apply(nex.matrix, 1, function(x) {
      if (x == 0) {
        "?"
      } else {
        log(x)
      }
    })
    nex.matrix_log <- matrix(nex.matrix_log, nrow = nrow(nex.matrix))
    
    rownames(nex.matrix_log) <- unique(sample)
    colnames(nex.matrix_log) <- rownames(data)[j]
    trait.name <- paste("Orth", rownames(data)[j], unique(sexhb)[i], sep = "_")
    
    # Define NEXUS file content
    nexus_content <- c(
      "#NEXUS",
      "BEGIN DATA;",
      paste("DIMENSIONS NTAX=", nrow(nex.matrix_log), " NCHAR=", ncol(nex.matrix), ";", sep = ""),
      "FORMAT DATATYPE=CONTINUOUS MISSING=? GAP=-;",
      "MATRIX",
      paste(rownames(nex.matrix_log), apply(nex.matrix_log, 1, paste, collapse = ""), collapse = "\n"),
      ";",
      "END;"
    )
    
    # Write to a .nex file
    output.file <- paste(trait.name, ".nex", sep = "") # add dir path
    output.file <- file.path("data/expression_TPM", output.file)
    writeLines(nexus_content, output.file)
  }
  
}