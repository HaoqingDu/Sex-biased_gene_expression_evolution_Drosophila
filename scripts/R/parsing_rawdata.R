# Parsing Drosophila transcriptomics data
# Author Hdu
# Latest update 14.07.2025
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
# sex <- substr(sexhb, 1, 1)
# hb <- substr(sexhb, 2, 2)

# Write species_map.txt for RevBayes
# map <- matrix(unique(sample), ncol = 1)
# map <- cbind(map, substr(map[,1], 1, 4))
# map <- cbind(map, 0)
# colnames(map) <- c("Taxon", "Species", "Age")
# 
# write.table(map, "data/species_map.txt", sep = "\t",
#             row.names = FALSE, col.names = TRUE, quote = FALSE)

# Transfer data into a nex matrix
# samples as row names, each gene expression value as a column
# Use for loops?

# create a job map for slurm job array
job.map <- matrix(NA, nrow = nrow(data)*length(unique(sexhb)), ncol = 3)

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
    output.file <- file.path("./data/expression_TPM", output.file)
    # writeLines(nexus_content, output.file)
    
    # write information to job map
    job.id = (j-1)*4 + i
    job.info <- c(output.file, rownames(data)[j], unique(sexhb)[i])
    job.map[job.id, ] <- job.info
  }
  
}

# write job map
write.table(job.map, "data/expression_TPM/job_map.txt", sep = "\t",
            row.names = TRUE, col.names = FALSE, quote = FALSE)



# Parse data to generate var files
# Dirty
for (i in 1:length(unique(sexhb))) { # categorize by sex+head/body
  data.subset <- data[, sexhb == unique(sexhb)[i]]
  species.subset <- species[sexhb == unique(sexhb)[i]]
  
  for (j in 1:nrow(data.subset)) { # nrow(data.subset)
    Orth <- data.subset[j,]
    
    nex.matrix <- matrix(ncol = 2)[-1,]
    
    for (k in 1:length(unique(species.subset))) {
      
      sps <- unique(species.subset)[k]
      expression <- Orth[species.subset == sps]
      if (sum(expression != 0) == 0 | sum(expression != 0) == 1) { # all zero or only one valid value
        expression.var <- "?"
      } else {
        expression <- expression[expression != 0]
        expression.log <- log(as.numeric(expression)) 
        expression.var <- log(sd(expression.log))
      }
      
      nex.matrix <- rbind(nex.matrix, c(sps, expression.var))
      
    }

    # colnames(nex.matrix_log) <- rownames(data)[j]
    trait.name <- paste("Orthvar", rownames(Orth), unique(sexhb)[i], sep = "_")
    
    # Define NEXUS file content
    nexus_content <- c(
      "#NEXUS",
      "BEGIN DATA;",
      paste("DIMENSIONS NTAX=", nrow(nex.matrix), " NCHAR=", 1, ";", sep = ""),
      "FORMAT DATATYPE=CONTINUOUS MISSING=? GAP=-;",
      "MATRIX",
      apply(
        nex.matrix, 1, function(x) paste(names(x), paste(x, collapse = " "), sep = " ")
      ),
      ";",
      "END;"
    )
    
    # Write to a .nex file
    output.file <- paste(trait.name, ".nex", sep = "") # add dir path
    output.file <- file.path("./data/expression_TPM_var", output.file)
    writeLines(nexus_content, output.file)
  }
}

# Clean

dirty.list <- matrix(ncol = 2)[-1,]
colnames(dirty.list) <- c("Orth", "Cat")

for (i in 1:length(unique(sexhb))) { # categorize by sex+head/body
  data.subset <- data[, sexhb == unique(sexhb)[i]]
  species.subset <- species[sexhb == unique(sexhb)[i]]
  
  for (j in 1:nrow(data.subset)) { # nrow(data.subset)
    Orth <- data.subset[j,]
    
    # Skip this orthogroup if any expression value is zero
    if (any(Orth == 0)) {
      dirty.list <- rbind(dirty.list, c(rownames(Orth), unique(sexhb)[i]))
      next
    }
    
    nex.matrix <- matrix(ncol = 2)[-1,]
    
    for (k in 1:length(unique(species.subset))) {
      
      sps <- unique(species.subset)[k]
      expression <- Orth[species.subset == sps]
      # expression <- expression[expression != 0]
      expression.log <- log(as.numeric(expression)) 
      expression.mean <- log(sd(expression.log))
      
      nex.matrix <- rbind(nex.matrix, c(sps, expression.mean))
      
    }
    
    # colnames(nex.matrix_log) <- rownames(data)[j]
    trait.name <- paste("Orthvar", rownames(Orth), unique(sexhb)[i], sep = "_")
    
    # Define NEXUS file content
    nexus_content <- c(
      "#NEXUS",
      "BEGIN DATA;",
      paste("DIMENSIONS NTAX=", nrow(nex.matrix), " NCHAR=", 1, ";", sep = ""),
      "FORMAT DATATYPE=CONTINUOUS MISSING=? GAP=-;",
      "MATRIX",
      apply(
        nex.matrix, 1, function(x) paste(names(x), paste(x, collapse = " "), sep = " ")
      ),
      ";",
      "END;"
    )
    
    # Write to a .nex file
    output.file <- paste(trait.name, ".nex", sep = "") # add dir path
    output.file <- file.path("./data/expression_TPM_var_clean", output.file)
    writeLines(nexus_content, output.file)
  }
}

write.csv(dirty.list, file = "data/expression_TPM_var_clean/dirty_list.csv")


# Parse data to generate mean files

# Dirty

for (i in 1:length(unique(sexhb))) { # categorize by sex+head/body
  data.subset <- data[, sexhb == unique(sexhb)[i]]
  species.subset <- species[sexhb == unique(sexhb)[i]]
  
  for (j in 1:nrow(data.subset)) { # nrow(data.subset)
    Orth <- data.subset[j,]
    
    nex.matrix <- matrix(ncol = 2)[-1,]
    
    for (k in 1:length(unique(species.subset))) {
      
      sps <- unique(species.subset)[k]
      expression <- Orth[species.subset == sps]
      if (sum(expression != 0) == 0) { # all zero values
        expression.mean <- "?"
        # print(rownames(Orth))
      } else {
        expression <- expression[expression != 0]
        expression.log <- log(as.numeric(expression)) 
        expression.mean <- mean(expression.log)
      }
      
      nex.matrix <- rbind(nex.matrix, c(sps, expression.mean))
      
    }
    
    # colnames(nex.matrix_log) <- rownames(data)[j]
    trait.name <- paste("Orth", rownames(Orth), unique(sexhb)[i], sep = "_")
    
    # Define NEXUS file content
    nexus_content <- c(
      "#NEXUS",
      "BEGIN DATA;",
      paste("DIMENSIONS NTAX=", nrow(nex.matrix), " NCHAR=", 1, ";", sep = ""),
      "FORMAT DATATYPE=CONTINUOUS MISSING=? GAP=-;",
      "MATRIX",
      apply(
        nex.matrix, 1, function(x) paste(names(x), paste(x, collapse = " "), sep = " ")
      ),
      ";",
      "END;"
    )
    
    # Write to a .nex file
    output.file <- paste(trait.name, ".nex", sep = "") # add dir path
    output.file <- file.path("./data/expression_TPM_mean", output.file)
    writeLines(nexus_content, output.file)
  }
}

# Clean

dirty.list <- matrix(ncol = 2)[-1,]
colnames(dirty.list) <- c("Orth", "Cat")

for (i in 1:length(unique(sexhb))) { # categorize by sex+head/body
  data.subset <- data[, sexhb == unique(sexhb)[i]]
  species.subset <- species[sexhb == unique(sexhb)[i]]
  
  for (j in 1:nrow(data.subset)) { # nrow(data.subset)
    Orth <- data.subset[j,]
    
    # Skip this orthogroup if any expression value is zero
    if (any(Orth == 0)) {
      dirty.list <- rbind(dirty.list, c(rownames(Orth), unique(sexhb)[i]))
      next
    }
    
    nex.matrix <- matrix(ncol = 2)[-1,]
    
    for (k in 1:length(unique(species.subset))) {
      
      sps <- unique(species.subset)[k]
      expression <- Orth[species.subset == sps]
      # expression <- expression[expression != 0]
      expression.log <- log(as.numeric(expression)) 
      expression.mean <- mean(expression.log)
      
      nex.matrix <- rbind(nex.matrix, c(sps, expression.mean))
      
    }
    
    # colnames(nex.matrix_log) <- rownames(data)[j]
    trait.name <- paste("Orth", rownames(Orth), unique(sexhb)[i], sep = "_")
    
    # Define NEXUS file content
    nexus_content <- c(
      "#NEXUS",
      "BEGIN DATA;",
      paste("DIMENSIONS NTAX=", nrow(nex.matrix), " NCHAR=", 1, ";", sep = ""),
      "FORMAT DATATYPE=CONTINUOUS MISSING=? GAP=-;",
      "MATRIX",
      apply(
        nex.matrix, 1, function(x) paste(names(x), paste(x, collapse = " "), sep = " ")
      ),
      ";",
      "END;"
    )
    
    # Write to a .nex file
    output.file <- paste(trait.name, ".nex", sep = "") # add dir path
    output.file <- file.path("./data/expression_TPM_mean_clean", output.file)
    writeLines(nexus_content, output.file)
  }
}

write.csv(dirty.list, file = "data/expression_TPM_mean_clean/dirty_list.csv")


##

Orth.list <- rownames(data)
write(Orth.list, file = "Orth.txt")



for (i in 1:1) { # categorize by sex+head length(unique(sexhb)
  data.subset <- data[, sexhb == unique(sexhb)[i]]
  species.subset <- species[sexhb == unique(sexhb)[i]]
  
  var.list <- data.frame(ncol = 6)[-1,]
  
  for (j in 1:nrow(data.subset)) { # nrow(data.subset)
    Orth <- data.subset[j,]
    
    expression.var <- c()
    
    expression.mean <- c()
    
    for (k in 1:length(unique(species.subset))) {
      
      sps <- unique(species.subset)[k]
      expression <- Orth[species.subset == sps]
      
      if (sum(expression != 0) == 0) { # all zero or only one valid value
        expression.var <- c(expression.var, NA)
        expression.mean <- c(expression.mean, NA)
      }  else if (sum(expression != 0) == 1) {
        expression.var <- c(expression.var, NA)
        expression.mean <- c(expression.mean, log(as.numeric(expression[expression != 0])))
      } else {
        expression <- expression[expression != 0]
        expression.log <- log(as.numeric(expression))
        expression.mean <- c(expression.mean, )
        expression.var <- c(expression.var, sd(expression.log))
      }
      
    }
    
    var.list <- rbind(var.list, c(Orth, sd(expression.mean), expression.var))

  }
}
