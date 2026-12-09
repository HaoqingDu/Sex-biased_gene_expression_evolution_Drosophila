# Summary RevBayes log files
# Author Hdu
# Latest update 19.05.2025
# Here we focus on the output from simple OU model with multi-samples


### Set working dir ----
setwd("/home/hdu/projects/Drosophila/")
# getwd()


### Load packages ----
# library()

### Load log file ----
args <- commandArgs(trailingOnly = TRUE)
model <- "OU"
Orth <- args[1]
BH <- args[2]

### Check for convergence first
con_f <- read.csv(file = paste0("./results/rb/OUbs_v2/", BH, ".csv"), header = T)
con_m <- read.csv(file = paste0("./results/rb/OUbs_v2/", BH, ".csv"), header = T)

if (con_f[con_f$Orth == Orth, ]$convergence != TRUE | 
    con_m[con_m$Orth == Orth, ]$convergence != TRUE) {
  convergence = FALSE
} else {converegence = TRUE}


### Read files
filepath_M <- paste0("./results/rb/OUbs_v2/OU_", Orth, "_", BH, "M_run_", 1:4, ".log")

file1 <- read.table(file = paste0("./results/rb/OUbs_v2/OU_", Orth, "_", Group, "_run_1.log"), header = T)
file2 <- read.table(file = paste0("./results/rb/OUbs_v2/OU_", Orth, "_", Group, "_run_2.log"), header = T)
file3 <- read.table(file = paste0("./results/rb/OUbs_v2/OU_", Orth, "_", Group, "_run_3.log"), header = T)
file4 <- read.table(file = paste0("./results/rb/OUbs_v2/OU_", Orth, "_", Group, "_run_4.log"), header = T)
table_m <- rbind(file1, file2, file3, file4)

filepath_F <- paste0("./results/rb/OUbs_v2/OU_", Orth, "_", BH, "F_run_", 1:4, ".log")

file5 <- read.table(file = paste0("./results/rb/OUbs_v2/OU_", Orth, "_", Group, "_run_1.log"), header = T)
file6 <- read.table(file = paste0("./results/rb/OUbs_v2/OU_", Orth, "_", Group, "_run_2.log"), header = T)
file7 <- read.table(file = paste0("./results/rb/OUbs_v2/OU_", Orth, "_", Group, "_run_3.log"), header = T)
file8 <- read.table(file = paste0("./results/rb/OUbs_v2/OU_", Orth, "_", Group, "_run_4.log"), header = T)
table_f <- rbind(file5, file6, file7, file8)

### Compare sex bias on each branch
femalebias.prob.1 <- mean(table_f$theta.1 > table_m$theta.1)
femalebias.prob.2 <- mean(table_f$theta.2 > table_m$theta.2)
femalebias.prob.3  <- mean(table_f$theta.3  > table_m$theta.3)
femalebias.prob.4  <- mean(table_f$theta.4  > table_m$theta.4)
femalebias.prob.5  <- mean(table_f$theta.5  > table_m$theta.5)
femalebias.prob.6  <- mean(table_f$theta.6  > table_m$theta.6)
femalebias.prob.7  <- mean(table_f$theta.7  > table_m$theta.7)
femalebias.prob.8  <- mean(table_f$theta.8  > table_m$theta.8)
femalebias.prob.9  <- mean(table_f$theta.9  > table_m$theta.9)
femalebias.prob.10 <- mean(table_f$theta.10 > table_m$theta.10)

### Output
output <- data.frame(Orth,femalebias.prob.1,
                     femalebias.prob.2,
                     femalebias.prob.3,
                     femalebias.prob.4,
                     femalebias.prob.5,
                     femalebias.prob.6,
                     femalebias.prob.7,
                     femalebias.prob.8,
                     femalebias.prob.9,
                     femalebias.prob.10)

outpath <- paste0("./results/R/OUbs_v2", BH, "_bias.csv")

if (file.exists(outpath)) {
  write.table(output, 
              file = outpath, sep = ",", dec = ".", row.names = FALSE, col.names = FALSE, append = TRUE)
} else {
  write.table(output, 
              file = outpath, sep = ",", dec = ".", row.names = FALSE, col.names = TRUE, append = FALSE)
}