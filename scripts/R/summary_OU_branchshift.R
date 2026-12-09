# Summary outputs of branch-specific OU model
# Author H. Du
# Latest update 09.12.2026

# rm(list = ls())

### Set working dir ----
setwd()


### Load packages ----
# library()
library(convenience) # check convergence

### Load log file ----
args <- commandArgs(trailingOnly = TRUE)
model <- "OU"
Orth <- args[1]
Group <- args[2]

filepath <- paste0("results/rb/OU_branchshift/OU_", Orth, "_", Group, "_run_", 1:4, ".log")

file1 <- read.table(file = paste0("results/rb/OU_branchshift/OU_", Orth, "_", Group, "_run_1.log"), header = T)
file2 <- read.table(file = paste0("results/rb/OU_branchshift/OU_", Orth, "_", Group, "_run_2.log"), header = T)
file3 <- read.table(file = paste0("results/rb/OU_branchshift/OU_", Orth, "_", Group, "_run_3.log"), header = T)
file4 <- read.table(file = paste0("results/rb/OU_branchshift/OU_", Orth, "_", Group, "_run_4.log"), header = T)

convergence <- tryCatch({
  chk <- checkConvergence(list_files = filepath)
  
  if (isTRUE(chk$converged)) {
    TRUE
  } else {
    FALSE
  }
},
error = function(e) {
  warning(paste("WARNING: convergence check failed for", Orth, Group, "-", e$message))
  "WARNING"
}
)

table <- rbind(file1, file2, file3, file4)

sigma <- median(table$sigma)
alpha <- median(table$alpha)
pth <- median(table$p_th)
t_half <- median(table$t_half)
theta_root <- median(table$theta_root)

# upshift_prob.1.   <- mean(table$branch_delta.1. > 0)
# downshift_prob.1. <- mean(table$branch_delta.1. < 0)
upshift_prob.2.   <- mean(table$branch_delta.2. > 0)
downshift_prob.2. <- mean(table$branch_delta.2. < 0)
upshift_prob.3.   <- mean(table$branch_delta.3. > 0)
downshift_prob.3. <- mean(table$branch_delta.3. < 0)
upshift_prob.4.   <- mean(table$branch_delta.4. > 0)
downshift_prob.4. <- mean(table$branch_delta.4. < 0)
upshift_prob.5.   <- mean(table$branch_delta.5. > 0)
downshift_prob.5. <- mean(table$branch_delta.5. < 0)
upshift_prob.6.   <- mean(table$branch_delta.6. > 0)
downshift_prob.6. <- mean(table$branch_delta.6. < 0)
upshift_prob.7.   <- mean(table$branch_delta.7. > 0)
downshift_prob.7. <- mean(table$branch_delta.7. < 0)
upshift_prob.8.   <- mean(table$branch_delta.8. > 0)
downshift_prob.8. <- mean(table$branch_delta.8. < 0)
upshift_prob.9.   <- mean(table$branch_delta.9. > 0)
downshift_prob.9. <- mean(table$branch_delta.9. < 0)
upshift_prob.10.   <- mean(table$branch_delta.10. > 0)
downshift_prob.10. <- mean(table$branch_delta.10. < 0)


for (i in 1:10) {
  assign(paste0("theta.", i),
         median(table[[paste0("theta.", i, ".")]]))
  
  assign(paste0("lower.", i),
         as.numeric(quantile(table[[paste0("theta.", i, ".")]])[2]))
  
  assign(paste0("upper.", i),
         as.numeric(quantile(table[[paste0("theta.", i, ".")]])[4]))
}


output <- data.frame(Orth, convergence, sigma, alpha, pth, t_half, theta_root,
                # upshift_prob.1., downshift_prob.1.,
                upshift_prob.2., downshift_prob.2.,
                upshift_prob.3., downshift_prob.3.,
                upshift_prob.4., downshift_prob.4.,
                upshift_prob.5., downshift_prob.5.,
                upshift_prob.6., downshift_prob.6.,
                upshift_prob.7., downshift_prob.7.,
                upshift_prob.8., downshift_prob.8.,
                upshift_prob.9., downshift_prob.9.,
                upshift_prob.10., downshift_prob.10.,
                theta.1, theta.2, theta.3, theta.4, theta.5,
                theta.6, theta.7, theta.8, theta.9, theta.10,
                lower.1, lower.2, lower.3, lower.4, lower.5,
                lower.6, lower.7, lower.8, lower.9, lower.10,
                upper.1, upper.2, upper.3, upper.4, upper.5,
                upper.6, upper.7, upper.8, upper.9, upper.10)
outpath <- paste0("results/R/OU_branchshift/", Group, "/Orth_", Orth, ".csv")

write.table(output, 
            file = outpath, sep = ",", dec = ".", row.names = FALSE, col.names = TRUE, append = FALSE)



### Summarize shifts ----

process_shift_data <- function(df) {
  df <- na.omit(df)
  
  df <- df[df$convergence == "TRUE",]
  
  for (i in 2:10) {
    df[[paste0("upshift_prob_BF.", i, ".")]] <- df[[paste0("upshift_prob.", i, ".")]] / (1-df[[paste0("upshift_prob.", i, ".")]]) / # posterior
      ( 0.1 / (1 - 0.1) ) # prior
    df[[paste0("downshift_prob_BF.", i, ".")]] <- df[[paste0("downshift_prob.", i, ".")]] / (1-df[[paste0("downshift_prob.", i, ".")]]) / # posterior
      ( 0.1 / (1 - 0.1) ) # prior
    
    df[[paste0("shift.", i, ".")]] <- "no"
    df[[paste0("shift.", i, ".")]][df[[paste0("upshift_prob_BF.", i, ".")]] > 3.2 ] <- "up1"
    df[[paste0("shift.", i, ".")]][df[[paste0("downshift_prob_BF.", i, ".")]] > 3.2 ] <- "down1"
    df[[paste0("shift.", i, ".")]][df[[paste0("upshift_prob_BF.", i, ".")]] > 10 ] <- "up2"
    df[[paste0("shift.", i, ".")]][df[[paste0("downshift_prob_BF.", i, ".")]] > 10 ] <- "down2"
  }
  
  df <- df[, c("Orth", "shift.2.", "shift.3.", "shift.4.", "shift.5.",
               "shift.6.", "shift.7.", "shift.8.", "shift.9.", "shift.10.")]
  return(df)
}

BM <- read.csv("results/R/OU_branchshift/BM.csv")
BF <- read.csv("results/R/OU_branchshift/BF.csv")
HM <- read.csv("results/R/OU_branchshift/HM.csv")
HF <- read.csv("results/R/OU_branchshift/HF.csv")

BM <- BM[BM$convergence == "TRUE", ]
BF <- BF[BF$convergence == "TRUE", ]
HM <- HM[HM$convergence == "TRUE", ]
HF <- HF[HF$convergence == "TRUE", ]

branchshift_BM <- process_shift_data(BM)
branchshift_BF <- process_shift_data(BF)
branchshift_HM <- process_shift_data(HM)
branchshift_HF <- process_shift_data(HF)

write.csv(branchshift_BM, "results/R/OU_branchshift/branchshift_BM.csv", row.names = F)
write.csv(branchshift_BF, "results/R/OU_branchshift/branchshift_BF.csv", row.names = F)
write.csv(branchshift_HM, "results/R/OU_branchshift/branchshift_HM.csv", row.names = F)
write.csv(branchshift_HF, "results/R/OU_branchshift/branchshift_HF.csv", row.names = F)