# Summary RevBayes log files
# Author Hdu
# Latest update 18.11.2025
# Here we focus on the output from simple OU model with multi-samples


### Set working dir ----
setwd("/home/hdu/projects/Drosophila/")
# getwd()


### Load packages ----
# library()
.libPaths("/home/hdu/R/x86_64-suse-linux-gnu-library/4.3")
.libPaths()
library(convenience) # check convergence

### Load log file ----
args <- commandArgs(trailingOnly = TRUE)
model <- "OU"
Orth <- args[1]
Group <- args[2]

filepath <- paste0("./results/rb/OUbs_v2/OU_", Orth, "_", Group, "_run_", 1:4, ".log")

file1 <- read.table(file = paste0("./results/rb/OUbs_v2/OU_", Orth, "_", Group, "_run_1.log"), header = T)
file2 <- read.table(file = paste0("./results/rb/OUbs_v2/OU_", Orth, "_", Group, "_run_2.log"), header = T)
file3 <- read.table(file = paste0("./results/rb/OUbs_v2/OU_", Orth, "_", Group, "_run_3.log"), header = T)
file4 <- read.table(file = paste0("./results/rb/OUbs_v2/OU_", Orth, "_", Group, "_run_4.log"), header = T)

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
downshift_prob.9. <- mean(table$branch_delta.9. > 0)
upshift_prob.10.   <- mean(table$branch_delta.10. > 0)
downshift_prob.10. <- mean(table$branch_delta.10. > 0)


theta.1 <- median(table$theta.1.)
theta.2 <- median(table$theta.2.)
theta.3 <- median(table$theta.3.)
theta.4 <- median(table$theta.4.)
theta.5 <- median(table$theta.5.)
theta.6 <- median(table$theta.6.)
theta.7 <- median(table$theta.7.)
theta.8 <- median(table$theta.8.)
theta.9 <- median(table$theta.9.)
theta.10 <- median(table$theta.10.) 

output <- cbind(Orth, convergence, sigma, alpha, pth, t_half, theta_root,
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
                theta.6, theta.7, theta.8, theta.9, theta.10)
outpath <- paste0("./results/R/OUbs_v2/", Group, "/Orth_", Orth, ".csv")

write.table(output, 
            file = outpath, sep = ",", dec = ".", row.names = FALSE, col.names = TRUE, append = FALSE)

