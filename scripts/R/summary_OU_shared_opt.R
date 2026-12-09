# Summarizing the outputs of OU model with a shared optimum
# Author H. Du
# Latest update 09.12.2026

# rm(list = ls())

### Set working dir ----
# setwd()
# getwd()

### Load data ----
# create matrices to write down values

mat_sigma <- matrix(NA, ncol = 5)
colnames(mat_sigma) <- c("Ortho", "BF", "BM", "HF", "HM")
mat_sigma <- mat_sigma[-1,]

mat_alpha <- matrix(NA, ncol = 5)
colnames(mat_alpha) <- c("Ortho", "BF", "BM", "HF", "HM")
mat_alpha <- mat_alpha[-1,]

mat_theta <- matrix(NA, ncol = 7)
colnames(mat_theta) <- c("Ortho", "BF", "BM", "HF", "HM", "bf_body", "bf_head")
mat_theta <- mat_theta[-1,]

mat_half <- matrix(NA, ncol = 7)
colnames(mat_half) <- c("Ortho", "BF", "BM", "HF", "HM", "bf_body", "bf_head")
mat_half <- mat_half[-1,]

mat_st_var <- matrix(NA, ncol = 5)
colnames(mat_st_var) <- c("Ortho", "BF", "BM", "HF", "HM")
mat_st_var <- mat_st_var[-1,]

OrthoID <- read.csv("data/Orth.txt", header = F)

for (orth in OrthoID) {
  
  filepath1 <- paste0("results/rb/OU_shared_opt/BF/OU_", orth, "_", "BF.log")
  filepath2 <- paste0("results/rb/OU_shared_opt/BM/OU_", orth, "_", "BM.log")
  filepath3 <- paste0("results/rb/OU_shared_opt/HF/OU_", orth, "_", "HF.log")
  filepath4 <- paste0("results/rb/OU_shared_opt/HM/OU_", orth, "_", "HM.log")
  
  table1 <- if (file.exists(filepath1)) {
    read.table(filepath1, sep = "\t", header = TRUE)
  } else {
    data.frame(sigma = NA, alpha = NA, theta = NA, t_half = NA, 
               species_var.1. = NA, species_var.2. = NA, species_var.3. = NA, 
               species_var.4. = NA, species_var.5. = NA, species_var.6. = NA)
  }
  
  table2 <- if (file.exists(filepath2)) {
    read.table(filepath2, sep = "\t", header = TRUE)
  } else {
    data.frame(sigma = NA, alpha = NA, theta = NA, t_half = NA, 
               species_var.1. = NA, species_var.2. = NA, species_var.3. = NA, 
               species_var.4. = NA, species_var.5. = NA, species_var.6. = NA)
  }
  
  table3 <- if (file.exists(filepath3)) {
    read.table(filepath3, sep = "\t", header = TRUE)
  } else {
    data.frame(sigma = NA, alpha = NA, theta = NA, t_half = NA,
               species_var.1. = NA, species_var.2. = NA, species_var.3. = NA,
               species_var.4. = NA, species_var.5. = NA, species_var.6. = NA)
  }

  table4 <- if (file.exists(filepath4)) {
    read.table(filepath4, sep = "\t", header = TRUE)
  } else {
    data.frame(sigma = NA, alpha = NA, theta = NA, t_half = NA,
               species_var.1. = NA, species_var.2. = NA, species_var.3. = NA,
               species_var.4. = NA, species_var.5. = NA, species_var.6. = NA)
  }
  
  
  sigma <- c(orth, median(table1$sigma), median(table2$sigma), median(table3$sigma), median(table4$sigma))
  alpha <- c(orth, median(table1$alpha), median(table2$alpha), median(table3$alpha), median(table4$alpha))
  theta <- c(orth, median(table1$theta), median(table2$theta), median(table3$theta), median(table4$theta))
  
  bf_body_theta <- if (!all(is.na(table1$theta)) && !all(is.na(table2$theta))) {
    mean(table1$theta > table2$theta) / (1-mean(table1$theta > table2$theta))
  } else {
    NA
  }
  
  bf_head_theta <- if (!all(is.na(table3$theta)) && !all(is.na(table4$theta))) {
    mean(table3$theta > table4$theta) / (1-mean(table3$theta > table4$theta))
  } else {
    NA
  }
  
  theta <- c(theta, bf_body_theta, bf_head_theta)
  
  half <- c(orth, median(table1$t_half), median(table2$t_half), median(table3$t_half), median(table4$t_half))
  
  bf_body_half <- if (!all(is.na(table1$t_half)) && !all(is.na(table2$t_half))) {
    mean(table1$t_half > table2$t_half) / (1-mean(table1$t_half > table2$t_half))
  } else {
    NA
  }
  
  bf_head_half <- if (!all(is.na(table3$t_half)) && !all(is.na(table4$t_half))) {
    mean(table3$t_half > table4$t_half) / (1-mean(table3$t_half > table4$t_half))
  } else {
    NA
  }

  half <- c(half, bf_body_half, bf_head_half)
  
  half <- c(half, bf_body_half)
  
  st_var1 <- median(
    table1$sigma^2 / (2*table1$alpha)
  )
  
  st_var2 <- median(
    table2$sigma^2 / (2*table2$alpha)
  )
  
  st_var3 <- median(
    table3$sigma^2 / (2*table3$alpha)
  )

  st_var4 <- median(
    table4$sigma^2 / (2*table4$alpha)
  )
  
  st_var <- c(orth, st_var1, st_var2, st_var3, st_var4)
  
  mat_sigma <- rbind(mat_sigma, sigma)
  mat_alpha <- rbind(mat_alpha, alpha)
  mat_theta <- rbind(mat_theta, theta)
  mat_half <- rbind(mat_half, half)
  mat_st_var <- rbind(mat_st_var, st_var)
}

write.csv2(mat_sigma, file = "results/R/OU_shared_opt/TPM_sigma_ou.csv", sep = ";")
write.csv2(mat_alpha, file = "results/R/OU_shared_opt/TPM_alpha_ou.csv", sep = ";")
write.csv2(mat_theta, file = "results/R/OU_shared_opt/TPM_theta_ou.csv", sep = ";")
write.csv2(mat_half, file = "results/R/OU_shared_opt/TPM_hl_ou.csv", sep = ";")
write.csv2(mat_st_var, file = "results/R/OU_shared_opt/TPM_stvar_ou.csv", sep = ";")