# Summary RevBayes log files
# Author Hdu
# Latest update 20.06.2025
# Here we focus on the output from simple OU model with multi-samples


### Set working dir ----
setwd("/home/hdu/Documents/Drosophila/")
# getwd()


### Load packages ----
# library()


### Load data ----

# list.files() gets all filenames
# fn <- list.files("results/rb/simpleOU_multisamples/")
# fn <- list.files("results/rb/vars/OU/")

# create empty vectors
OrthoID <- c()
# sexhb <- c()
# sigma <- c()
# alpha <- c()
# theta <- c()
# 
# sp1_var <- c()
# sp2_var <- c()
# sp3_var <- c()
# sp4_var <- c()
# sp5_var <- c()
# sp6_var <- c()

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

mat_st_var <- matrix(NA, ncol = 5)
colnames(mat_st_var) <- c("Ortho", "BF", "BM", "HF", "HM")
mat_st_var <- mat_st_var[-1,]

mat_half <- matrix(NA, ncol = 7)
colnames(mat_half) <- c("Ortho", "BF", "BM", "HF", "HM", "bf_body", "bf_head")
mat_half <- mat_half[-1,]

mat_p_th <- matrix(NA, ncol = 5)
colnames(mat_p_th) <- c("Ortho", "BF", "BM", "HF", "HM")
mat_p_th <- mat_p_th[-1,]

mat_spv <- matrix(NA, ncol = 8)
colnames(mat_spv) <- c("Ortho", "cat", "sp1", "sp2", "sp3",
                       "sp4", "sp5", "sp6")
mat_spv <- mat_spv[-1,]

write.table(mat_spv,  file = "./results/R/TPM_spv_ou.csv",  sep = ",", dec = ".", row.names = FALSE, col.names = TRUE)

# loop through every file based on filenames
# for (file in fn) {
#   OrthoID <- c(OrthoID, strsplit(file, "[_.]")[[1]][2])
#   # sexhb <- c(sexhb, strsplit(file, "[_.]")[[1]][3])
# }
# 
# OrthoID <- unique(OrthoID)

OrthoID <- read.csv("./Orth.txt", header = F)
OrthoID <- OrthoID$V1

for (orth in OrthoID) {
  
  filepath1 <- paste0("/netvolumes/srva229/bayes/Haoqing/Drosophila/results/rb/multisamples/OU_BF/OU_", orth, "_", "BF.log")
  filepath2 <- paste0("/netvolumes/srva229/bayes/Haoqing/Drosophila/results/rb/multisamples/OU_BM/OU_", orth, "_", "BM.log")
  filepath3 <- paste0("/netvolumes/srva229/bayes/Haoqing/Drosophila/results/rb/multisamples/OU_HF/OU_", orth, "_", "HF.log")
  filepath4 <- paste0("/netvolumes/srva229/bayes/Haoqing/Drosophila/results/rb/multisamples/OU_HM/OU_", orth, "_", "HM.log")
  
  # file.exists(filepath1)
  
  table1 <- if (file.exists(filepath1)) {
    read.table(filepath1, sep = "\t", header = TRUE)
  } else {
    data.frame(sigma = NA, alpha = NA, theta = NA, t_half = NA, p_th = NA,
               species_var.1. = NA, species_var.2. = NA, species_var.3. = NA, 
               species_var.4. = NA, species_var.5. = NA, species_var.6. = NA)
  }
  
  table2 <- if (file.exists(filepath2)) {
    read.table(filepath2, sep = "\t", header = TRUE)
  } else {
    data.frame(sigma = NA, alpha = NA, theta = NA, t_half = NA, p_th = NA,
               species_var.1. = NA, species_var.2. = NA, species_var.3. = NA, 
               species_var.4. = NA, species_var.5. = NA, species_var.6. = NA)
  }
  
  table3 <- if (file.exists(filepath3)) {
    read.table(filepath3, sep = "\t", header = TRUE)
  } else {
    data.frame(sigma = NA, alpha = NA, theta = NA, t_half = NA, p_th = NA,
               species_var.1. = NA, species_var.2. = NA, species_var.3. = NA,
               species_var.4. = NA, species_var.5. = NA, species_var.6. = NA)
  }

  table4 <- if (file.exists(filepath4)) {
    read.table(filepath4, sep = "\t", header = TRUE)
  } else {
    data.frame(sigma = NA, alpha = NA, theta = NA, t_half = NA, p_th = NA,
               species_var.1. = NA, species_var.2. = NA, species_var.3. = NA,
               species_var.4. = NA, species_var.5. = NA, species_var.6. = NA)
  }

  
  sigma <- c(orth, median(table1$sigma), median(table2$sigma),
  median(table3$sigma), median(table4$sigma))
  alpha <- c(orth, median(table1$alpha), median(table2$alpha),
  median(table3$alpha), median(table4$alpha))
  theta <- c(orth, median(table1$theta), median(table2$theta),
  median(table3$theta), median(table4$theta))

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
  # theta <- c(theta, bf_body_theta)

  half <- c(orth, median(table1$t_half), median(table2$t_half),
  median(table3$t_half), median(table4$t_half))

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
  # half <- c(half, bf_body_half)
  
  spv1 <- c(orth, "BF",
            median(table1$species_var.1.), median(table1$species_var.2.),
            median(table1$species_var.3.), median(table1$species_var.4.),
            median(table1$species_var.5.), median(table1$species_var.6.))

  spv2 <- c(orth, "BM",
            median(table2$species_var.1.), median(table2$species_var.2.),
            median(table2$species_var.3.), median(table2$species_var.4.),
            median(table2$species_var.5.), median(table2$species_var.6.))

  spv3 <- c(orth, "HF",
            median(table3$species_var.1.), median(table3$species_var.2.),
            median(table3$species_var.3.), median(table3$species_var.4.),
            median(table3$species_var.5.), median(table3$species_var.6.))

  spv4 <- c(orth, "HM",
            median(table4$species_var.1.), median(table4$species_var.2.),
            median(table4$species_var.3.), median(table4$species_var.4.),
            median(table4$species_var.5.), median(table4$species_var.6.))
  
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
  # st_var <- c(orth, st_var1, st_var2
  # )

  p_th <- c(orth, median(table1$p_th), median(table2$p_th),
            median(table3$p_th), median(table4$p_th))

  mat_sigma <- rbind(mat_sigma, sigma)
  mat_alpha <- rbind(mat_alpha, alpha)
  mat_theta <- rbind(mat_theta, theta)
  mat_half <- rbind(mat_half, half)
  mat_spv <- rbind(mat_spv, spv1, spv2, spv3, spv4)
  # mat_spv <- rbind(spv1, spv2, spv3, spv4)
  # write.table(mat_spv,  file = "./results/R/TPM_spv_ou.csv",  sep = ",", dec = ".", row.names = FALSE, col.names = FALSE, append = TRUE)
  mat_st_var <- rbind(mat_st_var, st_var)
  mat_p_th <- rbind(mat_p_th, p_th)
  
}


### Save outputs ----
write.table(mat_sigma, file = "./results/R/TPM_sigma_ou.csv", sep = ",", dec = ".", row.names = FALSE, col.names = TRUE)
write.table(mat_alpha, file = "./results/R/TPM_alpha_ou.csv", sep = ",", dec = ".", row.names = FALSE, col.names = TRUE)
write.table(mat_theta, file = "./results/R/TPM_theta_ou.csv", sep = ",", dec = ".", row.names = FALSE, col.names = TRUE)
write.table(mat_half,  file = "./results/R/TPM_half_ou.csv",  sep = ",", dec = ".", row.names = FALSE, col.names = TRUE)
write.table(mat_st_var, file = "./results/R/TPM_stvar_ou.csv", sep = ",", dec = ".", row.names = FALSE, col.names = TRUE)
write.table(mat_p_th,  file = "./results/R/TPM_pth_ou.csv",  sep = ",", dec = ".", row.names = FALSE, col.names = TRUE)
write.table(mat_spv,  file = "./results/R/TPM_spv_ou.csv",  sep = ",", dec = ".", row.names = FALSE, col.names = TRUE)

# write.table(mat_sigma, file = "./results/R/TPM_sigma_ou.csv", sep = ",", dec = ".", row.names = FALSE, col.names = FALSE, append = TRUE)
# write.table(mat_alpha, file = "./results/R/TPM_alpha_ou.csv", sep = ",", dec = ".", row.names = FALSE, col.names = FALSE, append = TRUE)
# write.table(mat_theta, file = "./results/R/TPM_theta_ou.csv", sep = ",", dec = ".", row.names = FALSE, col.names = FALSE, append = TRUE)
# write.table(mat_half,  file = "./results/R/TPM_half_ou.csv",  sep = ",", dec = ".", row.names = FALSE, col.names = FALSE, append = TRUE)
# write.table(mat_st_var, file = "./results/R/TPM_stvar_ou.csv", sep = ",", dec = ".", row.names = FALSE, col.names = FALSE, append = TRUE)
# write.table(mat_p_th,  file = "./results/R/TPM_pth_ou.csv",  sep = ",", dec = ".", row.names = FALSE, col.names = FALSE, append = TRUE)
# write.table(mat_spv,  file = "./results/R/TPM_spv_ou.csv",  sep = ",", dec = ".", row.names = FALSE, col.names = FALSE, append = TRUE)

