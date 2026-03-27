# Plottting RevBayes output for Drosophila transcriptomics data
# Author Hdu
# Latest update 27.03.2026
# Here we focus on the output from simple OU model with multi-samples


### Set working dir ----
setwd("/home/hdu/Documents/Drosophila/")
# getwd()


### Load packages ----
library(ggplot2)
library(ggpubr)

library(Cairo)

### Load data ----

# list.files() gets all filenames
fn <- list.files("results/rb/simpleOU_multisamples/")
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

mat_sigma <- matrix(NA, ncol = 3)
colnames(mat_sigma) <- c("Ortho", "BF", "BM")
mat_sigma <- mat_sigma[-1,]

mat_alpha <- matrix(NA, ncol = 3)
colnames(mat_alpha) <- c("Ortho", "BF", "BM")
mat_alpha <- mat_alpha[-1,]

mat_theta <- matrix(NA, ncol = 4)
colnames(mat_theta) <- c("Ortho", "BF", "BM", "bf_body")
mat_theta <- mat_theta[-1,]

mat_spv <- matrix(NA, ncol = 8)
colnames(mat_spv) <- c("Ortho", "cat", "sp1", "sp2", "sp3",
                        "sp4", "sp5", "sp6")
mat_spv <- mat_spv[-1,]

mat_st_var <- matrix(NA, ncol = 3)
colnames(mat_st_var) <- c("Ortho", "BF", "BM")
mat_st_var <- mat_st_var[-1,]

mat_half <- matrix(NA, ncol = 4)
colnames(mat_half) <- c("Ortho", "BF", "BM", "bf_body")
mat_half <- mat_half[-1,]

mat_p_th <- matrix(NA, ncol = 3)
colnames(mat_p_th) <- c("Ortho", "BF", "BM")
mat_p_th <- mat_st_var[-1,]

# loop through every file based on filenames
# for (file in fn) {
#   OrthoID <- c(OrthoID, strsplit(file, "[_.]")[[1]][2])
#   # sexhb <- c(sexhb, strsplit(file, "[_.]")[[1]][3])
# }
# 
# OrthoID <- unique(OrthoID)

OrthoID <- read.csv("./Orth.txt", header = F)

for (orth in OrthoID) {
  
  filepath1 <- paste0("/netvolumes/srva229/bayes/Haoqing/Drosophila/results/rb/multisamples/OU_BF/OU_", orth, "_", "BF.log")
  filepath2 <- paste0("/netvolumes/srva229/bayes/Haoqing/Drosophila/results/rb/multisamples/OU_BM/OU_", orth, "_", "BM.log")
  # filepath3 <- paste0("/netvolumes/srva229/bayes/Haoqing/Drosophila/results/rb/multisamples/OU_HF/OU_", orth, "_", "HF.log")
  # filepath4 <- paste0("/netvolumes/srva229/bayes/Haoqing/Drosophila/results/rb/multisamples/OU_HM/OU_", orth, "_", "HM.log")
  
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
  
  # table3 <- if (file.exists(filepath3)) {
  #   read.table(filepath3, sep = "\t", header = TRUE)
  # } else {
  #   data.frame(sigma = NA, alpha = NA, theta = NA, t_half = NA,
  #              species_var.1. = NA, species_var.2. = NA, species_var.3. = NA,
  #              species_var.4. = NA, species_var.5. = NA, species_var.6. = NA)
  # }
  # 
  # table4 <- if (file.exists(filepath4)) {
  #   read.table(filepath4, sep = "\t", header = TRUE)
  # } else {
  #   data.frame(sigma = NA, alpha = NA, theta = NA, t_half = NA,
  #              species_var.1. = NA, species_var.2. = NA, species_var.3. = NA,
  #              species_var.4. = NA, species_var.5. = NA, species_var.6. = NA)
  # }
  
  
  sigma <- c(orth, median(table1$sigma), median(table2$sigma)) 
             # median(table3$sigma), median(table4$sigma))
  alpha <- c(orth, median(table1$alpha), median(table2$alpha)) 
             # median(table3$alpha), median(table4$alpha))
  theta <- c(orth, median(table1$theta), median(table2$theta)) 
             # median(table3$theta), median(table4$theta))
  
  bf_body_theta <- if (!all(is.na(table1$theta)) && !all(is.na(table2$theta))) {
    mean(table1$theta > table2$theta) / (1-mean(table1$theta > table2$theta))
  } else {
    NA
  }
  
  # bf_head_theta <- if (!all(is.na(table3$theta)) && !all(is.na(table4$theta))) {
  #   mean(table3$theta > table4$theta) / (1-mean(table3$theta > table4$theta))
  # } else {
  #   NA
  # }
  
  # theta <- c(theta, bf_body_theta, bf_head_theta)
  theta <- c(theta, bf_body_theta)
  
  half <- c(orth, median(table1$t_half), median(table2$t_half)) 
            # median(table3$t_half), median(table4$t_half))
  
  bf_body_half <- if (!all(is.na(table1$t_half)) && !all(is.na(table2$t_half))) {
    mean(table1$t_half > table2$t_half) / (1-mean(table1$t_half > table2$t_half))
  } else {
    NA
  }
  
  # bf_head_half <- if (!all(is.na(table3$t_half)) && !all(is.na(table4$t_half))) {
  #   mean(table3$t_half > table4$t_half) / (1-mean(table3$t_half > table4$t_half))
  # } else {
  #   NA
  # }
  
  # half <- c(half, bf_body_half, bf_head_half)
  
  half <- c(half, bf_body_half)
  
  # spv1 <- c(orth, "BF",
  #           median(table1$species_var.1.), median(table1$species_var.2.),
  #           median(table1$species_var.3.), median(table1$species_var.4.),
  #           median(table1$species_var.5.), median(table1$species_var.6.))
  # 
  # spv2 <- c(orth, "BM",
  #           median(table2$species_var.1.), median(table2$species_var.2.),
  #           median(table2$species_var.3.), median(table2$species_var.4.),
  #           median(table2$species_var.5.), median(table2$species_var.6.))
  
  # spv3 <- c(orth, "HF",
  #           median(table3$species_var.1.), median(table3$species_var.2.),
  #           median(table3$species_var.3.), median(table3$species_var.4.),
  #           median(table3$species_var.5.), median(table3$species_var.6.))
  # 
  # spv4 <- c(orth, "HM",
  #           median(table4$species_var.1.), median(table4$species_var.2.),
  #           median(table4$species_var.3.), median(table4$species_var.4.),
  #           median(table4$species_var.5.), median(table4$species_var.6.))
  
  st_var1 <- median(
    table1$sigma^2 / (2*table1$alpha)
      )
  
  st_var2 <- median(
    table2$sigma^2 / (2*table2$alpha)
  )
  
  # st_var3 <- median(
  #   table3$sigma^2 / (2*table3$alpha)
  # )
  # 
  # st_var4 <- median(
  #   table4$sigma^2 / (2*table4$alpha)
  # )
  
  # st_var <- c(orth, st_var1, st_var2, st_var3, st_var4)
  st_var <- c(orth, st_var1, st_var2
              )
  
  p_th <- c(orth, median(table1$p_th), median(table2$p_th))
  
  mat_sigma <- rbind(mat_sigma, sigma)
  mat_alpha <- rbind(mat_alpha, alpha)
  mat_theta <- rbind(mat_theta, theta)
  mat_half <- rbind(mat_half, half)
  # mat_spv <- rbind(mat_spv, spv1, spv2, spv3, spv4)
  mat_st_var <- rbind(mat_st_var, st_var)
  mat_p_th <- rbind(mat_p_th, p_th)
}



# read data from the cluster
mat_sigma <- read.csv(file = "results/R/TPM_sigma_ou.csv", sep = ",")

mat_spv <- read.csv(file = "results/R/TPM_spv_ou.csv", sep = ",")

mat_alpha <- read.csv(file = "results/R/TPM_alpha_ou.csv", sep = ",")

mat_theta <- read.csv(file = "results/R/TPM_theta_ou.csv", sep = ",")

mat_st_var <- read.csv(file = "results/R/TPM_stvar_ou.csv", sep = ",")

mat_half <- read.csv(file = "results/R/TPM_half_ou.csv", sep = ",")

mat_p_th <- read.csv(file = "results/R/TPM_pth_ou.csv", sep = ",")

### Plotting ----

### Dot plot

# BF
# prepare the data
df <- na.omit(data.frame(mat_sigma[,c(1,2)]))

df$BF <- as.numeric(df$BF)

df$Ortho <- factor(df$Ortho, levels = df$Ortho[order(df$BF)])

# Create the dot plot
fig1a <- ggplot(df, aes(x = Ortho, y = BF)) +
  geom_point(size = 0.5, color = "blue") +
  ylim(0, 0.75) +
  labs(x = "Gene Index", y = "sigma", title = "Drosophila Female Body GE") +
  theme(
    axis.text.x = element_blank(),  # Remove x-axis text
    axis.ticks.x = element_blank(),  # Remove x-axis ticks
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  )

ggsave("results/TPM_simpleOU_BF_sigma.png", plot = fig1a)

# BM
# prepare the data
df <- na.omit(data.frame(mat_sigma[,c(1,3)]))

df$BM <- as.numeric(df$BM)

df$Ortho <- factor(df$Ortho, levels = df$Ortho[order(df$BM)])

# Create the dot plot
fig1b <- ggplot(df, aes(x = Ortho, y = BM)) +
  geom_point(size = 0.5, color = "blue") +
  ylim(0, 0.75) +
  labs(x = "Gene Index", y = "sigma", title = "Drosophila Male Body GE") +
  theme(
    axis.text.x = element_blank(),  # Remove x-axis text
    axis.ticks.x = element_blank(),  # Remove x-axis ticks
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  ) 

ggsave("results/simpleOU_BM_sigma.png", plot = fig1b)

# HF
# prepare the data
df <- na.omit(data.frame(mat_sigma[,c(1,4)]))

df$HF <- as.numeric(df$HF)

df$Ortho <- factor(df$Ortho, levels = df$Ortho[order(df$HF)])

# Create the dot plot
fig1c <- ggplot(df, aes(x = Ortho, y = HF)) +
  geom_point(size = 0.5, color = "blue") +
  ylim(0, 0.75) +
  labs(x = "Gene Index", y = "sigma", title = "Drosophila Female Head GE") +
  theme(
    axis.text.x = element_blank(),  # Remove x-axis text
    axis.ticks.x = element_blank(),  # Remove x-axis ticks
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  ) 

ggsave("results/simpleOU_HF_sigma.png", plot = fig1c)

# HM
# prepare the data
df <- na.omit(data.frame(mat_sigma[,c(1,5)]))

df$HM <- as.numeric(df$HM)

df$Ortho <- factor(df$Ortho, levels = df$Ortho[order(df$HM)])

# Create the dot plot
fig1d <- ggplot(df, aes(x = Ortho, y = HM)) +
  geom_point(size = 0.5, color = "blue") +
  ylim(0, 0.75) +
  labs(x = "Gene Index", y = "sigma", title = "Drosophila Male Head GE") +
  theme(
    axis.text.x = element_blank(),  # Remove x-axis text
    axis.ticks.x = element_blank(),  # Remove x-axis ticks
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  ) 

ggsave("results/simpleOU_HM_sigma.png", plot = fig1d)


### alpha
### Dot plot

# BF
# prepare the data
df3 <- na.omit(data.frame(mat_alpha[,c(1,2)]))

df3$BF <- as.numeric(df3$BF)

df3$Ortho <- factor(df3$Ortho, levels = df3$Ortho[order(df3$BF)])

# Create the dot plot
fig3a <- ggplot(df3, aes(x = Ortho, y = BF)) +
  geom_point(size = 0.5, color = "blue") +
  ylim(0, 0.1) +
  labs(x = "Gene Index", y = "alpha", title = "Drosophila Female Body GE") +
  theme(
    axis.text.x = element_blank(),  # Remove x-axis text
    axis.ticks.x = element_blank(),  # Remove x-axis ticks
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  )

ggsave("results/simpleOU_BF_alpha.png", plot = fig3a)

hist_alpha_bf <- ggplot(data = df3, aes(x = BF)) +
  geom_histogram(binwidth = 0.001, fill = "lightblue", color = "black") +
  labs(x = "alpha", y = "Nr. gene") +
  theme_classic()+
  scale_x_continuous(limits = c(0, 0.06))

ggsave("results/Rplot/simpleOU_BF_alpha_hist.png", plot = hist_alpha_bf)

# BM
# prepare the data
df3 <- na.omit(data.frame(mat_alpha[,c(1,3)]))

df3$BM <- as.numeric(df3$BM)

df3$Ortho <- factor(df3$Ortho, levels = df3$Ortho[order(df3$BM)])

# Create the dot plot
fig3b <- ggplot(df3, aes(x = Ortho, y = BM)) +
  geom_point(size = 0.5, color = "blue") +
  ylim(0, 0.3) +
  labs(x = "Gene Index", y = "alpha", title = "Drosophila Male Body GE") +
  theme(
    axis.text.x = element_blank(),  # Remove x-axis text
    axis.ticks.x = element_blank(),  # Remove x-axis ticks
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  )

ggsave("results/simpleOU_BM_alpha.png", plot = fig3b)

hist_alpha_bm <- ggplot(data = df3, aes(x = BM)) +
  geom_histogram(binwidth = 0.001, fill = "lightblue", color = "black") +
  labs(x = "alpha", y = "Nr. gene") +
  theme_classic()+
  scale_x_continuous(limits = c(0, 0.06))

ggsave("results/Rplot/simpleOU_BM_alpha_hist.png", plot = hist_alpha_bm)

# HF
# prepare the data
df3 <- na.omit(data.frame(mat_alpha[,c(1,4)]))

df3$HF <- as.numeric(df3$HF)

df3$Ortho <- factor(df3$Ortho, levels = df3$Ortho[order(df3$HF)])

# Create the dot plot
fig3c <- ggplot(df3, aes(x = Ortho, y = HF)) +
  geom_point(size = 0.5, color = "blue") +
  ylim(0, 0.3) +
  labs(x = "Gene Index", y = "alpha", title = "Drosophila Female Head GE") +
  theme(
    axis.text.x = element_blank(),  # Remove x-axis text
    axis.ticks.x = element_blank(),  # Remove x-axis ticks
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  )

ggsave("results/simpleOU_HF_alpha.png", plot = fig3c)

hist_alpha_hf <- ggplot(data = df3, aes(x = HF)) +
  geom_histogram(binwidth = 0.001, fill = "lightblue", color = "black") +
  labs(x = "alpha", y = "Nr. gene") +
  theme_classic()+
  scale_x_continuous(limits = c(0, 0.06))

ggsave("results/Rplot/simpleOU_HF_alpha_hist.png", plot = hist_alpha_hf)

# HM
# prepare the data
df3 <- na.omit(data.frame(mat_alpha[,c(1,5)]))

df3$HM <- as.numeric(df3$HM)

df3$Ortho <- factor(df3$Ortho, levels = df3$Ortho[order(df3$HM)])

# Create the dot plot
fig3d <- ggplot(df3, aes(x = Ortho, y = HM)) +
  geom_point(size = 0.5, color = "blue") +
  ylim(0, 0.3) +
  labs(x = "Gene Index", y = "alpha", title = "Drosophila Male Head GE") +
  theme(
    axis.text.x = element_blank(),  # Remove x-axis text
    axis.ticks.x = element_blank(),  # Remove x-axis ticks
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  )

ggsave("results/simpleOU_HM_alpha.png", plot = fig3d)

hist_alpha_hm <- ggplot(data = df3, aes(x = HM)) +
  geom_histogram(binwidth = 0.001, fill = "lightblue", color = "black") +
  labs(x = "alpha", y = "Nr. gene") +
  theme_classic()+
  scale_x_continuous(limits = c(0, 0.06))

ggsave("results/simpleOU_HM_alpha_hist.png", plot = hist_alpha_hm)

### plot the ratios

# comparing two sexes

df2 <- na.omit(data.frame(mat_sigma[, c(1,2,3)]))
df2$BF <- as.numeric(df2$BF)
df2$BM <- as.numeric(df2$BM)
df2$FM <- df2$BF / df2$BM

df2$Ortho <- factor(df2$Ortho, levels = df2$Ortho[order(df2$FM)])

# Create the dot plot
fig2a <- ggplot(df2, aes(x = Ortho, y = FM)) +
  geom_point(size = 0.5, color = "blue") +
  geom_hline(yintercept = 1, linetype = "dotted", color = "grey", linewidth = 1.0) +
  labs(x = "Gene Index", y = "ratio", title = "Drosophila Body Female/Male") +
  scale_y_log10(breaks = c(0.01, 0.1, 1, 10, 100),
                labels = scales::label_number(),
                limits = c(0.01, 100)) +
  theme(
    axis.text.x = element_blank(),  # Remove x-axis text
    axis.ticks.x = element_blank(),  # Remove x-axis ticks
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  ) 

ggsave("results/simpleOU_FMratio_body.png", plot = fig2a)


df2 <- na.omit(data.frame(mat_sigma[, c(1,4,5)]))
df2$HF <- as.numeric(df2$HF)
df2$HM <- as.numeric(df2$HM)
df2$FM <- df2$HF / df2$HM

df2$Ortho <- factor(df2$Ortho, levels = df2$Ortho[order(df2$FM)])

# Create the dot plot
fig2c <- ggplot(df2, aes(x = Ortho, y = FM)) +
  geom_point(size = 0.5, color = "blue") +
  geom_hline(yintercept = 1, linetype = "dotted", color = "grey", linewidth = 1.0) +
  labs(x = "Gene Index", y = "ratio", title = "Drosophila Head Female/Male") +
  scale_y_log10(breaks = c(0.01, 0.1, 1, 10, 100),
                labels = scales::label_number(),
                limits = c(0.01, 100)) +
  theme(
    axis.text.x = element_blank(),  # Remove x-axis text
    axis.ticks.x = element_blank(),  # Remove x-axis ticks
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  ) 

ggsave("results/simpleOU_FMratio_head.png", plot = fig2c)


# comparing theta

plot_theta <- function(body_df, head_df, path) {
  theta_b <- ggplot() +
    geom_point(data = subset(body_df, body_df$color == "grey"),
               aes(x = BF, y = BM, color = color),
               size = 2, alpha = 0.4) +
    geom_point(data = subset(body_df, body_df$color != "grey"),
               aes(x = BF, y = BM, color = color),
               size = 2, alpha = 0.6) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
    labs(title = "body", color = "Sex bias") +
    scale_x_continuous(breaks = seq(-5, 10, 3), limits = c(-5, 10)) +
    scale_y_continuous(breaks = seq(-5, 10, 3), limits = c(-5, 10)) +
    scale_color_manual(values = c("red" = "red", "blue" = "blue", "grey" = "grey"),
                       breaks = c("red", "blue", "grey"),
                       labels = c("red" = "\u2640", "blue" = "\u2642", "grey" = "ns")) +
    guides(color = guide_legend(override.aes = list(size = 6))) +
    theme(
      panel.grid.major = element_blank(),  # Remove major gridlines
      panel.grid.minor = element_blank(),  # Remove minor gridlines
      panel.background = element_blank(),
      axis.line = element_line(color = "black"),  # Keep axis lines
      # legend.position = "bottom",
      # legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
      legend.title = element_text(size = 27),  # Change legend title size
      legend.text = element_text(size = 25),  # Change legend text size
      axis.title.x = element_blank(),  # Adjust x-axis label size
      axis.title.y = element_blank(),  # Adjust y-axis label size
      axis.text.x = element_text(size = 27),   # Adjust x-axis tick size
      axis.text.y = element_text(size = 27),    # Adjust y-axis tick size
      plot.title = element_text(size = 30, hjust = 0.5)
    )
  
  theta_h <- ggplot() +
    geom_point(data = subset(head_df, head_df$color == "grey"),
               aes(x = HF, y = HM, color = color),
               size = 2, alpha = 0.4) +
    geom_point(data = subset(head_df, head_df$color != "grey"),
               aes(x = HF, y = HM, color = color),
               size = 2, alpha = 0.6) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
    labs(title = "head", color = "Sex bias") +
    scale_x_continuous(breaks = seq(-5, 10, 3), limits = c(-5, 10)) +
    scale_y_continuous(breaks = seq(-5, 10, 3), limits = c(-5, 10)) +
    scale_color_manual(values = c("red" = "red", "blue" = "blue", "grey" = "grey"),
                       breaks = c("red", "blue", "grey"),
                       labels = c("red" = "\u2640", "blue" = "\u2642", "grey" = "ns")) +
    guides(color = guide_legend(override.aes = list(size = 6))) +
    theme(
      panel.grid.major = element_blank(),  # Remove major gridlines
      panel.grid.minor = element_blank(),  # Remove minor gridlines
      panel.background = element_blank(),
      axis.line = element_line(color = "black"),  # Keep axis lines
      # legend.position = "bottom",
      # legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
      legend.title = element_text(size = 27),  # Change legend title size
      legend.text = element_text(size = 25),  # Change legend text size
      axis.title.x = element_blank(),  # Adjust x-axis label size
      axis.title.y = element_blank(),  # Adjust y-axis label size
      axis.text.x = element_text(size = 27),   # Adjust x-axis tick size
      axis.text.y = element_text(size = 27),    # Adjust y-axis tick size
      plot.title = element_text(size = 30, hjust = 0.5)
    )
  
  combined <- ggarrange(
    theta_b, theta_h,
    # labels = c("A", "B"),
    ncol = 2, nrow = 1,
    common.legend = TRUE,
    legend = "right"
  )
  
  combined <- annotate_figure(combined, left = text_grob(expression("Estimated " * theta * " in \u2642 (" * log[2] * TPM * ")"), rot = 90, size = 27),
                  bottom = text_grob(expression("Estimated " * theta * " in \u2640 (" * log[2] * TPM * ")"), size = 27))
  
  ggsave(filename = path, plot = combined, device = cairo_pdf, width = 25, height = 12)  # require package Cairo
}

# BF & BM
df2_b <- na.omit(data.frame(mat_theta[, c(1,2,3,6)]))
df2_b$BF <- as.numeric(df2_b$BF)
df2_b$BM <- as.numeric(df2_b$BM)
df2_b$bf_body <- as.numeric(df2_b$bf_body)
df2_b$color <- ifelse(log10(df2_b$bf_body) > 2 | log10(df2_b$bf_body) == Inf, "red",
                      ifelse(log10(df2_b$bf_body) < -2 | log10(df2_b$bf_body) == -Inf, "blue", "grey"))

# HF & HM
df2_h <- na.omit(data.frame(mat_theta[, c(1,4,5,7)]))
df2_h$HF <- as.numeric(df2_h$HF)
df2_h$HM <- as.numeric(df2_h$HM)
df2_h$bf_head <- as.numeric(df2_h$bf_head)
df2_h$color <- ifelse(log10(df2_h$bf_head) >= 2 | log10(df2_h$bf_head) == Inf, "red",
                      ifelse(log10(df2_h$bf_head) <= -2 | log10(df2_h$bf_head) == -Inf, "blue", "grey"))

plot_theta(body_df = df2_b, head_df = df2_h, path = "results/Rplot/TPM_simpleOU_theta_combined.pdf")

# df2$FM <- df2$BF / df2$BM # theta could be minus, so don't use ratios

# df2$Ortho <- factor(df2$Ortho, levels = df2$Ortho[order(df2$FM)])

# Create the dot plot
# fig2_theta_b <- ggplot(df2, aes(x = Ortho, y = FM)) +
#   geom_point(size = 0.5, color = "blue") +
#   geom_hline(yintercept = 1, linetype = "dotted", color = "grey", linewidth = 1.0) +
#   labs(x = "Gene Index", y = "theta ratio", title = "Drosophila Body Female/Male") +
#   scale_y_log10(breaks = c(0.01, 0.1, 1, 10, 100),
#                 labels = scales::label_number(),
#                 limits = c(0.01, 100)) +
#   theme(
#     axis.text.x = element_blank(),  # Remove x-axis text
#     axis.ticks.x = element_blank(),  # Remove x-axis ticks
#     panel.grid.major = element_blank(),  # Remove major gridlines
#     panel.grid.minor = element_blank(),  # Remove minor gridlines
#     panel.background = element_blank(),
#     axis.line = element_line(color = "black")  # Keep axis lines
#   ) 

# filtering: more than two ind. express per sps
filter_BF <- read.table(file = "results/R/filter_list/filtered_BF.txt")
filter_BM <- read.table(file = "results/R/filter_list/filtered_BM.txt")
filter_b <- intersect(filter_BF[,1], filter_BM[,1])

df2_b_filtered <- data.frame(mat_theta[mat_theta$Ortho %in% filter_b, c(1,2,3,6)])
df2_b_filtered$BF <- as.numeric(df2_b_filtered$BF)
df2_b_filtered$BM <- as.numeric(df2_b_filtered$BM)
df2_b_filtered$bf_body <- as.numeric(df2_b_filtered$bf_body)
df2_b_filtered$color <- ifelse(log10(df2_b_filtered$bf_body) > 2 | log10(df2_b_filtered$bf_body) == Inf, "red",
                               ifelse(log10(df2_b_filtered$bf_body) < -2 | log10(df2_b_filtered$bf_body) == -Inf, "blue", "grey"))

filter_HF <- read.table(file = "results/R/filter_list/filtered_HF.txt")
filter_HM <- read.table(file = "results/R/filter_list/filtered_HM.txt")
filter_h <- intersect(filter_HF[,1], filter_HM[,1])

df2_h_filtered <- data.frame(mat_theta[mat_theta$Ortho %in% filter_h, c(1,4,5,7)])
df2_h_filtered$HF <- as.numeric(df2_h_filtered$HF)
df2_h_filtered$HM <- as.numeric(df2_h_filtered$HM)
df2_h_filtered$bf_head <- as.numeric(df2_h_filtered$bf_head)
df2_h_filtered$color <- ifelse(log10(df2_h_filtered$bf_head) >= 2 | log10(df2_h_filtered$bf_head) == Inf, "red",
                               ifelse(log10(df2_h_filtered$bf_head) <= -2 | log10(df2_h_filtered$bf_head) == -Inf, "blue", "grey"))


# Save list of biased genes
# list_fb_filtered <- df2_b_filtered$Ortho[df2_b_filtered$color == "red"]
# write.table(list_fb_filtered, file = "results/R/gene_list/list_female_body.txt", row.names = F, col.names = F)
# 
# list_mb_filtered <- df2_b_filtered$Ortho[df2_b_filtered$color == "blue"]
# write.table(list_mb_filtered, file = "results/R/gene_list/list_male_body.txt", row.names = F, col.names = F)
# 
# list_fh_filtered <- df2_h_filtered$Ortho[df2_h_filtered$color == "red"]
# write.table(list_fh_filtered, file = "results/R/gene_list/list_female_head.txt", row.names = F, col.names = F)
# 
# list_mb_filtered <- df2_h_filtered$Ortho[df2_h_filtered$color == "blue"]
# write.table(list_mh_filtered, file = "results/R/gene_list/list_male_head.txt", row.names = F, col.names = F)

plot_theta(body_df = df2_b_filtered, head_df = df2_h_filtered, path = "results/Rplot/TPM_simpleOU_theta_combined_f1.pdf")

# filtering: Expressed genes based on DESeq2?
filter_B <- read.table(file = "results/R/filter_list/ExpGene_B.txt")

df2_b_filtered2 <- data.frame(mat_theta[mat_theta$Ortho %in% filter_B[,1], c(1,2,3,6)])
df2_b_filtered2$BF <- as.numeric(df2_b_filtered2$BF)
df2_b_filtered2$BM <- as.numeric(df2_b_filtered2$BM)
df2_b_filtered2$bf_body <- as.numeric(df2_b_filtered2$bf_body)
df2_b_filtered2$color <- ifelse(log10(df2_b_filtered2$bf_body) > 2 | log10(df2_b_filtered2$bf_body) == Inf, "red",
                               ifelse(log10(df2_b_filtered2$bf_body) < -2 | log10(df2_b_filtered2$bf_body) == -Inf, "blue", "grey"))

filter_H <- read.table(file = "results/R/filter_list/ExpGene_H.txt")

df2_h_filtered2 <- data.frame(mat_theta[mat_theta$Ortho %in% filter_H[,1], c(1,4,5,7)])
df2_h_filtered2$HF <- as.numeric(df2_h_filtered2$HF)
df2_h_filtered2$HM <- as.numeric(df2_h_filtered2$HM)
df2_h_filtered2$bf_head <- as.numeric(df2_h_filtered2$bf_head)
df2_h_filtered2$color <- ifelse(log10(df2_h_filtered2$bf_head) >= 2 | df2_h_filtered2$bf_head == Inf, "red",
                               ifelse(log10(df2_h_filtered2$bf_head) <= -2 | df2_h_filtered2$bf_head == -Inf, "blue", "grey"))

plot_theta(body_df = df2_b_filtered2, head_df = df2_h_filtered2, path = "results/Rplot/TPM_simpleOU_theta_combined_f2.pdf")



# ploting stationary variance

# BF & BM
df_stv <- na.omit(data.frame(mat_st_var[, c(1,2,3)]))
df_stv$BF <- as.numeric(df4$BF)
df_stv$BM <- as.numeric(df4$BM)
df_stv$color_theta <- df2_b$color


# Create the dot plot

fig5_bfbm <- ggplot(df_stv, aes(x = BF, y = BM, color = color_theta)) +
  geom_point(size = 1.5) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Female", y = "Male", title = "body", color = "log_10 Bayes Factor") +
  # scale_x_continuous(breaks = seq(0, 125, 25), limits = c(0, 140)) +
  # scale_y_continuous(breaks = seq(0, 125, 25), limits = c(0, 140)) +
  scale_color_manual(values = c("grey" = "grey", "red" = "red"),
                     labels = c("grey" = "< 2", "red" = "≥ 2")) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    legend.position = "inside",
    legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
    legend.title = element_text(size = 27),  # Change legend title size
    legend.text = element_text(size = 25),  # Change legend text size
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

ggplot(data.frame(BF = sort(df_stv$BF), index = seq_along(df_stv$BF)),
       aes(x = index, y = BF)) +
  geom_point(size = 1, color = "blue") +
  labs(x = "Gene Index", y = "Stationary variance") +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    legend.position = "inside",
    legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
    legend.title = element_text(size = 27),  # Change legend title size
    legend.text = element_text(size = 25),  # Change legend text size
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 
  
ggplot(
  data.frame(BF = sort(df_stv$BF)[1:600], index = 1:600),
  aes(x = index, y = BF)
) +
  geom_point(size = 1, color = "blue") +
  labs(x = "Gene Index", y = "Stationary variance") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    legend.position = "inside",
    legend.position.inside = c(0.8, 0.15),
    legend.title = element_text(size = 27),
    legend.text = element_text(size = 25),
    axis.title.x = element_text(size = 27),
    axis.title.y = element_text(size = 27),
    axis.text.x = element_text(size = 25),
    axis.text.y = element_text(size = 25),
    plot.title = element_text(size = 30, hjust = 0.5)
  )


  # ggplot(df_stv, aes(x = BF, y = BM)) +
  # geom_point(size = 0.5, color = "blue") +
  # geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey", linewidth = 1.25) +
  # labs(x = "Female", y = "Male", title = "Drosophila body stationary variance") +
  # theme(
  #   panel.grid.major = element_blank(),  # Remove major gridlines
  #   panel.grid.minor = element_blank(),  # Remove minor gridlines
  #   panel.background = element_blank(),
  #   axis.line = element_line(color = "black")  # Keep axis lines
  # ) 
ggsave("results/Rplot/simpleOU_stvar_body.png", plot = fig5_bfbm)


# HF & HM
df4 <- na.omit(data.frame(mat_st_var[, c(1,4,5)]))
df4$HF <- as.numeric(df4$HF)
df4$HM <- as.numeric(df4$HM)


# Create the dot plot

fig5_hfhm <- ggplot(df4, aes(x = HF, y = HM)) +
  geom_point(size = 0.5, color = "blue") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey", linewidth = 1.25) +
  labs(x = "Female", y = "Male", title = "Drosophila head stationary variance") +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  ) 
ggsave("results/Rplot/simpleOU_stvar_head.png", plot = fig5_hfhm)


# plotting half life

plot_hl <- function(body_df, head_df, color = "theta", path) {
  if(color == "theta"){
    col_body <- "color_theta"
    col_head <- "color_theta"
    legend_title <- expression("Sex bias in " * theta)
  } else {
    col_body <- "color"
    col_head <- "color"
    legend_title <- expression("Sex bias in " * t[1/2])
  }
  
  hl_b <- ggplot() +
    annotate("rect", xmin = 0, xmax = 48, ymin = 0, ymax = 48,
             fill = "lightyellow") +
    geom_point(data = subset(body_df, body_df[[col_body]] == "grey"),
               aes(x = BF, y = BM, color = .data[[col_body]]),
               size = 2, alpha = 0.4) +
    geom_point(data = subset(body_df, body_df[[col_body]] != "grey"),
               aes(x = BF, y = BM, color = .data[[col_body]]),
               size = 2, alpha = 0.6) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
    scale_x_continuous(breaks = seq(0, 150, 25), limits = c(0, 160)) +
    scale_y_continuous(breaks = seq(0, 150, 25), limits = c(0, 160)) +
    scale_color_manual(values = c("red" = "red", "blue" = "blue", "grey" = "grey"),
                       breaks = c("red", "blue", "grey"),
                       labels = c("red" = "\u2640", "blue" = "\u2642", "grey" = "ns")) +
    labs(title = "body", color = expression("Sex bias in " * theta)) +
    guides(color = guide_legend(override.aes = list(size = 6))) +
    theme(
      panel.grid.major = element_blank(),  # Remove major gridlines
      panel.grid.minor = element_blank(),  # Remove minor gridlines
      panel.background = element_blank(),
      axis.line = element_line(color = "black"),  # Keep axis lines
      # legend.position = "bottom",
      # legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
      legend.title = element_text(size = 27),  # Change legend title size
      legend.text = element_text(size = 25),  # Change legend text size
      axis.title.x = element_blank(),  # Adjust x-axis label size
      axis.title.y = element_blank(),  # Adjust y-axis label size
      axis.text.x = element_text(size = 27),   # Adjust x-axis tick size
      axis.text.y = element_text(size = 27),    # Adjust y-axis tick size
      plot.title = element_text(size = 30, hjust = 0.5)
    )
  
  hl_h <- ggplot() +
    annotate("rect", xmin = 0, xmax = 48, ymin = 0, ymax = 48,
             fill = "lightyellow") +
    geom_point(data = subset(head_df, head_df[[col_head]] == "grey"),
               aes(x = HF, y = HM, color = .data[[col_head]]),
               size = 2, alpha = 0.4) +
    geom_point(data = subset(head_df, head_df[[col_head]] != "grey"),
               aes(x = HF, y = HM, color = .data[[col_head]]),
               size = 2, alpha = 0.6) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
    scale_x_continuous(breaks = seq(0, 150, 25), limits = c(0, 160)) +
    scale_y_continuous(breaks = seq(0, 150, 25), limits = c(0, 160)) +
    scale_color_manual(values = c("red" = "red", "blue" = "blue", "grey" = "grey"),
                       breaks = c("red", "blue", "grey"),
                       labels = c("red" = "\u2640", "blue" = "\u2642", "grey" = "ns")) +
    labs(title = "head", color = expression("Sex bias in " * theta)) +
    guides(color = guide_legend(override.aes = list(size = 6))) +
    theme(
      panel.grid.major = element_blank(),  # Remove major gridlines
      panel.grid.minor = element_blank(),  # Remove minor gridlines
      panel.background = element_blank(),
      axis.line = element_line(color = "black"),  # Keep axis lines
      # legend.position = "bottom",
      # legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
      legend.title = element_text(size = 27),  # Change legend title size
      legend.text = element_text(size = 25),  # Change legend text size
      axis.title.x = element_blank(),  # Adjust x-axis label size
      axis.title.y = element_blank(),  # Adjust y-axis label size
      axis.text.x = element_text(size = 27),   # Adjust x-axis tick size
      axis.text.y = element_text(size = 27),    # Adjust y-axis tick size
      plot.title = element_text(size = 30, hjust = 0.5)
    )

  combined <- ggarrange(
    hl_b, hl_h,
    # labels = c("A", "B"),
    ncol = 2, nrow = 1,
    common.legend = TRUE,
    legend = "right"
  )

  combined <- annotate_figure(combined, left = text_grob(expression("Estimated " * t[1/2] * " in \u2642 (Myrs)"), rot = 90, size = 27),
                              bottom = text_grob(expression("Estimated " * t[1/2] * " in \u2640 (Myrs)"), size = 27))

  ggsave(filename = path, plot = combined, device = cairo_pdf, width = 25, height = 12)  # require package Cairo
}

# BF & BM
df4_b <- na.omit(data.frame(mat_half[, c(1,2,3,6)]))
df4_b$BF <- as.numeric(df4_b$BF)
df4_b$BM <- as.numeric(df4_b$BM)
df4_b$bf_body <- as.numeric(df4_b$bf_body)
df4_b$color <- ifelse(log10(df4_b$bf_body) > 1 | log10(df4_b$bf_body) == Inf, "red",
                      ifelse(log10(df4_b$bf_body) < -1 | log10(df4_b$bf_body) == -Inf, "blue", "grey"))
df4_b$color_theta <- df2_b$color
df4_b$color_theta <- factor(df4_b$color_theta,
                            levels = c("red", "blue", "grey"))

# HF & HM
df4_h <- na.omit(data.frame(mat_half[, c(1,4,5,7)]))
df4_h$HF <- as.numeric(df4_h$HF)
df4_h$HM <- as.numeric(df4_h$HM)
df4_h$bf_head <- as.numeric(df4_h$bf_head)
df4_h$color <- ifelse(log10(df4_h$bf_head) > 1 | log10(df4_h$bf_head) == Inf, "red",
                      ifelse(log10(df4_h$bf_head) < -1 | log10(df4_h$bf_head) == -Inf, "blue", "grey"))
df4_h$color_theta <- df2_h$color
df4_h$color_theta <- factor(df4_h$color_theta,
                            levels = c("red", "blue", "grey"))

plot_hl(body_df = df4_b, head_df = df4_h, color = "theta", path = "results/Rplot/TPM_simpleOU_hl_theta.pdf")

my_comparisons <- list( c("blue", "grey"), c("blue", "red"))
ggboxplot(data = df4_b, x = "color_theta", y = "BM", color = "color_theta") +
  scale_x_discrete(labels = c("red" = "\u2640", "blue" = "\u2642", "grey" = "ns")) +
  scale_y_continuous(breaks = seq(0, 150, 50), limits = c(0, 200)) +
  scale_color_manual(values = c("red" = "red", "blue" = "blue", "grey" = "grey"),
                     breaks = c("red", "blue", "grey")) +
  labs(title = "Male Body", x = expression("Sex bias in " * theta), y = expression(t[1/2] * "(Myrs)")) +
  theme(
    axis.line = element_line(color = "black"),  # Keep axis lines
    legend.position = "none",
    # legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
    # legend.title = element_text(size = 27),  # Change legend title size
    # legend.text = element_text(size = 25),  # Change legend text size
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 27),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 27),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) +
  stat_compare_means(comparisons = my_comparisons, size = 7) # Add pairwise comparisons p-value

my_comparisons <- list( c("red", "grey"), c("blue", "red"))
ggboxplot(data = df4_b, x = "color_theta", y = "BF", color = "color_theta") +
  scale_x_discrete(labels = c("red" = "\u2640", "blue" = "\u2642", "grey" = "ns")) +
  scale_y_continuous(breaks = seq(0, 150, 50), limits = c(0, 200)) +
  scale_color_manual(values = c("red" = "red", "blue" = "blue", "grey" = "grey"),
                     breaks = c("red", "blue", "grey")) +
  labs(title = "Female Body", x = expression("Sex bias in " * theta), y = expression(t[1/2] * "(Myrs)")) +
  theme(
    axis.line = element_line(color = "black"),  # Keep axis lines
    legend.position = "none",
    # legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
    # legend.title = element_text(size = 27),  # Change legend title size
    # legend.text = element_text(size = 25),  # Change legend text size
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 27),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 27),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) +
  stat_compare_means(comparisons = my_comparisons, size = 7) # Add pairwise comparisons p-value

# my_comparisons <- list( c("blue", "grey"), c("blue", "red"))
ggboxplot(data = df4_h, x = "color_theta", y = "HM", color = "color_theta") +
  scale_x_discrete(drop = FALSE, labels = c("red" = "\u2640", "blue" = "\u2642", "grey" = "ns")) +
  scale_y_continuous(breaks = seq(0, 150, 50), limits = c(0, 200)) +
  scale_color_manual(values = c("red" = "red", "blue" = "blue", "grey" = "grey"),
                     breaks = c("red", "blue", "grey"),
                     drop = FALSE) +
  labs(title = "Male Head", x = expression("Sex bias in " * theta), y = expression(t[1/2] * "(Myrs)")) +
  theme(
    axis.line = element_line(color = "black"),  # Keep axis lines
    legend.position = "none",
    # legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
    # legend.title = element_text(size = 27),  # Change legend title size
    # legend.text = element_text(size = 25),  # Change legend text size
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 27),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 27),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

my_comparisons <- list( c("red", "grey"))
ggboxplot(data = df4_h, x = "color_theta", y = "HF", color = "color_theta") +
  scale_x_discrete(drop = FALSE,labels = c("red" = "\u2640", "blue" = "\u2642", "grey" = "ns")) +
  scale_y_continuous(breaks = seq(0, 150, 50), limits = c(0, 200)) +
  scale_color_manual(values = c("red" = "red", "blue" = "blue", "grey" = "grey"),
                     breaks = c("red", "blue", "grey")) +
  labs(title = "Female Head", x = expression("Sex bias in " * theta), y = expression(t[1/2] * "(Myrs)")) +
  theme(
    axis.line = element_line(color = "black"),  # Keep axis lines
    legend.position = "none",
    # legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
    # legend.title = element_text(size = 27),  # Change legend title size
    # legend.text = element_text(size = 25),  # Change legend text size
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 27),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 27),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) +
  stat_compare_means(comparisons = my_comparisons, size = 7) # Add pairwise comparisons p-value

# Create the dot plot
# 
# fig6_hfhm <- ggplot(df4, aes(x = HF, y = HM)) +
#   geom_point(size = 0.5, color = "blue") +
#   geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey", linewidth = 1.25) +
#   labs(x = "Female", y = "Male", title = "Drosophila head half-life") +
#   theme(
#     panel.grid.major = element_blank(),  # Remove major gridlines
#     panel.grid.minor = element_blank(),  # Remove minor gridlines
#     panel.background = element_blank(),
#     axis.line = element_line(color = "black")  # Keep axis lines
#   ) 
# ggsave("results/Rplot/simpleOU_half_head.png", plot = fig6_hfhm)

library(ape)
library(ggtree)
library(cowplot)

phylo <- read.nexus(file = "data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre", )
phylo$edge.length <- phylo$edge.length / 10

p <- ggtree(phylo) + geom_tiplab(size = 6, angle = 30, offset = 0.25)

spv_bf <- na.omit(mat_spv[mat_spv$cat == "BF", 3:8])
colnames(spv_bf) <- c("Dmel", "Dsim", "Dsuz", "Dana", "Dsub", "Dimm")

spv_bf <- as.data.frame(t(spv_bf))

heat_bf <- gheatmap(p, data = spv_bf[, 1:200], offset = 2, width= 5, 
         colnames=FALSE)+ 
  scale_fill_gradient(low = "blue", high = "red") +
  theme(legend.position = c(.05, .8),
        legend.title = element_text(size = 20),  
        legend.text = element_text(size = 20),  
        plot.title = element_text(size = 22, face = "bold")) +
  ggtitle("Body + Female")
 
ggsave("results/TPM_spv_bf.png", heat_bf, width = 20, height = 10)


spv_bm <- na.omit(mat_spv[mat_spv$cat == "BM", 3:8])
colnames(spv_bm) <- c("Dmel", "Dsim", "Dsuz", "Dana", "Dsub", "Dimm")

spv_bm <- as.data.frame(t(spv_bm))

heat_bm <- gheatmap(p, data = spv_bm[, 1:200], offset = 2, width= 5, 
                    colnames=FALSE)+ 
  scale_fill_gradient(low = "blue", high = "red") +
  theme(legend.position = c(.05, .8),
        legend.title = element_text(size = 20),  
        legend.text = element_text(size = 20),  
        plot.title = element_text(size = 22, face = "bold")) +
  ggtitle("Body + Male")

ggsave("results/TPM_spv_bm.png", heat_bf, width = 20, height = 10)


spv_hf <- na.omit(mat_spv[mat_spv$cat == "HF", 3:8])
colnames(spv_hf) <- c("Dmel", "Dsim", "Dsuz", "Dana", "Dsub", "Dimm")

spv_hf <- as.data.frame(t(spv_hf))

heat_hf <- gheatmap(p, data = spv_hf[, 1:200], offset = 2, width= 5, 
                    colnames=FALSE)+ 
  scale_fill_gradient(low = "blue", high = "red") +
  theme(legend.position = c(.05, .8),
        legend.title = element_text(size = 20),  
        legend.text = element_text(size = 20),  
        plot.title = element_text(size = 22, face = "bold")) +
  ggtitle("Head + Female")

ggsave("results/TPM_spv_hf.png", heat_hf, width = 20, height = 10)

spv_hm <- na.omit(mat_spv[mat_spv$cat == "HM", 3:8])
colnames(spv_hm) <- c("Dmel", "Dsim", "Dsuz", "Dana", "Dsub", "Dimm")

spv_hm <- as.data.frame(t(spv_hm))

heat_hm <- gheatmap(p, data = spv_hm[, 1:200], offset = 2, width= 5, 
                    colnames=FALSE)+ 
  scale_fill_gradient(low = "blue", high = "red") +
  theme(legend.position = c(.05, .8),
        legend.title = element_text(size = 20),  
        legend.text = element_text(size = 20),  
        plot.title = element_text(size = 22, face = "bold")) +
  ggtitle("Head + Male")

ggsave("results/TPM_spv_hm.png", heat_hm, width = 20, height = 10)


combined_spv <- ggarrange(
  heat_bf, heat_bm, heat_hf, heat_hm,
  # labels = c("A", "B", "C", "D"),
  ncol = 1, nrow = 4,
  common.legend = T,
  legend = "bottom"
)

ggsave("results/TPM_simpleOU_spv_combined.png", plot = combined_spv, width = 10, height = 15, bg = "white")


df3 <- na.omit(data.frame(mat_spv))

df3_log <- log(df3[,3:8])

spv12_1 <- ggplot(df3_log, aes(x = sp1, y = sp2)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dmel", y = "Dsim") +
  xlim(-400, -350) +
  ylim(-40, 10) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

spv12_2 <- ggplot(df3_log, aes(x = sp1, y = sp2)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dmel", y = "Dsim") +
  xlim(-40, 10) +
  ylim(-40, 10) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

spv12_3 <- ggplot(df3_log, aes(x = sp1, y = sp2)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dmel", y = "Dsim") +
  xlim(-400, -350) +
  ylim(-400, -350) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

spv12_4 <- ggplot(df3_log, aes(x = sp1, y = sp2)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dmel", y = "Dsim") +
  xlim(-40, 10) +
  ylim(-400, -350) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

spv12 <- ggarrange(spv12_1, spv12_2, spv12_3, spv12_4,
          ncol = 2, nrow = 2)

ggsave("results/spv12.pdf", plot = spv12, width = 20, height = 20)

# spv13 <- ggplot(df3_log, aes(x = sp1, y = sp3)) +
#   geom_point(size = 1, color = "#1A237E") +
#   geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
#   labs(x = "Dmel", y = "Dsuz") +
#   xlim(-12, 2) +
#   ylim(-12, 2) +
#   theme(
#     panel.grid.major = element_blank(),  # Remove major gridlines
#     panel.grid.minor = element_blank(),  # Remove minor gridlines
#     panel.background = element_blank(),
#     axis.line = element_line(color = "black"),  # Keep axis lines
#     axis.title.x = element_text(size = 27),  # Adjust x-axis label size
#     axis.title.y = element_text(size = 27),  # Adjust y-axis label size
#     axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
#     axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
#     plot.title = element_text(size = 30, hjust = 0.5)
#   ) 

spv13_1 <- ggplot(df3_log, aes(x = sp1, y = sp3)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dmel", y = "Dsuz") +
  xlim(-400, -350) +
  ylim(-40, 10) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

spv13_2 <- ggplot(df3_log, aes(x = sp1, y = sp3)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dmel", y = "Dsim") +
  xlim(-40, 10) +
  ylim(-40, 10) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

spv13_3 <- ggplot(df3_log, aes(x = sp1, y = sp3)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dmel", y = "Dsim") +
  xlim(-400, -350) +
  ylim(-400, -350) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

spv13_4 <- ggplot(df3_log, aes(x = sp1, y = sp3)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dmel", y = "Dsim") +
  xlim(-40, 10) +
  ylim(-400, -350) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

spv13 <- ggarrange(spv13_1, spv13_2, spv13_3, spv13_4,
                   ncol = 2, nrow = 2)

ggsave("results/spv13.pdf", plot = spv13, width = 20, height = 20)

spv14 <- ggplot(df3_log, aes(x = sp1, y = sp4)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dmel", y = "Dana") +
  xlim(-12, 2) +
  ylim(-12, 2) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 



ggsave("results/spv14.pdf", plot = spv14, width = 9, height = 9)

spv15 <- ggplot(df3_log, aes(x = sp1, y = sp5)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dmel", y = "Dsub") +
  xlim(-12, 2) +
  ylim(-12, 2) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

ggsave("results/spv15.pdf", plot = spv15, width = 9, height = 9)

spv16 <- ggplot(df3_log, aes(x = sp1, y = sp6)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dmel", y = "Dimm") +
  xlim(-12, 2) +
  ylim(-12, 2) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

ggsave("results/spv16.pdf", plot = spv16, width = 9, height = 9)

spv23 <- ggplot(df3_log, aes(x = sp2, y = sp3)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dsim", y = "Dsuz") +
  xlim(-12, 2) +
  ylim(-12, 2) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

ggsave("results/spv23.pdf", plot = spv23, width = 9, height = 9)

spv24 <- ggplot(df3_log, aes(x = sp2, y = sp4)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dsim", y = "Dana") +
  xlim(-12, 2) +
  ylim(-12, 2) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

ggsave("results/spv24.pdf", plot = spv24, width = 9, height = 9)

spv25 <- ggplot(df3_log, aes(x = sp2, y = sp5)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dsim", y = "Dsub") +
  xlim(-12, 2) +
  ylim(-12, 2) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

ggsave("results/spv25.pdf", plot = spv25, width = 9, height = 9)

spv26 <- ggplot(df3_log, aes(x = sp2, y = sp6)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dsim", y = "Dimm") +
  xlim(-12, 2) +
  ylim(-12, 2) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

ggsave("results/spv26.pdf", plot = spv26, width = 9, height = 9)

spv34 <- ggplot(df3_log, aes(x = sp3, y = sp4)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dsuz", y = "Dana") +
  xlim(-12, 2) +
  ylim(-12, 2) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

ggsave("results/spv34.pdf", plot = spv34, width = 9, height = 9)

spv35 <- ggplot(df3_log, aes(x = sp3, y = sp5)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dsuz", y = "Dsub") +
  xlim(-12, 2) +
  ylim(-12, 2) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

ggsave("results/spv35.pdf", plot = spv35, width = 9, height = 9)

spv36 <- ggplot(df3_log, aes(x = sp3, y = sp6)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dsuz", y = "Dimm") +
  xlim(-12, 2) +
  ylim(-12, 2) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

ggsave("results/spv36.pdf", plot = spv36, width = 9, height = 9)

spv45 <- ggplot(df3_log, aes(x = sp4, y = sp5)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dana", y = "Dsub") +
  xlim(-12, 2) +
  ylim(-12, 2) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

ggsave("results/spv45.pdf", plot = spv45, width = 9, height = 9)

spv46 <- ggplot(df3_log, aes(x = sp4, y = sp6)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dana", y = "Dimm") +
  xlim(-12, 2) +
  ylim(-12, 2) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

ggsave("results/spv46.pdf", plot = spv46, width = 9, height = 9)

spv56 <- ggplot(df3_log, aes(x = sp5, y = sp6)) +
  geom_point(size = 1, color = "#1A237E") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
  labs(x = "Dsub", y = "Dimm") +
  xlim(-12, 2) +
  ylim(-12, 2) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title.x = element_text(size = 27),  # Adjust x-axis label size
    axis.title.y = element_text(size = 27),  # Adjust y-axis label size
    axis.text.x = element_text(size = 25),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 25),    # Adjust y-axis tick size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) 

ggsave("results/spv56.pdf", plot = spv56, width = 9, height = 9)


ggplot(data = df2_b, aes(x = BF)) +
 geom_histogram(binwidth = 0.2, fill = "lightblue", color = "black") +
 labs(x = "theta", y = "Nr. gene") +
 theme_classic()

ggplot(data = df4_b, aes(x = BF)) +
geom_histogram(binwidth = 5, fill = "lightblue", color = "black") +
 labs(x = "half life", y = "Nr. gene") +
 theme_classic() + geom_vline(xintercept = 47, color = "red", linetype = "dashed", linewidth = 1)


# Plot pth
ggplot(mat_p_th, aes(x = HF)) +
  geom_histogram(bins = 50, fill = "skyblue", color = "black") +
  geom_vline(xintercept = 0.75, color = "red", linetype = "dashed", size = 1) +
  coord_cartesian(xlim = c(0, 1)) +  # zooms in without dropping bins
  theme_minimal()

ggplot(mat_p_th, aes(x = HM)) +
  geom_histogram(bins = 50, fill = "skyblue", color = "black") +
  geom_vline(xintercept = 0.75, color = "red", linetype = "dashed", size = 1) +
  coord_cartesian(xlim = c(0, 1)) +  # zooms in without dropping bins
  theme_minimal()

ggplot(mat_p_th, aes(x = BF)) +
  geom_histogram(bins = 50, fill = "skyblue", color = "black") +
  geom_vline(xintercept = 0.75, color = "red", linetype = "dashed", size = 1) +
  coord_cartesian(xlim = c(0, 1)) +  # zooms in without dropping bins
  theme_minimal()

ggplot(mat_p_th, aes(x = BM)) +
  geom_histogram(bins = 50, fill = "skyblue", color = "black") +
  geom_vline(xintercept = 0.75, color = "red", linetype = "dashed", size = 1) +
  coord_cartesian(xlim = c(0, 1)) +  # zooms in without dropping bins
  theme_minimal()


ggplot(mat_half, aes(x = BM)) +
  geom_histogram(bins = 50, fill = "skyblue", color = "black") +
  geom_vline(xintercept = c(25, 50), color = "red", linetype = "dashed", size = 1) +
  theme_minimal()
