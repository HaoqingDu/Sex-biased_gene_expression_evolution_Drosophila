# Plottting RevBayes output for Drosophila transcriptomics data
# Author Hdu
# Latest update 08.01.2025
# Here we focus on the output from simple BM model with multi-samples


### Set working dir ----

setwd("/home/hdu/Documents/Drosophila/")
# getwd()

### Load packages ----
# install.packages("BiocManager")
# BiocManager::install("ggtree")
# 
# install.packages("devtools")
# devtools::install_github("ropensci/magick")
# devtools::install_github("GuangchuangYu/ggimage")
# devtools::install_github("revbayes/RevGadgets")
# devtools::install_github("lfabreti/convenience")
# library(RevGadgets)
library(ggplot2)



### Load data ----
# list.files() gets all filenames
fn <- list.files("results/rb/simpleBM_multisamples/")

# create empty vectors
OrthoID <- c()
sexhb <- c()
sigma <- c()
sp1_var <- c()
sp2_var <- c()
sp3_var <- c()
sp4_var <- c()
sp5_var <- c()
sp6_var <- c()

# loop through every file based on filenames
for (file in fn) {
  OrthoID <- c(OrthoID, strsplit(file, "[_.]")[[1]][2])
  sexhb <- c(sexhb, strsplit(file, "[_.]")[[1]][3])
  
  filepath <- paste0("results/rb/simpleBM_multisamples/", file)
  table <- read.table(filepath, sep = "\t", header = T)
  sigma <- c(sigma, median(table[,"sigma"]))
  
  sp1_var <- c(sp1_var, median(table[,"species_var.1."]))
  sp2_var <- c(sp2_var, median(table[,"species_var.2."]))
  sp3_var <- c(sp3_var, median(table[,"species_var.3."]))
  sp4_var <- c(sp4_var, median(table[,"species_var.4."]))
  sp5_var <- c(sp5_var, median(table[,"species_var.5."]))
  sp6_var <- c(sp6_var, median(table[,"species_var.6."]))
}

matrix1 <- cbind(OrthoID, sexhb, sigma, 
                 sp1_var, sp2_var, sp3_var, sp4_var, sp5_var, sp6_var)
sp_var <- cbind(sp1_var, sp2_var, sp3_var, sp4_var, sp5_var, sp6_var)

# sort according to orthogroups
Ortho_group <- unique(OrthoID)
cat <- unique(sexhb)

mat_sigma <- matrix(NA, ncol = 5)
colnames(mat_sigma) <- c("Ortho", "BF", "BM", "HF", "HM")
mat_sigma <- mat_sigma[-1,]

for (orth in Ortho_group) {
  r <- c(orth)
  
  for (i in 2:5) {
    value <- sigma[OrthoID == orth & sexhb == colnames(mat_sigma)[i]]
    
    if (length(value) == 0) {
      value <- NA
    }
    
    r <- c(r, value)
  }
  
  mat_sigma <- rbind(mat_sigma, r)
}

mat_spv <- matrix(NA, ncol = 8)
colnames(mat_sp1v) <- c("Ortho", "cat", "sp1", "sp2", "sp3",
                        "sp4", "sp5", "sp6")
mat_spv <- mat_sp1v[-1,]

for (orth in Ortho_group) {
  
  for (i in cat) {
    r <- c(orth, i)
    
    for (j in 1:6) {
      value <- sp_var[OrthoID == orth & sexhb == i, j]
      
      if (length(value) == 0) {
        value <- NA
      }
      
      r <- c(r, value)
    }
    
    mat_spv <- rbind(mat_spv, r)
  }
}

# read data from the cluster
mat_sigma <- read.csv(file = "results/R/mat_sigma_bm.csv", sep = ";")

mat_spv <- read.csv(file = "results/R/mat_spv_bm.csv", sep = ";")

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

ggsave("results/simpleBM_BF_sigma.png", plot = fig1a)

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

ggsave("results/simpleBM_BM_sigma.png", plot = fig1b)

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

ggsave("results/simpleBM_HF_sigma.png", plot = fig1c)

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

ggsave("results/simpleBM_HM_sigma.png", plot = fig1d)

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

ggsave("results/simpleBM_FMratio_body.png", plot = fig2a)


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

ggsave("results/simpleBM_FMratio_head.png", plot = fig2c)


# ggplot(df2, aes(x = BF, y = BM)) +
#   geom_point(size = 2.5, color = "blue") +
#   labs(x = "Female", y = "Male", title = "Body sigma") +
#   xlim(0, 0.3) +
#   ylim(0, 0.3) +
#   theme(
#     panel.grid.major = element_blank(),  # Remove major gridlines
#     panel.grid.minor = element_blank(),  # Remove minor gridlines
#     panel.background = element_blank(),
#     axis.line = element_line(color = "black")  # Keep axis lines
#   ) 

# comparing bodyparts

df2 <- na.omit(data.frame(mat_sigma[, c(1,2,4)]))
df2$BF <- as.numeric(df2$BF)
df2$HF <- as.numeric(df2$HF)
df2$BH <- df2$BF / df2$HF

df2$Ortho <- factor(df2$Ortho, levels = df2$Ortho[order(df2$BH)])

# Create the dot plot
fig2b <- ggplot(df2, aes(x = Ortho, y = BH)) +
  geom_point(size = 0.5, color = "blue") +
  geom_hline(yintercept = 1, linetype = "dotted", color = "grey", linewidth = 1.0) +
  labs(x = "Gene Index", y = "ratio", title = "Drosophila Female Body/Head") +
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

ggsave("results/simpleBM_BHratio_female.png", plot = fig2b)

# ggplot(df2, aes(x = BF, y = HF)) +
#   geom_point(size = 2.5, color = "blue") +
#   labs(x = "Body", y = "Head", title = "Female sigma") +
#   xlim(0, 0.3) +
#   ylim(0, 0.3) +
#   theme(
#     panel.grid.major = element_blank(),  # Remove major gridlines
#     panel.grid.minor = element_blank(),  # Remove minor gridlines
#     panel.background = element_blank(),
#     axis.line = element_line(color = "black")  # Keep axis lines
#   ) 


df2 <- na.omit(data.frame(mat_sigma[, c(1,3,5)]))
df2$BM <- as.numeric(df2$BM)
df2$HM <- as.numeric(df2$HM)
df2$BH <- df2$BM / df2$HM

df2$Ortho <- factor(df2$Ortho, levels = df2$Ortho[order(df2$BH)])

# Create the dot plot
fig2d <- ggplot(df2, aes(x = Ortho, y = BH)) +
  geom_point(size = 0.5, color = "blue") +
  geom_hline(yintercept = 1, linetype = "dotted", color = "grey", linewidth = 1.0) +
  labs(x = "Gene Index", y = "ratio", title = "Drosophila Male Body/Head") +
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

ggsave("results/simpleBM_BHratio_male.png", plot = fig2d)

# plotting within species variance

df3 <- na.omit(data.frame(mat_spv)[, c(3,4)])
df3$sp1 <- as.numeric(df3$sp1)
df3$sp2 <- as.numeric(df3$sp2)

fig3a <- ggplot(df3, aes(x = sp1, y = sp2)) +
  geom_point(size = 0.5, color = "blue") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey", linewidth = 1.25) +
  labs(x = "sp1", y = "sp2", title = "within-species var") +
  xlim(0, 8) +
  ylim(0, 8) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  ) 

ggsave("results/simpleBM_sp12.png", plot = fig3a)

df3 <- na.omit(data.frame(mat_spv)[, c(3,5)])
df3$sp1 <- as.numeric(df3$sp1)
df3$sp3 <- as.numeric(df3$sp3)

fig3b <- ggplot(df3, aes(x = sp1, y = sp3)) +
  geom_point(size = 0.5, color = "blue") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey", linewidth = 1.25) +
  labs(x = "sp1", y = "sp3", title = "within-species var") +
  xlim(0, 8) +
  ylim(0, 8) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  ) 

ggsave("results/simpleBM_sp13.png", plot = fig3b)

df3 <- na.omit(data.frame(mat_spv)[, c(3,6)])
df3$sp1 <- as.numeric(df3$sp1)
df3$sp4 <- as.numeric(df3$sp4)

fig3c <- ggplot(df3, aes(x = sp1, y = sp4)) +
  geom_point(size = 0.5, color = "blue") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey", linewidth = 1.25) +
  labs(x = "sp1", y = "sp4", title = "within-species var") +
  xlim(0, 8) +
  ylim(0, 8) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  ) 

ggsave("results/simpleBM_sp14.png", plot = fig3c)

df3 <- na.omit(data.frame(mat_spv)[, c(3,7)])
df3$sp1 <- as.numeric(df3$sp1)
df3$sp5 <- as.numeric(df3$sp5)

fig3d <- ggplot(df3, aes(x = sp1, y = sp5)) +
  geom_point(size = 0.5, color = "blue") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey", linewidth = 1.25) +
  labs(x = "sp1", y = "sp5", title = "within-species var") +
  xlim(0, 8) +
  ylim(0, 8) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  ) 

ggsave("results/simpleBM_sp15.png", plot = fig3d)

df3 <- na.omit(data.frame(mat_spv)[, c(3,8)])
df3$sp1 <- as.numeric(df3$sp1)
df3$sp6 <- as.numeric(df3$sp6)

fig3e <- ggplot(df3, aes(x = sp1, y = sp6)) +
  geom_point(size = 0.5, color = "blue") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey", linewidth = 1.25) +
  labs(x = "sp1", y = "sp6", title = "within-species var") +
  xlim(0, 8) +
  ylim(0, 8) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  ) 

ggsave("results/simpleBM_sp16.png", plot = fig3e)

df3 <- na.omit(data.frame(mat_spv)[, c(4,5)])
df3$sp2 <- as.numeric(df3$sp2)
df3$sp3 <- as.numeric(df3$sp3)

fig3f <- ggplot(df3, aes(x = sp2, y = sp3)) +
  geom_point(size = 0.5, color = "blue") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey", linewidth = 1.25) +
  labs(x = "sp2", y = "sp3", title = "within-species var") +
  xlim(0, 8) +
  ylim(0, 8) +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black")  # Keep axis lines
  ) 

ggsave("results/simpleBM_sp23.png", plot = fig3f)
