# How to check the fit of the model to the data
# error: mean abs. diff. between theta and species mean
# Author Hdu
# Latest update 05.12.2025


rm(list = ls())

### Set working dir ----
setwd("/home/hdu/Documents/Drosophila/")
# getwd()


### Load packages ----
library(ggplot2)

# ### Calculate the errors ----
# Takes a long time, already did on the cluster
# log_transform <- function(v) {
#   sapply(v, function(x) {
#     if (x == 0) {
#       NA
#     } else {
#       log(x)
#     }
#   })
# }
# 
# 
# ## Read files
# # Raw data
# exp_data <- read.csv2(file = "./data/Drosophila Heads and Bodies Expression/HeadsBodies_1to1_TPM.csv",
#                       sep = ",")
# 
# # Extract and log-transform expression values from raw data
# # Remove unneccessary ID columns
# exp_data <- exp_data[,-(1:10)]
# 
# rownames(exp_data) <- exp_data[,1] # change rownames
# exp_data <- exp_data[,-1]
# 
# samples.id <- colnames(exp_data)
# # head(samples.id)
# 
# species <- substr(samples.id, start = 1, stop = 4)
# sample.list <- strsplit(samples.id, "_")
# sexhb <- matrix(unlist(sample.list), nrow = length(sample.list), byrow = T)[,2]
# 
# jitter_df <- function(orthogroup_id, cat) {
#   
#   raw_values <- as.numeric(exp_data[rownames(exp_data) == orthogroup_id, sexhb == cat])
#   log_values <- log_transform(raw_values)
#   
#   # Combine into a dataframe
#   jitter_df <- data.frame(
#     sps = species[sexhb == cat],
#     log_expression = log_values
#   )
#   
#   return(jitter_df)
# }
# 
# ## How to test for the fit of the model?
# 
# ## the error between estiamted theta and the pecies mean?
# # use jitter_df() to get the expression data per gene per group
# 
# est_error <- function(orthogroup_id, cat) {
#   exp_df <- jitter_df(orthogroup_id, cat)
#   exp_df <- na.omit(exp_df)
#   
#   mean_df <- aggregate(exp_df$log_expression, list(exp_df$sps), FUN=mean)
#   
#   ref <- data.frame(
#     rev_branch = 1:6,
#     sps = c("Dimm", "Dsub", "Dana", "Dsuz", "Dsim", "Dmel")
#   )
#   
#   mean_df <- merge(mean_df, ref, by.x = "Group.1", by.y = "sps")
#   
#   est_df <- read.csv(paste0("results/R/OUbs_v2/", cat, ".csv"))
#   est_df <- data.frame(
#     rev_branch = 1:6,
#     # lower = est_df[est_df$Orth == orthogroup_id,paste0("lower.", 1:6)], 
#     # upper = est_df[est_df$Orth == orthogroup_id,paste0("upper.", 1:6)],
#     median = as.numeric(est_df[est_df$Orth == orthogroup_id,paste0("theta.", 1:6)])
#   )
#   
#   df <- merge(mean_df, est_df, by.x = "rev_branch", by.y = "rev_branch")
#   
#   return(df)
# }
# 
# error_data <- list()
# k <- 1
# 
# for (cat in c("BF", "BM", "HF", "HM")) {
#   df <- read.csv(paste0("results/R/OUbs_v2/", cat, ".csv"))
#   df <- df[df$convergence == "TRUE", ]
#   
#   for (i in seq_len(nrow(df))) {
#     orth <- df$Orth[i]
#     df_orth <- df[i, ]
#     error_df <- est_error(orth, cat)
#     error <- mean(abs(error_df$x - error_df$median))
#     
#     alpha <- df_orth$alpha
#     sigma <- df_orth$sigma
#     t_half <- df_orth$t_half
#     
#     error_data[[k]] <-
#       data.frame(orth, cat, error, alpha, sigma, t_half)
#     
#     k <- k+1
#   }
# }
# 
# error_data <- do.call(rbind, error_data)
# error_data$stat_var <- error_data$sigma^2 / (2*error_data$alpha)
# 
# write.csv(error_data, file = "results/R/OUbs_v2/error_data.csv", row.names = F)

error_data <- read.csv(file = "results/R/OUbs_v2/error_data.csv")

### Plotting ----
ggplot() +
  geom_point(data = error_data, aes(x = t_half, y = error, color = sigma)) +
  scale_color_continuous(low = "blue", high = "red") +
  geom_vline(xintercept = 49, linewidth = 0.8, color = "grey", linetype = "dashed") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.text = element_text(size = 20),
    axis.title = element_text(size = 22)
  )
ggsave("results/Rplot/error_hl.pdf", width = 10, height = 9)

ggplot() +
  geom_point(data = error_data, aes(x = sigma, y = error, color = t_half)) +
  scale_color_continuous(low = "blue", high = "red") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.text = element_text(size = 20),
    axis.title = element_text(size = 22)
  )

ggsave("results/Rplot/error_sigma.pdf", width = 10, height = 9)

ggplot() +
  geom_point(data = error_data, aes(x = stat_var, y = error, color = t_half)) +
  scale_color_continuous(low = "blue", high = "red") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.text = element_text(size = 20),
    axis.title = element_text(size = 22)
  )

ggsave("results/Rplot/error_statvar.pdf", width = 10, height = 9)

# ggplot() +
#   geom_point(data = error_data, aes(x = sigma, y = alpha, color = error)) +
#   scale_color_continuous(low = "blue", high = "red") +
#   theme_minimal() +
#   theme(
#     panel.grid = element_blank(),
#     axis.line = element_line(color = "black", linewidth = 0.8),
#     axis.text = element_text(size = 20),
#     axis.title = element_text(size = 22)
#   )