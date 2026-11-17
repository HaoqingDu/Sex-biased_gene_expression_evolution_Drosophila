# Plottting RevBayes output for Drosophila transcriptomics data
# Author Hdu
# Latest update 17.11.2026
# Here we focus on the output from simple OU model with multi-samples

rm(list = ls())

### Set working dir ----
setwd("/home/hdu/Documents/Drosophila/")
# getwd()


### Load packages ----
library(ggplot2)
library(ggpubr)
library(ape)
library(ggtree)
library(Cairo)

library(introdataviz)

library(patchwork)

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

# comparing theta

plot_theta <- function(body_df, head_df, path) {
  body_df$color <- factor(
    body_df$color,
    levels = c("red", "#FFB09C", "blue", "lightblue", "grey")
  )
  
  head_df$color <- factor(
    head_df$color,
    levels = c("red", "#FFB09C", "blue", "lightblue", "grey")
  )
  
  theta_b <- ggplot() +
    geom_point(data = subset(body_df, body_df$color == "grey"),
               aes(x = BF, y = BM, color = color, fill = color),
               size = 2.5, alpha = 0.4, shape = 23) +
    geom_point(data = subset(body_df, (body_df$color == "#FFB09C" | body_df$color == "lightblue")),
               aes(x = BF, y = BM, color = color, fill = color),
               size = 2.5, alpha = 0.4, shape = 23) +
    geom_point(data = subset(body_df, (body_df$color == "red" | body_df$color == "blue")),
               aes(x = BF, y = BM, color = color, fill = color),
               size = 2.5, alpha = 0.6, shape = 23, show.legend = T) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
    labs(title = "Body") +
    scale_x_continuous(breaks = seq(-5, 10, 3), limits = c(-5, 10)) +
    scale_y_continuous(breaks = seq(-5, 10, 3), limits = c(-5, 10)) +
    # scale_color_manual(values = c("red" = "red", "blue" = "blue", "grey" = "grey"),
    #                    breaks = c("red", "blue", "grey"),
    #                    labels = c("red" = "\u2640", "blue" = "\u2642", "grey" = "ns")) +
    scale_color_manual(name = "Sex bias",
      values = c("red" = "red", "#FFB09C" = "red", "blue" = "blue", "lightblue" = "blue", "grey" = "grey"), 
                       breaks = c("red", "#FFB09C", "blue", "lightblue", "grey"),
                       labels = c("red" = "\u2640 (BF>10)", "#FFB09C" = "\u2640 (BF>3.2)", "blue" = "\u2642 (BF>10)", "lightblue" = "\u2642 (BF>3.2)", "grey" = "ns"),
                       drop = FALSE) +
    scale_fill_manual(name = "Sex bias",
      values = c("red" = "red", "#FFB09C" = "#FFB09C", "blue" = "blue", "lightblue" = "lightblue", "grey" = "grey"),
                       breaks = c("red", "#FFB09C", "blue", "lightblue", "grey"),
                       labels = c("red" = "\u2640 (BF>10)", "#FFB09C" = "\u2640 (BF>3.2)", "blue" = "\u2642 (BF>10)", "lightblue" = "\u2642 (BF>3.2)", "grey" = "ns"),
                       drop = FALSE) +
    guides(fill = guide_legend(override.aes = list(size = 6))) +
    theme(
      panel.grid.major = element_blank(),  # Remove major gridlines
      panel.grid.minor = element_blank(),  # Remove minor gridlines
      panel.background = element_blank(),
      axis.line = element_line(color = "black"),  # Keep axis lines
      # legend.position = "bottom",
      # legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
      legend.title = element_text(size = 27),  # Change legend title size
      legend.text = element_text(size = 25),  # Change legend text size
      # axis.title.x = element_blank(),  # Adjust x-axis label size
      # axis.title.y = element_blank(),  # Adjust y-axis label size
      axis.text.x = element_text(size = 27),   # Adjust x-axis tick size
      axis.text.y = element_text(size = 27),    # Adjust y-axis tick size
      plot.title = element_text(size = 30, hjust = 0.5, face = "bold")
    )
  
  theta_h <- ggplot() +
    geom_point(data = subset(head_df, head_df$color == "grey"),
               aes(x = HF, y = HM, color = color, fill = color),
               size = 2.5, alpha = 0.4, shape = 23) +
    geom_point(data = subset(head_df, (head_df$color == "#FFB09C" | head_df$color == "lightblue")),
               aes(x = HF, y = HM, color = color,  fill = color),
               size = 2.5, alpha = 0.4, shape = 23) +
    geom_point(data = subset(head_df, (head_df$color == "red" | head_df$color == "blue")),
               aes(x = HF, y = HM, color = color, fill = color),
               size = 2.5, alpha = 0.6, shape = 23, show.legend = T) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
    labs(title = "Head") +
    scale_x_continuous(breaks = seq(-5, 10, 3), limits = c(-5, 10)) +
    scale_y_continuous(breaks = seq(-5, 10, 3), limits = c(-5, 10)) +
    # scale_color_manual(values = c("red" = "red", "blue" = "blue", "grey" = "grey"),
    #                    breaks = c("red", "blue", "grey"),
    #                    labels = c("red" = "\u2640", "blue" = "\u2642", "grey" = "ns")) +
    scale_color_manual(name = "Sex bias",
      values = c("red" = "red", "#FFB09C" = "red", "blue" = "blue", "lightblue" = "blue", "grey" = "grey"),
                       breaks = c("red", "#FFB09C", "blue", "lightblue", "grey"),
                       labels = c("red" = "\u2640 (BF>10)", "#FFB09C" = "\u2640 (BF>3.2)", "blue" = "\u2642 (BF>10)", "lightblue" = "\u2642 (BF>3.2)", "grey" = "ns"),
                       drop = FALSE) +
    scale_fill_manual(name = "Sex bias",
      values = c("red" = "red", "#FFB09C" = "#FFB09C", "blue" = "blue", "lightblue" = "lightblue", "grey" = "grey"),
                      breaks = c("red", "#FFB09C", "blue", "lightblue", "grey"),
                      labels = c("red" = "\u2640 (BF>10)", "#FFB09C" = "\u2640 (BF>3.2)", "blue" = "\u2642 (BF>10)", "lightblue" = "\u2642 (BF>3.2)", "grey" = "ns"),
                      drop = FALSE) +
    guides(fill = guide_legend(override.aes = list(size = 6))) +
    theme(
      panel.grid.major = element_blank(),  # Remove major gridlines
      panel.grid.minor = element_blank(),  # Remove minor gridlines
      panel.background = element_blank(),
      axis.line = element_line(color = "black"),  # Keep axis lines
      # legend.position = "bottom",
      # legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
      legend.title = element_text(size = 27),  # Change legend title size
      legend.text = element_text(size = 25),  # Change legend text size
      # axis.title.x = element_blank(),  # Adjust x-axis label size
      # axis.title.y = element_blank(),  # Adjust y-axis label size
      axis.text.x = element_text(size = 27),   # Adjust x-axis tick size
      axis.text.y = element_text(size = 27),    # Adjust y-axis tick size
      plot.title = element_text(size = 30, hjust = 0.5, face = "bold")
    )
  
  combined <- (theta_h | theta_b) + 
    plot_layout(guides = "collect", axis_titles = "collect") & 
    theme(legend.position = "right")
  
  combined <- combined &
    labs(
      x = expression("Expression optima in \u2640 (" * log[2] * TPM * ")"),
      y = expression("Expression optima in \u2642 (" * log[2] * TPM * ")")
    ) &
    theme(
      axis.title.x = element_text(size = 27, face = "bold", margin = margin(t = 15)),
      axis.title.y = element_text(size = 27, face = "bold", angle = 90, margin = margin(r = 15))
    )

  if (is.na(path)) {
    return(wrap_elements(combined))
  } else {
    ggsave(filename = path, plot = combined, device = cairo_pdf, width = 25, height = 12)  # require package Cairo
  }

}

# BF & BM
df2_b <- na.omit(data.frame(mat_theta[, c(1,2,3,6)]))
df2_b$BF <- as.numeric(df2_b$BF)
df2_b$BM <- as.numeric(df2_b$BM)
df2_b$bf_body <- as.numeric(df2_b$bf_body)
# df2_b$color <- ifelse(log10(df2_b$bf_body) > log10(100) | log10(df2_b$bf_body) == Inf, "red",
#                       ifelse(log10(df2_b$bf_body) < -log10(100) | log10(df2_b$bf_body) == -Inf, "blue", "grey"))
df2_b$color <- ifelse(log10(df2_b$bf_body) > log10(10) | log10(df2_b$bf_body) == Inf, "red",
                      ifelse(log10(df2_b$bf_body) < -log10(10) | log10(df2_b$bf_body) == -Inf, "blue",
                             ifelse(log10(df2_b$bf_body) > log10(3.2), "#FFB09C",
                                    ifelse(log10(df2_b$bf_body) < -log10(3.2), "lightblue", "grey"))))
# write.table(df2_b[df2_b$color == "red" | df2_b$color == "#FFB09C",1], file = "results/R/conserved_FB_body_BF10.csv", row.names = F, col.names = F)
# write.table(df2_b[df2_b$color == "blue" | df2_b$color == "lightblue",1], file = "results/R/conserved_MB_body_BF10.csv", row.names = F, col.names = F)

# HF & HM
df2_h <- na.omit(data.frame(mat_theta[, c(1,4,5,7)]))
df2_h$HF <- as.numeric(df2_h$HF)
df2_h$HM <- as.numeric(df2_h$HM)
df2_h$bf_head <- as.numeric(df2_h$bf_head)
# df2_h$color <- ifelse(log10(df2_h$bf_head) >= 2 | log10(df2_h$bf_head) == Inf, "red",
#                       ifelse(log10(df2_h$bf_head) <= -2 | log10(df2_h$bf_head) == -Inf, "blue", "grey"))
df2_h$color <- ifelse(log10(df2_h$bf_head) > log10(10) | log10(df2_h$bf_head) == Inf, "red",
                      ifelse(log10(df2_h$bf_head) < -log10(10) | log10(df2_h$bf_head) == -Inf, "blue",
                             ifelse(log10(df2_h$bf_head) > log10(3.2), "#FFB09C",
                                    ifelse(log10(df2_h$bf_head) < -log10(3.2), "lightblue", "grey"))))
# write.table(df2_h[df2_h$color == "red" | df2_h$color == "#FFB09C",1], file = "results/R/conserved_FB_head_BF10.csv", row.names = F, col.names = F)
# write.table(df2_h[df2_h$color == "blue" | df2_h$color == "lightblue",1], file = "results/R/conserved_MB_head_BF10.csv", row.names = F, col.names = F)

# plot_theta(body_df = df2_b, head_df = df2_h, path = "results/Rplot/TPM_simpleOU_theta_combined_2510.pdf")
theta_combine <- plot_theta(body_df = df2_b, head_df = df2_h, path = NA)

### Jitter plots

log_transform <- function(v) {
  sapply(v, function(x) {
    if (x == 0) {
      NA
    } else {
      log(x)
    }
  })
}

jitter_df <- function(orthogroup_id, cat) {
  # Raw data
  exp_data <- read.csv2(file = "./data/Drosophila Heads and Bodies Expression/HeadsBodies_1to1_TPM.csv",
                        sep = ",")
  
  # Extract and log-transform expression values from raw data
  # Remove unneccessary ID columns
  exp_data <- exp_data[,-(1:10)]
  
  rownames(exp_data) <- exp_data[,1] # change rownames
  exp_data <- exp_data[,-1]
  
  samples.id <- colnames(exp_data)
  # head(samples.id)
  
  species <- substr(samples.id, start = 1, stop = 4)
  sample.list <- strsplit(samples.id, "_")
  sexhb <- matrix(unlist(sample.list), nrow = length(sample.list), byrow = T)[,2]
  hb <- substr(sexhb, 1, 1)
  sex <- substr(sexhb, 2, 2)
  
  raw_values <- as.numeric(exp_data[rownames(exp_data) == orthogroup_id, hb == cat])
  log_values <- log_transform(raw_values)
  
  # Combine into a dataframe
  jitter_df <- data.frame(
    sps = species[hb == cat],
    sex = sex[hb == cat],
    log_expression = log_values
  )
  
  return(jitter_df)
}

plot_jitter <- function(orth, cat, notes = NA) {
  
  if (is.na(notes)) {
    notes <- ""
  }
  
  ## jitter plot
  #
  phylo <- read.nexus(file = "data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre")
  ref_tree <- ggtree(phylo)
  tree_y <- ref_tree$data[, c("label", "y")]
  
  jitter_data <- jitter_df(orthogroup_id = orth, cat = cat)
  
  jitter_data <- merge(jitter_data, tree_y, by.x = "sps", by.y = "label")
  jitter_data$y_sex <- ifelse(
    jitter_data$sex == "F",
    jitter_data$y + 0.2,
    jitter_data$y - 0.2
  )
  
  jitter <- ggplot(data = jitter_data, aes(x = log_expression, y = y_sex, color = sex)) +
    geom_jitter(width = 0, size = 3, alpha = 0.4, height = 0.15, aes(shape = "Individual")) +
    # scale_color_manual(values = c("#7E5072", "#AB5A74", "#E27E7E", "#EA9E79", "#E9B661", "#EB8126")) +
    scale_color_manual(values = c("F" = "red", "M" = "blue"), labels = c("F" = expression("\u2640"), "M" = expression("\u2642"))) +
    # scale_x_continuous(limits = x_limits, guide = guide_axis(position = "top")) +
    # coord_cartesian(xlim = range) +
    labs(x = expression("Expression ("* log[2] * TPM * ")"), caption = "Expression data for each strain") +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.text.y = element_blank(),
      axis.title.y = element_blank(),
      axis.line.x.top = element_line(color = "black", linewidth = 0.8),
      axis.text.x.top = element_text(size = 18),
      axis.title.x.top = element_text(size = 18),
      plot.caption = element_text(size = 18, face = "bold", hjust = 0, color = "black", margin = margin(t = 15)),
      plot.caption.position = "panel",
      legend.position = "none", #c(0.85, 0.85),
      # legend.text = element_text(size = 15),
      # legend.title = element_text(size = 15)
    )
  
  log_m <- read.table(file = paste0("results/rb/OU_multisamples/OU_", orth, "_", cat, "M.log"), header = T)
  log_f <- read.table(file = paste0("results/rb/OU_multisamples/OU_", orth, "_", cat, "F.log"), header = T)
  
  log <- data.frame(
    theta = c(log_m$theta, log_f$theta),
    sex = c(rep("M", 50001), rep("F", 50001))
  )
  
  x_limits <- range(c(jitter_data$log_expression, log$theta), na.rm = TRUE)
  
  jitter <- jitter + scale_x_continuous(limits = x_limits, guide = guide_axis(position = "top"))
  
  p_violin <- ggplot(data = log, aes(x = "", y = theta, fill = factor(sex, levels = c("M", "F")))) +
    geom_split_violin(alpha = 0.6, color = "black", trim = FALSE) +
    scale_fill_manual(name = "Sex", values = c("F" = "red", "M" = "blue"), limits = c("F", "M"), labels = c("F" = expression("\u2640"), "M" = expression("\u2642"))) +
    scale_y_continuous(limits = x_limits) + 
    coord_flip() +
    labs(title = "Posterior distribution of optima") +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      legend.text = element_text(size = 15),
      legend.title = element_text(size = 15),
      # legend.position = "none",
      plot.title = element_text(size = 18, face = "bold"),
      # legend.position = "none"
    )
  
  ## theta on the tree
  # read the tree
  # phylo <- read.nexus(file = "data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre")
  p <- ggtree(phylo) + geom_tiplab(size = 5, angle = 270, vjust = - 0.3, hjust = 0.5) + hexpand(ratio = 0.1)
  
  # (p | jitter) +
  #   plot_layout(widths = c(1, 3))
  
  exp_data <- read.csv2(file = "./data/Drosophila Heads and Bodies Expression/HeadsBodies_1to1_TPM.csv",
                        sep = ",")
  genename <- exp_data$GeneName_Flybase[exp_data$OMA_group == orth]
  body <- ifelse(cat == "B", "body", "head")
  p_text <- ggplot() +
    annotate("text", x = 0, y = 0, label = paste0(genename, "\nin ", body, "\n", notes), size = 8, fontface = "bold.italic", color = "grey25") +
    theme_void() 
  
  layout_design <- "
    NVVV
    TJJJ
  "
  final_plot <- wrap_plots(jitter, p_text, p, p_violin, design = layout_design) +
    plot_layout(heights = c(1, 3))

  return(wrap_elements(final_plot))
}

jitter1 <- plot_jitter(19202, "H", notes = "BF > 10") # Yp1
jitter2 <- plot_jitter(19196, "H", notes = "BF > 10") # Yp2, in fig_sup
jitter3 <- plot_jitter(19392, "H", notes = "BF > 10") # Yp3, in fig_sup
# 20855 "B", 32343 "H", 4258 "B"

# jitter4 <- plot_jitter(4242, "B", notes = "BF > 3.2") # FB, BF >3.2
jitter4 <- plot_jitter(25619, "H", notes = "BF > 3.2") # FB, BF >3.2
jitter5 <- plot_jitter(3823, "B", notes = "BF > 3.2") # MB, BF >3.2
jitter6 <- plot_jitter(19702, "H", notes = "BF > 3.2")

jitter7 <- plot_jitter(20891, "B", notes = "BF < 3.2") # NB
jitter8 <- plot_jitter(18316, "H", notes = "BF < 3.2") # NB
jitter9 <- plot_jitter(8222, "B", notes = "BF < 3.2") # NB
# 4285 "H"

# missing data
jitter10 <- plot_jitter(7653, "B", notes = "BF > 10")
jitter11 <- plot_jitter(24432, "H", notes = "BF > 10")
# 13204 "B"

# large variation
jitter12 <- plot_jitter(32437, "H", notes = "BF < 3.2")
jitter13 <- plot_jitter(21296, "B", notes = "BF < 3.2")
# 3124 "B"

fig1 <- (theta_combine / (jitter1 | jitter4 | jitter7))  + 
  plot_layout(heights = c(1.6, 1), tag_level = "keep") +
  plot_annotation(tag_levels = 'A') & 
  theme(plot.tag = element_text(size = 32, face = "bold"))
ggsave("results/Rplot/OU_theta_jitter_1711.pdf", fig1, width = 21, height = 18, device = cairo_pdf)

fig_sup <- ((jitter2 | jitter3) / 
              (jitter5 | jitter6) /
              (jitter8 | jitter9) /
              (jitter10 | jitter11) /
              (jitter12 | jitter13)) +
  plot_layout(tag_level = "keep") +
  plot_annotation(tag_levels = 'A') & 
  theme(plot.tag = element_text(size = 32, face = "bold"))
ggsave("results/Rplot/conserved_jitter_0111.pdf", fig_sup, width = 21, height = 43, device = cairo_pdf)

ggplot(subset(df2_b, color %in% c("red", "blue")), aes(x = color, y = abs(BF - BM), fill = color)) + 
  geom_jitter(width = 0.25, size = 2, color = "grey80", alpha = 0.7) +
  geom_boxplot(width = 0.6, alpha = 0.7, outlier.shape = NA) +
  scale_fill_manual(values = c("red" = "red", "blue" = "blue")) +
  scale_x_discrete(label = c("red" = "\u2640 (BF>100)", "blue" = "\u2642 (BF>100)")) +
  scale_y_continuous(limits = c(0,11)) +
  labs(x = "Sex bias", y = "Diff in optima") +
  stat_compare_means(
    method = "t.test",
    label = "p.signif",   # or "p.signif"
    label.y = 10.3,
    size = 12
  ) +
  theme_classic() +
  theme(legend.position = "none",
        axis.text = element_text(size = 20),
        axis.title = element_text(size = 24))

ggsave(filename = "results/Rplot/diff_optima.pdf", device = cairo_pdf)


# filtering: more than two ind. express per sps
# filter_BF <- read.table(file = "results/R/filter_list/filtered_BF.txt")
# filter_BM <- read.table(file = "results/R/filter_list/filtered_BM.txt")
# filter_b <- intersect(filter_BF[,1], filter_BM[,1])
# 
# df2_b_filtered <- data.frame(mat_theta[mat_theta$Ortho %in% filter_b, c(1,2,3,6)])
# df2_b_filtered$BF <- as.numeric(df2_b_filtered$BF)
# df2_b_filtered$BM <- as.numeric(df2_b_filtered$BM)
# df2_b_filtered$bf_body <- as.numeric(df2_b_filtered$bf_body)
# df2_b_filtered$color <- ifelse(log10(df2_b_filtered$bf_body) > 2 | log10(df2_b_filtered$bf_body) == Inf, "red",
#                                ifelse(log10(df2_b_filtered$bf_body) < -2 | log10(df2_b_filtered$bf_body) == -Inf, "blue", "grey"))
# 
# filter_HF <- read.table(file = "results/R/filter_list/filtered_HF.txt")
# filter_HM <- read.table(file = "results/R/filter_list/filtered_HM.txt")
# filter_h <- intersect(filter_HF[,1], filter_HM[,1])
# 
# df2_h_filtered <- data.frame(mat_theta[mat_theta$Ortho %in% filter_h, c(1,4,5,7)])
# df2_h_filtered$HF <- as.numeric(df2_h_filtered$HF)
# df2_h_filtered$HM <- as.numeric(df2_h_filtered$HM)
# df2_h_filtered$bf_head <- as.numeric(df2_h_filtered$bf_head)
# df2_h_filtered$color <- ifelse(log10(df2_h_filtered$bf_head) >= 2 | log10(df2_h_filtered$bf_head) == Inf, "red",
#                                ifelse(log10(df2_h_filtered$bf_head) <= -2 | log10(df2_h_filtered$bf_head) == -Inf, "blue", "grey"))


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

# plot_theta(body_df = df2_b_filtered, head_df = df2_h_filtered, path = "results/Rplot/TPM_simpleOU_theta_combined_f1.pdf")
# 
# # filtering: Expressed genes based on DESeq2?
# filter_B <- read.table(file = "results/R/filter_list/ExpGene_B.txt")
# 
# df2_b_filtered2 <- data.frame(mat_theta[mat_theta$Ortho %in% filter_B[,1], c(1,2,3,6)])
# df2_b_filtered2$BF <- as.numeric(df2_b_filtered2$BF)
# df2_b_filtered2$BM <- as.numeric(df2_b_filtered2$BM)
# df2_b_filtered2$bf_body <- as.numeric(df2_b_filtered2$bf_body)
# df2_b_filtered2$color <- ifelse(log10(df2_b_filtered2$bf_body) > 2 | log10(df2_b_filtered2$bf_body) == Inf, "red",
#                                ifelse(log10(df2_b_filtered2$bf_body) < -2 | log10(df2_b_filtered2$bf_body) == -Inf, "blue", "grey"))
# 
# filter_H <- read.table(file = "results/R/filter_list/ExpGene_H.txt")
# 
# df2_h_filtered2 <- data.frame(mat_theta[mat_theta$Ortho %in% filter_H[,1], c(1,4,5,7)])
# df2_h_filtered2$HF <- as.numeric(df2_h_filtered2$HF)
# df2_h_filtered2$HM <- as.numeric(df2_h_filtered2$HM)
# df2_h_filtered2$bf_head <- as.numeric(df2_h_filtered2$bf_head)
# df2_h_filtered2$color <- ifelse(log10(df2_h_filtered2$bf_head) >= 2 | df2_h_filtered2$bf_head == Inf, "red",
#                                ifelse(log10(df2_h_filtered2$bf_head) <= -2 | df2_h_filtered2$bf_head == -Inf, "blue", "grey"))
# 
# plot_theta(body_df = df2_b_filtered2, head_df = df2_h_filtered2, path = "results/Rplot/TPM_simpleOU_theta_combined_f2.pdf")

# filtering: no-shift genes
# filter_noshift_b <- read.table("results/R/OUbs_v2/conserved_body.txt")
# 
# df2_b_filtered <- data.frame(mat_theta[mat_theta$Ortho %in% filter_noshift_b[,1], c(1,2,3,6)])
# df2_b_filtered$BF <- as.numeric(df2_b_filtered$BF)
# df2_b_filtered$BM <- as.numeric(df2_b_filtered$BM)
# df2_b_filtered$bf_body <- as.numeric(df2_b_filtered$bf_body)
# df2_b_filtered$color <- ifelse(log10(df2_b_filtered$bf_body) > log10(100) | log10(df2_b_filtered$bf_body) == Inf, "red",
#                                ifelse(log10(df2_b_filtered$bf_body) < -log10(100) | log10(df2_b_filtered$bf_body) == -Inf, "blue",
#                                       ifelse(log10(df2_b_filtered$bf_body) > log10(10), "#FFB09C",
#                                              ifelse(log10(df2_b_filtered$bf_body) < -log10(10), "lightblue", "grey"))))
# 
# filter_noshift_h <- read.table("results/R/OUbs_v2/conserved_head.txt")
# 
# df2_h_filtered <- data.frame(mat_theta[mat_theta$Ortho %in% filter_noshift_h[,1], c(1,4,5,7)])
# df2_h_filtered$BF <- as.numeric(df2_h_filtered$BF)
# df2_h_filtered$BM <- as.numeric(df2_h_filtered$BM)
# df2_h_filtered$bf_head <- as.numeric(df2_h_filtered$bf_head)
# df2_h_filtered$color <- ifelse(log10(df2_h_filtered$bf_head) > log10(100) | log10(df2_h_filtered$bf_head) == Inf, "red",
#                                ifelse(log10(df2_h_filtered$bf_head) < -log10(100) | log10(df2_h_filtered$bf_head) == -Inf, "blue",
#                                       ifelse(log10(df2_h_filtered$bf_head) > log10(10), "#FFB09C",
#                                              ifelse(log10(df2_h_filtered$bf_head) < -log10(10), "lightblue", "grey"))))
# 
# plot_theta(body_df = df2_b_filtered, head_df = df2_h_filtered, path = "results/Rplot/TPM_simpleOU_theta_combined_noshift_0810.pdf")

# ploting stationary variance
plot_stv <- function(body_df, head_df, path) {
  
  body_df$color_theta <- factor(
    body_df$color_theta,
    levels = c("red", "#FFB09C", "blue", "lightblue", "grey")
  )
  
  head_df$color_theta <- factor(
    head_df$color_theta,
    levels = c("red", "#FFB09C", "blue", "lightblue", "grey")
  )
  
  stv_b <- ggplot() +
    geom_point(data = subset(body_df, body_df$color_theta == "grey"),
               aes(x = BF, y = BM, color = color_theta, fill = color_theta),
               size = 2.5, alpha = 0.4, shape = 21) +
    geom_point(data = subset(body_df, body_df$color_theta != "grey"),
               aes(x = BF, y = BM, color = color_theta, fill = color_theta),
               size = 2.5, alpha = 0.4, shape = 21, show.legend = T) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
    scale_x_continuous(breaks = seq(0, 20, 5), limits = c(0, 22), expand = c(0.01, 0)) +
    scale_y_continuous(breaks = seq(0, 20, 5), limits = c(0, 22), expand = c(0.01, 0)) +
    scale_color_manual(name = expression("Sex bias in " * theta),
                       values = c("red" = "red", "#FFB09C" = "red", "blue" = "blue", "lightblue" = "blue", "grey" = "grey"),
                       breaks = c("red", "#FFB09C", "blue", "lightblue", "grey"),
                       labels = c("red" = "\u2640 (BF>100)", "#FFB09C" = "\u2640 (BF>10)", "blue" = "\u2642 (BF>100)", "lightblue" = "\u2642 (BF>10)", "grey" = "ns"),
                       drop = FALSE) +
    scale_fill_manual(name = expression("Sex bias in " * theta),
                      values = c("red" = "red", "#FFB09C" = "#FFB09C", "blue" = "blue", "lightblue" = "lightblue", "grey" = "grey"),
                      breaks = c("red", "#FFB09C", "blue", "lightblue", "grey"),
                      labels = c("red" = "\u2640 (BF>100)", "#FFB09C" = "\u2640 (BF>10)", "blue" = "\u2642 (BF>100)", "lightblue" = "\u2642 (BF>10)", "grey" = "ns"),
                      drop = FALSE) +
    labs(title = "Body") +
    guides(fill = guide_legend(override.aes = list(size = 6))) +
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
      plot.title = element_text(size = 30, hjust = 0.5, face = "bold")
    )
  
  stv_h <- ggplot() +
    geom_point(data = subset(head_df, head_df$color_theta == "grey"),
               aes(x = HF, y = HM, color = color_theta, fill = color_theta),
               size = 2.5, alpha = 0.4, shape = 21) +
    geom_point(data = subset(head_df, head_df$color_theta != "grey"),
               aes(x = HF, y = HM, color = color_theta, fill = color_theta),
               size = 2.5, alpha = 0.4, shape = 21, show.legend = T) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
    scale_x_continuous(breaks = seq(0, 20, 5), limits = c(0, 22), expand = c(0.01, 0)) +
    scale_y_continuous(breaks = seq(0, 20, 5), limits = c(0, 22), expand = c(0.01, 0)) +
    scale_color_manual(name = expression("Sex bias in " * theta),
                       values = c("red" = "red", "#FFB09C" = "red", "blue" = "blue", "lightblue" = "blue", "grey" = "grey"),
                       breaks = c("red", "#FFB09C", "blue", "lightblue", "grey"),
                       labels = c("red" = "\u2640 (BF>100)", "#FFB09C" = "\u2640 (BF>10)", "blue" = "\u2642 (BF>100)", "lightblue" = "\u2642 (BF>10)", "grey" = "ns"),
                       drop = FALSE) +
    scale_fill_manual(name = expression("Sex bias in " * theta),
                      values = c("red" = "red", "#FFB09C" = "#FFB09C", "blue" = "blue", "lightblue" = "lightblue", "grey" = "grey"),
                      breaks = c("red", "#FFB09C", "blue", "lightblue", "grey"),
                      labels = c("red" = "\u2640 (BF>100)", "#FFB09C" = "\u2640 (BF>10)", "blue" = "\u2642 (BF>100)", "lightblue" = "\u2642 (BF>10)", "grey" = "ns"),
                      drop = FALSE) +
    labs(title = "Head") +
    guides(fill = guide_legend(override.aes = list(size = 6))) +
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
      plot.title = element_text(size = 30, hjust = 0.5, face = "bold")
    )
  
  combined <- ggarrange(
    stv_h, stv_b,
    # labels = c("A", "B"),
    ncol = 2, nrow = 1,
    common.legend = TRUE,
    legend = "right"
  )
  
  combined <- annotate_figure(combined, left = text_grob(expression("Stationary variance in \u2642"), rot = 90, size = 27),
                              bottom = text_grob(expression("Stationary variance in \u2640"), size = 27))
  
  # return(combined)
  
  ggsave(filename = path, plot = combined, device = cairo_pdf, width = 25, height = 12)  # require package Cairo
}

# BF & BM
df3_b <- na.omit(data.frame(mat_st_var[, c(1,2,3)]))
df3_b$BF <- as.numeric(df3_b$BF)
df3_b$BM <- as.numeric(df3_b$BM)
df3_b$color_theta <- df2_b$color

# HF & HM
df3_h <- na.omit(data.frame(mat_st_var[, c(1,4,5)]))
df3_h$HF <- as.numeric(df3_h$HF)
df3_h$HM <- as.numeric(df3_h$HM)
df3_h$color_theta <- df2_h$color

plot_stv(body_df = df3_b, head_df = df3_h, path = "results/Rplot/TPM_simpleOU_stv_theta_2010.pdf")


# plotting half life

plot_hl <- function(body_df, head_df, path) {
  
  body_df$color_theta <- factor(
    body_df$color_theta,
    levels = c("red", "#FFB09C", "blue", "lightblue", "grey")
  )
  
  head_df$color_theta <- factor(
    head_df$color_theta,
    levels = c("red", "#FFB09C", "blue", "lightblue", "grey")
  )
  
  hl_b <- ggplot() +
    # annotate("rect", xmin = 0, xmax = 48, ymin = 0, ymax = 48,
    #          fill = "lightyellow") +
    # annotate("rect", xmin = 0, xmax = 47.385908/2, ymin = 0, ymax = 47.385908/2,
    #          fill = "#FFFF70") +
    geom_point(data = subset(body_df, body_df$color_theta == "grey"),
               aes(x = BF/47.385908, y = BM/47.385908, color = color_theta, fill = color_theta),
               size = 2.5, alpha = 0.6, shape = 24) +
    geom_point(data = subset(body_df, body_df$color_theta != "grey"),
               aes(x = BF/47.385908, y = BM/47.385908, color = color_theta, fill = color_theta),
               size = 2.5, alpha = 0.6, shape = 24, show.legend = T) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
    scale_x_continuous(breaks = seq(0.5, 3, 0.5), limits = c(0, 3.25), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0.5, 3, 0.5), limits = c(0, 3.25), expand = c(0, 0)) +
    scale_color_manual(name = expression("Sex bias in " * theta),
                       values = c("red" = "red", "#FFB09C" = "red", "blue" = "blue", "lightblue" = "blue", "grey" = "grey"),
                       breaks = c("red", "#FFB09C", "blue", "lightblue", "grey"),
                       labels = c("red" = "\u2640 (BF>10)", "#FFB09C" = "\u2640 (BF>3.2)", "blue" = "\u2642 (BF>10)", "lightblue" = "\u2642 (BF>3.2)", "grey" = "ns"),
                       drop = FALSE) +
    scale_fill_manual(name = expression("Sex bias in " * theta),
                      values = c("red" = "red", "#FFB09C" = "#FFB09C", "blue" = "blue", "lightblue" = "lightblue", "grey" = "grey"),
                      breaks = c("red", "#FFB09C", "blue", "lightblue", "grey"),
                      labels = c("red" = "\u2640 (BF>10)", "#FFB09C" = "\u2640 (BF>3.2)", "blue" = "\u2642 (BF>10)", "lightblue" = "\u2642 (BF>3.2)", "grey" = "ns"),
                       drop = FALSE) +
    labs(title = "Body") +
    guides(fill = guide_legend(override.aes = list(size = 6))) +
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
      plot.title = element_text(size = 30, hjust = 0.5, face = "bold")
    )
  
  hl_h <- ggplot() +
    # annotate("rect", xmin = 0, xmax = 47.385908, ymin = 0, ymax = 47.385908,
    #          fill = "lightyellow") +
    # annotate("rect", xmin = 0, xmax = 47.385908/2, ymin = 0, ymax = 47.385908/2,
    #          fill = "#FFFF70") +
    geom_point(data = subset(head_df, head_df$color_theta == "grey"),
               aes(x = HF/47.385908, y = HM/47.385908, color = color_theta, fill = color_theta),
               size = 2.5, alpha = 0.6, shape = 24) +
    geom_point(data = subset(head_df, head_df$color_theta != "grey"),
               aes(x = HF/47.385908, y = HM/47.385908, color = color_theta, fill = color_theta),
               size = 2.5, alpha = 0.6, shape = 24, show.legend = T) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#404040", linewidth = 1.25) +
    scale_x_continuous(breaks = seq(0.5, 3, 0.5), limits = c(0, 3.25), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0.5, 3, 0.5), limits = c(0, 3.25), expand = c(0, 0)) +
    scale_color_manual(name = expression("Sex bias in " * theta),
                       values = c("red" = "red", "#FFB09C" = "red", "blue" = "blue", "lightblue" = "blue", "grey" = "grey"),
                       breaks = c("red", "#FFB09C", "blue", "lightblue", "grey"),
                       labels = c("red" = "\u2640 (BF>10)", "#FFB09C" = "\u2640 (BF>3.2)", "blue" = "\u2642 (BF>10)", "lightblue" = "\u2642 (BF>3.2)", "grey" = "ns"),
                       drop = FALSE) +
    scale_fill_manual(name = expression("Sex bias in " * theta),
                      values = c("red" = "red", "#FFB09C" = "#FFB09C", "blue" = "blue", "lightblue" = "lightblue", "grey" = "grey"),
                      breaks = c("red", "#FFB09C", "blue", "lightblue", "grey"),
                      labels = c("red" = "\u2640 (BF>10)", "#FFB09C" = "\u2640 (BF>3.2)", "blue" = "\u2642 (BF>10)", "lightblue" = "\u2642 (BF>3.2)", "grey" = "ns"),
                      drop = FALSE) +
    labs(title = "Head") +
    guides(fill = guide_legend(override.aes = list(size = 6))) +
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
      plot.title = element_text(size = 30, hjust = 0.5, face = "bold")
    )
# 
#   combined <- ggarrange(
#     hl_h, hl_b,
#     # labels = c("A", "B"),
#     ncol = 2, nrow = 1,
#     common.legend = TRUE,
#     legend = "right"
#   )
# 
#   combined <- annotate_figure(combined, left = text_grob(expression("Normalized " * t[1/2] * " in \u2642"), rot = 90, size = 27),
#                               bottom = text_grob(expression("Normalized " * t[1/2] * " in \u2640"), size = 27))
  
  combined <- (hl_h | hl_b) + 
    plot_layout(guides = "collect", axis_titles = "collect") & 
    theme(legend.position = "right")
  
  combined <- combined &
    labs(
      x = expression("Normalized " * t[1/2] * " in \u2642"),
      y = expression("Normalized " * t[1/2] * " in \u2640")
    ) &
    theme(
      axis.title.x = element_text(size = 27, face = "bold", margin = margin(t = 15)),
      axis.title.y = element_text(size = 27, face = "bold", angle = 90, margin = margin(r = 15))
    )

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

# HF & HM
df4_h <- na.omit(data.frame(mat_half[, c(1,4,5,7)]))
df4_h$HF <- as.numeric(df4_h$HF)
df4_h$HM <- as.numeric(df4_h$HM)
df4_h$bf_head <- as.numeric(df4_h$bf_head)
df4_h$color <- ifelse(log10(df4_h$bf_head) > 1 | log10(df4_h$bf_head) == Inf, "red",
                      ifelse(log10(df4_h$bf_head) < -1 | log10(df4_h$bf_head) == -Inf, "blue", "grey"))
df4_h$color_theta <- df2_h$color

plot_hl(body_df = df4_b, head_df = df4_h, path = "results/Rplot/TPM_simpleOU_hl_theta_1011.pdf")



my_comparisons <- list( c("blue", "grey"), c("blue", "red"), c("red", "grey"))
hl_bm <- ggviolin(data = df4_b, x = "color_theta", y = "BM", color = "color_theta", size = 1.5) +
  scale_x_discrete(labels = c("red" = "\u2640", "blue" = "\u2642", "grey" = "ns")) +
  scale_y_continuous(breaks = seq(0, 150, 50), limits = c(0, 210)) +
  scale_color_manual(values = c("red" = "red", "blue" = "blue", "grey" = "grey"),
                     breaks = c("red", "blue", "grey")) +
  labs(title = "Male Body", x = expression("Sex bias in " * theta), y = expression(t[1/2] * "(Myrs)")) +
  theme(
    axis.line = element_line(color = "black"),  # Keep axis lines
    legend.position = "none",
    # legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
    # legend.title = element_text(size = 27),  # Change legend title size
    # legend.text = element_text(size = 25),  # Change legend text size
    axis.title.x = element_blank(),  # Adjust x-axis label size
    axis.title.y = element_blank(),  # Adjust y-axis label size
    axis.text.x = element_text(size = 27),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 27),    # Adjust y-axis tick size
    legend.title = element_text(size = 27),  # Change legend title size
    legend.text = element_text(size = 25),  # Change legend text size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) +
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", label = "p.signif", size = 7) # Add pairwise comparisons p-value

# my_comparisons <- list( c("red", "grey"), c("blue", "red"), c("blue", "grey"))
hl_bf <- ggviolin(data = df4_b, x = "color_theta", y = "BF", color = "color_theta", size = 1.5) +
  scale_x_discrete(labels = c("red" = "\u2640", "blue" = "\u2642", "grey" = "ns")) +
  scale_y_continuous(breaks = seq(0, 150, 50), limits = c(0, 220)) +
  scale_color_manual(values = c("red" = "red", "blue" = "blue", "grey" = "grey"),
                     breaks = c("red", "blue", "grey")) +
  labs(title = "Female Body", x = expression("Sex bias in " * theta), y = expression(t[1/2] * "(Myrs)")) +
  theme(
    axis.line = element_line(color = "black"),  # Keep axis lines
    legend.position = "none",
    # legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
    # legend.title = element_text(size = 27),  # Change legend title size
    # legend.text = element_text(size = 25),  # Change legend text size
    axis.title.x = element_blank(),  # Adjust x-axis label size
    axis.title.y = element_blank(),  # Adjust y-axis label size
    axis.text.x = element_text(size = 27),   # Adjust x-axis tick size
    axis.text.y = element_text(size = 27),    # Adjust y-axis tick size
    legend.title = element_text(size = 27),  # Change legend title size
    legend.text = element_text(size = 25),  # Change legend text size
    plot.title = element_text(size = 30, hjust = 0.5)
  ) +
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", label = "p.signif", size = 7) # Add pairwise comparisons p-value

combined_comparison <- ggarrange(
  hl_bf, hl_bm,
  # labels = c("A", "B"),
  ncol = 2, nrow = 1,
  common.legend = TRUE,
  legend = "none"
)

combined_comparison <- annotate_figure(combined_comparison, left = text_grob(expression(t[1/2] * "(Myrs)"), rot = 90, size = 27),
                            bottom = text_grob(expression("Sex bias in " * theta), size = 27))

ggsave("results/Rplot/dif_hl_body.pdf", combined_comparison, device = cairo_pdf, width = 25, height = 12)

# ggarrange(hl, combined_comparison, ncol = 1, nrow = 2, common.legend = TRUE, legend = "right")

# my_comparisons <- list( c("red", "grey"))
# ggviolin(data = df4_h, x = "color_theta", y = "HM", color = "color_theta") +
#   scale_x_discrete(drop = FALSE, labels = c("red" = "\u2640", "blue" = "\u2642", "grey" = "ns")) +
#   scale_y_continuous(breaks = seq(0, 150, 50), limits = c(0, 200)) +
#   scale_color_manual(values = c("red" = "red", "blue" = "blue", "grey" = "grey"),
#                      breaks = c("red", "blue", "grey"),
#                      drop = FALSE) +
#   labs(title = "Male Head", x = expression("Sex bias in " * theta), y = expression(t[1/2] * "(Myrs)")) +
#   theme(
#     axis.line = element_line(color = "black"),  # Keep axis lines
#     legend.position = "none",
#     # legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
#     # legend.title = element_text(size = 27),  # Change legend title size
#     # legend.text = element_text(size = 25),  # Change legend text size
#     axis.title.x = element_text(size = 27),  # Adjust x-axis label size
#     axis.title.y = element_text(size = 27),  # Adjust y-axis label size
#     axis.text.x = element_text(size = 27),   # Adjust x-axis tick size
#     axis.text.y = element_text(size = 27),    # Adjust y-axis tick size
#     plot.title = element_text(size = 30, hjust = 0.5)
#   ) +
#   stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", label = "p.signif", size = 7)
# 
# # my_comparisons <- list( c("red", "grey"))
# ggviolin(data = df4_h, x = "color_theta", y = "HF", color = "color_theta") +
#   scale_x_discrete(drop = FALSE,labels = c("red" = "\u2640", "blue" = "\u2642", "grey" = "ns")) +
#   scale_y_continuous(breaks = seq(0, 150, 50), limits = c(0, 200)) +
#   scale_color_manual(values = c("red" = "red", "blue" = "blue", "grey" = "grey"),
#                      breaks = c("red", "blue", "grey")) +
#   labs(title = "Female Head", x = expression("Sex bias in " * theta), y = expression(t[1/2] * "(Myrs)")) +
#   theme(
#     axis.line = element_line(color = "black"),  # Keep axis lines
#     legend.position = "none",
#     # legend.position.inside = c(0.8, 0.15),  # Adjust legend position inside
#     # legend.title = element_text(size = 27),  # Change legend title size
#     # legend.text = element_text(size = 25),  # Change legend text size
#     axis.title.x = element_text(size = 27),  # Adjust x-axis label size
#     axis.title.y = element_text(size = 27),  # Adjust y-axis label size
#     axis.text.x = element_text(size = 27),   # Adjust x-axis tick size
#     axis.text.y = element_text(size = 27),    # Adjust y-axis tick size
#     plot.title = element_text(size = 30, hjust = 0.5)
#   ) +
#   stat_compare_means(comparisons = my_comparisons, size = 7) # Add pairwise comparisons p-value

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
