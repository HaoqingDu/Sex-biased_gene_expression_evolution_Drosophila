# Plottting branchshift analysis
# Author Hdu
# Latest update 04.11.2026

rm(list = ls())

### Set working dir ----
setwd("/home/hdu/Documents/Drosophila/")
# getwd()


### Load packages ----
library(ggplot2)
# library(ggpubr)
library(ggplotify)
library(ggforce)
library(ggnewscale)
# library(ggridges)
library(ggtext)
library(cowplot)
library(patchwork)
library(ggtree)
library(ape)

# library(aplot)
# options("aplot_guides" = "keep")

library(dplyr)
library(stringr)
library(Cairo)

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

BM <- read.csv("results/R/OUbs_v2/BM.csv")
BF <- read.csv("results/R/OUbs_v2/BF.csv")
HM <- read.csv("results/R/OUbs_v2/HM.csv")
HF <- read.csv("results/R/OUbs_v2/HF.csv")

BM <- BM[BM$convergence == "TRUE", ]
BF <- BF[BF$convergence == "TRUE", ]
HM <- HM[HM$convergence == "TRUE", ]
HF <- HF[HF$convergence == "TRUE", ]

branchshift_BM <- process_shift_data(BM)
branchshift_BF <- process_shift_data(BF)
branchshift_HM <- process_shift_data(HM)
branchshift_HF <- process_shift_data(HF)

write.csv(branchshift_BM, "results/R/OUbs_v2/branchshift_BM.csv", row.names = F)
write.csv(branchshift_BF, "results/R/OUbs_v2/branchshift_BF.csv", row.names = F)
write.csv(branchshift_HM, "results/R/OUbs_v2/branchshift_HM.csv", row.names = F)
write.csv(branchshift_HF, "results/R/OUbs_v2/branchshift_HF.csv", row.names = F)


### Plotting ----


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

theta_shift <- function(orthogroup_id, cat) {
  
  # read theta
  theta_df <- read.csv(paste0("results/R/OUbs_v2/", cat, ".csv"))
  # read shift file
  shift_df <- read.csv(paste0("results/R/OUbs_v2/branchshift_", cat, ".csv"))
  
  # theta for all branches
  theta <- t(theta_df[theta_df$Orth == orthogroup_id,paste0("theta.", 1:10)])
  colnames(theta) <- "theta"
  node <- c(6, 5, 4, 3, 2, 1, 11, 10, 9, 8)
  theta <- data.frame(cbind(node, theta))
  
  # stationary variance
  sigma <- theta_df[theta_df$Orth == orthogroup_id, "sigma"]
  alpha <- theta_df[theta_df$Orth == orthogroup_id, "alpha"]
  statvar <- sigma^2/(2*alpha)
  
  # shift event on all branches
  shift <- t(shift_df[shift_df$Orth == orthogroup_id,2:10])
  colnames(shift) <- "shift"
  node <- c(5, 4, 3, 2, 1, 11, 10, 9, 8)
  shift <- cbind(node, shift)
  # shift <- merge(p$data, shift, by.x = "node", by.y = "node")
  
  return(list(theta, statvar, shift))
}

get_the_range <- function(orth) {
  # jitter_BF <- jitter_df(orthogroup_id = orth, cat = "BF")
  # jitter_BM <- jitter_df(orthogroup_id = orth, cat = "BM")
  # jitter_HF <- jitter_df(orthogroup_id = orth, cat = "HF")
  # jitter_HM <- jitter_df(orthogroup_id = orth, cat = "HM")
  jitter_B <- jitter_df(orthogroup_id = orth, cat = "B")
  jitter_H <- jitter_df(orthogroup_id = orth, cat = "H")
  
  ts_BF <- theta_shift(orthogroup_id = orth, cat = "BF")
  ts_BM <- theta_shift(orthogroup_id = orth, cat = "BM")
  ts_HF <- theta_shift(orthogroup_id = orth, cat = "HF")
  ts_HM <- theta_shift(orthogroup_id = orth, cat = "HM")
  
  range <-c(
    jitter_B$log_expression,
    jitter_H$log_expression,
    ts_BF[[1]]$theta,
    ts_BM[[1]]$theta,
    ts_HF[[1]]$theta,
    ts_HM[[1]]$theta
  )
  
  range <- c(
    min(range, na.rm = T),
    max(range, na.rm = T)
  )
  
  return(range)
}

plot_theta_jitter <- function(orth, cat) {
  
  range <- get_the_range(orth)
  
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
  
  mean_data <- summarise(group_by(jitter_data, sps, sex, y_sex),
    mean_expression = mean(log_expression)
  )
  
  # get theta values for all tip branches
  ts_f <- theta_shift(orthogroup_id = orth, cat = paste0(cat, "F"))
  theta_f <- ts_f[[1]]
  theta_data_f <- theta_f[1:6, ]
  sps <- c("Dimm", "Dsub", "Dana", "Dsuz", "Dsim", "Dmel")
  theta_data_f <- data.frame(cbind(theta_data_f, sps))
  theta_data_f <- merge(theta_data_f, tree_y,
                        by.x = "sps", by.y = "label")
  theta_data_f$nudge <- 0.2
  theta_data_f$sex <- "F"
  statvar_f <- ts_f[[2]]
  theta_data_f$min <- theta_data_f$theta - statvar_f
  theta_data_f$max <- theta_data_f$theta + statvar_f
  
  
  ts_m <- theta_shift(orthogroup_id = orth, cat = paste0(cat, "M"))
  theta_m <- ts_m[[1]]
  theta_data_m <- theta_m[1:6, ]
  theta_data_m <- data.frame(cbind(theta_data_m, sps))
  theta_data_m <- merge(theta_data_m, tree_y,
                        by.x = "sps", by.y = "label")
  theta_data_m$nudge <-  -0.2
  theta_data_m$sex <- "M"
  statvar_m <- ts_m[[2]]
  theta_data_m$min <- theta_data_m$theta - statvar_m
  theta_data_m$max <- theta_data_m$theta + statvar_m
  
  theta_data <- rbind(theta_data_f, theta_data_m)
  
  jitter <- ggplot(data = jitter_data, aes(x = log_expression, y = y_sex, color = sex)) +
    geom_jitter(width = 0, size = 0, alpha = 0, shape = 16) + # fake plotting to fix the aes
    geom_rect(data = theta_data, aes(xmin = min, xmax = max, ymin = y + nudge - 0.2, ymax = y + nudge + 0.2), color = NA, fill = "grey70", alpha = 0.4, inherit.aes = FALSE) + 
    geom_jitter(width = 0, size = 7, alpha = 0.4, height = 0.15, aes(shape = "Individual")) +
    geom_point(
      data = mean_data,
      aes(x = mean_expression, y = y_sex + 0.1, shape = "Mean"),
      size = 10
      # shape = 18
    ) +
    # geom_point(data = theta_data_f, aes(x = as.numeric(theta), y = y, shape = "Estimated optimum"), size = 7, color = "red", stroke = 2.5, position = position_nudge(y = 0.1)) +
    # geom_point(data = theta_data_m, aes(x = as.numeric(theta), y = y, shape = "Estimated optimum"), size = 7, color = "blue", stroke = 2.5, position = position_nudge(y = -0.3)) +
    geom_point(data = theta_data, aes(x = as.numeric(theta), y = y + nudge - 0.1, color = sex, shape = "Estimated optimum"), size = 7, stroke = 2) +
    scale_shape_manual(
      name = "Point type",
      values = c(
        "Individual" = 16,
        "Mean" = 18,
        "Estimated optimum" = 5
      ),
      labels = c("Individual" = "Strain", "Mean" = "Species mean", "Estimated optimum" = "Optimum"),
      breaks = c("Individual", "Mean", "Estimated optimum")
    ) +
    # scale_color_manual(values = c("#7E5072", "#AB5A74", "#E27E7E", "#EA9E79", "#E9B661", "#EB8126")) +
    scale_color_manual(name = "Sex", values = c("F" = "red", "M" = "blue"), labels = c("F" = expression("\u2640"), "M" = expression("\u2642"))) +
    # scale_x_continuous(limits = range) +
    coord_cartesian(xlim = range) +
    labs(x = expression("Expression ("* log[2] * TPM * ")")) +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.text.y = element_blank(),
      axis.title.y = element_blank(),
      axis.line.x = element_line(color = "black", linewidth = 0.8),
      axis.text.x = element_text(size = 28),
      axis.title.x = element_text(size = 28, face = "bold"),
      # legend.position = "none", #c(0.85, 0.85),
      legend.text = element_text(size = 28),
      legend.title = element_text(size = 28)
    )
  
  # jitter <- jitter +
  #   geom_errorbarh(data = theta_data,aes(xmin = min, xmax = max, y = sps), height = 0, color = "grey80", alpha = 0.3, linewidth = 46.5, inherit.aes = FALSE)
  # jitter$layers <- list(jitter$layers[[4]], jitter$layers[[1]], jitter$layers[[2]], jitter$layers[[3]])
  # jitter$layers <- list(jitter$layers[2:length(jitter$layes)], jitter$layers[1])
  
  ## theta on the tree
  # read the tree
  # phylo <- read.nexus(file = "data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre")
  p_f <- ggtree(phylo) + labs(x = expression("Estimated optima & inferred shifts in \u2640")) + theme(axis.title.x = element_text(size = 28, face = "bold"))
  
  shift_f <- ts_f[[3]]
  shift_f <- merge(p_f$data, shift_f, by.x = "node", by.y = "node")

  # Make the tree plot
  p_f <- p_f %<+% theta_f +
    geom_tree(aes(color=theta), size = 2.5) +
    scale_color_gradient2(low = "#E8EC83", mid = "#59DDD1", high = "#142588",
                          limits = range, midpoint = mean(range),
                          name = expression("Optimum (" * log[2] * TPM * ")")) +
    geom_tiplab(size = 12, angle = 90, vjust = 1.2, hjust = 0.5, fontface = "italic") +
    hexpand(0.1) +
    new_scale_color() +
    geom_point(
      data = shift_f,
      aes(x = branch - branch.length / 2, y = y, shape = shift, fill = shift, color = shift),
      size = 6,
      stroke = 2
    ) +
    scale_color_manual(values = c("up2" = "green", "down2" = "red", "up1" = "green", "down1" = "red" ), guide = "none") +
    scale_shape_manual(values = c("no" = NA, "up1" = 24, "down1" = 25, "up2" = 24, "down2" = 25)) +
    scale_fill_manual(values = c("up2" = "green", "down2" = "red", "up1" = "#D7F6D5", "down1" = "#F6D3D3" )) + #
    guides(shape = "none", fill = "none", linetype = "none") +
    theme(legend.position = "none",
          legend.text = element_text(size = 28),
          legend.title = element_text(size = 28),
          legend.key.size = unit(1.2, "cm"))
  
  p_m <- ggtree(phylo) + labs(x = expression("Estimated optima & inferred shifts in \u2642")) + theme(axis.title.x = element_text(size = 28, face = "bold"))
  max <- max(p_m$data$x)
  p_m$data$x <- max - p_m$data$x
  
  shift_m <- ts_m[[3]]
  shift_m <- merge(p_m$data, shift_m, by.x = "node", by.y = "node")
  
  # Make the tree plot
  p_m <- p_m %<+% theta_m +
    geom_tree(aes(color=theta), size = 2.5) +
    scale_color_gradient2(low = "#E8EC83", mid = "#59DDD1", high = "#142588",
                          limits = range, midpoint = mean(range),
                          name = expression(atop("Optimum", "(" * log[2] * " TPM" * ")"))) +
    geom_tiplab(size = 12, angle = 90, vjust = -0.7, hjust = 0.5, fontface = "italic") +
    hexpand(0.1, direction = -1) +
    new_scale_color() +
    geom_point(
      data = shift_m,
      aes(x = max - branch + branch.length / 2, y = y, shape = shift, fill = shift, color = shift),
      size = 6,
      stroke = 2
    ) +
    scale_color_manual(values = c("up2" = "green", "down2" = "red", "up1" = "green", "down1" = "red" ), guide = "none") +
    scale_shape_manual(values = c("no" = NA, "up1" = 24, "down1" = 25, "up2" = 24, "down2" = 25)) +
    scale_fill_manual(values = c("up2" = "green", "down2" = "red", "up1" = "#D7F6D5", "down1" = "#F6D3D3" )) + #
    guides(shape = "none", fill = "none", linetype = "none") +
    theme(legend.position = c(0.85, 0.85),
          legend.text = element_text(size = 28),
          legend.title = element_text(size = 28),
          legend.key.size = unit(1.2, "cm"))
  
  
  # as.ggplot(jitter %>% insert_left(p_f)) %>% insert_right(p_m)
  (p_f | jitter | p_m) +
    plot_layout(widths = c(1, 2, 1))
  
}

plot_tj_combined <- function(orth, path){  
  H_tj <- plot_theta_jitter(orth, "H")
  B_tj <- plot_theta_jitter(orth, "B")
  
  # Build facet-style layout
  Body <- ggplot() +
    geom_rect(aes(xmin=0, xmax=0.1, ymin=0, ymax=1), fill="grey80") +
    annotate("text", x = 0.1/2, y=0.5, label="Body", size=12, fontface="bold", angle = 90) +
    theme_void()+
    coord_fixed()
  
  Head <- ggplot() +
    geom_rect(aes(xmin=0, xmax=0.1, ymin=0, ymax=1), fill="grey80") +
    annotate("text", x=0.1/2, y=0.5, label="Head", size=12, fontface="bold", angle = 90) +
    theme_void() +
    coord_fixed()
  
  exp_data <- read.csv2(file = "./data/Drosophila Heads and Bodies Expression/HeadsBodies_1to1_TPM.csv",
                        sep = ",")
  genename <- exp_data$GeneName_Flybase[exp_data$OMA_group == orth]
  Name <- ggplot() +
    annotate("text", x = 0, y = 0, label = genename, size = 13, fontface = "bold.italic", color = "grey25") +
    theme_void() 
  
  design <- "
    1###
    23#6
    45#6
  "
  
  final_plot <- wrap_plots(Name, Head, H_tj, Body, B_tj, guide_area()) +
    plot_layout(design = design, widths = c(1, 9, 0.1, 1), heights = c(1, 10, 10), guides = "collect")
  
  if (is.na(path)) {
    return(wrap_elements(final_plot))
  } else {
  ggsave(path, final_plot, width = 33, height = 22, device = cairo_pdf)
    }
}

for (o in c(
  13010,
  21426, 21650, 30960, 8544, 7934, 28285, 28420,
  10023
)) {
  plot_tj_combined(o, paste0("results/Rplot/OUbs_v2/orth_", o, "_0411.pdf"))
}


### Euler diagram ----

# library(VennDiagram)
# 
# venn.diagram(
#   x = list(bf1$Orth[bf1$shift == "up"], bm1$Orth[bm1$shift == "up"],
#            bf1$Orth[bf1$shift == "down"], bm1$Orth[bm1$shift == "down"]),
#   category.names = c("Upshifts in  Females" , "Upshifts in Males", 
#                      "Downshifts in  Females", "Downshifts in Males"),
#   filename = "results/Rplot/venn.png")

# library(eulerr)
devtools::install_github("HaoqingDu/eulerr@layout")
library(eulerr)


get_region_centers <- function(fit, remove_zeros = TRUE) {
  # Extract ellipse parameters
  ellipses <- as.data.frame(fit$ellipses)
  ellipses$set <- rownames(ellipses)
  
  # Extract disjoint region values
  values <- fit$original.values
  region_names <- names(values)
  
  # Optionally remove zero-valued regions
  if (remove_zeros) {
    keep <- values > 0
    values <- values[keep]
    region_names <- region_names[keep]
  }
  
  # Function to compute approximate center of each region
  centers <- lapply(region_names, function(region) {
    sets <- unlist(strsplit(region, "&", fixed = TRUE))
    subset_ellipses <- ellipses[ellipses$set %in% sets, ]
    
    n_sets <- nrow(subset_ellipses)
    
    if (n_sets == 1) {
      # Single set: use ellipse center
      x <- subset_ellipses$h
      y <- subset_ellipses$k
      
    } else if (n_sets == 2) {
      #
      d = diff(subset_ellipses$h)^2 + diff(subset_ellipses$k)^2
      x = (d - subset_ellipses$a[1]^2 + subset_ellipses$a[2]^2) / (2*d) * subset_ellipses$h[1] +
        (d + subset_ellipses$a[1]^2 - subset_ellipses$a[2]^2) / (2*d) * subset_ellipses$h[2]
      y = (d - subset_ellipses$a[1]^2 + subset_ellipses$a[2]^2) / (2*d) * subset_ellipses$k[1] +
        (d + subset_ellipses$a[1]^2 - subset_ellipses$a[2]^2) / (2*d) * subset_ellipses$k[2]
    }
    
    # Approximate center as the mean of ellipse centers
    data.frame(
      region = region,
      x = x,
      y = y,
      value = values[region]
    )
  })
  
  centers_df <- do.call(rbind, centers)
  rownames(centers_df) <- NULL
  centers_df
}

plot_shift_euler <- function(df_female, df_male, branch, part,
                             seed = 9,
                             fills = c(
                               "Upshift_Female" = "skyblue",
                               "Downshift_Female" = "pink",
                               "Upshift_Male" = "lightgreen",
                               "Downshift_Male" = "orange"
                             )) {
  set.seed(seed)
  
  # Extract sets based on shift 
  shift <- paste0("shift.", branch, ".")
  
  up_female <- df_female$Orth[df_female[[shift]] == "up1" |
                                df_female[[shift]] == "up2"]
  down_female <- df_female$Orth[df_female[[shift]] == "down1" |
                                  df_female[[shift]] == "down2"]
  up_male <- df_male$Orth[df_male[[shift]] == "up1" |
                            df_male[[shift]] == "up2"]
  down_male <- df_male$Orth[df_male[[shift]] == "down1" |
                              df_male[[shift]] == "down2"]
  # up_female <- df_female$Orth[df_female[[shift]] == "up2"]
  # down_female <- df_female$Orth[df_female[[shift]] == "down2"]
  # up_male <- df_male$Orth[df_male[[shift]] == "up2"]
  # down_male <- df_male$Orth[df_male[[shift]] == "down2"]
  
  sets <- list(
    Upshift_Female = up_female,
    Downshift_Female = down_female,
    Upshift_Male = up_male,
    Downshift_Male = down_male
  )

  # Generate Euler fit
  fit <- euler(sets)
  write.csv(
    fit$original.values,
    file = paste0("./results/R/euler/euler_summary_", part, "_", branch, ".csv"),
    row.names = TRUE
  )
  
  ellipses <- fit$ellipses
  ellipses$group <- rownames(ellipses)
  ellipses$group <- factor(ellipses$group, levels = names(fills))
  
  # Region counts (disjoint areas)
  region_centers <- get_region_centers(fit)

  alpha_val <- 0.3

  # Plot with fills, alpha, and labels
  ggplot(ellipses) +
    geom_ellipse(aes(x0 = h, y0 = k, a = a, b = b, angle = phi, fill = group),
                 color = "grey10", alpha = alpha_val, linewidth = 0.5, show.legend = TRUE) +
    # geom_text(aes(x = h, y = k, label = group), fontface = 2, vjust = -1) +
    geom_ellipse(aes(x0 = h, y0 = k, a = a, b = b, angle = phi),
                 color = "black", alpha = alpha_val, linewidth = 0.5) +
    scale_fill_manual(name = "Shift Category (BF > 3.2)",
                      values = fills,
                      labels = c(
                        "Upshift_Female" = "Female Up",
                        "Downshift_Female" = "Female Down",
                        "Upshift_Male" = "Male Up",
                        "Downshift_Male" = "Male Down"
                      ),
                      drop = FALSE) +
    geom_text(data = region_centers, aes(x = x, y = y, label = value), size = 8) +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.text = element_blank(),
      axis.title = element_blank(),
      axis.line = element_blank(),
      # legend.position = "none",
      legend.title = element_text(size = 32),
      legend.text = element_text(size = 32)
    )

}

plot_shift_tree <- function(node_num) {
  phylo <- read.nexus("data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre")
  
  p <- ggtree(phylo)
  
  # Create a variable indicating whether an edge ends at node_num
  p$data$highlight <- ifelse(p$data$node == node_num, "red", "black")
  
  tree_plot <- ggplot(p$data) +
    geom_tree(aes(color = highlight),
              linewidth = 1.15) +
    geom_tiplab(aes(color = highlight),
                size = 6,
                offset = -0.1,
                hjust = 0) +
    scale_color_identity() +
    coord_cartesian(clip = "off") +
    theme_tree() +
    theme(
      plot.margin = margin(5, 30, 5, 5)
    )
  
  tree_plot
}

# plot_tree_euler_combo <- function(node_num, euler_plot) {
#   phylo <- read.nexus(file = "data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre", )
#   phylo$edge.length <- phylo$edge.length / 10
#   p <- ggtree(phylo) + coord_flip() + scale_x_reverse()
#   grouped_tree <- groupClade(p, .node = node_num)
#   
#   # Tree plot
#   tree_plot <- grouped_tree +
#     aes(color = group) +
#     geom_tiplab(offset = -0.2, hjust = 0.15) +
#     scale_color_manual(values = c("1" = "red", "0" = "black")) +
#     theme(legend.position = "none",
#           plot.margin = margin(5, 30, 5, 5))
#   
#   # Combine tree and Euler diagram
#   combined_plot <- plot_grid(tree_plot, euler_plot, ncol = 2, rel_widths =  c(1, 1.5))
#   return(combined_plot)
# }

branch_table <- data.frame(
  rev_branch = c(5, 6, 4, 3, 2, 7, 8, 9, 10, 1),
  r_branch = c(2, 1, 3, 4, 5, 11, 10, 9, 8, 6),
  parent_branch = c(7, 7, 8, 9, 10, 8, 9, 10, 1, 11)
)
# rev_branch <- c(5, 6, 4, 3, 2, 7, 8, 9, 10)
# r_branch <- c(2, 1, 3, 4, 5, 11, 10, 9, 8)

shift_euler_body <- list()
shift_tree_body <- list()

shift_euler_head <- list()
shift_tree_head <- list()

combined <- list()

axislim_body <- c(0, 0)
axislim_head <- c(0, 0)

# fills_body <- c(
#   "Upshift_Female" = "#4C72B0",   # Blue
#   "Downshift_Female" = "#8172B2", # Lavender
#   "Upshift_Male" = "#55A868",     # Teal/Green
#   "Downshift_Male" = "#64B5CD"    # Cyan
# )
# 
# fills_head <- c(
#   "Upshift_Female" = "#DD8452",   # Orange
#   "Downshift_Female" = "#C44E52", # Red
#   "Upshift_Male" = "#EFC94C",     # Gold
#   "Downshift_Male" = "#FF9DA7"    # Coral
# )

for (i in 1:9) {
  euler_body <- plot_shift_euler(branchshift_BF, branchshift_BM, branch_table$rev_branch[i], "body")
  
  axislim_body[1] <- min(axislim_body[1], min(na.omit(euler_body$data$h - euler_body$data$a)), 
                    min(na.omit(euler_body$data$k - euler_body$data$a)))
  axislim_body[2] <- max(axislim_body[2], max(na.omit(euler_body$data$h + euler_body$data$a)),
                    max(na.omit(euler_body$data$k + euler_body$data$a)))
  
  shift_euler_body[[as.character(i)]] <- euler_body
  
  euler_head <- plot_shift_euler(branchshift_HF, branchshift_HM, branch_table$rev_branch[i], "head")
  
  axislim_head[1] <- min(axislim_head[1], min(na.omit(euler_head$data$h - euler_head$data$a)), 
                         min(na.omit(euler_head$data$k - euler_head$data$a)))
  axislim_head[2] <- max(axislim_head[2], max(na.omit(euler_head$data$h + euler_head$data$a)),
                         max(na.omit(euler_head$data$k + euler_head$data$a)))
  
  shift_euler_head[[as.character(i)]] <- euler_head
  
  tree_branch <- plot_shift_tree(branch_table$r_branch[i])
  shift_tree_body[[as.character(i)]] <- tree_branch
  
}

if (diff(axislim_body) > diff(axislim_head)) {
  axislim_head <- ( diff(axislim_body) / diff(axislim_head) ) * axislim_head 
} else {
  axislim_body <- ( diff(axislim_head) / diff(axislim_body) ) * axislim_body
}

for (i in 1:9) {
  combined[[length(combined) + 1]] <- shift_tree_body[[as.character(i)]]
  combined[[length(combined) + 1]] <- shift_euler_head[[as.character(i)]] + 
    coord_equal() +
    scale_x_continuous(limits = axislim_head, expand = expansion(add = 0.2)) +
    scale_y_continuous(limits = axislim_head, expand = expansion(add = 0.2))
  combined[[length(combined) + 1]] <- shift_euler_body[[as.character(i)]] + 
    coord_equal() +
    scale_x_continuous(limits = axislim_body, expand = expansion(add = 0.2)) +
    scale_y_continuous(limits = axislim_body, expand = expansion(add = 0.2)) 
}

design <- "
#12#34
56789A
BCDEFG
HIJKLM
NOPQRS
TUV#W#
"
texth <- ggplot() +  
  annotate("text", x = 0, y = 0, label = "Head", size = 12, fontface = "bold", color = "black") +
  theme_void() 
textb <- ggplot() +  
  annotate("text", x = 0, y = 0, label = "Body", size = 12, fontface = "bold", color = "black") +
  theme_void()
all_plots <- c(
  list(texth, textb, texth, textb),
  combined, 
  list(guide_area())
)
euler <- wrap_plots(all_plots) +
  plot_layout(design = design, guides = "collect", widths = c(1, 5, 5, 1, 5, 5), heights = c(1, 5, 5, 5, 5, 5))

ggsave("./results/Rplot/euler_OUbs2_bf3.2_3010.pdf", euler, width = 20, height = 25, bg = "white")

### Correlation between nr. shifts and branch lengths
nshift_b <- c()
nshift_h <- c()
bl <- c()
for (i in 1:9) {
 nshift_b <- c(nshift_b, sum(branchshift_BF[[paste0("shift.", branch_table$rev_branch[i], ".")]] %in% c("up2", "down2")) +
   sum(branchshift_BM[[paste0("shift.", branch_table$rev_branch[i], ".")]] %in% c("up2", "down2")))
 nshift_h <- c(nshift_h, sum(branchshift_HF[[paste0("shift.", branch_table$rev_branch[i], ".")]] %in% c("up2", "down2")) +
                 sum(branchshift_HM[[paste0("shift.", branch_table$rev_branch[i], ".")]] %in% c("up2", "down2")))
 bl <- c(bl, phylo$edge.length[phylo$edge[,2] == branch_table$r_branch[i]])
}

shift_bl <- data.frame(
  nshift_b, nshift_h, bl
)
# r2 <- round(summary(lm(nshift ~ bl, data = shift_bl))$r.squared, 4)
r2 <- round(summary(lm(nshift_h ~ bl, data = shift_bl[-9,]))$r.squared, 4)

cor_h <- ggplot(data = shift_bl[-9,], aes(x = bl, y = nshift_h)) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed", se = TRUE) +
  geom_point(size = 5, shape = 17, color = "#124559") +
  annotate("point", x = shift_bl$bl[9], y = shift_bl$nshift_h[9], color = "#aec3b0", size = 5, shape = 17) +
  annotate("text", x = 35, y = 0, 
           label = paste0("R^2 == ", r2), size = 9, fontface = "bold", parse = TRUE) +
  coord_cartesian(ylim = c(0, 250)) +
  theme_minimal() +
  labs(title = "Head") +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 20),
    plot.title = element_text(size = 24, hjust = 0.5, face = "bold")
  )

r2 <- round(summary(lm(nshift_b ~ bl, data = shift_bl[-9,]))$r.squared, 4)

cor_b <- ggplot(data = shift_bl[-9,], aes(x = bl, y = nshift_b)) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed", se = TRUE) +
  geom_point(size = 5, shape = 17, color = "#124559") +
  annotate("point", x = shift_bl$bl[9], y = shift_bl$nshift_b[9], color = "#aec3b0", size = 5, shape = 17) +
  annotate("text", x = 35, y = 0, 
           label = paste0("R^2 == ", r2), size = 9, fontface = "bold", parse = TRUE) +
  coord_cartesian(ylim = c(0, 250)) +
  theme_minimal() +
  labs(title = "Body") +
  theme(
    panel.grid.major = element_blank(),  # Remove major gridlines
    panel.grid.minor = element_blank(),  # Remove minor gridlines
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),  # Keep axis lines
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 20),
    plot.title = element_text(size = 24, hjust = 0.5, face = "bold")
  )

plot_cor <- (cor_h | cor_b) + plot_layout(axis_titles = "collect") & labs(x = "Branch length", y = "No. of shifts")
ggsave("results/Rplot/nshift_bl_0211.pdf", plot_cor, width = 20, height = 11)

# # Percentage of concordant and opposing shifts
# percent_table_head <- do.call(rbind, lapply(branch_table$rev_branch[1:9], function(branch) {
#   
#   count_table <- read.csv(
#     paste0("results/R/euler/euler_summary_head_", branch, ".csv")
#   )
#   
#   types <- count_table[, 1]
#   counts <- count_table[, 2]
#   total <- sum(counts)
#   
#   concordant <- sum(counts[types %in% c("Upshift_Female&Upshift_Male", "Downshift_Female&Downshift_Male")])
#   opposing   <- sum(counts[types %in% c("Upshift_Female&Downshift_Male", "Downshift_Female&Upshift_Male")])
#   
#   data.frame(
#     Branch = branch,
#     total = total,
#     concordant = concordant,
#     opposing = opposing,
#     pc_con = concordant / total,
#     pc_opp = opposing / total
#   )
# }))
# percent_table_head$part <- "head"
# 
# percent_table_body <- do.call(rbind, lapply(branch_table$rev_branch[1:9], function(branch) {
#   
#   count_table <- read.csv(
#     paste0("results/R/euler/euler_summary_body_", branch, ".csv")
#   )
#   
#   types <- count_table[, 1]
#   counts <- count_table[, 2]
#   total <- sum(counts)
#   
#   concordant <- sum(counts[types %in% c("Upshift_Female&Upshift_Male", "Downshift_Female&Downshift_Male")])
#   opposing   <- sum(counts[types %in% c("Upshift_Female&Downshift_Male", "Downshift_Female&Upshift_Male")])
#   
#   data.frame(
#     Branch = branch,
#     total = total,
#     concordant = concordant,
#     opposing = opposing,
#     pc_con = concordant / total,
#     pc_opp = opposing / total
#   )
# }))
# percent_table_body$part <- "body"
# 
# percent_con <- rbind(percent_table_head[, c(1,2,3,5,7)], percent_table_body[, c(1,2,3,5,7)])
# 
# plot_pc_con <- ggplot(percent_con, aes(x = factor(Branch, levels = c(5,6,4,3,2,7,8,9,10)), y = pc_con*100, color = part, shape = part)) +
#   geom_point(size = 8) +
#   geom_text(
#     aes(label = paste0(concordant, "/", total),
#       vjust = ifelse(part == "head", -2, 3),
#       color = part),
#     size = 7) +
#   scale_color_manual(values = c("head" = "#009E73", "body" = "#D55E00")) +
#   scale_shape_manual(values = c("head" = 5, "body" = 6)) +
#   labs(
#     x = "Branch",
#     y = "Percentage (%)"
#   ) +
#   scale_y_continuous(limits = c(0, 50)) +
#   theme_minimal() +
#   theme(
#     panel.grid = element_blank(),
#     axis.line.x = element_line(color = "black", linewidth = 0.8),
#     axis.text.x = element_blank(),
#     axis.title.x = element_text(size = 26),
#     axis.line.y = element_line(color = "black", linewidth = 0.8),
#     axis.text.y = element_text(size = 24),
#     axis.title.y = element_text(size = 26, vjust = 0.5),
#     legend.title = element_text(size = 24),
#     legend.text = element_text(size = 24),
#     legend.position = "none"
#   )
# 
# wilcox.test(
#   percent_table_head$pc_con,
#   percent_table_body$pc_con,
#   paired = TRUE
# )
# 
# # plot_pc_con <- plot_pc_con + annotate("text", x = 5, y = 48, size = 7,
# #                                       label = "Wilcoxon signed-rank test: p = 0.0039")
# ggsave("results/Rplot/percent_concordant.pdf", plot_pc_con, height = 10, width = 20)

### Quadrant plot ----
# Inspired by https://doi.org/10.1101/2025.10.10.681669 

plot_quadrant <- function(df_female, df_male, shift_female, shift_male, branch, ancestor) {
  if (ancestor != 11) {
    female <- data.frame(
    Orth = df_female[["Orth"]],
    female = df_female[[paste0("theta.", branch)]] - 
      df_female[[paste0("theta.", ancestor)]])
  male <- data.frame(
    Orth = df_male[["Orth"]],
    male = df_male[[paste0("theta.", branch)]] - 
      df_male[[paste0("theta.", ancestor)]])
  } else {
    female <- data.frame(
      Orth = df_female[["Orth"]],
      female = df_female[[paste0("theta.", branch)]] - 
        df_female[["theta_root"]])
    male <- data.frame(
      Orth = df_male[["Orth"]],
      male = df_male[[paste0("theta.", branch)]] - 
        df_male[["theta_root"]])
  }
  
  branch_data <- merge(female, male, by.x = "Orth", by.y = "Orth")

  shift_female <- data.frame(
    Orth = shift_female[["Orth"]],
    female_shift = shift_female[[paste0("shift.", branch, ".")]]
  )

  branch_data <- merge(branch_data, shift_female, by.x = "Orth", by.y = "Orth")
  
  shift_male <- data.frame(
    Orth = shift_male[["Orth"]],
    male_shift = shift_male[[paste0("shift.", branch, ".")]]
  )

  branch_data <- merge(branch_data, shift_male, by.x = "Orth", by.y = "Orth")

  # branch_data$shift <- ifelse(branch_data$female_shift == "no" & branch_data$male_shift == "no", "no", "yes")
  branch_data$shift <- case_when(
    branch_data$female_shift == "no" & branch_data$male_shift == "no" ~ "no",
    xor(branch_data$female_shift == "no", branch_data$male_shift == "no") ~ "one_shift",
    ((str_starts(branch_data$male_shift, "up") & str_starts(branch_data$female_shift, "up")) |
    (str_starts(branch_data$male_shift, "down") & str_starts(branch_data$female_shift, "down"))) ~ "concordant",
    ((str_starts(branch_data$female_shift, "up") & str_starts(branch_data$male_shift, "down")) |
      (str_starts(branch_data$female_shift, "down") & str_starts(branch_data$male_shift, "up"))) ~ "opposing",
    # (branch_data$female_shift != "up2" & branch_data$female_shift != "down2" & branch_data$male_shift %in% c("up2", "down2")) |
    #   (branch_data$male_shift != "up2" & branch_data$male_shift != "down2" & branch_data$female_shift %in% c("up2", "down2")) ~ "one_shift",
    # (branch_data$male_shift == "up2" & branch_data$female_shift == "up2") |
    #     (branch_data$male_shift == "down2" & branch_data$female_shift == "down2") ~ "concordant",
    # (branch_data$female_shift == "up2" & branch_data$male_shift == "down2") |
    #    (branch_data$female_shift == "down2" & branch_data$male_shift == "up2") ~ "opposing",
    .default = "no"
  )
  branch_data$shift <- factor(branch_data$shift,
                              levels = c("no", "one_shift", "concordant", "opposing"))
  branch_data <- branch_data[order(branch_data$shift), ]
  # branch_data$shift <- factor(branch_data$shift,
  #                             levels = c("female upshift", "female downshift", "male upshift", "male downshift", "concordant upshift", "concordant downshift",
  #                                        "opposing"))

  ggplot() +
    geom_vline(xintercept = 0, linewidth = 0.8, color = "grey", linetype = "dashed") +
    geom_hline(yintercept = 0, linewidth = 0.8, color = "grey", linetype = "dashed") +
    geom_point(
      data = branch_data[branch_data$shift != "no", ],
      aes(x = female, y = male, color = shift),
       alpha = 0.7, size = 4, shape = 18, show.legend = TRUE
    ) +
    # geom_point(
    #   data = branch_data[branch_data$shift == "concordant", ],
    #   aes(x = female, y = male, color = shift),
    #   alpha = 0.7, size = 3
    # ) +
    # geom_point(
    #   data = branch_data[branch_data$shift == "opposing", ],
    #   aes(x = female, y = male, color = shift),
    #   alpha = 0.7, size = 3
    # ) +
    # scale_color_manual(values = c(
    #   "female upshift" = "#762A83",
    #   "female downshift" = "#AF8DC3",
    #   "male upshift" = "#2166AC",
    #   "male downshift" = "#67A9CF",
    #   "concordant upshift" = "#1A9850",
    #   "concordant downshift" = "#66BD63", "opposing" = "#D73027"
    #   ),
    #                    limits = c(
    #                      "female upshift",
    #                      "female downshift",
    #                      "male upshift",
    #                      "male downshift",
    #                      "concordant upshift",
    #                      "concordant downshift",
    #                      "opposing"
    #                    ),
    #                    drop = FALSE) +
    scale_color_manual(name = "Shift (BF > 3.2)",
      values = c("one_shift" = "#89E7CD", "concordant" = "#007B59", "opposing" = "#D55E00"),
                       labels = c("one_shift" = "shift in one sex",
                                  "concordant" = "concordant shift",
                                  "opposing" = "opposing shift"),
                       limits = c("one_shift", "concordant", "opposing"),
                       drop = FALSE) +
    labs(x = expression("\u2640"), y = expression("\u2642")) +
    scale_x_continuous(limits = c(-2.45,2.45), breaks = seq(-2, 2, 1)) +
    scale_y_continuous(limits = c(-2.45,2.45), breaks = seq(-2, 2, 1)) +
    coord_equal() +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.line.x = element_line(color = "black", linewidth = 0.8),
      axis.text.x = element_text(size = 24),
      axis.title.x = element_text(size = 26),
      axis.line.y = element_line(color = "black", linewidth = 0.8),
      axis.text.y = element_text(size = 24),
      axis.title.y = element_text(size = 26, angle = 0, vjust = 0.5),
      legend.title = element_text(size = 32),
      legend.text = element_text(size = 32)
      # legend.position = "none"
    )
}


combined_quadrant <- list()

for (i in 1:9) {
  combined_quadrant[[length(combined_quadrant) + 1]] <- plot_shift_tree(branch_table$r_branch[i])
  
  combined_quadrant[[length(combined_quadrant) + 1]] <- plot_quadrant(HF, HM, branchshift_HF, branchshift_HM, branch_table$rev_branch[i], branch_table$parent_branch[i])
  
  combined_quadrant[[length(combined_quadrant) + 1]] <- plot_quadrant(BF, BM, branchshift_BF, branchshift_BM, branch_table$rev_branch[i], branch_table$parent_branch[i])
}

design <- "
#12#34
56789A
BCDEFG
HIJKLM
NOPQRS
TUV#W#
"
texth <- ggplot() +  
  annotate("text", x = 0, y = 0, label = "Head", size = 12, fontface = "bold", color = "black") +
  theme_void() 
textb <- ggplot() +  
  annotate("text", x = 0, y = 0, label = "Body", size = 12, fontface = "bold", color = "black") +
  theme_void()

all_plots <- c(
  list(texth, textb, texth, textb),
  combined_quadrant, 
  list(guide_area())
)
combined_quadrant_plot <- wrap_plots(all_plots) +
  plot_layout(design = design, guides = "collect", widths = c(1, 5, 5, 1, 5, 5), heights = c(1, 5, 5, 5, 5, 5))

ggsave("./results/Rplot/quadrant_bf32_0111.pdf", combined_quadrant_plot, width = 20, height = 25, bg = "white", device = cairo_pdf)



###
body_bias <- read.csv("./results/R/OUbs_v2/B_bias.csv", header = T)
head_bias <- read.csv("./results/R/OUbs_v2/H_bias.csv", header = T)

body_bias <- subset(body_bias, convergence == TRUE)[, -2]
head_bias <- subset(head_bias, convergence == TRUE)[, -2]

test_sex_bias <- function(df, threshold = 10) {
  df$sexbias.bf.1  <- df$femalebias.prob.1  / (1 - df$femalebias.prob.1)
  df$sexbias.bf.2  <- df$femalebias.prob.2  / (1 - df$femalebias.prob.2)
  df$sexbias.bf.3  <- df$femalebias.prob.3  / (1 - df$femalebias.prob.3)
  df$sexbias.bf.4  <- df$femalebias.prob.4  / (1 - df$femalebias.prob.4)
  df$sexbias.bf.5  <- df$femalebias.prob.5  / (1 - df$femalebias.prob.5)
  df$sexbias.bf.6  <- df$femalebias.prob.6  / (1 - df$femalebias.prob.6)
  df$sexbias.bf.7  <- df$femalebias.prob.7  / (1 - df$femalebias.prob.7)
  df$sexbias.bf.8  <- df$femalebias.prob.8  / (1 - df$femalebias.prob.8)
  df$sexbias.bf.9  <- df$femalebias.prob.9  / (1 - df$femalebias.prob.9)
  df$sexbias.bf.10 <- df$femalebias.prob.10 / (1 - df$femalebias.prob.10)
  
  df <- na.omit(df)
  
  df$sexbias.1  <- ifelse(df$sexbias.bf.1  > threshold, "FB", ifelse(df$sexbias.bf.1  < 1/threshold, "MB", "UB"))
  df$sexbias.2  <- ifelse(df$sexbias.bf.2  > threshold, "FB", ifelse(df$sexbias.bf.2  < 1/threshold, "MB", "UB"))
  df$sexbias.3  <- ifelse(df$sexbias.bf.3  > threshold, "FB", ifelse(df$sexbias.bf.3  < 1/threshold, "MB", "UB"))
  df$sexbias.4  <- ifelse(df$sexbias.bf.4  > threshold, "FB", ifelse(df$sexbias.bf.4  < 1/threshold, "MB", "UB"))
  df$sexbias.5  <- ifelse(df$sexbias.bf.5  > threshold, "FB", ifelse(df$sexbias.bf.5  < 1/threshold, "MB", "UB"))
  df$sexbias.6  <- ifelse(df$sexbias.bf.6  > threshold, "FB", ifelse(df$sexbias.bf.6  < 1/threshold, "MB", "UB"))
  df$sexbias.7  <- ifelse(df$sexbias.bf.7  > threshold, "FB", ifelse(df$sexbias.bf.7  < 1/threshold, "MB", "UB"))
  df$sexbias.8  <- ifelse(df$sexbias.bf.8  > threshold, "FB", ifelse(df$sexbias.bf.8  < 1/threshold, "MB", "UB"))
  df$sexbias.9  <- ifelse(df$sexbias.bf.9  > threshold, "FB", ifelse(df$sexbias.bf.9  < 1/threshold, "MB", "UB"))
  df$sexbias.10 <- ifelse(df$sexbias.bf.10 > threshold, "FB", ifelse(df$sexbias.bf.10 < 1/threshold, "MB", "UB"))
  
  return(df)
}

body_bias <- test_sex_bias(body_bias)
head_bias <- test_sex_bias(head_bias)

write.csv(body_bias[,c(1, 22:31)], file = "results/R/body_SB_bf10.csv", row.names = FALSE)
write.csv(head_bias[,c(1, 22:31)], file = "results/R/head_SB_bf10.csv", row.names = FALSE)

find_changes <- function(df, ref_table = branch_table) {
  output.table <- data.frame(node = numeric(), Orth = numeric(), change = character(), 
                             stringsAsFactors = FALSE)
  
  for (i in 1:10) {
    df_temp <- df[df[[paste0("sexbias.", ref_table$rev_branch[i])]] != 
                    df[[paste0("sexbias.", ref_table$parent_branch[i])]],]
    
    if (nrow(df_temp) == 0) next
    
    parent_bias <- df_temp[[paste0("sexbias.", ref_table$parent_branch[i])]]
    daughter_bias <- df_temp[[paste0("sexbias.", ref_table$rev_branch[i])]]
    
    Orth <- df_temp[["Orth"]]
    
    bias_changes <- data.frame(
      change = paste0(parent_bias, daughter_bias),
      node = ref_table$r_branch[i],
      Orth = Orth,
      stringsAsFactors = FALSE
    )
    
    output.table <- rbind(output.table, bias_changes)
  }
  
  return(output.table)
}

body_bias_changes_list <- find_changes(body_bias)

body_bias_changes <- as.data.frame.matrix(table(body_bias_changes_list$node, body_bias_changes_list$change))
for (i in c("FBUB", "MBUB", "UBFB", "UBMB", "FBMB", "MBFB")) {
  if (is.null(body_bias_changes[[i]])) {
    body_bias_changes[[i]] <- 0
  }
}
body_bias_changes$node <- as.numeric(rownames(body_bias_changes))

# ADD the total number of FB and MB
FB <- c()
MB <- c()
for (i in body_bias_changes$node) {
  FB <- c(FB, sum(body_bias[[paste0("sexbias.", branch_table$rev_branch[branch_table$r_branch == i])]] == "FB"))
  MB <- c(MB, sum(body_bias[[paste0("sexbias.", branch_table$rev_branch[branch_table$r_branch == i])]] == "MB"))
}
body_bias_changes$FB <- FB
body_bias_changes$MB <- MB

body_bias_changes$red_label <- paste0(body_bias_changes$FB, " (+", body_bias_changes$UBFB + body_bias_changes$MBFB, "/-", body_bias_changes$FBUB + body_bias_changes$FBMB, ")")
body_bias_changes$blue_label <- paste0(body_bias_changes$MB, " (+", body_bias_changes$UBMB + body_bias_changes$FBMB, "/-", body_bias_changes$MBUB + body_bias_changes$MBFB, ")")

body_bias_changes <- rbind(body_bias_changes, 
                           c(rep(NA, 6), 6, 
                             sum(body_bias[[paste0("sexbias.", branch_table$rev_branch[branch_table$r_branch == 6])]] == "FB"),
                             sum(body_bias[[paste0("sexbias.", branch_table$rev_branch[branch_table$r_branch == 6])]] == "MB"),
                             sum(body_bias[[paste0("sexbias.", branch_table$rev_branch[branch_table$r_branch == 6])]] == "FB"),
                             sum(body_bias[[paste0("sexbias.", branch_table$rev_branch[branch_table$r_branch == 6])]] == "MB")))
body_bias_changes$combined_label <- paste0(
  "<span style='color:red;'>", body_bias_changes$red_label, "</span><br>",
  "<span style='color:blue;'>", body_bias_changes$blue_label, "</span>"
)
body_bias_changes$nudge <- c(-1.2, -1.2, -6.3, -13.9, -20.2, -3.4, -6.3, -7.6, -5.1, -23.7)

phylo <- read.nexus(file = "data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre", )
p1 <- ggtree(phylo, linewidth = 1.25) + #+ coord_flip() + scale_x_reverse()
  geom_tiplab(size = 10, offset = 7, hjust = 0, align = TRUE, linetype = "dotted", fontface = "bold.italic") +
  coord_cartesian(clip="off") +
  theme( #legend.position = "none",
    plot.margin = margin(5, 30, 5, 5))
p1 <- p1 %<+% body_bias_changes +
  geom_richtext(
    aes(label = combined_label, x = x + nudge),
    size = 8.5,
    fill = "grey90",            # Keeps your grey background box
    label.color = "grey75",         # Removes the outer border outline if unwanted (or set to a color)
    alpha = 0.8,
    vjust = 0.5,              # Centers the combined block
    hjust = 0.5
  ) +
  labs(title = "Body") + 
  theme(plot.title = element_text(size = 30, hjust = 0.05, face = "bold"))
p1

head_bias_changes_list <- find_changes(head_bias)

head_bias_changes <- as.data.frame.matrix(table(head_bias_changes_list$node, head_bias_changes_list$change))
for (i in c("FBUB", "MBUB", "UBFB", "UBMB", "FBMB", "MBFB")) {
  if (is.null(head_bias_changes[[i]])) {
    head_bias_changes[[i]] <- 0
  }
}
head_bias_changes$node <- as.numeric(rownames(head_bias_changes))

# ADD the total number of FB and MB
FB <- c()
MB <- c()
for (i in head_bias_changes$node) {
  FB <- c(FB, sum(head_bias[[paste0("sexbias.", branch_table$rev_branch[branch_table$r_branch == i])]] == "FB"))
  MB <- c(MB, sum(head_bias[[paste0("sexbias.", branch_table$rev_branch[branch_table$r_branch == i])]] == "MB"))
}
head_bias_changes$FB <- FB
head_bias_changes$MB <- MB

head_bias_changes$red_label <- paste0(head_bias_changes$FB, " (+", head_bias_changes$UBFB + head_bias_changes$MBFB, "/-", head_bias_changes$FBUB + head_bias_changes$FBMB, ")")
head_bias_changes$blue_label <- paste0(head_bias_changes$MB, " (+", head_bias_changes$UBMB + head_bias_changes$FBMB, "/-", head_bias_changes$MBUB + head_bias_changes$MBFB, ")")

head_bias_changes <- rbind(head_bias_changes, 
                           c(rep(NA, 6), 6, 
                             sum(head_bias[[paste0("sexbias.", branch_table$rev_branch[branch_table$r_branch == 6])]] == "FB"),
                             sum(head_bias[[paste0("sexbias.", branch_table$rev_branch[branch_table$r_branch == 6])]] == "MB"),
                             sum(head_bias[[paste0("sexbias.", branch_table$rev_branch[branch_table$r_branch == 6])]] == "FB"),
                             sum(head_bias[[paste0("sexbias.", branch_table$rev_branch[branch_table$r_branch == 6])]] == "MB")))
head_bias_changes$combined_label <- paste0(
  "<span style='color:red;'>", head_bias_changes$red_label, "</span><br>",
  "<span style='color:blue;'>", head_bias_changes$blue_label, "</span>"
)
head_bias_changes$nudge <- c(-1.2, -1.2, -6.3, -13.9, -20.2, -3.4, -6.3, -7.6, -5.1, -23.7)

# phylo <- read.nexus(file = "data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre", )
p2 <- ggtree(phylo, linewidth = 1.25) + #+ coord_flip() + scale_x_reverse()
  geom_tiplab(size = 10, offset = 7, hjust = 0, align = TRUE, linetype = "dotted", fontface = "bold.italic") +
  coord_cartesian(clip="off") +
  theme( #legend.position = "none",
    plot.margin = margin(5, 30, 5, 5))
p2 <- p2 %<+% head_bias_changes +
  geom_richtext(
    aes(label = combined_label, x = x + nudge),
    size = 8.5,
    fill = "grey90",            # Keeps your grey background box
    label.color = "grey75",         # Removes the outer border outline if unwanted (or set to a color)
    alpha = 0.8,
    vjust = 0.5,              # Centers the combined block
    hjust = 0.5
  ) +
  labs(title = "Head") + 
  theme(plot.title = element_text(size = 30, hjust = 0.05, face = "bold"))
p2

loss_gain <- p2 | p1
ggsave("results/Rplot/SBtree_bf10_0311.pdf", loss_gain, width = 30, height = 11)

# sex bias switch only
p3 <- ggtree(phylo, linewidth = 1.25) + #+ coord_flip() + scale_x_reverse()
  geom_tiplab(size = 10, offset = 7, hjust = 0, align = TRUE, linetype = "dotted", fontface = "bold.italic") +
  coord_cartesian(clip="off") +
  theme( #legend.position = "none",
    plot.margin = margin(5, 30, 5, 5))
p3 <- p3 %<+% body_bias_changes +
  geom_text(aes(label = paste0("0 | ", MBFB)),
            color = "#ef476f", size = 8.5,
            vjust = -0.6, hjust = 1.2) +
  geom_text(aes(label = paste0("0 | ", FBMB)),
            color = "#118ab2", size = 8.5,
            vjust = 1.2, hjust = 1.2)
p3
ggsave("results/Rplot/SBswitch_0409.pdf", p3, width = 18, height = 11)

### Connecting sex bias changes with shifts
match_change_shift <- function(df_changes, df_femaleshift, df_maleshift, df_femaletheta, df_maletheta) {

  femaleshift <- df_femaleshift[match(df_changes$Orth, df_femaleshift$Orth), ]
  maleshift <- df_maleshift[match(df_changes$Orth, df_maleshift$Orth), ]
  
  femaletheta <- df_femaletheta[match(df_changes$Orth, df_femaletheta$Orth), 26:35]
  maletheta <- df_maletheta[match(df_changes$Orth, df_maletheta$Orth), 26:35]
  
  fshift <- c()
  mshift <- c()
  ftheta <- c()
  mtheta <- c()
  for (i in 1:nrow(df_changes)) {
    rev_branch <- branch_table$rev_branch[branch_table$r_branch == df_changes$node[i]]
    parent_branch <- branch_table$parent_branch[branch_table$r_branch == df_changes$node[i]]
    fshift <- c(fshift, femaleshift[[paste0("shift.", rev_branch, ".")]][i])
    mshift <- c(mshift, maleshift[[paste0("shift.", rev_branch, ".")]][i])
    
    ftheta <- c(ftheta, femaletheta[[paste0("theta.", rev_branch)]][i] - femaletheta[[paste0("theta.", parent_branch)]][i])
    mtheta <- c(mtheta, maletheta[[paste0("theta.", rev_branch)]][i] - maletheta[[paste0("theta.", parent_branch)]][i])
  }
  
  df_changes$femaleshift <- fshift
  df_changes$maleshift <- mshift
  df_changes$femaletheta <- ftheta
  df_changes$maletheta <- mtheta
  
  return(df_changes)
}

body_bias_changes_shift <- match_change_shift(body_bias_changes_list, branchshift_BF, branchshift_BM, BF, BM)
write.csv(body_bias_changes_shift, file = "results/R/OUbs_v2/bias_optshift_body_bf10.csv", row.names = F)

body_bias_changes_shift$cat <- case_when(
  # body_bias_changes_shift$femaleshift == "no" & body_bias_changes_shift$maleshift == "no" ~ "no",
  # str_starts(body_bias_changes_shift$femaleshift, "up") & body_bias_changes_shift$maleshift == "no" ~ "female upshift",
  # str_starts(body_bias_changes_shift$femaleshift, "down") & body_bias_changes_shift$maleshift == "no" ~ "female downshift",
  # str_starts(body_bias_changes_shift$maleshift, "up") & body_bias_changes_shift$femaleshift == "no" ~ "male upshift",
  # str_starts(body_bias_changes_shift$maleshift, "down") & body_bias_changes_shift$femaleshift == "no" ~ "male downshift",
  # str_starts(body_bias_changes_shift$maleshift, "up") & str_starts(body_bias_changes_shift$femaleshift, "up") ~ "concordant upshift",
  # str_starts(body_bias_changes_shift$maleshift, "down") & str_starts(body_bias_changes_shift$femaleshift, "down") ~ "concordant downshift",
  # xor(body_bias_changes_shift$femaleshift == "no", body_bias_changes_shift$maleshift == "no") ~ "one_shift",
  # (str_starts(body_bias_changes_shift$maleshift, "up") & str_starts(body_bias_changes_shift$femaleshift, "up")) |
  # (str_starts(body_bias_changes_shift$maleshift, "down") & str_starts(body_bias_changes_shift$femaleshift, "down")) ~ "concordant",
  # (str_starts(body_bias_changes_shift$femaleshift, "up") & str_starts(body_bias_changes_shift$maleshift, "down")) |
  #   (str_starts(body_bias_changes_shift$femaleshift, "down") & str_starts(body_bias_changes_shift$maleshift, "up")) ~ "opposing",
  (body_bias_changes_shift$femaleshift != "up2" & body_bias_changes_shift$femaleshift != "down2" & body_bias_changes_shift$maleshift %in% c("up2", "down2")) |
    (body_bias_changes_shift$maleshift != "up2" & body_bias_changes_shift$maleshift != "down2" & body_bias_changes_shift$femaleshift %in% c("up2", "down2")) ~ "one_shift",
  (body_bias_changes_shift$maleshift == "up2" & body_bias_changes_shift$femaleshift == "up2") |
    (body_bias_changes_shift$maleshift == "down2" & body_bias_changes_shift$femaleshift == "down2") ~ "concordant",
  (body_bias_changes_shift$femaleshift == "up2" & body_bias_changes_shift$maleshift == "down2") |
    (body_bias_changes_shift$femaleshift == "down2" & body_bias_changes_shift$maleshift == "up2") ~ "opposing",
  .default = "no"
)
body_bias_changes_shift$cat <- factor(body_bias_changes_shift$cat,
                                      levels = c("no", "one_shift", "concordant", "opposing"))
body_bias_changes_shift <- body_bias_changes_shift[order(body_bias_changes_shift$cat),]

head_bias_changes_shift <- match_change_shift(head_bias_changes_list, branchshift_HF, branchshift_HM, HF, HM)
write.csv(head_bias_changes_shift, file = "results/R/OUbs_v2/bias_optshift_head_bf10.csv", row.names = F)

head_bias_changes_shift$cat <- case_when(
  # head_bias_changes_shift$femaleshift == "no" & head_bias_changes_shift$maleshift == "no" ~ "no",
  # str_starts(head_bias_changes_shift$femaleshift, "up") & head_bias_changes_shift$maleshift == "no" ~ "female upshift",
  # str_starts(head_bias_changes_shift$femaleshift, "down") & head_bias_changes_shift$maleshift == "no" ~ "female downshift",
  # str_starts(head_bias_changes_shift$maleshift, "up") & head_bias_changes_shift$femaleshift == "no" ~ "male upshift",
  # str_starts(head_bias_changes_shift$maleshift, "down") & head_bias_changes_shift$femaleshift == "no" ~ "male downshift",
  # str_starts(head_bias_changes_shift$maleshift, "up") & str_starts(head_bias_changes_shift$femaleshift, "up") ~ "concordant upshift",
  # str_starts(head_bias_changes_shift$maleshift, "down") & str_starts(head_bias_changes_shift$femaleshift, "down") ~ "concordant downshift",
  # xor(head_bias_changes_shift$femaleshift == "no", head_bias_changes_shift$maleshift == "no") ~ "one_shift",
  # (str_starts(head_bias_changes_shift$maleshift, "up") & str_starts(head_bias_changes_shift$femaleshift, "up")) |
  # (str_starts(head_bias_changes_shift$maleshift, "down") & str_starts(head_bias_changes_shift$femaleshift, "down")) ~ "concordant",
  # (str_starts(head_bias_changes_shift$femaleshift, "up") & str_starts(head_bias_changes_shift$maleshift, "down")) |
  #   (str_starts(head_bias_changes_shift$femaleshift, "down") & str_starts(head_bias_changes_shift$maleshift, "up")) ~ "opposing",
  (head_bias_changes_shift$femaleshift != "up2" & head_bias_changes_shift$femaleshift != "down2" & head_bias_changes_shift$maleshift %in% c("up2", "down2")) |
    (head_bias_changes_shift$maleshift != "up2" & head_bias_changes_shift$maleshift != "down2" & head_bias_changes_shift$femaleshift %in% c("up2", "down2")) ~ "one_shift",
  (head_bias_changes_shift$maleshift == "up2" & head_bias_changes_shift$femaleshift == "up2") |
    (head_bias_changes_shift$maleshift == "down2" & head_bias_changes_shift$femaleshift == "down2") ~ "concordant",
  (head_bias_changes_shift$femaleshift == "up2" & head_bias_changes_shift$maleshift == "down2") |
    (head_bias_changes_shift$femaleshift == "down2" & head_bias_changes_shift$maleshift == "up2") ~ "opposing",
  .default = "no"
)
head_bias_changes_shift$cat <- factor(head_bias_changes_shift$cat,
                                      levels = c("no", "one_shift", "concordant", "opposing"))
head_bias_changes_shift <- head_bias_changes_shift[order(head_bias_changes_shift$cat),]

# plotting
SB_quadrant <- function(df, sex_bias_changes) {
  ggplot() + 
    geom_vline(xintercept = 0, linewidth = 0.8, color = "grey", linetype = "dashed") +
    geom_hline(yintercept = 0, linewidth = 0.8, color = "grey", linetype = "dashed") +
    geom_point(data = subset(df, change %in% sex_bias_changes),
               aes(x = femaletheta, y = maletheta, color = cat), size = 4, alpha = 0.7, shape = 18, show.legend = TRUE) +
    scale_color_manual(values = c("one_shift" = "#89E7CD", "concordant" = "#007B59", "opposing" = "#D55E00"),
                       labels = c("one_shift" = "shift in one sex",
                                  "concordant" = "concordant shift",
                                  "opposing" = "opposing shift"),
                       limits = c("one_shift", "concordant", "opposing"),
    drop = FALSE) +
    labs(x = expression(Delta*theta[female]), y = expression(Delta*theta[male]), color = "Shift (BF > 10)") +
    scale_x_continuous(limits = c(-2.2,2.2), breaks = seq(-2, 2, 1)) +
    scale_y_continuous(limits = c(-2.2,2.2), breaks = seq(-2, 2, 1)) +
    coord_equal() +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.line.x = element_line(color = "black", linewidth = 0.8),
      axis.text.x = element_text(size = 26),
      axis.title.x = element_text(size = 28),
      axis.line.y = element_line(color = "black", linewidth = 0.8),
      axis.text.y = element_text(size = 26),
      axis.title.y = element_text(size = 28, angle = 90, vjust = 0.5),
      legend.title = element_text(size = 26),
      legend.text = element_text(size = 26), 
      legend.position = "bottom"
    )
}

FB_gain_head <- SB_quadrant(head_bias_changes_shift, "UBFB") + labs(title = "A") + theme(plot.title = element_text(size = 24, face = "bold"))
FB_loss_head <- SB_quadrant(head_bias_changes_shift, "FBUB") + labs(title = "B") + theme(plot.title = element_text(size = 24, face = "bold"))
MB_gain_head <- SB_quadrant(head_bias_changes_shift, "UBMB") + labs(title = "E") + theme(plot.title = element_text(size = 24, face = "bold"))
MB_loss_head <- SB_quadrant(head_bias_changes_shift, "MBUB") + labs(title = "F") + theme(plot.title = element_text(size = 24, face = "bold"))

FB_gain_body <- SB_quadrant(body_bias_changes_shift, "UBFB") + labs(title = "C") + theme(plot.title = element_text(size = 24, face = "bold"))
FB_loss_body <- SB_quadrant(body_bias_changes_shift, "FBUB") + labs(title = "D") + theme(plot.title = element_text(size = 24, face = "bold"))
MB_gain_body <- SB_quadrant(body_bias_changes_shift, "UBMB") + labs(title = "G") + theme(plot.title = element_text(size = 24, face = "bold"))
MB_loss_body <- SB_quadrant(body_bias_changes_shift, "MBUB") + labs(title = "H") + theme(plot.title = element_text(size = 24, face = "bold"))


design <- "
#1122
#3456
789AB
CDEFG
"
texth <- ggplot() +  
  annotate("text", x = 0, y = 0, label = "Head", size = 12, fontface = "bold", color = "black") +
  theme_void() 
textb <- ggplot() +  
  annotate("text", x = 0, y = 0, label = "Body", size = 12, fontface = "bold", color = "black") +
  theme_void()
textg <- ggplot() +  
  annotate("text", x = 0, y = 0, label = "Gains", size = 9, fontface = "bold", color = "black") +
  theme_void()
textl <- ggplot() +  
  annotate("text", x = 0, y = 0, label = "Losses", size = 9, fontface = "bold", color = "black") +
  theme_void()
textf <- ggplot() +  
  annotate("text", x = 0, y = 0, label = "Female\nbias", size = 10, fontface = "bold", color = "black") +
  theme_void()
textm <- ggplot() +  
  annotate("text", x = 0, y = 0, label = "Male\nbias", size = 10, fontface = "bold", color = "black") +
  theme_void()

fig_bias_shift <- wrap_plots(texth, textb, textg, textl, textg, textl, textf, FB_gain_head, FB_loss_head, FB_gain_body, FB_loss_body, textm, MB_gain_head, MB_loss_head, MB_gain_body, MB_loss_body) +
  plot_layout(design = design, guides = "collect", heights = c(0.2, 0.1, 1, 1), widths = c(0.3, 1, 1, 1, 1)) &
  theme(legend.position = "bottom")
          
ggsave(filename = "results/Rplot/bias_shift_bf10_0111.pdf", fig_bias_shift, width = 24, height = 14)


ggplot() + 
  geom_vline(xintercept = 0, linewidth = 0.8, color = "grey", linetype = "dashed") +
  geom_hline(yintercept = 0, linewidth = 0.8, color = "grey", linetype = "dashed") +
  geom_point(data = subset(body_bias_changes_shift, change == "FBMB" | change == "MBFB"),
             aes(x = femaletheta, y = maletheta, color = cat, shape = change), size = 5, alpha = 0.75) +
  scale_color_manual(values = c(
    "female upshift" = "#762A83",
    "female downshift" = "#AF8DC3",
    "male upshift" = "#2166AC",
    "male downshift" = "#67A9CF",
    "concordant upshift" = "#1A9850",
    "concordant downshift" = "#66BD63", "opposing" = "#D73027"
  )) +
  scale_shape_manual(values = c("FBMB" = 15, "MBFB" = 16),
                     labels = c("FBMB" = "FB to MB", "MBFB" = "MB to FB")) +
  labs(x = expression(Delta*theta[female]), y = expression(Delta*theta[male]), color = "Shift", shape = "Change in SB optima") +
  scale_x_continuous(limits = c(-2.2,2.2), breaks = seq(-2, 2, 1)) +
  scale_y_continuous(limits = c(-2.2,2.2), breaks = seq(-2, 2, 1)) +
  coord_equal() +
  theme_minimal() +
  guides(
    color = guide_legend(nrow = 1, order = 2),
    shape = guide_legend(nrow = 1, order = 1)
  ) +
  theme(
    panel.grid = element_blank(),
    axis.line.x = element_line(color = "black", linewidth = 0.8),
    axis.text.x = element_text(size = 20),
    axis.title.x = element_text(size = 22),
    axis.line.y = element_line(color = "black", linewidth = 0.8),
    axis.text.y = element_text(size = 20),
    axis.title.y = element_text(size = 22, angle = 90, vjust = 0.5),
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 22),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.box.just = "left"
  )
ggsave(filename = "results/Rplot/bias_turnover_body_0810.pdf", width = 11, height = 11)


### genes with and without expression shifts ----

df_hl <- data.frame(
  shift_or_not = c(
    ifelse(rowSums(branchshift_BM[,2:10] == "no") == 9, "conserved optimum", "shift in optimum"),
    ifelse(rowSums(branchshift_BF[,2:10] == "no") == 9, "conserved optimum", "shift in optimum"),
    ifelse(rowSums(branchshift_HM[,2:10] == "no") == 9, "conserved optimum", "shift in optimum"),
    ifelse(rowSums(branchshift_HF[,2:10] == "no") == 9, "conserved optimum", "shift in optimum")
  ),
  t_half = c(BM$t_half, BF$t_half, HM$t_half, HF$t_half) / 47.385908,
  sex = c(rep("Male", nrow(BM)), rep("Female", nrow(BF)), rep("Male", nrow(HM)), rep("Female", nrow(HF))),
  body = c(rep("Body", nrow(BM) + nrow(BF)), rep("Head", nrow(HM) + nrow(HF)))
)

hist_hl <- ggplot(df_hl, aes(x = t_half, y = shift_or_not, fill = shift_or_not)) +
  stat_binline(bins = 25) +
  scale_fill_manual(values = c("conserved optimum" = "#b38a5895", "shift in optimum" = "#2a9d8f95")) +
  labs(x = "Normalized phylogenetic half-life") +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.title.y = element_blank(),
    axis.text = element_text(size = 18),
    axis.title.x = element_text(size = 20),
    # strip.background = element_rect(fill = "grey85", color = "grey50"),
    strip.text = element_text(face = "bold", size = 20)
  ) +
  facet_grid(rows=vars(sex), cols=vars(body))

ggsave("results/Rplot/hist_hl_0710.pdf", hist_hl, width = 18, height = 15)
