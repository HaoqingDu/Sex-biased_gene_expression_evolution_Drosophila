# Plottting branchshift analysis
# Author Hdu
# Latest update 22.04.2026

rm(list = ls())

### Set working dir ----
setwd("/home/hdu/Documents/Drosophila/")
# getwd()


### Load packages ----
library(ggplot2)
library(ggpubr)
library(ggplotify)
library(ggforce)
library(ggnewscale)
library(cowplot)
library(patchwork)
library(ggtree)
library(ape)

library(aplot)
options("aplot_guides" = "keep")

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
    df[[paste0("shift.", i, ".")]][df[[paste0("upshift_prob_BF.", i, ".")]] > 20 ] <- "up2"
    df[[paste0("shift.", i, ".")]][df[[paste0("downshift_prob_BF.", i, ".")]] > 20 ] <- "down2"
  }
  
  df <- df[, c("Orth", "shift.2.", "shift.3.", "shift.4.", "shift.5.",
               "shift.6.", "shift.7.", "shift.8.", "shift.9.", "shift.10.")]
  return(df)
}

BM <- read.csv("results/R/OUbs_v2/BM.csv")
BF <- read.csv("results/R/OUbs_v2/BF.csv")
HM <- read.csv("results/R/OUbs_v2/HM.csv")
HF <- read.csv("results/R/OUbs_v2/HF.csv")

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


## Read files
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

jitter_df <- function(orthogroup_id, cat) {
  
  raw_values <- as.numeric(exp_data[rownames(exp_data) == orthogroup_id, sexhb == cat])
  log_values <- log_transform(raw_values)
  
  # Combine into a dataframe
  jitter_df <- data.frame(
    sps = species[sexhb == cat],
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
  jitter_BF <- jitter_df(orthogroup_id = orth, cat = "BF")
  jitter_BM <- jitter_df(orthogroup_id = orth, cat = "BM")
  jitter_HF <- jitter_df(orthogroup_id = orth, cat = "HF")
  jitter_HM <- jitter_df(orthogroup_id = orth, cat = "HM")
  
  ts_BF <- theta_shift(orthogroup_id = orth, cat = "BF")
  ts_BM <- theta_shift(orthogroup_id = orth, cat = "BM")
  ts_HF <- theta_shift(orthogroup_id = orth, cat = "HF")
  ts_HM <- theta_shift(orthogroup_id = orth, cat = "HM")
  
  range <-c(
    jitter_BF$log_expression,
    jitter_BM$log_expression,
    jitter_HF$log_expression,
    jitter_HM$log_expression,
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
  jitter_data <- jitter_df(orthogroup_id = orth, cat = cat)
  # get theta values for all tip branches
  ts <- theta_shift(orthogroup_id = orth, cat = cat)
  theta <- ts[[1]]
  theta_data <- theta[1:6, ]
  sps <- c("Dimm", "Dsub", "Dana", "Dsuz", "Dsim", "Dmel")
  theta_data <- data.frame(cbind(theta_data, sps))
  
  # grey stat var
  statvar <- ts[[2]]
  theta_data$min <- theta_data$theta - statvar
  theta_data$max <- theta_data$theta + statvar
  
  jitter <- ggplot(data = jitter_data, aes(x = log_expression, y = sps, color = sps)) +
    geom_jitter(width = 0, size = 0, alpha = 0, shape = 16) + # fake plotting to fix the aes
    geom_errorbarh(data = theta_data,aes(xmin = min, xmax = max, y = sps), height = 0, color = "grey80", alpha = 0.3, linewidth = 46.5, inherit.aes = FALSE) +
    geom_jitter(width = 0, size = 6, alpha = 0.7, height = 0.15, shape = 16) +
    stat_summary(
      geom = "point",
      fun = mean,
      position = position_nudge(y = 0.1),
      size = 8,
      shape = 17
    ) +
    geom_point(data = theta_data, aes(x = as.numeric(theta), y = sps), size = 5, shape = 2, stroke = 2.5, position = position_nudge(y = -0.1)) +
    scale_color_manual(values = c("#7E5072", "#AB5A74", "#E27E7E", "#EA9E79", "#E9B661", "#EB8126")) +
    # scale_x_continuous(limits = range) +
    coord_cartesian(xlim = range) +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.text.y = element_blank(),
      axis.title.y = element_blank(),
      axis.line.x = element_line(color = "black", linewidth = 0.8),
      axis.text.x = element_text(size = 20),
      axis.title.x = element_text(size = 24, face = "bold"),
      legend.position = "none"
    )
  
  # jitter <- jitter +
  #   geom_errorbarh(data = theta_data,aes(xmin = min, xmax = max, y = sps), height = 0, color = "grey80", alpha = 0.3, linewidth = 46.5, inherit.aes = FALSE)
  # jitter$layers <- list(jitter$layers[[4]], jitter$layers[[1]], jitter$layers[[2]], jitter$layers[[3]])
  # jitter$layers <- list(jitter$layers[2:length(jitter$layes)], jitter$layers[1])
  
  ## theta on the tree
  # read the tree
  phylo <- read.nexus(file = "data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre")
  p <- ggtree(phylo)
  
  shift <- ts[[3]]
  shift <- merge(p$data, shift, by.x = "node", by.y = "node")
  
  # Make the tree plot
  p <- p %<+% theta +
    geom_tree(aes(color=theta), size = 2.5) + 
    scale_color_gradient2(low = "#E8EC83", mid = "#59DDD1", high = "#142588", 
                          limits = range, midpoint = mean(range)) +
    geom_tiplab(size = 9, angle = 270, vjust = - 0.5, hjust = 0.5) +
    new_scale_color() +
    geom_point(
      data = shift,
      aes(x = branch - branch.length / 2, y = y, shape = shift, fill = shift, color = shift),
      size = 6,
      stroke = 2
    ) +
    scale_color_manual(values = c("up2" = "green", "down2" = "red", "up1" = "green", "down1" = "red" ), guide = "none") +
    scale_shape_manual(values = c("no" = NA, "up1" = 24, "down1" = 25, "up2" = 24, "down2" = 24)) +
    scale_fill_manual(values = c("up2" = "green", "down2" = "red", "up1" = "#D7F6D5", "down1" = "#F6D3D3" )) + # 
    guides(shape = "none", fill = "none", linetype = "none") +
    theme(legend.position = c(0.15, 0.85),
          legend.text = element_text(size = 20),
          legend.title = element_text(size = 22),
          legend.key.size = unit(1.2, "cm"))
  
  
  as.ggplot(jitter %>% insert_left(p))
  
}

for (orth in c(30429,
               10019, 10023, 10032, 10049, 10058, 10066,
               10069, 10082, 10133, 10134, 10138, 10141,
               10147, 10150, 10153, 10156, 10163, 10170,
               10178, 10410)) { # 10019, 10023, 10032, 10049, 10058, 10066,
  # 10069, 10082, 10133, 10134, 10138, 10141,
  # 10147, 10150, 10153, 10156, 10163, 10170,
  # 10178, 10410
  # intersect(intersect(branchshift_BF$Orth, branchshift_BM$Orth), intersect(branchshift_HF$Orth, branchshift_HM$Orth))[1:20]
  
  BM_tj <- plot_theta_jitter(orth, "BM")
  BF_tj <- plot_theta_jitter(orth, "BF")
  HM_tj <- plot_theta_jitter(orth, "HM")
  HF_tj <- plot_theta_jitter(orth, "HF")
  
  # Build facet-style layout
  Body <- ggplot() +
    geom_rect(aes(xmin=0, xmax=0.1, ymin=0, ymax=1), fill="grey80") +
    annotate("text", x = 0.1/2, y=0.5, label="Body", size=10, fontface="bold", angle = 90) +
    theme_void()+
    coord_fixed()
  
  Head <- ggplot() +
    geom_rect(aes(xmin=0, xmax=0.1, ymin=0, ymax=1), fill="grey80") +
    annotate("text", x=0.1/2, y=0.5, label="Head", size=10, fontface="bold", angle = 90) +
    theme_void() +
    coord_fixed()
  
  Male <- ggplot() +
    geom_rect(aes(xmin=0, xmax=2, ymin=0, ymax=0.1), fill="grey80") +
    annotate("text", x=1, y=0.1/2, label="Male", size=10, fontface="bold") +
    theme_void() +
    coord_fixed()
  
  Female <- ggplot() +
    geom_rect(aes(xmin=0, xmax=2, ymin=0, ymax=0.1), fill="grey80") +
    annotate("text", x=1, y=0.1/2, label="Female", size=10, fontface="bold") +
    theme_void() +
    coord_fixed()
  
  final_plot <- 
    plot_spacer() + Male + Female + Body + BM_tj + BF_tj + Head + HM_tj + HF_tj +
    plot_layout(widths = c(1,10,10), heights = c(1,10,10))
  
  filepath <- paste0("results/Rplot/OUbs_v2/orth_", orth, "_2204.pdf")
  ggsave(filepath, final_plot, width = 40, height = 20)
}

# plot_theta_jitter(10070, "BF")
# ggsave("results/Rplot/orth10070_BF.pdf", width = 25, height = 15)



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

plot_shift_euler <- function(df_female, df_male, branch, seed = 9,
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
  
  sets <- list(
    Upshift_Female = up_female,
    Downshift_Female = down_female,
    Upshift_Male = up_male,
    Downshift_Male = down_male
  )

  # Generate Euler fit
  fit <- euler(sets)
  
  ellipses <- fit$ellipses
  ellipses$group <- rownames(ellipses)
  
  # Region counts (disjoint areas)
  region_centers <- get_region_centers(fit)

  # Define colors and alpha
  # fills <- c(
  #   "Upshift_Female" = "skyblue",
  #   "Downshift_Female" = "pink",
  #   "Upshift_Male" = "lightgreen",
  #   "Downshift_Male" = "orange"
  # )
  alpha_val <- 0.3

  # Plot with fills, alpha, and labels
  ggplot(ellipses) +
    geom_ellipse(aes(x0 = h, y0 = k, a = a, b = b, angle = phi, fill = group),
                 color = "#00000030", alpha = alpha_val, linewidth = 0.5) +
    # geom_text(aes(x = h, y = k, label = group), fontface = 2, vjust = -1) +
    geom_ellipse(aes(x0 = h, y0 = k, a = a, b = b, angle = phi),
                 color = "black", alpha = alpha_val, linewidth = 0.5) +
    scale_fill_manual(name = "Shift Category",
                      values = fills,
                      labels = c(
                        "Upshift_Female" = "Female Up",
                        "Downshift_Female" = "Female Down",
                        "Upshift_Male" = "Male Up",
                        "Downshift_Male" = "Male Down"
                      )) +
    geom_text(data = region_centers, aes(x = x, y = y, label = value), size = 6, fontface = "bold") +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.text = element_blank(),
      axis.title = element_blank(),
      axis.line = element_blank(),
      legend.position = "none",
      legend.title = element_text(size = 24),
      legend.text = element_text(size = 24)
    )

  # Plot
  # plot(fit,
  #      quantities = list(type = "counts"),
  #      fills = list(fill = c("skyblue", "pink", "lightgreen", "orange"), alpha = 0.6),
  #      labels = list(font = 2))

  # return(fit$ellipses)
}

plot_shift_tree <- function(node_num) {
  phylo <- read.nexus(file = "data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre", )
  phylo$edge.length <- phylo$edge.length
  p <- ggtree(phylo) #+ coord_flip() + scale_x_reverse()
  grouped_tree <- groupClade(p, .node = node_num)
  
  # Tree plot
  tree_plot <- grouped_tree +
    aes(color = group)+
    geom_tiplab(aes(color = group), size = 6, offset = -0.1, hjust = 0) +
    scale_color_manual(values = c("1" = "red", "0" = "black")) +
    coord_cartesian(clip="off") +
    guides(color = "none") +
    theme( #legend.position = "none",
          plot.margin = margin(5, 30, 5, 5))
  
  return(tree_plot)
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


rev_branch <- c(5, 6, 4, 3, 2, 7, 8, 9, 10)
r_branch <- c(2, 1, 3, 4, 5, 11, 10, 9, 8)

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
  euler_body <- plot_shift_euler(branchshift_BF, branchshift_BM, rev_branch[i])
  
  axislim_body[1] <- min(axislim_body[1], min(euler_body$data$h - euler_body$data$a), 
                    min(euler_body$data$k - euler_body$data$a))
  axislim_body[2] <- max(axislim_body[2], max(euler_body$data$h + euler_body$data$a),
                    max(euler_body$data$k + euler_body$data$a))
  
  shift_euler_body[[as.character(i)]] <- euler_body
  
  euler_head <- plot_shift_euler(branchshift_HF, branchshift_HM, rev_branch[i])
  
  axislim_head[1] <- min(axislim_head[1], min(euler_head$data$h - euler_head$data$a), 
                         min(euler_head$data$k - euler_head$data$a))
  axislim_head[2] <- max(axislim_head[2], max(euler_head$data$h + euler_head$data$a),
                         max(euler_head$data$k + euler_head$data$a))
  
  shift_euler_head[[as.character(i)]] <- euler_head
  
  tree_branch <- plot_shift_tree(r_branch[i])
  shift_tree_body[[as.character(i)]] <- tree_branch
  
}

if (diff(axislim_body) > diff(axislim_head)) {
  axislim_head <- ( diff(axislim_body) / diff(axislim_head) ) * axislim_head 
} else {
  axislim_body <- ( diff(axislim_head) / diff(axislim_body) ) * axislim_body
}

for (i in 1:9) {
  combined[[length(combined) + 1]] <- shift_tree_body[[as.character(i)]]
  combined[[length(combined) + 1]] <- shift_euler_body[[as.character(i)]] + 
    coord_equal() +
    scale_x_continuous(limits = axislim_body, expand = expansion(add = 0.2)) +
    scale_y_continuous(limits = axislim_body, expand = expansion(add = 0.2)) 
  combined[[length(combined) + 1]] <- shift_euler_head[[as.character(i)]] + 
    coord_equal() +
    scale_x_continuous(limits = axislim_head, expand = expansion(add = 0.2)) +
    scale_y_continuous(limits = axislim_head, expand = expansion(add = 0.2))
}

euler <- ggarrange(plotlist = combined, ncol = 6, nrow = 5, widths = rep(c(1, 4, 4), 9),
                   common.legend = TRUE, legend = "right")

ggsave("./results/Rplot/euler_OUbs2_2104.pdf", euler, width = 25, height = 25, bg = "white")

# body
shift_euler_body <- list()
shift_tree_body <- list()
combined_body <- list()

axislim <- c(0, 0)

for (i in 1:9) {
  euler_branch <- plot_shift_euler(branchshift_BF, branchshift_BM, rev_branch[i])
  
  axislim[1] <- min(axislim[1], min(euler_branch$data$h - euler_branch$data$a), 
                    min(euler_branch$data$k - euler_branch$data$a))
  axislim[2] <- max(axislim[2], max(euler_branch$data$h + euler_branch$data$a),
                    max(euler_branch$data$k + euler_branch$data$a))
  
  shift_euler_body[[as.character(i)]] <- euler_branch
  
  tree_branch <- plot_shift_tree(r_branch[i])
  shift_tree_body[[as.character(i)]] <- tree_branch
}

for (i in 1:9) {
  combined_body[[length(combined_body) + 1]] <- shift_tree_body[[as.character(i)]]
  combined_body[[length(combined_body) + 1]] <- shift_euler_body[[as.character(i)]] + 
    coord_equal() +
    scale_x_continuous(limits = axislim, expand = expansion(add = 0.2)) +
    scale_y_continuous(limits = axislim, expand = expansion(add = 0.2))
}

body_euler <- annotate_figure(
  ggarrange(plotlist = combined_body, ncol = 6, nrow = 3, widths = rep(c(1, 4), 9),
            common.legend = TRUE, legend = "bottom"),
  bottom = text_grob("Body", face = "bold", size = 28)
)

ggsave("./results/Rplot/body_euler_OUbs2_1304.pdf", body_euler, width = 28, height = 20, bg = "white")

# head
shift_euler_head <- list()
shift_tree_head <- list()
combined_head <- list()

axislim <- c(0, 0)

for (i in 1:9) {
  euler_branch <- plot_shift_euler(branchshift_HF, branchshift_HM, rev_branch[i])
  
  axislim[1] <- min(axislim[1], min(euler_branch$data$h - euler_branch$data$a), 
                    min(euler_branch$data$k - euler_branch$data$a))
  axislim[2] <- max(axislim[2], max(euler_branch$data$h + euler_branch$data$a),
                    max(euler_branch$data$k + euler_branch$data$a))
  
  shift_euler_head[[as.character(i)]] <- euler_branch
  
  tree_branch <- plot_shift_tree(r_branch[i])
  shift_tree_head[[as.character(i)]] <- tree_branch
}

for (i in 1:9) {
  combined_head[[length(combined_head) + 1]] <- shift_tree_head[[as.character(i)]]
  combined_head[[length(combined_head) + 1]] <- shift_euler_head[[as.character(i)]] + 
    coord_equal() +
    scale_x_continuous(limits = axislim, expand = expansion(add = 0.2)) +
    scale_y_continuous(limits = axislim, expand = expansion(add = 0.2))
}

head_euler <- annotate_figure(
  ggarrange(plotlist = combined_head, ncol = 6, nrow = 3, widths = rep(c(1, 4), 9),
            common.legend = TRUE, legend = "bottom"),
  bottom = text_grob("Head", face = "bold", size = 28)
)

ggsave("./results/Rplot/head_euler_OUbs2_1304.pdf", head_euler, width = 28, height = 20, bg = "white")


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
    branch_data$female_shift == branch_data$male_shift & branch_data$female_shift != "no" ~ "concordant",
    (str_starts(branch_data$female_shift, "up") & str_starts(branch_data$male_shift, "down")) |
      (str_starts(branch_data$female_shift, "down") & str_starts(branch_data$male_shift, "up")) ~ "opposing"
  )
  branch_data$shift <- factor(branch_data$shift,
                              levels = c("no", "one_shift", "concordant", "opposing"))

  ggplot() +
    geom_vline(xintercept = 0, linewidth = 0.8, color = "grey", linetype = "dashed") +
    geom_hline(yintercept = 0, linewidth = 0.8, color = "grey", linetype = "dashed") +
    geom_point(
      data = branch_data,
      aes(x = female, y = male,color = shift),
       alpha = 0.7
    ) +
    scale_color_manual(values = c("no" = "grey",
                                  "one_shift" = "#90D5FF",
                                  "concordant" = "blue",
                                  "opposing" = "#ff4b33"),
                       labels = c("no" = "no shift",
                                  "one_shift" = "shift in one sex",
                                  "concordant" = "concordant shift",
                                  "opposing" = "opposing shift"),
                       drop = FALSE) +
    labs(x = expression("\u2640"), y = expression("\u2642")) +
    scale_x_continuous(limits = c(-2.3,2.3), breaks = seq(-2, 2, 1)) +
    scale_y_continuous(limits = c(-2.3,2.3), breaks = seq(-2, 2, 1)) +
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
      legend.title = element_text(size = 24),
      legend.text = element_text(size = 24),
      legend.position = "none"
    )
}

branch_table <- data.frame(
  rev_branch = c(5, 6, 4, 3, 2, 7, 8, 9, 10),
  r_branch = c(2, 1, 3, 4, 5, 11, 10, 9, 8),
  parent_branch = c(7, 7, 8, 9, 10, 8, 9, 10, 11)
  )

combined_quadrant <- list()

for (i in 1:9) {
  combined_quadrant[[length(combined_quadrant) + 1]] <- plot_shift_tree(branch_table$r_branch[i])
  
  combined_quadrant[[length(combined_quadrant) + 1]] <- plot_quadrant(BF, BM, branchshift_BF, branchshift_BM, branch_table$rev_branch[i], branch_table$parent_branch[i])
  
  combined_quadrant[[length(combined_quadrant) + 1]] <- plot_quadrant(HF, HM, branchshift_HF, branchshift_HM, branch_table$rev_branch[i], branch_table$parent_branch[i])
}

combined_quadrant_plot <- ggarrange(plotlist = combined_quadrant, ncol = 6, nrow = 5, widths = rep(c(1, 4, 4), 9),
                               common.legend = TRUE, legend = "right")

ggsave("./results/Rplot/quadrant_2104.pdf", combined_quadrant_plot, width = 28, height = 25, bg = "white", device = cairo_pdf)
