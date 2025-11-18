# Plottting branchshift analysis
# Author Hdu
# Latest update 18.11.2025

rm(list = ls())

### Set working dir ----
setwd("/home/hdu/Documents/Drosophila/")
# getwd()


### Load packages ----
library(ggplot2)
library(ggpubr)
library(ggplotify)
library(cowplot)
library(patchwork)
library(ggtree)
library(ape)

library(aplot)
options("aplot_guides" = "keep")

### Create a function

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

# phylo <- read.nexus(file = "data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre", )
# p <- ggtree(phylo)
# 
# node <- c(6, 5, 4, 3, 2, 1, 11, 10, 9, 8)
# 
# bf_up <- c()
# bm_up <- c()
# bf_down <- c()
# bm_down <- c()
# 
# hf_up <- c()
# hm_up <- c()
# hf_down <- c()
# hm_down <- c()
# 
# for (i in 1:10) {
#   body_female_up <- sum(branchshift_BF[[paste0("shift.", i, ".")]] == "up")
#   body_male_up <- sum(branchshift_BM[[paste0("shift.", i, ".")]] == "up")
#   body_female_down <- sum(branchshift_BF[[paste0("shift.", i, ".")]] == "down")
#   body_male_down <- sum(branchshift_BM[[paste0("shift.", i, ".")]] == "down")
#   
#   head_female_up <- sum(branchshift_HF[[paste0("shift.", i, ".")]] == "up")
#   head_male_up <- sum(branchshift_HM[[paste0("shift.", i, ".")]] == "up")
#   head_female_down <- sum(branchshift_HF[[paste0("shift.", i, ".")]] == "down")
#   head_male_down <- sum(branchshift_HM[[paste0("shift.", i, ".")]] == "down")
#   
#   bf_up <- c(bf_up, body_female_up)
#   bm_up <- c(bm_up, body_male_up)
#   bf_down <- c(bf_down, body_female_down)
#   bm_down <- c(bm_down, body_male_down)
#   
#   hf_up <- c(hf_up, head_female_up)
#   hm_up <- c(hm_up, head_male_up)
#   hf_down <- c(hf_down, head_female_down)
#   hm_down <- c(hm_down, head_male_down)
# }
# 
# df <- data.frame(node,
#                  bf_up, bm_up, bf_down, bm_down,
#                  hf_up, hm_up, hf_down, hm_down)
# df$bf <- paste0("+", bf_up, "/-", bf_down)
# df$bm <- paste0("+", bm_up, "/-", bm_down)
# 
# df <- merge(p$data, df, by.x = "node", by.y = "node")
# 
# p + 
#   geom_text(data = df, aes(x= (2*x - branch.length)/2, label = bf), hjust = 0, vjust = 2, color = "red", size = 6) +
#   geom_text(data = df, aes(x= (2*x - branch.length)/2, label = bm), hjust = 0, vjust = -2, color = "blue", size = 6) + 
#   geom_tiplab()


# BM_theta <- t(BM[,c("theta_root", paste0("theta.", 1:10))])
# colnames(BM_theta) <- paste0("orth", BM[,"Orth"])
# node <- c(7, 6, 5, 4, 3, 2, 1, 11, 10, 9, 8)
# BM_theta <- cbind(node, BM_theta)
# BM_theta <- merge(p$data, BM_theta, by.x = "node", by.y = "node")
# 
# BM_shift <- t(branchshift_BM[,2:11])
# colnames(BM_shift) <- paste0("orth", branchshift_BM[,"Orth"])
# BM_shift <- rbind(shift.11 = "no", BM_shift)
# # node <- c(7, 6, 5, 4, 3, 2, 1, 11, 10, 9, 8)
# BM_shift <- cbind(node, BM_shift)
# BM_shift <- merge(p$data, BM_shift, by.x = "node", by.y = "node")
# 
# bf <- sexhb == "BF"
# bm <- sexhb == "BM"
# hf <- sexhb == "HF"
# hm <- sexhb == "HM"

log_transform <- function(v) {
  sapply(v, function(x) {
    if (x == 0) {
      NA
    } else {
      log(x)
    }
  })
}

plot_jitter <- function(orthogroup_id, cat) {
  # Extract and log-transform expression values
  # Raw data
  exp_data <- read.csv2(file = "./data/Drosophila Heads and Bodies Expression/HeadsBodies_1to1_TPM.csv",
                        sep = ",")
  
  # Remove unneccessary ID columns
  exp_data <- exp_data[,-(1:10)]
  
  rownames(exp_data) <- exp_data[,1] # change rownames
  exp_data <- exp_data[,-1]
  
  samples.id <- colnames(exp_data)
  # head(samples.id)
  
  species <- substr(samples.id, start = 1, stop = 4)
  sample.list <- strsplit(samples.id, "_")
  sexhb <- matrix(unlist(sample.list), nrow = length(sample.list), byrow = T)[,2]
  
  raw_values <- as.numeric(exp_data[rownames(exp_data) == orthogroup_id, sexhb == cat])
  log_values <- log_transform(raw_values)
  
  # Combine into a dataframe
  jitter_df <- data.frame(
    sps = species[sexhb == cat],
    log_expression = log_values
  )

  theta_df <- read.csv(paste0("results/R/OUbs_v2/", cat, ".csv"))
  theta <- t(theta_df[theta_df$Orth == orthogroup_id,paste0("theta.", 1:6)])
  colnames(theta) <- "theta"
  sps <- c("Dimm", "Dsub", "Dana", "Dsuz", "Dsim", "Dmel")
  theta <- data.frame(cbind(theta, sps))
  
  jitter <- ggplot(data = jitter_df, aes(x = log_expression, y = sps, color = sps)) +
    geom_jitter(width = 0.15, size = 6, alpha = 0.7, height = 0.1, shape = 16) +
    stat_summary(
      geom = "point",
      fun = mean,
      position = position_nudge(y = 0.1),
      size = 8,
      shape = 17
    ) +
    geom_point(data = theta, aes(x = as.numeric(theta), y = sps), size = 5, shape = 2, stroke = 2.5, position = position_nudge(y = -0.1)) +
    scale_color_manual(values = c("#7E5072", "#AB5A74", "#E27E7E", "#EA9E79", "#E9B661", "#EB8126")) +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      # panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
      axis.text.y = element_blank(),
      axis.title.y = element_blank(),
      axis.line.x = element_line(color = "black", linewidth = 0.8),
      axis.text.x = element_text(size = 20),
      axis.title.x = element_text(size = 24, face = "bold"),
      legend.position = "none"
    )
}


plot_theta <- function(orthogroup_id, cat) {
  
  # read the tree
  phylo <- read.nexus(file = "data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre")
  p <- ggtree(phylo)
  
    # read summary file
  theta_df <- read.csv(paste0("results/R/OUbs_v2/", cat, ".csv"))
  shift_df <- read.csv(paste0("results/R/OUbs_v2/branchshift_", cat, ".csv"))
  
  # theta
  theta <- t(theta_df[theta_df$Orth == orthogroup_id,paste0("theta.", 1:10)])
  colnames(theta) <- "theta"
  node <- c(6, 5, 4, 3, 2, 1, 11, 10, 9, 8)
  theta <- data.frame(cbind(node, theta))
  # theta <- merge(p$data, theta, by.x = "node", by.y = "node")
  
  
  shift <- t(shift_df[shift_df$Orth == orthogroup_id,2:10])
  colnames(shift) <- "shift"
  # shift <- rbind(shift.11 = "no", shift)
  node <- c(5, 4, 3, 2, 1, 11, 10, 9, 8)
  shift <- cbind(node, shift)
  shift <- merge(p$data, shift, by.x = "node", by.y = "node")

  
  orth_name <- sym(paste0("orth", orthogroup_id))
  
  # Make the jitter plot
  p <- p %<+% theta + geom_tree(aes(color=theta), size = 2.5) +
    scale_color_continuous(limits = c(min(theta$theta), max(theta$theta))) +
    geom_tiplab(size = 9, angle = 270, vjust = - 0.5, hjust = 0.5) +
    geom_point(
      data = shift,
      aes(x = branch - branch.length / 2, y = y, shape = shift, fill = shift),
      size = 8
    ) +
    scale_shape_manual(values = c("no" = NA, "up1" = 24, "down1" = 25, "up2" = 24, "down2" = 24)) +
    scale_fill_manual(values = c("up2" = "green", "down2" = "red", "up1" = "#D7F6D575", "down1" = "#F6D3D375" )) +
    guides(shape = "none", fill = "none") +
    theme(legend.position = c(0.15, 0.85),
          legend.text = element_text(size = 20),
          legend.title = element_text(size = 22), 
          legend.key.size = unit(1.2, "cm")) 
  
}

for (orth in c(10058, 10082, 10138)) { # intersect(intersect(branchshift_BF$Orth, branchshift_BM$Orth), intersect(branchshift_HF$Orth, branchshift_HM$Orth))[1:20]
  jitter_BM <- plot_jitter(orth, "BM")
  jitter_BF <- plot_jitter(orth, "BF")
  jitter_HM <- plot_jitter(orth, "HM")
  jitter_HF <- plot_jitter(orth, "HF")
  
  theta_BM <- plot_theta(orth, "BM")
  theta_BF <- plot_theta(orth, "BF")
  theta_HM <- plot_theta(orth, "HM")
  theta_HF <- plot_theta(orth, "HF")
  
  range <- c(
      ggplot_build(jitter_BM)$layout$panel_scales_x[[1]]$range$range,
      ggplot_build(jitter_BF)$layout$panel_scales_x[[1]]$range$range,
      ggplot_build(jitter_HM)$layout$panel_scales_x[[1]]$range$range,
      ggplot_build(jitter_HF)$layout$panel_scales_x[[1]]$range$range,
      theta_BM$scales$scales[[2]]$limits,
      theta_BF$scales$scales[[2]]$limits,
      theta_HM$scales$scales[[2]]$limits,
      theta_HF$scales$scales[[2]]$limits
    )
  
  jitter_BM <- jitter_BM + scale_x_continuous(limits = c(min(range), max(range)))
  jitter_BF <- jitter_BF + scale_x_continuous(limits = c(min(range), max(range)))
  jitter_HM <- jitter_HM + scale_x_continuous(limits = c(min(range), max(range)))
  jitter_HF <- jitter_HF + scale_x_continuous(limits = c(min(range), max(range)))
  
  theta_BM <- theta_BM  + scale_color_gradient2(low = "#E8EC83", mid = "#59DDD1", high = "#142588", 
                                              limits = c(min(range), max(range)),
                                              midpoint = mean(c(min(range), max(range))),
                                              name = "log_expression")
  theta_BF <- theta_BF  + scale_color_gradient2(low = "#E8EC83", mid = "#59DDD1", high = "#142588", 
                                                limits = c(min(range), max(range)),
                                                midpoint = mean(c(min(range), max(range))),
                                                name = "log_expression")
  theta_HM <- theta_HM  + scale_color_gradient2(low = "#E8EC83", mid = "#59DDD1", high = "#142588", 
                                                limits = c(min(range), max(range)),
                                                midpoint = mean(c(min(range), max(range))),
                                                name = "log_expression")
  theta_HF <- theta_HF  + scale_color_gradient2(low = "#E8EC83", mid = "#59DDD1", high = "#142588", 
                                                limits = c(min(range), max(range)),
                                                midpoint = mean(c(min(range), max(range))),
                                                name = "log_expression")
  
  BM <- as.ggplot(jitter_BM %>% insert_left(theta_BM))
  BF <- as.ggplot(jitter_BF %>% insert_left(theta_BF))
  HM <- as.ggplot(jitter_HM %>% insert_left(theta_HM))
  HF <- as.ggplot(jitter_HF %>% insert_left(theta_HF))
  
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
    plot_spacer() + Male + Female + Body + BM + BF + Head + HM + HF +
    plot_layout(widths = c(1,10,10), heights = c(1,10,10))
  
  filepath <- paste0("results/Rplot/OUbs_v2/orth_", orth, "_v2.pdf")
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


plot_shift_euler <- function(df_female, df_male, seed = 9) {
  set.seed(9)
  
  # Extract sets based on shift direction
  up_female <- df_female$Orth[df_female$shift == "up"]
  down_female <- df_female$Orth[df_female$shift == "down"]
  up_male <- df_male$Orth[df_male$shift == "up"]
  down_male <- df_male$Orth[df_male$shift == "down"]
  
  sets <- list(
    Upshift_Female = up_female,
    Downshift_Female = down_female,
    Upshift_Male = up_male,
    Downshift_Male = down_male
  )
  
  # Generate Euler fit
  fit <- euler(sets)
  
  # Plot
  plot(fit,
       quantities = list(type = "counts"),
       fills = list(fill = c("skyblue", "pink", "lightgreen", "orange"), alpha = 0.6),
       labels = list(font = 2))
  
  # return(fit)
}



plot_tree_euler_combo <- function(node_num, euler_plot) {
  phylo <- read.nexus(file = "data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre", )
  phylo$edge.length <- phylo$edge.length / 10
  p <- ggtree(phylo) + coord_flip() + scale_x_reverse()
  grouped_tree <- groupClade(p, .node = node_num)
  
  # Tree plot
  tree_plot <- grouped_tree +
    aes(color = group) +
    geom_tiplab(offset = -0.2, hjust = 0.15) +
    scale_color_manual(values = c("1" = "blue", "0" = "black")) +
    theme(legend.position = "none",
          plot.margin = margin(5, 30, 5, 5))
  
  # Combine tree and Euler diagram
  combined_plot <- plot_grid(tree_plot, euler_plot, ncol = 2, rel_widths =  c(1, 1.5))
  return(combined_plot)
}



euler_branches <- Map(plot_shift_euler, bf_list, bm_list)

branch_numbers <- c(6, 5, 4, 3, 2, 1, 11, 10, 9, 8)

euler_plots <- Map(plot_tree_euler_combo, branch_numbers, euler_branches)

body_euler <- annotate_figure(
  ggarrange(plotlist = euler_plots, ncol = 3, nrow = 4, widths = c(1.5, 1.5)),
  bottom = text_grob("Body", face = "bold", size = 16)
)


ggsave("./results/Rplot/branchshifts/body_euler.png", body_euler, width = 27, height = 20, bg = "white")

euler_branches <- Map(plot_shift_euler, hf_list, hm_list)

euler_plots <- Map(plot_tree_euler_combo, branch_numbers, euler_branches)

head_euler <- annotate_figure(
  ggarrange(plotlist = euler_plots, ncol = 3, nrow = 4, widths = c(1.5, 1.5)),
  bottom = text_grob("Body", face = "bold", size = 16)
)

ggsave("./results/Rplot/branchshifts/head_euler.png", head_euler, width = 27, height = 20, bg = "white")


euler_branches_filtered <- Map(plot_shift_euler, bf_filtered, bm_filtered)
euler_plots_filtered <- Map(plot_tree_euler_combo, branch_numbers, euler_branches_filtered)
body_euler_filtered <- annotate_figure(
  ggarrange(plotlist = euler_plots_filtered, ncol = 3, nrow = 4, widths = c(1.5, 1.5)),
  bottom = text_grob("Body", face = "bold", size = 16)
)
ggsave("./results/Rplot/branchshifts/body_euler_filtered.png", body_euler_filtered, width = 27, height = 20, bg = "white")

euler_branches_filtered <- Map(plot_shift_euler, hf_filtered, hm_filtered)
euler_plots_filtered <- Map(plot_tree_euler_combo, branch_numbers, euler_branches_filtered)
head_euler_filtered <- annotate_figure(
  ggarrange(plotlist = euler_plots_filtered, ncol = 3, nrow = 4, widths = c(1.5, 1.5)),
  bottom = text_grob("Head", face = "bold", size = 16)
)
ggsave("./results/Rplot/branchshifts/head_euler_filtered.png", head_euler_filtered, width = 27, height = 20, bg = "white")

