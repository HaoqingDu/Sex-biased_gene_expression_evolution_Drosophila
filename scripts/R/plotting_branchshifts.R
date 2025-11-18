# Plottting branchshift analysis
# Author Hdu
# Latest update 25.07.2025


### Set working dir ----
setwd("/home/hdu/Documents/Drosophila/")
# getwd()


### Load packages ----
library(ggplot2)
library(ggpubr)
library(cowplot)

library(ggtree)
library(ape)

### Create a function

process_shift_data <- function(df) {
  df <- na.omit(df)
  df$shift_prob_BF <- df$shift_prob / (1 - df$shift_prob)
  df$shift <- "no"
  df$shift[df$shift_prob_BF > 3.2 | is.infinite(df$shift_prob_BF)] <- "yes"
  
  df$upshift_prob_BF <- df$upshift_prob / (1 - df$upshift_prob) / # posterior
    ( 0.25 / (1 - 0.25) ) # prior
  df$downshift_prob_BF <- df$downshift_prob / (1 - df$downshift_prob) / # posterior
    ( 0.25 / (1 - 0.25) ) # prior
  
  df$direction <- "nc"
  df$direction[df$upshift_prob_BF > 3.2 ] <- "up"
  df$direction[df$downshift_prob_BF > 3.2 ] <- "down"
  
  df <- df[, c("Orth", "shift", "direction")]
  return(df)
}




### Load data ----

read_and_process <- function(group, n) {
  files <- paste0("results/R/OUbs/OU_multisamples_branchshits_", group, "_", 1:n, ".csv")
  data_list <- lapply(files, function(file) {
    df <- read.csv(file)
    process_shift_data(df)
  })
  names(data_list) <- paste0(group, 1:n)
  return(data_list)
}

# Process all groups
bf_list <- read_and_process("BF", 10)
bm_list <- read_and_process("BM", 10)
hf_list <- read_and_process("HF", 10)
hm_list <- read_and_process("HM", 10)

### Filtering ----
# Filter orthologs
filter_BF <- read.table(file = "results/R/filter_list/filtered_BF.txt")
filter_BM <- read.table(file = "results/R/filter_list/filtered_BM.txt")
filter_HF <- read.table(file = "results/R/filter_list/filtered_HF.txt")
filter_HM <- read.table(file = "results/R/filter_list/filtered_HM.txt")

bf_filtered <- bf_list

for ( name in names(bf_filtered)) {
  # bf_filtered[[vec]] <- vec[vec$Orth %in% filter_BF[,1],]
  bf_filtered[[name]] <- bf_filtered[[name]][bf_filtered[[name]]$Orth %in% filter_BF[,1],]
}

bm_filtered <- bm_list

for ( name in names(bm_filtered)) {
  bm_filtered[[name]] <- bm_filtered[[name]][bm_filtered[[name]]$Orth %in% filter_BM[,1],]
}

hf_filtered <- hf_list

for ( name in names(hf_filtered)) {
  hf_filtered[[name]] <- hf_filtered[[name]][hf_filtered[[name]]$Orth %in% filter_HF[,1],]
}

hm_filtered <- hm_list

for ( name in names(hm_filtered)) {
  hm_filtered[[name]] <- hm_filtered[[name]][hm_filtered[[name]]$Orth %in% filter_HM[,1],]
}

# Filter based on Expressed Genes by DESeq2

filter_B <- read.table(file = "results/R/filter_list/ExpGene_B.txt")
filter_H <- read.table(file = "results/R/filter_list/ExpGene_H.txt")

bf_filtered_expgen <- bf_list

for ( name in names(bf_filtered_expgen)) {
  # bf_filtered[[vec]] <- vec[vec$Orth %in% filter_BF[,1],]
  bf_filtered_expgen[[name]] <- bf_filtered_expgen[[name]][bf_filtered_expgen[[name]]$Orth %in% filter_B[,1],]
}

bm_filtered_expgen <- bm_list

for ( name in names(bm_filtered_expgen)) {
  bm_filtered_expgen[[name]] <- bm_filtered_expgen[[name]][bm_filtered_expgen[[name]]$Orth %in% filter_B[,1],]
}

hf_filtered_expgen <- hf_list

for ( name in names(hf_filtered_expgen)) {
  hf_filtered_expgen[[name]] <- hf_filtered_expgen[[name]][hf_filtered_expgen[[name]]$Orth %in% filter_H[,1],]
}

hm_filtered_expgen <- hm_list

for ( name in names(hm_filtered_expgen)) {
  hm_filtered_expgen[[name]] <- hm_filtered_expgen[[name]][hm_filtered_expgen[[name]]$Orth %in% filter_H[,1],]
}

### Plotting ----

# plot_tree_with_shifts <- function(df, node_num, tree_file = "data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre") {
#   # Count up/down shifts
#   shift_counts <- table(df$shift[df$shift != "no"])
#   up_count <- ifelse("up" %in% names(shift_counts), shift_counts["up"], 0)
#   down_count <- ifelse("down" %in% names(shift_counts), shift_counts["down"], 0)
#   
#   # Read tree and group clade
#   tree <- read.nexus(file = tree_file)
#   p <- ggtree(tree)
#   grouped_tree <- groupClade(p, .node = node_num)
#   
#   # Get x/y for the node
#   node_coords <- grouped_tree$data[grouped_tree$data$node == node_num, ]
#   parent <- grouped_tree$data$parent[grouped_tree$data$node == node_num]
#   parent_coords <- grouped_tree$data[grouped_tree$data$node == parent, ]
#   
#   y = node_coords$y
#   x = (node_coords$x + parent_coords$x) / 2
#   
#   # Plot
#   grouped_tree +
#     aes(color = group) +
#     geom_tiplab() +
#     scale_color_manual(values = c("1" = "blue", "0" = "black")) +
#     annotate("text", x = x, y = y + 0.2,
#              label = up_count, size = 5, color = "#00883A") +
#     annotate("text", x = x, y = y - 0.2,
#              label = down_count, size = 5, color = "red") +
#     theme(legend.position = "none")
# }
# 
# fig_bf1 <- plot_tree_with_shifts(bf1, 6)
# 
# fig_bf2 <- plot_tree_with_shifts(bf2, 5)
# 
# fig_bf3 <- plot_tree_with_shifts(bf3, 4)
# 
# fig_bf4 <- plot_tree_with_shifts(bf4, 3)
# 
# fig_bf5 <- plot_tree_with_shifts(bf5, 2)
# 
# fig_bf6 <- plot_tree_with_shifts(bf6, 1)
# 
# fig_bf7 <- plot_tree_with_shifts(bf7, 11)
# 
# fig_bf8 <- plot_tree_with_shifts(bf8, 10)
# 
# fig_bf9 <- plot_tree_with_shifts(bf9, 9)
# 
# fig_bf10 <- plot_tree_with_shifts(bf10, 8)
# 
# bodyfemale <- annotate_figure(
#   ggarrange(
#     fig_bf1, fig_bf2, fig_bf3, fig_bf4, fig_bf5,
#     fig_bf6, fig_bf7, fig_bf8, fig_bf9, fig_bf10,
#     ncol = 2, nrow = 5,
#     widths = c(1.5, 1.5)
#   ),
#   bottom =  text_grob("Body Female", face = "bold", size = 16)
# )
# 
# ggsave("./results/Rplot/branchshifts/bofyfemale.pdf", bodyfemale, width = 20, height = 20)
# 
# 
# fig_bm1 <- plot_tree_with_shifts(bm1, 6)
# 
# fig_bm2 <- plot_tree_with_shifts(bm2, 5)
# 
# fig_bm3 <- plot_tree_with_shifts(bm3, 4)
# 
# fig_bm4 <- plot_tree_with_shifts(bm4, 3)
# 
# fig_bm5 <- plot_tree_with_shifts(bm5, 2)
# 
# fig_bm6 <- plot_tree_with_shifts(bm6, 1)
# 
# fig_bm7 <- plot_tree_with_shifts(bm7, 11)
# 
# fig_bm8 <- plot_tree_with_shifts(bm8, 10)
# 
# fig_bm9 <- plot_tree_with_shifts(bm9, 9)
# 
# fig_bm10 <- plot_tree_with_shifts(bm10, 8)
# 
# bodymale <- annotate_figure(
#   ggarrange(
#     fig_bm1, fig_bm2, fig_bm3, fig_bm4, fig_bm5,
#     fig_bm6, fig_bm7, fig_bm8, fig_bm9, fig_bm10,
#     ncol = 2, nrow = 5,
#     widths = c(1.5, 1.5)
#   ),
#   bottom =  text_grob("Body Male", face = "bold", size = 16)
# )
# 
# ggsave("./results/Rplot/branchshifts/bofymale.pdf", bodymale, width = 20, height = 20)
# 
# 
# plot_tree_with_overlap_shifts <- function(df_female, df_male, node_num, tree_file = "data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre") {
#   # Calculate overlap and unique counts
#   overlap_up <- length(intersect(df_female$Orth[df_female$shift == "up"], 
#                               df_male$Orth[df_male$shift == "up"]))
#   female_up <- sum(df_female$shift == "up") - overlap_up
#   male_up <- sum(df_male$shift == "up") - overlap_up
#   
#   overlap_down <- length(intersect(df_female$Orth[df_female$shift == "down"], 
#                                  df_male$Orth[df_male$shift == "down"]))
#   female_down <- sum(df_female$shift == "down") - overlap_down
#   male_down <- sum(df_male$shift == "down") - overlap_down
#   
#   # Read and group tree
#   tree <- read.nexus(file = tree_file)
#   p <- ggtree(tree)
#   grouped_tree <- groupClade(p, .node = node_num)
#   
#   # Get node coordinates
#   node_coords <- grouped_tree$data[grouped_tree$data$node == node_num, ]
#   parent <- grouped_tree$data$parent[grouped_tree$data$node == node_num]
#   parent_coords <- grouped_tree$data[grouped_tree$data$node == parent, ]
#   
#   y <- node_coords$y
#   x <- (node_coords$x + parent_coords$x) / 2
#   
#   # Plot with label
#   grouped_tree +
#     aes(color = group) +
#     geom_tiplab() +
#     scale_color_manual(values = c("1" = "blue", "0" = "black")) +
#     annotate("text", x = x, y = y + 0.2, 
#              label = paste0("F:", female_up, "  F&M:", overlap_up, "  M:", male_up), 
#              size = 3, color = "#00883A") +
#     annotate("text", x = x, y = y - 0.2, 
#              label = paste0("F:", female_down, "  F&M:", overlap_down, "  M:", male_down), 
#              size = 3, color = "red") +
#     theme(legend.position = "none",
#           plot.margin = margin(5, 30, 5, 5))
# }
# 
# branch1 <- plot_tree_with_overlap_shifts(bf1, bm1, 6)
# 
# branch2 <- plot_tree_with_overlap_shifts(bf2, bm2, 5)
# 
# branch3 <- plot_tree_with_overlap_shifts(bf3, bm3, 4)
# 
# branch4 <- plot_tree_with_overlap_shifts(bf4, bm4, 3)
# 
# branch5 <- plot_tree_with_overlap_shifts(bf5, bm5, 2)
# 
# branch6 <- plot_tree_with_overlap_shifts(bf6, bm6, 1)
# 
# branch7 <- plot_tree_with_overlap_shifts(bf7, bm7, 11)
# 
# branch8 <- plot_tree_with_overlap_shifts(bf8, bm8, 10)
# 
# branch9 <- plot_tree_with_overlap_shifts(bf9, bm9, 9)
# 
# branch10 <- plot_tree_with_overlap_shifts(bf10, bm10, 8)
# 
# 
# body <- annotate_figure(
#   ggarrange(
#     branch1, branch2, branch3, branch4, branch5,
#     branch6, branch7, branch8, branch9, branch10,
#     ncol = 4, nrow = 3,
#     widths = c(1.5, 1.5)
#   ),
#   bottom =  text_grob("Body", face = "bold", size = 16)
# )
# 
# ggsave("./results/Rplot/branchshifts/body_slides.png", body, width = 30, height = 20)
# 
# 
# plot_tree_with_opposite_shifts <- function(df_female, df_male, node_num, tree_file = "data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre") {
#   # Calculate overlap and unique counts
#   overlap1 <- length(intersect(df_female$Orth[df_female$shift == "up"], 
#                                  df_male$Orth[df_male$shift == "down"]))
#   # female1 <- sum(df_female$shift == "up") - overlap1
#   # male1 <- sum(df_male$shift == "down") - overlap1
#   
#   overlap2 <- length(intersect(df_female$Orth[df_female$shift == "down"], 
#                                    df_male$Orth[df_male$shift == "up"]))
#   # female2 <- sum(df_female$shift == "down") - overlap2
#   # male2 <- sum(df_male$shift == "up") - overlap2
#   
#   # Read and group tree
#   tree <- read.nexus(file = tree_file)
#   p <- ggtree(tree)
#   grouped_tree <- groupClade(p, .node = node_num)
#   
#   # Get node coordinates
#   node_coords <- grouped_tree$data[grouped_tree$data$node == node_num, ]
#   parent <- grouped_tree$data$parent[grouped_tree$data$node == node_num]
#   parent_coords <- grouped_tree$data[grouped_tree$data$node == parent, ]
#   
#   y <- node_coords$y
#   x <- (node_coords$x + parent_coords$x) / 2
#   
#   # Plot with label
#   grouped_tree +
#     aes(color = group) +
#     geom_tiplab() +
#     scale_color_manual(values = c("1" = "blue", "0" = "black")) +
#     annotate("text", x = x, y = y + 0.2, 
#              label = overlap1, 
#              size = 5, color = "#E69F00") +
#     annotate("text", x = x, y = y - 0.2, 
#              label = overlap2, 
#              size = 5, color = "#009E73") +
#     theme(legend.position = "none",
#           plot.margin = margin(5, 30, 5, 5))
# }
# 
# branch1 <- plot_tree_with_opposite_shifts(bf1, bm1, 6)
# 
# branch2 <- plot_tree_with_opposite_shifts(bf2, bm2, 5)
# 
# branch3 <- plot_tree_with_opposite_shifts(bf3, bm3, 4)
# 
# branch4 <- plot_tree_with_opposite_shifts(bf4, bm4, 3)
# 
# branch5 <- plot_tree_with_opposite_shifts(bf5, bm5, 2)
# 
# branch6 <- plot_tree_with_opposite_shifts(bf6, bm6, 1)
# 
# branch7 <- plot_tree_with_opposite_shifts(bf7, bm7, 11)
# 
# branch8 <- plot_tree_with_opposite_shifts(bf8, bm8, 10)
# 
# branch9 <- plot_tree_with_opposite_shifts(bf9, bm9, 9)
# 
# branch10 <- plot_tree_with_opposite_shifts(bf10, bm10, 8)
# 
# 
# body_opposite <- annotate_figure(
#   ggarrange(
#     branch1, branch2, branch3, branch4, branch5,
#     branch6, branch7, branch8, branch9, branch10,
#     ncol = 2, nrow = 5,
#     widths = c(1.5, 1.5)
#   ),
#   bottom =  text_grob("Body", face = "bold", size = 16)
# )
# 
# ggsave("./results/Rplot/branchshifts/bofy_opposite.pdf", body_opposite, width = 20, height = 20)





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


### Save Orth lists ----

sps_branch <- data.frame(
  sps = c("Dimm", "Dsub", "Dana", "Dsuz", "Dsim", "Dmel", "Dsim + Dmel",
          "Dsuz + Dsim + Dmel", "Dana + Dsuz + Dsim + Dmel",
          "Dsub + Dana + Dsuz + Dsim + Dmel"),
  branch = 1:10
)

# readable list for all shifts

allshiftlist <- function(bf, bm, hf, hm) {
  
  shift_list <- data.frame(
    Orth = c(),
    # shift = c(),
    direction = c(),
    Branch = c(),
    Sex = c(),
    Species = c(),
    Body = c()
  )
  
  for (i in 1:10) {
    df <- bf[[i]]
    
    # df <- df[df$shift == "yes" | df$direction != "nc",]
    df <- df[df$direction != "nc",c("Orth", "direction")]
    
    df$Branch <- rep(i, nrow(df))
    df$Sex <- rep("F", nrow(df))
    df$Species <- rep(sps_branch$sps[i], nrow(df))
    df$Body <- rep("Body", nrow(df))
    
    shift_list <- rbind(shift_list, df)
  }
  
  for (i in 1:10) {
    df <- bm[[i]]
    
    # df <- df[df$shift == "yes" | df$direction != "nc",]
    df <- df[df$direction != "nc",c("Orth", "direction")]
    
    df$Branch <- rep(i, nrow(df))
    df$Sex <- rep("M", nrow(df))
    df$Species <- rep(sps_branch$sps[i], nrow(df))
    df$Body <- rep("Body", nrow(df))
    
    shift_list <- rbind(shift_list, df)
  }
  
  for (i in 1:10) {
    df <- hf[[i]]
    
    # df <- df[df$shift == "yes" | df$direction != "nc",]
    df <- df[df$direction != "nc",c("Orth", "direction")]
    
    df$Branch <- rep(i, nrow(df))
    df$Sex <- rep("F", nrow(df))
    df$Species <- rep(sps_branch$sps[i], nrow(df))
    df$Body <- rep("Head", nrow(df))
    
    shift_list <- rbind(shift_list, df)
  }
  
  for (i in 1:10) {
    df <- hm[[i]]
    
    # df <- df[df$shift == "yes" | df$direction != "nc",]
    df <- df[df$direction != "nc",c("Orth", "direction")]
    
    df$Branch <- rep(i, nrow(df))
    df$Sex <- rep("M", nrow(df))
    df$Species <- rep(sps_branch$sps[i], nrow(df))
    df$Body <- rep("Head", nrow(df))
    
    shift_list <- rbind(shift_list, df)
  }
  
  return(shift_list)
  
}

shift_list <- allshiftlist(bf_list, bm_list, hf_list, hm_list)
write.csv(shift_list, "results/R/OUbs/branchshifts_full.csv", row.names = FALSE)

shift_filtered <- allshiftlist(bf_filtered, bm_filtered, hf_filtered, hm_filtered)
write.csv(shift_filtered, "results/R/OUbs/branchshifts_full_filtered.csv", row.names = FALSE)

shift_filtered_expgen <- allshiftlist(bf_filtered_expgen, bm_filtered_expgen, hf_filtered_expgen, hm_filtered_expgen)
write.csv(shift_filtered, "results/R/OUbs/branchshifts_full_filtered_expgen.csv", row.names = FALSE)

# overlap list

overlaplist <- function(bf.list, bm.list, hf.list, hm.list,
                        body.listfile, 
                        head.listfile,
                        overlap.listfile) {
branch_indices <- 1:10

overlap_body <- lapply(branch_indices, function(i) {
  bf <- bf.list[[i]]
  bm <- bm.list[[i]]
  list(
    Orth = list(
      intersect(bf$Orth[bf$direction == "up"],   bm$Orth[bm$direction == "up"]),
      intersect(bf$Orth[bf$direction == "up"],   bm$Orth[bm$direction == "down"]),
      intersect(bf$Orth[bf$direction == "down"], bm$Orth[bm$direction == "up"]),
      intersect(bf$Orth[bf$direction == "down"], bm$Orth[bm$direction == "down"])
    ),
    Label = paste0("bf", i, c("ubm", "ubm", "dbm", "dbm"), i, c("u", "d", "u", "d"))
  )
})

overlap_body <- setNames(
  unlist(lapply(overlap_body, `[[`, "Orth"), recursive = FALSE),
  unlist(lapply(overlap_body, `[[`, "Label"))
)

overlap_body_df <- stack(overlap_body)

colnames(overlap_body_df) <- c("Orth", "shift")

write.csv(overlap_body_df, body.listfile, row.names = FALSE)

# Head

overlap_head <- lapply(branch_indices, function(i) {
  hf <- hf_list[[i]]
  hm <- hm_list[[i]]
  list(
    Orth = list(
      intersect(hf$Orth[hf$direction == "up"],   hm$Orth[hm$direction == "up"]),
      intersect(hf$Orth[hf$direction == "up"],   hm$Orth[hm$direction == "down"]),
      intersect(hf$Orth[hf$direction == "down"], hm$Orth[hm$direction == "up"]),
      intersect(hf$Orth[hf$direction == "down"], hm$Orth[hm$direction == "down"])
    ),
    Label = paste0("hf", i, c("uhm", "uhm", "dhm", "dhm"), i, c("u", "d", "u", "d"))
  )
})

overlap_head <- setNames(
  unlist(lapply(overlap_head, `[[`, "Orth"), recursive = FALSE),
  unlist(lapply(overlap_head, `[[`, "Label"))
)


overlap_head_df <- stack(overlap_head)
colnames(overlap_head_df) <- c("Orth", "shift")

write.csv(overlap_head_df, head.listfile, row.names = FALSE)

# READABLE LIST
overlap_list <- data.frame(
  Orth = c(),
  Branch = c(),
  Female = c(),
  Male = c(),
  Species = c(),
  Body = c()
)

for (i in 1:10) {
  label_body = paste0("bf", i, c("ubm", "ubm", "dbm", "dbm"), i, c("u", "d", "u", "d"))
  label_head = paste0("hf", i, c("uhm", "uhm", "dhm", "dhm"), i, c("u", "d", "u", "d"))
  
  orth1 <- overlap_body[[label_body[1]]]
  orth2 <- overlap_body[[label_body[2]]]
  orth3 <- overlap_body[[label_body[3]]]
  orth4 <- overlap_body[[label_body[4]]]
  
  df1 <- data.frame(
    Orth = c(orth1, orth2, orth3, orth4),
    Branch = rep(i, length(orth1) + length(orth2) + length(orth3) + length(orth4)),
    Female = c(rep("Up", length(orth1) + length(orth2)), 
               rep("Down", length(orth3) + length(orth4))),
    Male = c(rep("Up", length(orth1)), rep("Down", length(orth2)),
             rep("Up", length(orth3)), rep("Down", length(orth4))),
    Species = rep(sps_branch$sps[i], 
                  length(orth1) + length(orth2) + length(orth3) + length(orth4)),
    Body = rep("Body", 
               length(orth1) + length(orth2) + length(orth3) + length(orth4)) 
  )
  
  
  orth5 <- overlap_head[[label_head[1]]]
  orth6 <- overlap_head[[label_head[2]]]
  orth7 <- overlap_head[[label_head[3]]]
  orth8 <- overlap_head[[label_head[4]]]
  
  df2 <- data.frame(
    Orth = c(orth5, orth6, orth7, orth8),
    Branch = rep(i, length(orth5) + length(orth6) + length(orth7) + length(orth8)),
    Female = c(rep("Up", length(orth5) + length(orth6)), 
               rep("Down", length(orth7) + length(orth8))),
    Male = c(rep("Up", length(orth5)), rep("Down", length(orth6)),
             rep("Up", length(orth7)), rep("Down", length(orth8))),
    Species = rep(sps_branch$sps[i], 
                  length(orth5) + length(orth6) + length(orth7) + length(orth8)),
    Body = rep("Head", 
               length(orth5) + length(orth6) + length(orth7) + length(orth8)) 
    
  )
  
  overlap_list <- rbind(overlap_list, df1, df2)
}

write.csv(overlap_list, overlap.listfile, row.names = FALSE)

}

overlaplist(bf_list, bm_list, hf_list, hm_list,
            body.listfile = "results/R/OUbs/branchshifts_body.csv",
            head.listfile = "results/R/OUbs/branchshifts_head.csv",
            overlap.listfile = "results/R/OUbs/branchshifts_overlap.csv")

overlaplist(bf_filtered, bm_filtered, hf_filtered, hm_filtered,
            body.listfile = "results/R/OUbs/branchshifts_body_filtered.csv",
            head.listfile = "results/R/OUbs/branchshifts_head_filtered.csv",
            overlap.listfile = "results/R/OUbs/branchshifts_overlap_filtered.csv")

overlaplist(bf_filtered_expgen, bm_filtered_expgen, hf_filtered_expgen, hm_filtered_expgen,
            body.listfile = "results/R/OUbs/branchshifts_body_filtered_expgen.csv",
            head.listfile = "results/R/OUbs/branchshifts_head_filtered_expgen.csv",
            overlap.listfile = "results/R/OUbs/branchshifts_overlap_filtered_expgen.csv")






 

