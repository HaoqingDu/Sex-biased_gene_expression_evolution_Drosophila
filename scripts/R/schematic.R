# Schematic figure
# Author Hdu
# Latest update 26.10.2026

setwd("Documents/Drosophila/")

library(ggtree)
library(ape)
library(ggplot2)
library(patchwork)

# library(RevGadgets)



tree <- read.nexus("data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre")

p <- ggtree(tree, size = 2) + 
  # geom_tiplab(size = 10, angle = 270, hjust = 0.5, offset = 5) + 
  theme(plot.margin = margin(0, 10, 0, 0))


OU <- function(y, sigma2, alpha, theta, dt) {
  dy <- alpha * ( theta - y ) * dt + sigma2 * rnorm(1, mean = 0, sd = dt)
  y_new <- y + dy
  return(y_new)
}

sim_ou <- function(ou1, ou2, ou3, ou4, ou5, ou6, sex) {
  sim_df <- list() # list of empty dataframes
  
  sim_df <- expand.grid(it=1:400,
                         branch=1:6,
                         value=NA) # initiate dataframe
  sim_df$value[sim_df$it == 1] <- ou1[3]
  sim_df$state <- NA
  
  # state 0: All
  for (j in 1:80) {
    sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==1 & sim_df$it==j)],
                                                                    sigma2 = ou1[1],
                                                                    alpha  = ou1[2],
                                                                    theta  = ou1[3],
                                                                    dt = 0.01)
    sim_df$value[which(sim_df$branch==2 & sim_df$it==j+1)] <-
      sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)]
    sim_df$value[which(sim_df$branch==3 & sim_df$it==j+1)] <-
      sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)]
    sim_df$value[which(sim_df$branch==4 & sim_df$it==j+1)] <-
      sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)]
    sim_df$value[which(sim_df$branch==5 & sim_df$it==j+1)] <-
      sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)]
    sim_df$value[which(sim_df$branch==6 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==6 & sim_df$it==j)],
                                                                    sigma2 = ou6[1],
                                                                    alpha  = ou6[2],
                                                                    theta  = ou6[3],
                                                                    dt = 0.01)
  }
  sim_df$state[which(sim_df$branch %in% 1:6 & sim_df$it %in% 1:80)] <- paste0(sex, "1")
  sim_df$state[which(sim_df$branch == 6 & sim_df$it %in% 1:80)] <- paste0(sex, "6")
  
  # state 0: P,(Q,R)
  for (j in 81:160) {
    sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==1 & sim_df$it==j)],
                                                                    sigma2 = ou1[1],
                                                                    alpha  = ou1[2],
                                                                    theta  = ou1[3],
                                                                    dt = 0.01)
    sim_df$value[which(sim_df$branch==2 & sim_df$it==j+1)] <- 
      sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)]
    sim_df$value[which(sim_df$branch==3 & sim_df$it==j+1)] <- 
      sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)]
    sim_df$value[which(sim_df$branch==4 & sim_df$it==j+1)] <- 
      sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)]
    sim_df$value[which(sim_df$branch==5 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==5 & sim_df$it==j)],
                                                                    sigma2 = ou5[1],
                                                                    alpha  = ou5[2],
                                                                    theta  = ou5[3],
                                                                    dt = 0.01)
    sim_df$value[which(sim_df$branch==6 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==6 & sim_df$it==j)],
                                                                    sigma2 = ou6[1],
                                                                    alpha  = ou6[2],
                                                                    theta  = ou6[3],
                                                                    dt = 0.01)
  }
  sim_df$state[which(sim_df$branch %in% 1:6 & sim_df$it %in% 81:160)] <- paste0(sex, "1")
  sim_df$state[which(sim_df$branch == 5 & sim_df$it %in% 81:160)] <- paste0(sex, "5")
  sim_df$state[which(sim_df$branch == 6 & sim_df$it %in% 81:160)] <- paste0(sex, "6")
  
  
  for (j in 161:280) {
    sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==1 & sim_df$it==j)],
                                                                    sigma2 = ou1[1],
                                                                    alpha  = ou1[2],
                                                                    theta  = ou1[3],
                                                                    dt = 0.01)
    sim_df$value[which(sim_df$branch==2 & sim_df$it==j+1)] <- 
      sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)]
    sim_df$value[which(sim_df$branch==3 & sim_df$it==j+1)] <- 
      sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)]
    sim_df$value[which(sim_df$branch==4 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==4 & sim_df$it==j)],
                                                                    sigma2 = ou4[1],
                                                                    alpha  = ou4[2],
                                                                    theta  = ou4[3],
                                                                    dt = 0.01)
    sim_df$value[which(sim_df$branch==5 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==5 & sim_df$it==j)],
                                                                    sigma2 = ou5[1],
                                                                    alpha  = ou5[2],
                                                                    theta  = ou5[3],
                                                                    dt = 0.01)
    sim_df$value[which(sim_df$branch==6 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==6 & sim_df$it==j)],
                                                                    sigma2 = ou6[1],
                                                                    alpha  = ou6[2],
                                                                    theta  = ou6[3],
                                                                    dt = 0.01)
  }
  sim_df$state[which(sim_df$branch %in% 1:6 & sim_df$it %in% 161:280)] <- paste0(sex, "1")
  sim_df$state[which(sim_df$branch == 4 & sim_df$it %in% 161:280)] <- paste0(sex, "4")
  sim_df$state[which(sim_df$branch == 5 & sim_df$it %in% 161:280)] <- paste0(sex, "5")
  sim_df$state[which(sim_df$branch == 6 & sim_df$it %in% 161:280)] <- paste0(sex, "6")
  
  for (j in 281:360) {
    sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==1 & sim_df$it==j)],
                                                                    sigma2 = ou1[1],
                                                                    alpha  = ou1[2],
                                                                    theta  = ou1[3],
                                                                    dt = 0.01)
    sim_df$value[which(sim_df$branch==2 & sim_df$it==j+1)] <- 
      sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)]
    sim_df$value[which(sim_df$branch==3 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==3 & sim_df$it==j)],
                                                                    sigma2 = ou3[1],
                                                                    alpha  = ou3[2],
                                                                    theta  = ou3[3],
                                                                    dt = 0.01)
    sim_df$value[which(sim_df$branch==4 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==4 & sim_df$it==j)],
                                                                    sigma2 = ou4[1],
                                                                    alpha  = ou4[2],
                                                                    theta  = ou4[3],
                                                                    dt = 0.01)
    sim_df$value[which(sim_df$branch==5 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==5 & sim_df$it==j)],
                                                                    sigma2 = ou5[1],
                                                                    alpha  = ou5[2],
                                                                    theta  = ou5[3],
                                                                    dt = 0.01)
    sim_df$value[which(sim_df$branch==6 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==6 & sim_df$it==j)],
                                                                    sigma2 = ou6[1],
                                                                    alpha  = ou6[2],
                                                                    theta  = ou6[3],
                                                                    dt = 0.01)
  }
  sim_df$state[which(sim_df$branch %in% 1:6 & sim_df$it %in% 281:360)] <- paste0(sex, "1")
  sim_df$state[which(sim_df$branch == 3 & sim_df$it %in% 281:360)] <- paste0(sex, "3")
  sim_df$state[which(sim_df$branch == 4 & sim_df$it %in% 281:360)] <- paste0(sex, "4")
  sim_df$state[which(sim_df$branch == 5 & sim_df$it %in% 281:360)] <- paste0(sex, "5")
  sim_df$state[which(sim_df$branch == 6 & sim_df$it %in% 281:360)] <- paste0(sex, "6")
  
  for (j in 361:400) {
    sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==1 & sim_df$it==j)],
                                                                    sigma2 = ou1[1],
                                                                    alpha  = ou1[2],
                                                                    theta  = ou1[3],
                                                                    dt = 0.01)
    sim_df$value[which(sim_df$branch==2 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==2 & sim_df$it==j)],
                                                                    sigma2 = ou2[1],
                                                                    alpha  = ou2[2],
                                                                    theta  = ou2[3],
                                                                    dt = 0.01)
    sim_df$value[which(sim_df$branch==3 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==3 & sim_df$it==j)],
                                                                    sigma2 = ou3[1],
                                                                    alpha  = ou3[2],
                                                                    theta  = ou3[3],
                                                                    dt = 0.01)
    sim_df$value[which(sim_df$branch==4 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==4 & sim_df$it==j)],
                                                                    sigma2 = ou4[1],
                                                                    alpha  = ou4[2],
                                                                    theta  = ou4[3],
                                                                    dt = 0.01)
    sim_df$value[which(sim_df$branch==5 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==5 & sim_df$it==j)],
                                                                    sigma2 = ou5[1],
                                                                    alpha  = ou5[2],
                                                                    theta  = ou5[3],
                                                                    dt = 0.01)
    sim_df$value[which(sim_df$branch==6 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==6 & sim_df$it==j)],
                                                                    sigma2 = ou6[1],
                                                                    alpha  = ou6[2],
                                                                    theta  = ou6[3],
                                                                    dt = 0.01)
  }
  sim_df$state[which(sim_df$branch == 1 & sim_df$it %in% 361:400)] <- paste0(sex, "1")
  sim_df$state[which(sim_df$branch == 2 & sim_df$it %in% 361:400)] <- paste0(sex, "2")
  sim_df$state[which(sim_df$branch == 3 & sim_df$it %in% 361:400)] <- paste0(sex, "3")
  sim_df$state[which(sim_df$branch == 4 & sim_df$it %in% 361:400)] <- paste0(sex, "4")
  sim_df$state[which(sim_df$branch == 5 & sim_df$it %in% 361:400)] <- paste0(sex, "5")
  sim_df$state[which(sim_df$branch == 6 & sim_df$it %in% 361:400)] <- paste0(sex, "6")
  
  return(sim_df)
}

### conserved unbiased optima
# sigma2, alpha, theta
paras_f <- c(1, 1, 1)
paras_m <- c(1, 1, 1)

sim_ou_f1 <- sim_ou(paras_f, paras_f, paras_f, paras_f, paras_f, paras_f, "F")
sim_ou_m1 <- sim_ou(paras_m, paras_m, paras_m, paras_m, paras_m, paras_m, "M")
# write.csv(sim_ou_f1, "results/R/schematic/sim_ou_f1.csv", row.names = F)
# write.csv(sim_ou_m1, "results/R/schematic/sim_ou_m1.csv", row.names = F)

plot_dummy1 <- ggplot() # initiate plot object
plot_dummy1 <- plot_dummy1 +
  geom_line(data=sim_ou_f1, aes(x=it,y=value, group = branch), color = "#CC4D42", alpha = 1, linewidth = 1.2) +
  geom_line(data=sim_ou_m1, aes(x=it,y=value, group = branch), color = "#6AB7B4", alpha = 1, linewidth = 1.2) +
  geom_hline(yintercept = c(paras_f[3], paras_m[3]), color = "grey", linewidth = 2, linetype = "dotted") +
  scale_x_continuous(limits = c(0, 420), expand = c(0, 0)) +
  scale_y_continuous(limits = c(min(paras_f[3], paras_m[3]) - 0.4, max(paras_f[3], paras_m[3]) + 0.4)) +
  labs(x = "Time", y = "Expression", title = "Conserved unbiased expression") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 18),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 24, face = "bold"),
    panel.grid =  element_blank()
  )
plot_dummy1

### Conserved biased optima
# sigma2, alpha, theta
paras_f <- c(1, 1, 1)
paras_m <- c(1, 1, 0.8)

# sim_ou_f2 <- sim_ou(paras_f, paras_f, paras_f, paras_f, paras_f, paras_f, "F")
sim_ou_f2 <- read.csv("results/R/schematic/sim_ou_f1.csv", header = T, sep = ",")
sim_ou_m2 <- sim_ou(paras_m, paras_m, paras_m, paras_m, paras_m, paras_m, "M")
# write.csv(sim_ou_m2, "results/R/schematic/sim_ou_m2.csv", row.names = F)

plot_dummy2 <- ggplot() # initiate plot object
plot_dummy2 <- plot_dummy2 +
  geom_line(data=sim_ou_f2, aes(x=it,y=value, group = branch), color = "#CC4D42", alpha = 1, linewidth = 1.2) +
  geom_line(data=sim_ou_m2, aes(x=it,y=value, group = branch), color = "#6AB7B4", alpha = 1, linewidth = 1.2) +
  geom_hline(yintercept = c(paras_f[3], paras_m[3]), color = "grey", linewidth = 2, linetype = "dotted") +
  scale_x_continuous(limits = c(0, 420), expand = c(0, 0)) +
  scale_y_continuous(limits = c(min(paras_f[3], paras_m[3]) - 0.4, max(paras_f[3], paras_m[3]) + 0.4)) +
  labs(x = "Time", y = "Expression", title = "Conserved sex-biased expression") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 18),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 24, face = "bold"),
    panel.grid =  element_blank()
  )
plot_dummy2

### Concordant shift, unbiased
paras_f <- c(1, 1, 1)
paras_m <- c(1, 1, 1)

paras_f_shift <- c(1, 1, 1.3)
paras_m_shift <- c(1, 1, 1.3)

sim_ou_f3 <- sim_ou(paras_f, paras_f, paras_f, paras_f_shift, paras_f, paras_f, "F")
sim_ou_m3 <- sim_ou(paras_m, paras_m, paras_m, paras_m_shift, paras_m, paras_m, "M")
# write.csv(sim_ou_f3, "results/R/schematic/sim_ou_f3.csv", row.names = F)
# write.csv(sim_ou_m3, "results/R/schematic/sim_ou_m3.csv", row.names = F)

plot_dummy3 <- ggplot() # initiate plot object
plot_dummy3 <- plot_dummy3 +
  geom_line(data=sim_ou_f3, aes(x=it,y=value, group = branch, color = state), alpha = 1, linewidth = 1.2) +
  geom_line(data=sim_ou_m3, aes(x=it,y=value, group = branch, color = state), alpha = 1, linewidth = 1.2) +
  geom_hline(yintercept = c(paras_f[3], paras_m[3]), color = "grey", linewidth = 2, linetype = "dotted") +
  geom_segment(aes(x = 161, xend = 161, y = paras_f[3], yend = paras_f_shift[3]), color = "grey", linewidth = 2, linetype = "dotted") +
  geom_segment(aes(x = 161, xend = 400, y = paras_f_shift[3], yend = paras_f_shift[3]), color = "grey", linewidth = 2, linetype = "dotted") +
  geom_segment(aes(x = 161, xend = 400, y = paras_m_shift[3], yend = paras_m_shift[3]), color = "grey", linewidth = 2, linetype = "dotted") +
  scale_color_manual(values = c(
    "F1" = "#E87168", "F2" = "#E87168", "F3" = "#E87168", "F4" = "#98190F", "F5" = "#E87168", "F6" = "#E87168",
    "M1" = "#97D3D1", "M2" = "#97D3D1", "M3" = "#97D3D1", "M4" = "#2D8884", "M5" = "#97D3D1", "M6" = "#97D3D1"
  )) +
  scale_x_continuous(limits = c(0, 420), expand = c(0, 0)) +
  scale_y_continuous(limits = c(min(paras_f[3], paras_m[3], paras_f_shift[3], paras_m_shift[3]) - 0.3, max(paras_f[3], paras_m[3], paras_f_shift[3], paras_m_shift[3]) + 0.3)) +
  labs(x = "Time", y = "Expression", title = "Unbiased expression with shifts in both sexes") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 18),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 24, face = "bold"),
    panel.grid =  element_blank(),
    legend.position = "none"
  )
plot_dummy3

### Shift in one sex
sim_ou_f4 <- read.csv("results/R/schematic/sim_ou_f3.csv", header = T, sep = ",")
sim_ou_m4 <- read.csv("results/R/schematic/sim_ou_m1.csv", header = T, sep = ",")

plot_dummy4 <- ggplot() # initiate plot object
plot_dummy4 <- plot_dummy4 +
  geom_line(data=sim_ou_f4, aes(x=it,y=value, group = branch, color = state), alpha = 1, linewidth = 1.2) +
  geom_line(data=sim_ou_m4, aes(x=it,y=value, group = branch, color = state), alpha = 1, linewidth = 1.2) +
  geom_hline(yintercept = c(paras_f[3], paras_m[3]), color = "grey", linewidth = 2, linetype = "dotted") +
  geom_segment(aes(x = 161, xend = 161, y = paras_f[3], yend = paras_f_shift[3]), color = "grey", linewidth = 2, linetype = "dotted") +
  geom_segment(aes(x = 161, xend = 400, y = paras_f_shift[3], yend = paras_f_shift[3]), color = "grey", linewidth = 2, linetype = "dotted") +
  geom_segment(aes(x = 161, xend = 400, y = paras_m_shift[3], yend = paras_m_shift[3]), color = "grey", linewidth = 2, linetype = "dotted") +
  scale_color_manual(values = c(
    "F1" = "#E87168", "F2" = "#E87168", "F3" = "#E87168", "F4" = "#98190F", "F5" = "#E87168", "F6" = "#E87168",
    "M1" = "#97D3D1", "M2" = "#97D3D1", "M3" = "#97D3D1", "M4" = "#97D3D1", "M5" = "#97D3D1", "M6" = "#97D3D1"
  )) +
  scale_x_continuous(limits = c(0, 420), expand = c(0, 0)) +
  scale_y_continuous(limits = c(min(paras_f[3], paras_m[3], paras_f_shift[3], paras_m_shift[3]) - 0.3, max(paras_f[3], paras_m[3], paras_f_shift[3], paras_m_shift[3]) + 0.3)) +
  labs(x = "Time", y = "Expression", title = "Sex-biased expression with shifts in one sex") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 18),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 24, face = "bold"),
    panel.grid =  element_blank(),
    legend.position = "none"
  )
plot_dummy4

### Final output
layout_design <- "
    #AB
    TAB
    TCD
    #CD
  "
final_plot <- wrap_plots(plot_dummy1, plot_dummy2, plot_dummy3, plot_dummy4, p, design = layout_design) +
  plot_layout(height = c(1.2, 0.5, 0.5, 1.2), widths = c(0.5, 1.5, 1.5))
ggsave("results/Rplot/schematic_2610.pdf", final_plot, width = 18, height = 15)
