# Schematic figure
# Author Hdu
# Latest update 27.10.2026

setwd("Documents/Drosophila/")

library(ggtree)
library(ape)
library(ggplot2)
library(patchwork)

# library(RevGadgets)



tree <- read.nexus("data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre")

p <- ggtree(tree, size = 2) + 
  # geom_tiplab(size = 10, angle = 270, hjust = 0.5, offset = 5) + 
  annotate(
    "text", x = 25, y = 0,
    label = "OU with shared optimum", size = 7) +
  theme(plot.margin = margin(0, 10, 0, 0))

p_shift <- ggtree(tree, size = 2) 
branch4 <- p_shift$data[p_shift$data$node == 4, ]
p_shift <- p_shift +
  geom_point(
    data = branch4,
    aes(x = x - branch.length, y = y),
    shape = 17,
    size = 7,
    color = "#f0c808"
  ) +
  annotate(
    "text", x = 25, y = 0,
    label = "OU with shift of\noptimum in one sps", size = 7) +
  theme(plot.margin = margin(0, 10, 0, 0))

OU <- function(y, sigma2, alpha, theta, dt) {
  dy <- alpha * ( theta - y ) * dt + sqrt(sigma2) * rnorm(1, mean = 0, sd = dt)
  y_new <- y + dy
  return(y_new)
}

sim_ou <- function(ou1, ou2, ou3, ou4, ou5, ou6, sex) {
  sim_df <- list() # list of empty dataframes
  
  sim_df <- expand.grid(it=1:200,
                         branch=1:6,
                         value=NA) # initiate dataframe
  sim_df$value[sim_df$it == 1] <- ou1[3] + rnorm(1, sd = 0.1)
  sim_df$state <- NA
  
  # state 0: All
  for (j in 1:40) {
    sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==1 & sim_df$it==j)],
                                                                    sigma2 = ou1[1],
                                                                    alpha  = ou1[2],
                                                                    theta  = ou1[3],
                                                                    dt = 1)
    sim_df$value[which(sim_df$branch==6 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==6 & sim_df$it==j)],
                                                                    sigma2 = ou6[1],
                                                                    alpha  = ou6[2],
                                                                    theta  = ou6[3],
                                                                    dt = 1)
  }
  sim_df$value[which(sim_df$branch==5 & sim_df$it == 41)] <- sim_df$value[which(sim_df$branch==1 & sim_df$it == 41)]
  sim_df$state[which(sim_df$branch %in% 1:6 & sim_df$it %in% 1:40)] <- paste0(sex, "1")
  sim_df$state[which(sim_df$branch == 6 & sim_df$it %in% 1:40)] <- paste0(sex, "6")
  
  # state 0: P,(Q,R)
  for (j in 41:80) {
    sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==1 & sim_df$it==j)],
                                                                    sigma2 = ou1[1],
                                                                    alpha  = ou1[2],
                                                                    theta  = ou1[3],
                                                                    dt = 1)
    sim_df$value[which(sim_df$branch==5 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==5 & sim_df$it==j)],
                                                                    sigma2 = ou5[1],
                                                                    alpha  = ou5[2],
                                                                    theta  = ou5[3],
                                                                    dt = 1)
    sim_df$value[which(sim_df$branch==6 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==6 & sim_df$it==j)],
                                                                    sigma2 = ou6[1],
                                                                    alpha  = ou6[2],
                                                                    theta  = ou6[3],
                                                                    dt = 1)
  }
  sim_df$value[which(sim_df$branch==4 & sim_df$it == 81)] <- sim_df$value[which(sim_df$branch==1 & sim_df$it == 81)]
  sim_df$state[which(sim_df$branch %in% 1:6 & sim_df$it %in% 41:80)] <- paste0(sex, "1")
  sim_df$state[which(sim_df$branch == 5 & sim_df$it %in% 41:80)] <- paste0(sex, "5")
  sim_df$state[which(sim_df$branch == 6 & sim_df$it %in% 41:80)] <- paste0(sex, "6")
  
  
  for (j in 81:140) {
    sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==1 & sim_df$it==j)],
                                                                    sigma2 = ou1[1],
                                                                    alpha  = ou1[2],
                                                                    theta  = ou1[3],
                                                                    dt = 1)
    sim_df$value[which(sim_df$branch==4 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==4 & sim_df$it==j)],
                                                                    sigma2 = ou4[1],
                                                                    alpha  = ou4[2],
                                                                    theta  = ou4[3],
                                                                    dt = 1)
    sim_df$value[which(sim_df$branch==5 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==5 & sim_df$it==j)],
                                                                    sigma2 = ou5[1],
                                                                    alpha  = ou5[2],
                                                                    theta  = ou5[3],
                                                                    dt = 1)
    sim_df$value[which(sim_df$branch==6 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==6 & sim_df$it==j)],
                                                                    sigma2 = ou6[1],
                                                                    alpha  = ou6[2],
                                                                    theta  = ou6[3],
                                                                    dt = 1)
  }
  sim_df$value[which(sim_df$branch==3 & sim_df$it == 141)] <- sim_df$value[which(sim_df$branch==1 & sim_df$it == 141)]
  sim_df$state[which(sim_df$branch %in% 1:6 & sim_df$it %in% 81:140)] <- paste0(sex, "1")
  sim_df$state[which(sim_df$branch == 4 & sim_df$it %in% 81:140)] <- paste0(sex, "4")
  sim_df$state[which(sim_df$branch == 5 & sim_df$it %in% 81:140)] <- paste0(sex, "5")
  sim_df$state[which(sim_df$branch == 6 & sim_df$it %in% 81:140)] <- paste0(sex, "6")
  
  for (j in 141:180) {
    sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==1 & sim_df$it==j)],
                                                                    sigma2 = ou1[1],
                                                                    alpha  = ou1[2],
                                                                    theta  = ou1[3],
                                                                    dt = 1)
    sim_df$value[which(sim_df$branch==3 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==3 & sim_df$it==j)],
                                                                    sigma2 = ou3[1],
                                                                    alpha  = ou3[2],
                                                                    theta  = ou3[3],
                                                                    dt = 1)
    sim_df$value[which(sim_df$branch==4 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==4 & sim_df$it==j)],
                                                                    sigma2 = ou4[1],
                                                                    alpha  = ou4[2],
                                                                    theta  = ou4[3],
                                                                    dt = 1)
    sim_df$value[which(sim_df$branch==5 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==5 & sim_df$it==j)],
                                                                    sigma2 = ou5[1],
                                                                    alpha  = ou5[2],
                                                                    theta  = ou5[3],
                                                                    dt = 1)
    sim_df$value[which(sim_df$branch==6 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==6 & sim_df$it==j)],
                                                                    sigma2 = ou6[1],
                                                                    alpha  = ou6[2],
                                                                    theta  = ou6[3],
                                                                    dt = 1)
  }
  sim_df$value[which(sim_df$branch==2 & sim_df$it == 181)] <- sim_df$value[which(sim_df$branch==1 & sim_df$it == 181)]
  sim_df$state[which(sim_df$branch %in% 1:6 & sim_df$it %in% 141:180)] <- paste0(sex, "1")
  sim_df$state[which(sim_df$branch == 3 & sim_df$it %in% 141:180)] <- paste0(sex, "3")
  sim_df$state[which(sim_df$branch == 4 & sim_df$it %in% 141:180)] <- paste0(sex, "4")
  sim_df$state[which(sim_df$branch == 5 & sim_df$it %in% 141:180)] <- paste0(sex, "5")
  sim_df$state[which(sim_df$branch == 6 & sim_df$it %in% 141:180)] <- paste0(sex, "6")
  
  for (j in 181:200) {
    sim_df$value[which(sim_df$branch==1 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==1 & sim_df$it==j)],
                                                                    sigma2 = ou1[1],
                                                                    alpha  = ou1[2],
                                                                    theta  = ou1[3],
                                                                    dt = 1)
    sim_df$value[which(sim_df$branch==2 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==2 & sim_df$it==j)],
                                                                    sigma2 = ou2[1],
                                                                    alpha  = ou2[2],
                                                                    theta  = ou2[3],
                                                                    dt = 1)
    sim_df$value[which(sim_df$branch==3 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==3 & sim_df$it==j)],
                                                                    sigma2 = ou3[1],
                                                                    alpha  = ou3[2],
                                                                    theta  = ou3[3],
                                                                    dt = 1)
    sim_df$value[which(sim_df$branch==4 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==4 & sim_df$it==j)],
                                                                    sigma2 = ou4[1],
                                                                    alpha  = ou4[2],
                                                                    theta  = ou4[3],
                                                                    dt = 1)
    sim_df$value[which(sim_df$branch==5 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==5 & sim_df$it==j)],
                                                                    sigma2 = ou5[1],
                                                                    alpha  = ou5[2],
                                                                    theta  = ou5[3],
                                                                    dt = 1)
    sim_df$value[which(sim_df$branch==6 & sim_df$it==j+1)] <- OU(y = sim_df$value[which(sim_df$branch==6 & sim_df$it==j)],
                                                                    sigma2 = ou6[1],
                                                                    alpha  = ou6[2],
                                                                    theta  = ou6[3],
                                                                    dt = 1)
  }
  sim_df$state[which(sim_df$branch == 1 & sim_df$it %in% 181:200)] <- paste0(sex, "1")
  sim_df$state[which(sim_df$branch == 2 & sim_df$it %in% 181:200)] <- paste0(sex, "2")
  sim_df$state[which(sim_df$branch == 3 & sim_df$it %in% 181:200)] <- paste0(sex, "3")
  sim_df$state[which(sim_df$branch == 4 & sim_df$it %in% 181:200)] <- paste0(sex, "4")
  sim_df$state[which(sim_df$branch == 5 & sim_df$it %in% 181:200)] <- paste0(sex, "5")
  sim_df$state[which(sim_df$branch == 6 & sim_df$it %in% 181:200)] <- paste0(sex, "6")
  
  return(sim_df)
}

### conserved unbiased optima
# sigma2, alpha, theta
paras_f <- c(0.01^2, 0.01, 1)

sim_ou_f1 <- sim_ou(paras_f, paras_f, paras_f, paras_f, paras_f, paras_f, "F")
# write.csv(sim_ou_f1, "results/R/schematic/sim_ou_f1.csv", row.names = F)

dummy1 <- ggplot() # initiate plot object
dummy1 <- dummy1 +
  geom_line(data=sim_ou_f1, aes(x=it,y=value, group = branch), color = "#CC4D42", alpha = 1, linewidth = 1) +
  stat_function(
    fun = dnorm,
    args = list(mean = paras_f[3], sd = sqrt(paras_f[1] / (2*paras_f[2]))),
    geom = "ribbon", # Tells ggplot to fill the space
    aes(
      xmin = 200,                                 # The flat base at the end of the timeline
      xmax = 200 + after_stat(y) * 3,           # The outer curve profile
      y = after_stat(x)
    ),
    xlim = c(paras_f[3] - 2 * sqrt(paras_f[1] / (2*paras_f[2])), paras_f[3] + 2 * sqrt(paras_f[1] / (2*paras_f[2]))),
    fill = "#FFA19A", # Set your desired fill color here
    alpha = 0.3       # High transparency so underlying layers remain visible
  ) +
  stat_function(
    fun = dnorm,
    args = list(mean = paras_f[3], sd = sqrt(paras_f[1] / (2*paras_f[2]))),
    # Crucial step: map the density output to X, and the input sequence to Y
    aes(x = 200 + after_stat(y) * 3, y = after_stat(x)),
    xlim = c(paras_f[3] - 2 * sqrt(paras_f[1] / (2*paras_f[2])), paras_f[3] + 2 * sqrt(paras_f[1] / (2*paras_f[2]))), # Vertical range for the function
    linewidth = 1.2, alpha = 0.8, color = "black"
  ) +
  geom_segment(aes(x = 0, xend = 215, y = paras_f[3], yend = paras_f[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  annotate("text", x = 223, y = 1, label = "Optimum", size = 6, angle = 270, color = "black", fontface = "italic") +
  annotate("text", x = 210, y = 1.22, label = "Stationary variance", size = 6, angle = 270, color = "black", fontface = "italic") +
  scale_x_continuous(limits = c(0, 230), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.6, 1.4)) +
  labs(x = "Time", y = "Expression") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 18),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 24, face = "bold"),
    panel.grid =  element_blank()
  )
dummy1

## Compare between sex
paras_m <- c(0.01^2, 0.01, 1)

sim_ou_m1 <- sim_ou(paras_m, paras_m, paras_m, paras_m, paras_m, paras_m, "M")
# write.csv(sim_ou_m1, "results/R/schematic/sim_ou_m1.csv", row.names = F)

dummy2 <- ggplot() # initiate plot object
dummy2 <- dummy2 +
  geom_line(data=sim_ou_f1, aes(x=it,y=value, group = branch), color = "#CC4D42", alpha = 1, linewidth = 1) +
  geom_line(data=sim_ou_m1, aes(x=it,y=value, group = branch), color = "#6AB7B4", alpha = 0.4, linewidth = 1) +
  geom_segment(aes(x = 0, xend = 205, y = paras_f[3], yend = paras_f[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  annotate("text", x = 220, y = 1, label = "Optimum\nin both sexes", size = 7, angle = 270, color = "black", fontface = "italic") +
  scale_x_continuous(limits = c(0, 230), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.6, 1.4)) +
  labs(x = "Time", y = "Expression", title = "Conserved unbiased expression") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 18),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 24, face = "bold"),
    panel.grid =  element_blank()
  )
dummy2


### Conserved biased optima
sim_ou_f2 <- sim_ou_f1
sim_ou_f2$value <- sim_ou_f2$value + 0.15
sim_ou_m2 <- sim_ou_m1
sim_ou_m2$value <- sim_ou_m2$value - 0.15

dummy3 <- ggplot() # initiate plot object
dummy3 <- dummy3 +
  geom_line(data=sim_ou_f2, aes(x=it,y=value, group = branch), color = "#CC4D42", alpha = 1, linewidth = 1) +
  geom_line(data=sim_ou_m2, aes(x=it,y=value, group = branch), color = "#6AB7B4", alpha = 0.4, linewidth = 1) +
  geom_segment(aes(x = 0, xend = 205, y = paras_f[3] + 0.15, yend = paras_f[3] + 0.15), color = "black", linewidth = 1.5, linetype = "dotted") +
  geom_segment(aes(x = 0, xend = 205, y = paras_m[3] - 0.15, yend = paras_m[3] - 0.15), color = "black", linewidth = 1.5, linetype = "dotted") +
  annotate("text", x = 220, y = 1.15, label = "Optimum\nin sex 1", size = 7, angle = 270, color = "black", fontface = "italic") +
  annotate("text", x = 220, y = 0.85, label = "Optimum\nin sex 2", size = 7, angle = 270, color = "black", alpha = 0.4, fontface = "italic") +
  scale_x_continuous(limits = c(0, 230), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.6, 1.4)) +
  labs(x = "Time", y = "Expression", title = "Conserved biased expression") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 18),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 24, face = "bold"),
    panel.grid =  element_blank()
  )
dummy3

### OU with shift
# paras_f <- c(0.01^2, 0.01, 1)
paras_f_shift <- c(0.01^2, 0.01, 1.2)

sim_ou_f3 <- sim_ou(paras_f, paras_f, paras_f, paras_f_shift, paras_f, paras_f, "F")
# write.csv(sim_ou_f3, "results/R/schematic/sim_ou_f3.csv", row.names = F)

dummy4 <- ggplot() # initiate plot object
dummy4 <- dummy4 +
  geom_line(data=sim_ou_f3, aes(x=it,y=value, group = branch, color = state), alpha = 1, linewidth = 1) +
  stat_function(
    fun = dnorm,
    args = list(mean = paras_f[3], sd = sqrt(paras_f[1] / (2*paras_f[2]))),
    geom = "ribbon", # Tells ggplot to fill the space
    aes(
      xmin = 200,                                 # The flat base at the end of the timeline
      xmax = 200 + after_stat(y) * 3,           # The outer curve profile
      y = after_stat(x)
    ),
    xlim = c(paras_f[3] - 2 * sqrt(paras_f[1] / (2*paras_f[2])), paras_f[3] + 2 * sqrt(paras_f[1] / (2*paras_f[2]))),
    fill = "#FFA19A", # Set your desired fill color here
    alpha = 0.3       # High transparency so underlying layers remain visible
  ) +
  stat_function(
    fun = dnorm,
    args = list(mean = paras_f[3], sd = sqrt(paras_f[1] / (2*paras_f[2]))),
    # Crucial step: map the density output to X, and the input sequence to Y
    aes(x = 200 + after_stat(y) * 3, y = after_stat(x)),
    xlim = c(paras_f[3] - 2 * sqrt(paras_f[1] / (2*paras_f[2])), paras_f[3] + 2 * sqrt(paras_f[1] / (2*paras_f[2]))), # Vertical range for the function
    linewidth = 1.2, alpha = 0.8, color = "black"
  ) +
  stat_function(
    fun = dnorm,
    args = list(mean = paras_f_shift[3], sd = sqrt(paras_f_shift[1] / (2*paras_f_shift[2]))),
    geom = "ribbon", # Tells ggplot to fill the space
    aes(
      xmin = 200,                                 # The flat base at the end of the timeline
      xmax = 200 + after_stat(y) * 3,           # The outer curve profile
      y = after_stat(x)
    ),
    xlim = c(paras_f_shift[3] - 2 * sqrt(paras_f_shift[1] / (2*paras_f_shift[2])), paras_f_shift[3] + 2 * sqrt(paras_f_shift[1] / (2*paras_f_shift[2]))),
    fill = "#FFBD6B", # Set your desired fill color here
    alpha = 0.3       # High transparency so underlying layers remain visible
  ) +
  stat_function(
    fun = dnorm,
    args = list(mean = paras_f_shift[3], sd = sqrt(paras_f_shift[1] / (2*paras_f_shift[2]))),
    # Crucial step: map the density output to X, and the input sequence to Y
    aes(x = 200 + after_stat(y) * 3, y = after_stat(x)),
    xlim = c(paras_f_shift[3] - 2 * sqrt(paras_f_shift[1] / (2*paras_f_shift[2])), paras_f_shift[3] + 2 * sqrt(paras_f_shift[1] / (2*paras_f_shift[2]))), # Vertical range for the function
    linewidth = 1.2, alpha = 0.8, color = "black"
  ) +
  geom_segment(aes(x = 0, xend = 215, y = paras_f[3], yend = paras_f[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  geom_segment(aes(x = 81, xend = 81, y = paras_f[3], yend = paras_f_shift[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  geom_segment(aes(x = 81, xend = 215, y = paras_f_shift[3], yend = paras_f_shift[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  annotate("text", x = 223, y = 1, label = "Optimum", size = 6, angle = 270, color = "black", fontface = "italic") +
  annotate("text", x = 224, y = 1.2, label = "Shifted optimum\nin one sps", size = 6, angle = 270, color = "black", fontface = "italic") +
  annotate("text", x = 210, y = 0.78, label = "Stationary variance", size = 6, angle = 270, color = "black", fontface = "italic") +
  scale_color_manual(values = c(
    "F1" = "#CC4D42", "F2" = "#CC4D42", "F3" = "#CC4D42", "F4" = "#f8961e", "F5" = "#CC4D42", "F6" = "#CC4D42"
  )) +
  scale_x_continuous(limits = c(0, 230), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.6, 1.4)) +
  labs(x = "Time", y = "Expression") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 18),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 24, face = "bold"),
    panel.grid =  element_blank(),
    legend.position = "none"
  )
dummy4

### Concordant shift in optima
# paras_m <- c(0.01^2, 0.01, 1)
paras_m_shift <- c(0.01^2, 0.01, 1.2)

sim_ou_m3 <- sim_ou(paras_m, paras_m, paras_m, paras_m_shift, paras_m, paras_m, "M")
# write.csv(sim_ou_m3, "results/R/schematic/sim_ou_m3.csv", row.names = F)

dummy5 <- ggplot() # initiate plot object
dummy5 <- dummy5 +
  geom_line(data=sim_ou_f3, aes(x=it,y=value, group = branch, color = state), alpha = 1, linewidth = 1) +
  geom_line(data=sim_ou_m3, aes(x=it,y=value, group = branch, color = state), alpha = 0.4, linewidth = 1) +
  geom_segment(aes(x = 0, xend = 205, y = paras_f[3], yend = paras_f[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  geom_segment(aes(x = 81, xend = 81, y = paras_f[3], yend = paras_f_shift[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  geom_segment(aes(x = 81, xend = 205, y = paras_f_shift[3], yend = paras_f_shift[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  annotate("text", x = 220, y = 0.98, label = "Optimum", size = 6, angle = 270, color = "black", fontface = "italic") +
  annotate("text", x = 220, y = 1.2, label = "Shifted optimum\nin both sexes of one sps", size = 6, angle = 270, color = "black", fontface = "italic") +
  scale_color_manual(values = c(
    "F1" = "#CC4D42", "F2" = "#CC4D42", "F3" = "#CC4D42", "F4" = "#f8961e", "F5" = "#CC4D42", "F6" = "#CC4D42",
    "M1" = "#97D3D1", "M2" = "#97D3D1", "M3" = "#97D3D1", "M4" = "#aaf683", "M5" = "#97D3D1", "M6" = "#97D3D1"
  )) +
  scale_x_continuous(limits = c(0, 230), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.6, 1.4)) +
  labs(x = "Time", y = "Expression", title = "Concordant shifts in optimum, no change in sex bias") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 18),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 24, face = "bold"),
    panel.grid =  element_blank(),
    legend.position = "none"
  )
dummy5

###Only shift in one sex
dummy6 <- ggplot() # initiate plot object
dummy6 <- dummy6 +
  geom_line(data=sim_ou_f3, aes(x=it,y=value, group = branch, color = state), alpha = 1, linewidth = 1) +
  geom_line(data=sim_ou_m1, aes(x=it,y=value, group = branch, color = state), alpha = 0.4, linewidth = 1) +
  geom_segment(aes(x = 0, xend = 205, y = paras_f[3], yend = paras_f[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  geom_segment(aes(x = 81, xend = 81, y = paras_f[3], yend = paras_f_shift[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  geom_segment(aes(x = 81, xend = 205, y = paras_f_shift[3], yend = paras_f_shift[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  annotate("text", x = 220, y = 0.98, label = "Optimum", size = 6, angle = 270, color = "black", fontface = "italic") +
  annotate("text", x = 220, y = 1.2, label = "Shifted optimum\nin one sex of one sps", size = 6, angle = 270, color = "black", fontface = "italic") +
  scale_color_manual(values = c(
    "F1" = "#CC4D42", "F2" = "#CC4D42", "F3" = "#CC4D42", "F4" = "#f8961e", "F5" = "#CC4D42", "F6" = "#CC4D42",
    "M1" = "#97D3D1", "M2" = "#97D3D1", "M3" = "#97D3D1", "M4" = "#97D3D1", "M5" = "#97D3D1", "M6" = "#97D3D1"
  )) +
  scale_x_continuous(limits = c(0, 230), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.6, 1.4)) +
  labs(x = "Time", y = "Expression", title = "Shift in one sex, gain of sex bias") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 18),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 24, face = "bold"),
    panel.grid =  element_blank(),
    legend.position = "none"
  )
dummy6

### Final output
layout_design <- "
    T#A#BC
    S#D#EF
  "
final_plot <- wrap_plots(dummy1, dummy2, dummy3, dummy4, dummy5, dummy6, p_shift, p, design = layout_design) +
  plot_layout(widths = c(0.5, 0.1, 1.5, 0.1, 1.5, 1.5))
ggsave("results/Rplot/schematic_2710.pdf", final_plot, width = 32, height = 20)
