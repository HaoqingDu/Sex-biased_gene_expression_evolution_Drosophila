# Schematic figure
# Author Hdu
# Latest update 16.11.2026

setwd("Documents/Drosophila/")

library(ggtree)
library(ape)
library(ggplot2)
library(patchwork)

# library(RevGadgets)



tree <- read.nexus("data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre")

p<- ggtree(tree, size = 2) + 
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.1))) +
  hexpand(0.05)

p_shift <- ggtree(tree, size = 2) 
branch4 <- p_shift$data[p_shift$data$node == 4, ]
p_shift <- p_shift +
  geom_point(
    data = branch4,
    aes(x = x - branch.length, y = y),
    shape = 17,
    size = 10,
    color = "#f0c808"
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.1))) +
  hexpand(0.05)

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
  sim_df$value[sim_df$it == 1] <- ou1[3] + rnorm(1, sd = 0.05)
  sim_df$state <- NA
  
  for (j in 1:29) {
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
  sim_df$value[which(sim_df$branch==5 & sim_df$it == 30)] <- sim_df$value[which(sim_df$branch==1 & sim_df$it == 30)]
  sim_df$state[which(sim_df$branch %in% 1:6 & sim_df$it %in% 1:29)] <- paste0(sex, "1")
  sim_df$state[which(sim_df$branch == 6 & sim_df$it %in% 1:29)] <- paste0(sex, "6")
  
  # state 0: P,(Q,R)
  for (j in 30:82) {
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
  sim_df$value[which(sim_df$branch==4 & sim_df$it == 83)] <- sim_df$value[which(sim_df$branch==1 & sim_df$it == 83)]
  sim_df$state[which(sim_df$branch %in% 1:6 & sim_df$it %in% 30:82)] <- paste0(sex, "1")
  sim_df$state[which(sim_df$branch == 5 & sim_df$it %in% 30:82)] <- paste0(sex, "5")
  sim_df$state[which(sim_df$branch == 6 & sim_df$it %in% 30:82)] <- paste0(sex, "6")
  
  
  for (j in 83:147) {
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
  sim_df$value[which(sim_df$branch==3 & sim_df$it == 148)] <- sim_df$value[which(sim_df$branch==1 & sim_df$it == 148)]
  sim_df$state[which(sim_df$branch %in% 1:6 & sim_df$it %in% 83:147)] <- paste0(sex, "1")
  sim_df$state[which(sim_df$branch == 4 & sim_df$it %in% 83:147)] <- paste0(sex, "4")
  sim_df$state[which(sim_df$branch == 5 & sim_df$it %in% 83:147)] <- paste0(sex, "5")
  sim_df$state[which(sim_df$branch == 6 & sim_df$it %in% 83:147)] <- paste0(sex, "6")
  
  for (j in 148:192) {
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
  sim_df$value[which(sim_df$branch==2 & sim_df$it == 193)] <- sim_df$value[which(sim_df$branch==1 & sim_df$it == 193)]
  sim_df$state[which(sim_df$branch %in% 1:6 & sim_df$it %in% 148:192)] <- paste0(sex, "1")
  sim_df$state[which(sim_df$branch == 3 & sim_df$it %in% 148:192)] <- paste0(sex, "3")
  sim_df$state[which(sim_df$branch == 4 & sim_df$it %in% 148:192)] <- paste0(sex, "4")
  sim_df$state[which(sim_df$branch == 5 & sim_df$it %in% 148:192)] <- paste0(sex, "5")
  sim_df$state[which(sim_df$branch == 6 & sim_df$it %in% 148:192)] <- paste0(sex, "6")
  
  for (j in 193:200) {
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
  sim_df$state[which(sim_df$branch == 1 & sim_df$it %in% 193:200)] <- paste0(sex, "1")
  sim_df$state[which(sim_df$branch == 2 & sim_df$it %in% 193:200)] <- paste0(sex, "2")
  sim_df$state[which(sim_df$branch == 3 & sim_df$it %in% 193:200)] <- paste0(sex, "3")
  sim_df$state[which(sim_df$branch == 4 & sim_df$it %in% 193:200)] <- paste0(sex, "4")
  sim_df$state[which(sim_df$branch == 5 & sim_df$it %in% 193:200)] <- paste0(sex, "5")
  sim_df$state[which(sim_df$branch == 6 & sim_df$it %in% 193:200)] <- paste0(sex, "6")
  
  return(sim_df)
}

### conserved unbiased optima
# sigma2, alpha, theta
paras_f <- c(0.01^2, 0.01, 1)

sim_ou_f1 <- sim_ou(paras_f, paras_f, paras_f, paras_f, paras_f, paras_f, "F")
# write.csv(sim_ou_f1, "results/R/schematic/sim_ou_f1.csv", row.names = F)
# sim_ou_f1 <- read.csv("results/R/schematic/sim_ou_f1.csv")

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
  annotate("text", x = 230, y = 1, label = "Optimum", size = 8, angle = 0, color = "black", fontface = "italic") +
  annotate("text", x = 210, y = 1.2, label = "Stationary variance", size = 8, angle = 0, color = "black", fontface = "italic") +
  scale_x_continuous(limits = c(0, 250), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0.7, 1.3)) +
  labs(x = "Time", y = "Expression") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 24),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 26, face = "bold"),
    panel.grid =  element_blank()
  )
dummy1

## Compare between sex
paras_m <- c(0.01^2, 0.01, 1)

sim_ou_m1 <- sim_ou(paras_m, paras_m, paras_m, paras_m, paras_m, paras_m, "M")
# write.csv(sim_ou_m1, "results/R/schematic/sim_ou_m1.csv", row.names = F)
# sim_ou_m1 <- read.csv("results/R/schematic/sim_ou_m1.csv")

dummy2 <- ggplot() # initiate plot object
dummy2 <- dummy2 +
  geom_line(data=sim_ou_f1, aes(x=it,y=value, group = branch), color = "#CC4D42", alpha = 1, linewidth = 1) +
  geom_line(data=sim_ou_m1, aes(x=it,y=value, group = branch), color = "#457b9d", alpha = 0.4, linewidth = 1) +
  geom_segment(aes(x = 0, xend = 205, y = paras_f[3], yend = paras_f[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  annotate("text", x = 226, y = 1, label = "Optimum\nin both sexes", size = 8, angle = 0, color = "black", fontface = "italic") +
  scale_x_continuous(limits = c(0, 250), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0.7, 1.3)) +
  labs(x = "Time", y = "Expression", title = "Conserved unbiased expression") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 24),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 26, face = "bold"),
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
  geom_line(data=sim_ou_m2, aes(x=it,y=value, group = branch), color = "#457b9d", alpha = 0.4, linewidth = 1) +
  geom_segment(aes(x = 0, xend = 205, y = paras_f[3] + 0.15, yend = paras_f[3] + 0.15), color = "black", linewidth = 1.5, linetype = "dotted") +
  geom_segment(aes(x = 0, xend = 205, y = paras_m[3] - 0.15, yend = paras_m[3] - 0.15), color = "black", linewidth = 1.5, linetype = "dotted") +
  annotate("text", x = 226, y = 1.15, label = "Optimum\nin sex 1", size = 8, angle = 0, color = "black", fontface = "italic") +
  annotate("text", x = 226, y = 0.85, label = "Optimum\nin sex 2", size = 8, angle = 0, color = "black", alpha = 0.4, fontface = "italic") +
  scale_x_continuous(limits = c(0, 250), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0.6, 1.4)) +
  labs(x = "Time", y = "Expression", title = "Conserved sex-biased expression") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 24),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 26, face = "bold"),
    panel.grid =  element_blank()
  )
dummy3

### OU with shift
# paras_f <- c(0.01^2, 0.01, 1)
paras_f_shift <- c(0.01^2, 0.01, 1.2)

sim_ou_f3 <- sim_ou(paras_f, paras_f, paras_f, paras_f_shift, paras_f, paras_f, "F")
# write.csv(sim_ou_f3, "results/R/schematic/sim_ou_f3.csv", row.names = F)
# sim_ou_f3 <- read.csv("results/R/schematic/sim_ou_f3.csv")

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
  annotate("text", x = 234, y = 1, label = "Optimum", size = 8, angle = 0, color = "black", fontface = "italic") +
  annotate("text", x = 230, y = 1.3, label = "Shifted optimum", size = 8, angle = 0, color = "black", fontface = "italic") +
  annotate("text", x = 210, y = 0.78, label = "Stationary variance", size = 8, angle = 0, color = "black", fontface = "italic") +
  scale_color_manual(values = c(
    "F1" = "#CC4D42", "F2" = "#CC4D42", "F3" = "#CC4D42", "F4" = "#f8961e", "F5" = "#CC4D42", "F6" = "#CC4D42"
  )) +
  scale_x_continuous(limits = c(0, 250), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0.65, 1.35)) +
  labs(x = "Time", y = "Expression") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 24),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 26, face = "bold"),
    panel.grid =  element_blank(),
    legend.position = "none"
  )
dummy4

### Concordant shift in optima
# paras_m <- c(0.01^2, 0.01, 1)
paras_m_shift <- c(0.01^2, 0.01, 1.2)

sim_ou_m3 <- sim_ou(paras_m, paras_m, paras_m, paras_m_shift, paras_m, paras_m, "M")
# write.csv(sim_ou_m3, "results/R/schematic/sim_ou_m3.csv", row.names = F)
# sim_ou_m3 <- read.csv("results/R/schematic/sim_ou_m3.csv")

dummy5 <- ggplot() # initiate plot object
dummy5 <- dummy5 +
  geom_line(data=sim_ou_f3, aes(x=it,y=value, group = branch, color = state), alpha = 1, linewidth = 1) +
  geom_line(data=sim_ou_m3, aes(x=it,y=value, group = branch, color = state), alpha = 0.4, linewidth = 1) +
  geom_segment(aes(x = 0, xend = 205, y = paras_f[3], yend = paras_f[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  geom_segment(aes(x = 81, xend = 81, y = paras_f[3], yend = paras_f_shift[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  geom_segment(aes(x = 81, xend = 205, y = paras_f_shift[3], yend = paras_f_shift[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  annotate("text", x = 228, y = 0.98, label = "Optimum", size = 8, angle = 0, color = "black", fontface = "italic") +
  annotate("text", x = 230, y = 1.2, label = "Shifted optimum\nin both sexes", size = 8, angle = 0, color = "black", fontface = "italic") +
  scale_color_manual(values = c(
    "F1" = "#CC4D42", "F2" = "#CC4D42", "F3" = "#CC4D42", "F4" = "#f8961e", "F5" = "#CC4D42", "F6" = "#CC4D42",
    "M1" = "#457b9d", "M2" = "#457b9d", "M3" = "#457b9d", "M4" = "#22822a", "M5" = "#457b9d", "M6" = "#457b9d"
  )) +
  scale_x_continuous(limits = c(0, 250), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0.65, 1.35)) +
  labs(x = "Time", y = "Expression", title = "Concordant shifts, no change in sex bias") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 24),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 26, face = "bold"),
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
  geom_segment(aes(x = 83, xend = 83, y = paras_f[3], yend = paras_f_shift[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  geom_segment(aes(x = 83, xend = 205, y = paras_f_shift[3], yend = paras_f_shift[3]), color = "black", linewidth = 1.5, linetype = "dotted") +
  annotate("text", x = 228, y = 0.98, label = "Optimum", size = 8, angle = 0, color = "black", fontface = "italic") +
  annotate("text", x = 230, y = 1.2, label = "Shifted optimum\nin one sex", size = 8, angle = 0, color = "black", fontface = "italic") +
  scale_color_manual(values = c(
    "F1" = "#CC4D42", "F2" = "#CC4D42", "F3" = "#CC4D42", "F4" = "#f8961e", "F5" = "#CC4D42", "F6" = "#CC4D42",
    "M1" = "#457b9d", "M2" = "#457b9d", "M3" = "#457b9d", "M4" = "#457b9d", "M5" = "#457b9d", "M6" = "#457b9d"
  )) +
  scale_x_continuous(limits = c(0, 250), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0.65, 1.35)) +
  labs(x = "Time", y = "Expression", title = "Shift in one sex, gain of sex bias") +
  theme_classic() +
  theme(
    axis.title =element_text(size = 24),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 26, face = "bold"),
    panel.grid =  element_blank(),
    legend.position = "none"
  )
dummy6

### Some texts
text1 <- ggplot() +
  annotate("text", x = 0.1/2, y=0.5, label="OU with a shared optimum", size=10, fontface="bold", angle = 0) +
  theme_void()

text2 <- ggplot() +
  annotate("text", x = 0.1/2, y=0.5, label="OU with a branch-specific shift in optimum", size=10, fontface="bold", angle = 0) +
  theme_void()

model <- ggplot() +
  annotate("text", x = 0.1/2, y=0.5, label="Phylogenetic\nmodels", size=12, fontface="bold", angle = 90) +
  theme_void()

gee <- ggplot() +
  annotate("text", x = 0.1/2, y=0.5, label="Gene expression\nevolution", size=12, fontface="bold", angle = 90) +
  theme_void()

cmp <- ggplot() +
  annotate("text", x = 0.1/2, y=0.5, label="Comparison between sexes", size=12, fontface="bold", angle = 90) +
  theme_void()

### Final output
layout_design <- "
    ######
    #1#2#3
    #1#4#5
    ######
    #6#7#8
    ######
    #9#A#B
    #9#C#D
  "
final_plot <- wrap_plots(model, text1, text2, p, p_shift, gee, dummy1, dummy4, cmp, dummy2, dummy5, dummy3, dummy6, design = layout_design) +
  plot_layout(widths = c(0.05, 0.1, 0.05, 1, 0.05, 1), heights = c(0.05, 0.2, 0.5, 0.15, 1, 0.15, 1, 1))
ggsave("results/Rplot/schematic_1611.pdf", final_plot, width = 32, height = 20)
