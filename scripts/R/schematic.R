setwd("Documents/Drosophila/")

library(ggtree)
library(ape)
library(ggplot2)
library(patchwork)

library(RevGadgets)



tree <- read.nexus("data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre")

p <- ggtree(tree, size = 2) + 
  geom_tiplab(size = 10, angle = 270, hjust = 0.5, offset = 5) + 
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

### conserved unbias optima
# sigma2, alpha, theta
paras_f <- c(1, 3, 1)
paras_m <- c(1, 3, 1)

sim_ou_f <- sim_ou(paras_f, paras_f, paras_f, paras_f, paras_f, paras_f, "F")
sim_ou_m <- sim_ou(paras_m, paras_m, paras_m, paras_m, paras_m, paras_m, "M")

plot_dummy1 <- ggplot() # initiate plot object
plot_dummy1 <- plot_dummy1 +
  geom_line(data=sim_ou_f, aes(x=it,y=value, group = branch, color = state), alpha=0.8, linewidth = 1.2) +
  geom_line(data=sim_ou_m, aes(x=it,y=value, group = branch, color = state), alpha=0.8, linewidth = 1.2) +
  scale_color_manual(
    values = c(
      "F1" = "#FD8D3C", # 琥珀橙
      "F2" = "#FC4E2A", # 朱红
      "F3" = "#E31A1C", # 经典红
      "F4" = "#BD0026", # 胭脂红
      "F5" = "#990026", # 深红
      "F6" = "#7A001E",  # 浓栗红 (最深组，红褐色调明显)
      "M1" = "#6BAED6", # 晴空蓝 (足够饱满，白底不刺眼)
      "M2" = "#4292C6", # 意太利蓝
      "M3" = "#2171B5", # 经典蓝
      "M4" = "#1F619E", # 钢青蓝
      "M5" = "#08519C", # 科技蓝
      "M6" = "#08306B"  # 皇家蓝 (最深组，深邃高贵的纯正蓝色，绝不发黑)
    ))
  # scale_color_manual()

# plot_dummy

plot_dummy1 <- plot_dummy1 + 
  geom_hline(yintercept = c(0, 0.2), color = "grey", linewidth = 2, linetype = "dotted") +
  theme_classic() + 
  scale_y_continuous(limits = c(-0.25,0.45)) +
  xlab("time") +
  ylab("") +
  theme(legend.position = "none",
        axis.title.x = element_text(size=25, hjust=1),
        axis.title.y = element_text(size=25, angle=0, vjust=0.5),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.line = element_line(linewidth = 1.2),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
plot_dummy1


#OU
# sigma2, alpha, theta
ou1 <- c(1.5, 3, 0.2)
ou2 <- c(1.5, 3, 0.2)
ou3 <- c(1.5, 3, -0.2)
ou4 <- c(1.5, 3, 0.2)
ou5 <- c(1.5, 3, 0.2)
ou6 <- c(1.5, 3, 0.2)



sim_ou1 <- list() # list of empty dataframes

sim_ou1 <- expand.grid(it=1:200,
                       branch=1:6,
                       value=NA) # initiate dataframe
sim_ou1$value[sim_ou1$it == 1] <- 0.2
sim_ou1$state <- NA

# state 0: All
for (j in 1:40) {
  sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j)],
                                                                  sigma2 = ou1[1],
                                                                  alpha  = ou1[2],
                                                                  theta  = ou1[3],
                                                                  dt = 0.01)
  sim_ou1$value[which(sim_ou1$branch==2 & sim_ou1$it==j+1)] <-
    sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j+1)]
  sim_ou1$value[which(sim_ou1$branch==3 & sim_ou1$it==j+1)] <-
    sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j+1)]
  sim_ou1$value[which(sim_ou1$branch==4 & sim_ou1$it==j+1)] <-
    sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j+1)]
  sim_ou1$value[which(sim_ou1$branch==5 & sim_ou1$it==j+1)] <-
    sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j+1)]
  sim_ou1$value[which(sim_ou1$branch==6 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==6 & sim_ou1$it==j)],
                                                                  sigma2 = ou6[1],
                                                                  alpha  = ou6[2],
                                                                  theta  = ou6[3],
                                                                  dt = 0.01)
}
sim_ou1$state[which(sim_ou1$branch %in% 1:6 & sim_ou1$it %in% 1:40)] <- "1"
sim_ou1$state[which(sim_ou1$branch == 6 & sim_ou1$it %in% 1:40)] <- "6"

# state 0: P,(Q,R)
for (j in 41:80) {
  sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j)],
                                                                  sigma2 = ou1[1],
                                                                  alpha  = ou1[2],
                                                                  theta  = ou1[3],
                                                                  dt = 0.01)
  sim_ou1$value[which(sim_ou1$branch==2 & sim_ou1$it==j+1)] <- 
    sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j+1)]
  sim_ou1$value[which(sim_ou1$branch==3 & sim_ou1$it==j+1)] <- 
    sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j+1)]
  sim_ou1$value[which(sim_ou1$branch==4 & sim_ou1$it==j+1)] <- 
    sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j+1)]
  sim_ou1$value[which(sim_ou1$branch==5 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==5 & sim_ou1$it==j)],
                                                                  sigma2 = ou5[1],
                                                                  alpha  = ou5[2],
                                                                  theta  = ou5[3],
                                                                  dt = 0.01)
  sim_ou1$value[which(sim_ou1$branch==6 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==6 & sim_ou1$it==j)],
                                                                  sigma2 = ou6[1],
                                                                  alpha  = ou6[2],
                                                                  theta  = ou6[3],
                                                                  dt = 0.01)
}
sim_ou1$state[which(sim_ou1$branch %in% 1:6 & sim_ou1$it %in% 41:80)] <- "1"
sim_ou1$state[which(sim_ou1$branch == 5 & sim_ou1$it %in% 41:80)] <- "5"
sim_ou1$state[which(sim_ou1$branch == 6 & sim_ou1$it %in% 41:80)] <- "6"


for (j in 81:140) {
  sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j)],
                                                                  sigma2 = ou1[1],
                                                                  alpha  = ou1[2],
                                                                  theta  = ou1[3],
                                                                  dt = 0.01)
  sim_ou1$value[which(sim_ou1$branch==2 & sim_ou1$it==j+1)] <- 
    sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j+1)]
  sim_ou1$value[which(sim_ou1$branch==3 & sim_ou1$it==j+1)] <- 
    sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j+1)]
  sim_ou1$value[which(sim_ou1$branch==4 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==4 & sim_ou1$it==j)],
                                                                  sigma2 = ou4[1],
                                                                  alpha  = ou4[2],
                                                                  theta  = ou4[3],
                                                                  dt = 0.01)
  sim_ou1$value[which(sim_ou1$branch==5 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==5 & sim_ou1$it==j)],
                                                                  sigma2 = ou5[1],
                                                                  alpha  = ou5[2],
                                                                  theta  = ou5[3],
                                                                  dt = 0.01)
  sim_ou1$value[which(sim_ou1$branch==6 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==6 & sim_ou1$it==j)],
                                                                  sigma2 = ou6[1],
                                                                  alpha  = ou6[2],
                                                                  theta  = ou6[3],
                                                                  dt = 0.01)
}
sim_ou1$state[which(sim_ou1$branch %in% 1:6 & sim_ou1$it %in% 81:140)] <- "1"
sim_ou1$state[which(sim_ou1$branch == 4 & sim_ou1$it %in% 81:140)] <- "4"
sim_ou1$state[which(sim_ou1$branch == 5 & sim_ou1$it %in% 81:140)] <- "5"
sim_ou1$state[which(sim_ou1$branch == 6 & sim_ou1$it %in% 81:140)] <- "6"

for (j in 141:180) {
  sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j)],
                                                                  sigma2 = ou1[1],
                                                                  alpha  = ou1[2],
                                                                  theta  = ou1[3],
                                                                  dt = 0.01)
  sim_ou1$value[which(sim_ou1$branch==2 & sim_ou1$it==j+1)] <- 
    sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j+1)]
  sim_ou1$value[which(sim_ou1$branch==3 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==3 & sim_ou1$it==j)],
                                                                  sigma2 = ou3[1],
                                                                  alpha  = ou3[2],
                                                                  theta  = ou3[3],
                                                                  dt = 0.01)
  sim_ou1$value[which(sim_ou1$branch==4 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==4 & sim_ou1$it==j)],
                                                                  sigma2 = ou4[1],
                                                                  alpha  = ou4[2],
                                                                  theta  = ou4[3],
                                                                  dt = 0.01)
  sim_ou1$value[which(sim_ou1$branch==5 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==5 & sim_ou1$it==j)],
                                                                  sigma2 = ou5[1],
                                                                  alpha  = ou5[2],
                                                                  theta  = ou5[3],
                                                                  dt = 0.01)
  sim_ou1$value[which(sim_ou1$branch==6 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==6 & sim_ou1$it==j)],
                                                                  sigma2 = ou6[1],
                                                                  alpha  = ou6[2],
                                                                  theta  = ou6[3],
                                                                  dt = 0.01)
}
sim_ou1$state[which(sim_ou1$branch %in% 1:6 & sim_ou1$it %in% 141:180)] <- "1"
sim_ou1$state[which(sim_ou1$branch == 3 & sim_ou1$it %in% 141:180)] <- "3"
sim_ou1$state[which(sim_ou1$branch == 4 & sim_ou1$it %in% 141:180)] <- "4"
sim_ou1$state[which(sim_ou1$branch == 5 & sim_ou1$it %in% 141:180)] <- "5"
sim_ou1$state[which(sim_ou1$branch == 6 & sim_ou1$it %in% 141:180)] <- "6"

for (j in 181:200) {
  sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==1 & sim_ou1$it==j)],
                                                                  sigma2 = ou1[1],
                                                                  alpha  = ou1[2],
                                                                  theta  = ou1[3],
                                                                  dt = 0.01)
  sim_ou1$value[which(sim_ou1$branch==2 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==2 & sim_ou1$it==j)],
                                                                  sigma2 = ou2[1],
                                                                  alpha  = ou2[2],
                                                                  theta  = ou2[3],
                                                                  dt = 0.01)
  sim_ou1$value[which(sim_ou1$branch==3 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==3 & sim_ou1$it==j)],
                                                                  sigma2 = ou3[1],
                                                                  alpha  = ou3[2],
                                                                  theta  = ou3[3],
                                                                  dt = 0.01)
  sim_ou1$value[which(sim_ou1$branch==4 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==4 & sim_ou1$it==j)],
                                                                  sigma2 = ou4[1],
                                                                  alpha  = ou4[2],
                                                                  theta  = ou4[3],
                                                                  dt = 0.01)
  sim_ou1$value[which(sim_ou1$branch==5 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==5 & sim_ou1$it==j)],
                                                                  sigma2 = ou5[1],
                                                                  alpha  = ou5[2],
                                                                  theta  = ou5[3],
                                                                  dt = 0.01)
  sim_ou1$value[which(sim_ou1$branch==6 & sim_ou1$it==j+1)] <- OU(y = sim_ou1$value[which(sim_ou1$branch==6 & sim_ou1$it==j)],
                                                                  sigma2 = ou6[1],
                                                                  alpha  = ou6[2],
                                                                  theta  = ou6[3],
                                                                  dt = 0.01)
}
sim_ou1$state[which(sim_ou1$branch == 1 & sim_ou1$it %in% 181:200)] <- "1"
sim_ou1$state[which(sim_ou1$branch == 2 & sim_ou1$it %in% 181:200)] <- "2"
sim_ou1$state[which(sim_ou1$branch == 3 & sim_ou1$it %in% 181:200)] <- "3"
sim_ou1$state[which(sim_ou1$branch == 4 & sim_ou1$it %in% 181:200)] <- "4"
sim_ou1$state[which(sim_ou1$branch == 5 & sim_ou1$it %in% 181:200)] <- "5"
sim_ou1$state[which(sim_ou1$branch == 6 & sim_ou1$it %in% 181:200)] <- "6"


# sigma2, alpha, theta
ou1 <- c(1.5, 3, 0)
ou2 <- c(1.5, 3, 0.5)
ou3 <- c(1.5, 3, 0)
ou4 <- c(1.5, 3, 0)
ou5 <- c(1.5, 3, 0)
ou6 <- c(1.5, 3, 0)



sim_ou2 <- list() # list of empty dataframes

sim_ou2 <- expand.grid(it=1:200,
                       branch=1:6,
                       value=NA) # initiate dataframe
sim_ou2$value[sim_ou2$it == 1] <- 0
sim_ou2$state <- NA

# state 0: All
for (j in 1:40) {
  sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j)],
                                                                  sigma2 = ou1[1],
                                                                  alpha  = ou1[2],
                                                                  theta  = ou1[3],
                                                                  dt = 0.01)
  sim_ou2$value[which(sim_ou2$branch==2 & sim_ou2$it==j+1)] <-
    sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j+1)]
  sim_ou2$value[which(sim_ou2$branch==3 & sim_ou2$it==j+1)] <-
    sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j+1)]
  sim_ou2$value[which(sim_ou2$branch==4 & sim_ou2$it==j+1)] <-
    sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j+1)]
  sim_ou2$value[which(sim_ou2$branch==5 & sim_ou2$it==j+1)] <-
    sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j+1)]
  sim_ou2$value[which(sim_ou2$branch==6 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==6 & sim_ou2$it==j)],
                                                                  sigma2 = ou6[1],
                                                                  alpha  = ou6[2],
                                                                  theta  = ou6[3],
                                                                  dt = 0.01)
}
sim_ou2$state[which(sim_ou2$branch %in% 1:6 & sim_ou2$it %in% 1:40)] <- "21"
sim_ou2$state[which(sim_ou2$branch == 6 & sim_ou2$it %in% 1:40)] <- "26"

# state 0: P,(Q,R)
for (j in 41:80) {
  sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j)],
                                                                  sigma2 = ou1[1],
                                                                  alpha  = ou1[2],
                                                                  theta  = ou1[3],
                                                                  dt = 0.01)
  sim_ou2$value[which(sim_ou2$branch==2 & sim_ou2$it==j+1)] <- 
    sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j+1)]
  sim_ou2$value[which(sim_ou2$branch==3 & sim_ou2$it==j+1)] <- 
    sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j+1)]
  sim_ou2$value[which(sim_ou2$branch==4 & sim_ou2$it==j+1)] <- 
    sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j+1)]
  sim_ou2$value[which(sim_ou2$branch==5 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==5 & sim_ou2$it==j)],
                                                                  sigma2 = ou5[1],
                                                                  alpha  = ou5[2],
                                                                  theta  = ou5[3],
                                                                  dt = 0.01)
  sim_ou2$value[which(sim_ou2$branch==6 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==6 & sim_ou2$it==j)],
                                                                  sigma2 = ou6[1],
                                                                  alpha  = ou6[2],
                                                                  theta  = ou6[3],
                                                                  dt = 0.01)
}
sim_ou2$state[which(sim_ou2$branch %in% 1:6 & sim_ou2$it %in% 41:80)] <- "21"
sim_ou2$state[which(sim_ou2$branch == 5 & sim_ou2$it %in% 41:80)] <- "25"
sim_ou2$state[which(sim_ou2$branch == 6 & sim_ou2$it %in% 41:80)] <- "26"


for (j in 81:140) {
  sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j)],
                                                                  sigma2 = ou1[1],
                                                                  alpha  = ou1[2],
                                                                  theta  = ou1[3],
                                                                  dt = 0.01)
  sim_ou2$value[which(sim_ou2$branch==2 & sim_ou2$it==j+1)] <- 
    sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j+1)]
  sim_ou2$value[which(sim_ou2$branch==3 & sim_ou2$it==j+1)] <- 
    sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j+1)]
  sim_ou2$value[which(sim_ou2$branch==4 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==4 & sim_ou2$it==j)],
                                                                  sigma2 = ou4[1],
                                                                  alpha  = ou4[2],
                                                                  theta  = ou4[3],
                                                                  dt = 0.01)
  sim_ou2$value[which(sim_ou2$branch==5 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==5 & sim_ou2$it==j)],
                                                                  sigma2 = ou5[1],
                                                                  alpha  = ou5[2],
                                                                  theta  = ou5[3],
                                                                  dt = 0.01)
  sim_ou2$value[which(sim_ou2$branch==6 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==6 & sim_ou2$it==j)],
                                                                  sigma2 = ou6[1],
                                                                  alpha  = ou6[2],
                                                                  theta  = ou6[3],
                                                                  dt = 0.01)
}
sim_ou2$state[which(sim_ou2$branch %in% 1:6 & sim_ou2$it %in% 81:140)] <- "21"
sim_ou2$state[which(sim_ou2$branch == 4 & sim_ou2$it %in% 81:140)] <- "24"
sim_ou2$state[which(sim_ou2$branch == 5 & sim_ou2$it %in% 81:140)] <- "25"
sim_ou2$state[which(sim_ou2$branch == 6 & sim_ou2$it %in% 81:140)] <- "26"

for (j in 141:180) {
  sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j)],
                                                                  sigma2 = ou1[1],
                                                                  alpha  = ou1[2],
                                                                  theta  = ou1[3],
                                                                  dt = 0.01)
  sim_ou2$value[which(sim_ou2$branch==2 & sim_ou2$it==j+1)] <- 
    sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j+1)]
  sim_ou2$value[which(sim_ou2$branch==3 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==3 & sim_ou2$it==j)],
                                                                  sigma2 = ou3[1],
                                                                  alpha  = ou3[2],
                                                                  theta  = ou3[3],
                                                                  dt = 0.01)
  sim_ou2$value[which(sim_ou2$branch==4 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==4 & sim_ou2$it==j)],
                                                                  sigma2 = ou4[1],
                                                                  alpha  = ou4[2],
                                                                  theta  = ou4[3],
                                                                  dt = 0.01)
  sim_ou2$value[which(sim_ou2$branch==5 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==5 & sim_ou2$it==j)],
                                                                  sigma2 = ou5[1],
                                                                  alpha  = ou5[2],
                                                                  theta  = ou5[3],
                                                                  dt = 0.01)
  sim_ou2$value[which(sim_ou2$branch==6 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==6 & sim_ou2$it==j)],
                                                                  sigma2 = ou6[1],
                                                                  alpha  = ou6[2],
                                                                  theta  = ou6[3],
                                                                  dt = 0.01)
}
sim_ou2$state[which(sim_ou2$branch %in% 1:6 & sim_ou2$it %in% 141:180)] <- "21"
sim_ou2$state[which(sim_ou2$branch == 3 & sim_ou2$it %in% 141:180)] <- "23"
sim_ou2$state[which(sim_ou2$branch == 4 & sim_ou2$it %in% 141:180)] <- "24"
sim_ou2$state[which(sim_ou2$branch == 5 & sim_ou2$it %in% 141:180)] <- "25"
sim_ou2$state[which(sim_ou2$branch == 6 & sim_ou2$it %in% 141:180)] <- "26"

for (j in 181:200) {
  sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==1 & sim_ou2$it==j)],
                                                                  sigma2 = ou1[1],
                                                                  alpha  = ou1[2],
                                                                  theta  = ou1[3],
                                                                  dt = 0.01)
  sim_ou2$value[which(sim_ou2$branch==2 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==2 & sim_ou2$it==j)],
                                                                  sigma2 = ou2[1],
                                                                  alpha  = ou2[2],
                                                                  theta  = ou2[3],
                                                                  dt = 0.01)
  sim_ou2$value[which(sim_ou2$branch==3 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==3 & sim_ou2$it==j)],
                                                                  sigma2 = ou3[1],
                                                                  alpha  = ou3[2],
                                                                  theta  = ou3[3],
                                                                  dt = 0.01)
  sim_ou2$value[which(sim_ou2$branch==4 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==4 & sim_ou2$it==j)],
                                                                  sigma2 = ou4[1],
                                                                  alpha  = ou4[2],
                                                                  theta  = ou4[3],
                                                                  dt = 0.01)
  sim_ou2$value[which(sim_ou2$branch==5 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==5 & sim_ou2$it==j)],
                                                                  sigma2 = ou5[1],
                                                                  alpha  = ou5[2],
                                                                  theta  = ou5[3],
                                                                  dt = 0.01)
  sim_ou2$value[which(sim_ou2$branch==6 & sim_ou2$it==j+1)] <- OU(y = sim_ou2$value[which(sim_ou2$branch==6 & sim_ou2$it==j)],
                                                                  sigma2 = ou6[1],
                                                                  alpha  = ou6[2],
                                                                  theta  = ou6[3],
                                                                  dt = 0.01)
}
sim_ou2$state[which(sim_ou2$branch == 1 & sim_ou2$it %in% 181:200)] <- "21"
sim_ou2$state[which(sim_ou2$branch == 2 & sim_ou2$it %in% 181:200)] <- "22"
sim_ou2$state[which(sim_ou2$branch == 3 & sim_ou2$it %in% 181:200)] <- "23"
sim_ou2$state[which(sim_ou2$branch == 4 & sim_ou2$it %in% 181:200)] <- "24"
sim_ou2$state[which(sim_ou2$branch == 5 & sim_ou2$it %in% 181:200)] <- "25"
sim_ou2$state[which(sim_ou2$branch == 6 & sim_ou2$it %in% 181:200)] <- "26"

plot_dummy2 <- ggplot() # initiate plot object
plot_dummy2 <- plot_dummy2 +
  geom_line(data=sim_ou1, aes(x=it,y=value, group = branch, color = state), alpha=0.8, linewidth = 1.2) +
  geom_line(data=sim_ou2, aes(x=it,y=value, group = branch, color = state), alpha=0.8, linewidth = 1.2) +
  scale_color_manual(
    values = c(
      "1" = "#FD8D3C", # 琥珀橙
      "2" = "#FC4E2A", # 朱红
      "3" = "#FFD449", # 经典红
      "4" = "#BD0026", # 胭脂红
      "5" = "#990026", # 深红
      "6" = "#7A001E",  # 浓栗红 (最深组，红褐色调明显)
      "21" = "#6BAED6", # 晴空蓝 (足够饱满，白底不刺眼)
      "22" = "#629900", # 意太利蓝
      "23" = "#2171B5", # 经典蓝
      "24" = "#1F619E", # 钢青蓝
      "25" = "#08519C", # 科技蓝
      "26" = "#08306B"  # 皇家蓝 (最深组，深邃高贵的纯正蓝色，绝不发黑)
    ))
# scale_color_manual()

# plot_dummy

plot_dummy2 <- plot_dummy2 + 
  geom_hline(yintercept = c(0, 0.2), color = "grey", linewidth = 2, linetype = "dotted") +
  theme_classic() + 
  scale_y_continuous(limits = c(-0.25,0.45)) +
  xlab("time") +
  ylab("") +
  theme(legend.position = "none",
        axis.title.x = element_text(size=25, hjust=1),
        axis.title.y = element_text(size=25, angle=0, vjust=0.5),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.line = element_line(linewidth = 1.2),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
plot_dummy2


plot_dummy1 | plot_dummy2
ggsave(filename = "results/Rplot/dummy_sbou.pdf", width = 30, height = 12)



(p | plot_dummy1 | plot_dummy2) +
  plot_annotation(tag_levels = 'a') +
  plot_layout(widths = c(1, 2, 2)) &
  theme(
    plot.tag = element_text(size = 28)
  )

ggsave("results/Rplot/dummy.pdf", width = 24, height = 10)
