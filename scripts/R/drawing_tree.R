# Drawing the Drosophila time-tree
# Author Hdu
# Latest update 10.11.2026
# 


### Set working dir ----
setwd("/home/hdu/Documents/Drosophila/")
# getwd()

# library()
library(ape)
library(ggtree)
library(ggplot2)
library(treeio)
library(deeptime)
library(phytools)
#### Load tree file
tree <- read.beast("./data/phylogeny/Drosophila_rooted_codon_strict_MAP.tre")
tree@phylo$tip.label <- c("D. melanogaster", "D. simulans", "D. suzukii",
                    "D. ananassae", "D. subobscura", "D.immigrans")
tree_height <- 47.385908
ntips <- 6

#### Plotting

pp <- ggtree(tree, linewidth = 1.5)

max_age <- 75 # set the max age in the plot 200 Myr

interval <- max_age / 5
dx <- max_age %% interval

tick_height <- ntips / 100

geo_units = list("periods")

skipit <- c("Quaternary", "Holocene", "Late Pleistocene")

pp <- pp + coord_geo(
  dat  = geo_units,
  pos  = lapply(seq_len(length(geo_units)), function(x)
    "bottom"),
  size = lapply(seq_len(length(geo_units)), function(x)
    7),
  xlim = c(-75, 30),
  ylim = c(0.5, ntips *
             1.1),
  # fill = geo_color,
  skip = skipit,
  center_end_labels = TRUE,
  bord = c("right", "top", "bottom"),
  neg  = TRUE)

pp <- pp + scale_x_continuous(
  name = "Age (Ma)") +
  theme(axis.title.x = element_text(size = 20, hjust = 37.5/105))

pp <- revts(pp)

ticks <- c(0, 20, 40, 60)

pp <- pp +
  annotate(
    "segment",
    x = 0,
    y = 0.5,
    xend = -max_age,
    yend = 0.5,
    color = "black"
  ) +
  annotate(
    "segment",
    x = -ticks,
    y = 0.5,
    xend = -ticks,
    yend = 0.5 + tick_height * 1.8,
    color = "black"
  ) +
  annotate(
    "text",
    x = -rev(ticks),
    y = 0.5 + tick_height * 3,
    label = rev(ticks),
    size = 8)

pp <- pp + geom_tiplab(size = 8,
                       fontface = "italic",
                       offset = 0.25)

pp$data$age_0.95_HPD <-
  lapply(pp$data$age_0.95_HPD, function(z) {
    if (any(is.null(z)) ||
        any(is.na(z))) {
      return(c(NA, NA))
    } else {
      return(as.numeric(z))
    }
  })

minmax <- t(matrix(unlist(pp$data$age_0.95_HPD), nrow = 2))
bar_df <-
  data.frame(
    node_id = as.integer(pp$data$node),
    isTip = pp$data$isTip,
    as.data.frame(minmax)
  )
names(bar_df) <- c("node_id", "isTip", "min", "max")
# if (tip_age_bars == TRUE) {
#   tip_df <- dplyr::filter(bar_df, isTip == TRUE & !is.na(min))
#   tip_df <-
#     dplyr::left_join(tip_df, pp$data, by = c("node_id" = "node"))
#   tip_df <- dplyr::select(tip_df, node_id, min, max, y)
# }
bar_df <-
    dplyr::left_join(bar_df, pp$data, by = c("node_id" = "node"))
bar_df <- dplyr::select(bar_df,  node_id, min, max, y)
pp <-
    pp + geom_segment(aes(
        x = -min,
        y = y,
        xend = -max,
        yend = y
      ),
      data = bar_df,
      color = "#b388eb",
      linewidth = 8,
      alpha = 0.8
    )

clade_boxes <- data.frame(
  xmin  = c(15, 15,   20, 20, 20,   25, 25, 25, 25, 25),
  xmax  = c(19, 19,   24, 24, 24,   29, 29, 29, 29, 29),
  ymin  = c(0.6, 1.6, 0.6, 1.6, 2.6, 0.6, 1.6, 2.6, 3.6, 4.6),
  ymax  = c(1.4, 6.4, 1.4, 2.4, 6.4, 1.4, 2.4, 3.4, 4.4, 6.4),
  fill  = c(rep("#bde0fe", 2), rep("#e6e6e6", 3), rep("#def4c6", 5)),
  label = c(
    "Drosophila", "Sophophora",
    "immigrans", "subobscura", "melanogaster",
    "immigrans", "subobscura", "ananassae", "suzukii", "melanogaster"
  )
)

pp <- pp +
  annotate(
    "rect",
    xmin = clade_boxes$xmin,
    xmax = clade_boxes$xmax,
    ymin = clade_boxes$ymin,
    ymax = clade_boxes$ymax,
    fill = clade_boxes$fill
  ) +
  annotate(
    "text",
    x = (clade_boxes$xmin + clade_boxes$xmax) / 2,
    y = (clade_boxes$ymin + clade_boxes$ymax) / 2,
    label = clade_boxes$label,
    size = 7.5,
    fontface = "italic",
    angle = 90
  )

ggsave(pp, filename = "results/Rplot/Dro_tree_1011.pdf", width = 18, height = 12)
