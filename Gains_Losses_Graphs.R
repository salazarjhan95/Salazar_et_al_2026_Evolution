########################################################
##Ancestral state reconstruction graphs for the paper###
########################################################

## Packages we need for analysis and graphs

library(phytools)
library(caper)
library(geiger)
library(ape)
library(picante)
library(nlme)
library(rcompanion)
library(grid)
library(gridExtra)
library(cowplot)
library(ggplot2)


## Directory
setwd("")


# clibrated tree
tree <- read.nexus("mcc_thinned_allruns.trees")
tree <- ladderize(tree)

# Check the tree
checkValidPhylo(tree)

# Uploading datasets
species_bios <- read.csv("TableS1_final_July31-2026.csv")
rownames(species_bios) <- species_bios$Species


## We run this analysis for all species, and island and mainland species separately
## For island species
# species_bios <- species_bios[species_bios$Landmass == "Island", ]
# head(species_bios)
# nrow(species_bios)


## For mainland species
# species_bios <- species_bios[species_bios$Landmass == "Mainland", ]
# head(species_bios)
# nrow(species_bios)



# match tree with data
TreeOnly <- setdiff(tree$tip.label, rownames(species_bios))
TreeOnly # Enter the name of the object we just created to see what's in it.
DataOnly <- setdiff(rownames(species_bios), tree$tip.label)
DataOnly # Enter to see what species are in the data set but not the tree

# tree pruned
pruned <- drop.tip(tree, tip=TreeOnly)
plotTree(pruned)

# eliminate species without phylo and data info
species_bios <- species_bios[which(rownames(species_bios) %in% pruned$tip.label), ]
species_bios


#############################################
#############################################

## extract discrete character (category)
category <- as.factor(setNames(species_bios$x700m_minEle, rownames(species_bios)))

## do stochastic mapping
smap.trees<-make.simmap(pruned, category, model="ARD", nsim=200)

# Describe the results of the simmap
pd <- describe.simmap(smap.trees, message = F)

# Density the results of the simmap
m700_all_spp <- density(smap.trees)
m700_all_spp

## Extract the data from the describe.simmap analysis
m700_all_spp_gains_losses <- pd$count[, 2:3]
colnames(m700_all_spp_gains_losses) <- c("Gains", "Losses")
m700_all_spp_gains_losses_df <- as.data.frame(m700_all_spp_gains_losses)

# png("GainLosses_m700_Bio6_2.png", height = 9, width = 3, units = "in", res = 300)
# png("GainLosses_m700_Bio6.png", height = 6, width = 10, units = "in", res = 300)
Gains.m700_all_spp <- ggplot(m700_all_spp_gains_losses_df, aes(x = Gains)) +
  geom_histogram(color="#84a1fa", fill="#84a1fa", linewidth=0.1, binwidth = 0.5)+
  theme_classic()+
  theme(plot.margin = margin(0.5, 0.5, 0.5, 0.5, "cm"),
        plot.title    = element_text(family = "serif", size = 17),
        plot.subtitle    = element_text(family = "serif", size = 15)) +
  xlab("Number of shifts") + 
  ylab("Relative frequency") + 
  geom_vline(aes(xintercept = mean(Gains)), color="black", linetype="dashed", size=1) +
  ggtitle(label = "  ", 
          subtitle = "Shifts from low elevation to high elevation") +
  geom_text(x = 12,  y = 320, 
            label = "", 
            colour = "black")+
  geom_segment(x = 13, xend = 28, 
               y = 49.5, yend = 49.5,
               colour = "black", cex=2) + 
  scale_y_continuous(breaks=seq(0, 50, 10), limits = c(0, 50), expand = c(0, 0)) +
  scale_x_continuous(breaks=seq(0, 100, 25), limits = c(0, 100)) +
  coord_cartesian(xlim = c(0, 100)) +
  theme(axis.text.x = element_text(family="serif", size = 25, lineheight = 0.9, vjust = 1)) +
  theme(axis.text.y = element_text(family="serif",size = 25, lineheight = 0.9, vjust = 1)) +
  theme(axis.title.y = element_text(family="serif",vjust=1.2, size=27)) +
  theme(axis.title.x = element_text(family="serif",vjust=-0.5, size=27))



Losses.m700_all_spp <- ggplot(m700_all_spp_gains_losses_df, aes(x = Losses)) +
  geom_histogram(color="#D2D2D2", fill="#D2D2D2", linewidth=0.1, binwidth = 0.5)+
  theme_classic()+
  theme(plot.margin = margin(0.5, 0.5, 0.5, 0.5, "cm"),
        plot.title    = element_text(family = "serif", size = 17),
        plot.subtitle    = element_text(family = "serif", size = 15)) +
  xlab("Number of shifts") + 
  ylab("Relative frequency") + 
  geom_vline(aes(xintercept = mean(Losses)), color="black", linetype="dashed", size=1) +
  ggtitle(label ="    ",
          subtitle = "Shifts from high elevation to low elevation") +
  geom_text(x = 12,  y = 320, 
            label = "", 
            colour = "black")+
  geom_segment(x = 33, xend = 66, 
               y = 49.5, yend = 49.5,
               colour = "black", cex=2) + 
  scale_y_continuous(breaks=seq(0, 50, 10), limits = c(0, 50), expand = c(0, 0)) +
  scale_x_continuous(breaks=seq(0, 100, 25), limits = c(0, 100)) +
  coord_cartesian(xlim = c(0, 100)) +
  theme(axis.text.x = element_text(family="serif", size = 25, lineheight = 0.9, vjust = 1)) +
  theme(axis.text.y = element_text(family="serif",size = 25, lineheight = 0.9, vjust = 1)) +
  theme(axis.title.y = element_text(family="serif",vjust=1.2, size=27)) +
  theme(axis.title.x = element_text(family="serif",vjust=-0.5, size=27))


# plot_grid(Gains.m700_all_spp, Losses.m700_all_spp, labels = c("", ""), 
#           ncol = 1, nrow = 2, label_fontfamily = "serif", label_size = 25)
plot_grid(Gains.m700_all_spp, Losses.m700_all_spp, labels = c("", ""),
          ncol = 2, nrow = 1, label_fontfamily = "serif", label_size = 25)
# 
# dev.off()


my_final_grid <- plot_grid(Gains.m700_all_spp, Losses.m700_all_spp, ncol = 1)
ggsave("gains_losses_May07-2026.svg", plot = my_final_grid, height = 10, width = 6)