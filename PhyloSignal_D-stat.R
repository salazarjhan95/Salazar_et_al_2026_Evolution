#rate comparison
require(ape)
library(phytools)
library(ggplot2)
library(plyr)
library(grid)
library(gridExtra)
library(caper)


setwd("")

################################
## Phylo signal with phylo.d
################################
# Load bio data for All species

## For minium thermanl niche
bios_phylo.d <- read.csv("TableS1_final_July31-2026.csv", header=1)
bios_phylo.d
rownames(bios_phylo.d)<-bios_phylo.d$Species

## for CTmin
# bios_phylo.d <- read.csv("TableS2_final_July31-2026.csv", header=1)
# bios_phylo.d
# rownames(bios_phylo.d)<-bios_phylo.d$Species


###loac mcc tree and prune to species from All species with data
anole_tree_phylo.d <- read.nexus("mcc_thinned_allruns.trees")
anole_species_phylo.d <- row.names(bios_phylo.d)
pruned_tree_phylo.d <- drop.tip(anole_tree_phylo.d, setdiff(anole_tree_phylo.d$tip.label, anole_species_phylo.d))
pruned_tree_phylo.d <- ladderize(pruned_tree_phylo.d)
plotTree(pruned_tree_phylo.d)

### Order data
ordered_data_phylo.d <- bios_phylo.d[pruned_tree_phylo.d$tip.label,] # this puts your data into the same order as the tips on the tree
ordered_data_phylo.d ## note the column numbers associated with your trait data.
names(ordered_data_phylo.d)### Create vectors - basically make all your continuous variables into separate vectors.


#Caper needs are data and tree to be in a comparative data object
anoles_2 <- comparative.data(phy = pruned_tree_phylo.d, data = ordered_data_phylo.d, 
                             names.col = species, vcv = TRUE, na.omit = FALSE, warn.dropped = TRUE)


### 300m
result_300m <- phylo.d(data = anoles_2, binvar = x300m_criterion, permut = 10000)
result_300m

### 700m
result_700m <- phylo.d(data = anoles_2, binvar = x700m_minEle, permut = 10000)
result_700m

### 1400m
result_1400m <- phylo.d(data = anoles_2, binvar = x1400m_minEle, permut = 10000)
result_1400m

### 2100m
result_2100m <- phylo.d(data = anoles_2, binvar = x2100m_minEle, permut = 10000)
result_2100m
