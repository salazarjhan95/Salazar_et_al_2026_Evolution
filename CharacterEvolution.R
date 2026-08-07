library(ape)
library(phytools)
library(geiger)

# setwd("D:/PhD/DISSERTATION/Chapter 2/Results_Sep02-2025/Ancestral_State_Reconstruction/Bio6_all/700m")
setwd("~/Library/CloudStorage/Box-Box/ongoingProject/Chapter 2/Results_Sep02-2025/Ancestral_State_Reconstruction/Bio6_all/700m")

## Load data and tree we need for further analysis
sqData<-read.csv("TableS1_final_July31-2026.csv")
sqTree<-read.nexus("mcc_thinned_allruns.trees")
plotTree(sqTree,type="fan",lwd=1,fsize=0.5)


## We run this analysis for all species, and island and mainland species separately
## For island species
# sqData <- sqData[sqData$Landmass == "Island", ]
# head(sqData)
# nrow(sqData)


## For mainland species
# sqData <- sqData[sqData$Landmass == "Mainland", ]
# head(sqData)
# nrow(sqData)


## Look the data we just loaded
head(sqData)


setdiff(sqData$species, sqTree$tip.label)  # in data but not tree
setdiff(sqTree$tip.label, sqData$species)  # in tree but not data

#############################################
#############################################
## Let's create a character for "lowland" by finding all species that follow into that category
lowland <- sqData[,"x700m_minEle"] == 0
highland <- sqData[,"x700m_minEle"] == 1


## Match tree tips with the names in the data set
speciesNames<-sqData[,1]
speciesNames

species<-sub(" ","_",speciesNames)
names(highland)<-species

## Now, we can change what we are calling our character values (although TRUE & FALSE would be fine):
land <- sapply(highland,function(x) if(x) "highland" else "lowland")


## Simplest analysis, evolution of lowland and highland life can go back and forth
fitER <- fitDiscrete(sqTree,land, model="ER", nsim=200)
fitER
# plot(fitER, signif=5)


## Complex model; the rates are different - from lowland to highland have one probability and from highland to lowland have another probability
fitARD<-fitDiscrete(sqTree,land, model="ARD", nsim=200)
fitARD

plot(fitARD,signif=4)


