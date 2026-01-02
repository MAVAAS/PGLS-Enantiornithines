# WHY WORRY ABOUT PHYLOGENY ? 
# Harvey and Pagel 1991
# .pptx

# First case study
# Upload the dataset and the phylogetic tree in the supplementary information of
# Legendre et al 2016 Syst. Biol. 65(6):989-996
# available on Dryad at:
# https://doi.org/10.5061/dryad.2853k

library(ape)
library(caper)
library(gdata)
library(nlme)
library(MPSEM)
library(evobiR)
library(phytools)
library(Metrics)
library(geiger)

#Check in Mesquite the phylogenetic tree of the sample for femur and read it:
tree<-read.nexus("untitled.trees.trees.nex")
plot(tree)
#Modify species names and variable names in the femur dataset and read it:
data <- read.table("femur_body_mass_Q_dot.txt", header=T)
#the first line contains variable names (header=T)
data
a<-vcv(tree)
a

# we can export a table:
write.table(a, file="vcv.txt", sep="\t")
# be careful, the species names are lagged in the first row

plot(data$body_mass,data$Q_dot)
reg=lm(Q_dot~body_mass,data=data)
abline(reg, col="red")
summary(reg)
reg$coefficients
reg$fitted.values
reg$residuals

setdiff(tree$tip.label, data$species)
#NULL we have to solve the problem
#character(0) all is ok, we can continue

# Match the order of species in the dataset with that in the tree
# "taxa.names" indicates the column number (and not the column name)
data<-ReorderData(tree, data, taxa.names = 1)



# to link the dataset and the phylogeny:
Datacomp<-comparative.data(phy=tree, data=data, names.col=species, vcv=T, na.omit=F, warn.dropped=T)
# names.col=species indicates the name of the column containing species names
# vcv=T # construction of the variance / covariance matrix
# na.omit=F # Do not remove species with missing data
# warn.dropped=T # Let us know species with missing data


regphylo<-pgls(Q_dot~body_mass,data=Datacomp, lambda="ML")
summary(regphylo)
abline(regphylo, col="blue")
regphylo$residuals


# show the last slide .pptx

# TESTING FOR PHYLOGENETIC SIGNAL

phylosig(tree, regphylo$residuals, method="K", test=T) #phylog signal k phytools
phylosig(tree, regphylo$residuals, method="lambda", test=T) #phylog signal lambda phytools







# Extract coefficients from PGLS (or lm, same here)
alpha <- coef(regphylo)[1]
beta  <- coef(regphylo)[2]

# Create a data frame with fossil body masses
fossils <- data.frame(
  species = c("Concornis_lacustris_MCCM_LH_1184",
              "Enantiornithine_IVPP_V_17968"),
  body_mass = c(70, 132.41)
)

# Predict Q_dot
fossils$Q_dot_pred <- alpha + beta * fossils$body_mass

fossils















