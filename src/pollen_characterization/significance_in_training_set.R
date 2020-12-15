#Modern pollen characterization 

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'

load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))
rm(MNT_foss.time,MNT_prc)
load(paste0(basedrive, "/sirius/datasets/SHL_Cao_reconstructions/SHL_moderndata.RData"))
CAO_climate <- mod.clim
CAO_prc <- mod.poll
SHL_prc <- foss.poll
SHL_time <- foss.time
rm(mod.poll.meta,mod.poll,foss.poll,foss.time,mod.clim)
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/NAMPD_for_reconstruciton.RData"))
library(vegan)
library(geosphere)

 data(dune)
 data(dune.env)
# dune.Manure <- rda(dune ~ Manure, dune.env)
# plot(dune.Manure) 
# 
dune.Manure <- rda(dune ~ Manure, dune.env)
rda(dune)
dune.Manure
dune.env$random <- runif(20)
dune.Random <- rda(dune ~ random, dune.env)
dune.Random
dune.Manure$CCA$eig[1]/dune.Manure$CA$eig[2] #Explanatory strength
dune.Random$CCA$eig[1]/dune.Random$CA$eig[2] #<1 indeed it's not a good explanatory variable!
ord <- cca(dune ~ A1 + Management, data=dune.env)
anova(ord)
ord$CCA$eig[1]/ord$CA$eig[2]
##### Significance in all dataset:
envs <- colnames(CAO_climate)[-c(1,2,5,6:15)]
df.envs <- data.frame(envs = envs , significance = rep(NA, length(envs)))
for (i in seq(length(envs))){
rda_CAO <- rda(CAO_prc ~ get(envs[i]), CAO_climate[,-5], na.rm=T)
df.envs$significance[i] <-  rda_CAO$CCA$eig[1]/rda_CAO$CA$eig[2]
}
CAO.df.envs <- df.envs
envs <- colnames(EMPD_climate_meta)[-c(1,40)]
df.envs <- data.frame(envs = envs , significance = rep(NA, length(envs)))
for (i in seq(length(envs))){
  rda_EMPD <- rda(EMPD_prc ~ get(envs[i]), EMPD_climate_meta, na.rm=T)
  df.envs$significance[i] <-  rda_EMPD$CCA$eig[1]/rda_EMPD$CA$eig[2]
}
EMPD.df.envs <- df.envs
envs <- colnames(NAMPD_climate)[-c(1,50)]
df.envs <- data.frame(envs = envs , significance = rep(NA, length(envs)))
for (i in seq(length(envs))){
  rda_NAMPD <- rda(NAMPD_prc ~ get(envs[i]), NAMPD_climate, na.rm=T)
  df.envs$significance[i] <-  rda_NAMPD$CCA$eig[1]/rda_NAMPD$CA$eig[2]
}
NAMPD.df.envs <- df.envs

## They don't look so significance, however when I restrict up to 3000km I hope I'll find more significance!

coord_MNT <- c(15.605,40.931,656)
coord_SHL <- c(126.6,42.2833,797)

climate_variables <-  c("Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO")

dist <- seq(500,4000,500) #km
sig.matr <- matrix(nrow = (length(climate_variables)+1),ncol= length(dist)*2)
rownames(sig.matr) <- c(climate_variables,"random")
colnames(sig.matr) <- paste0(rep(dist,1, each=2),c(" /PCA2"," /PCA3"))
CAO.dist.df.envs <- list()
for (d in seq(length(dist))){
print(dist[d])
mask_distance <- distGeo(coord_SHL[-3],cbind(CAO_climate$Longitude,CAO_climate$Latitude)) < (dist[d]*1e+3)

for (i in seq(length(climate_variables))){
    # sqrt!!! ansombe trasf
    rdamp <- rda(sqrt(CAO_prc[mask_distance,]) ~ get(climate_variables[i]), CAO_climate[mask_distance,climate_variables], na.rm=T)
    sig.matr[i,d*2-1] <-  rdamp$CCA$eig[1]/rdamp$CA$eig[2]
    sig.matr[i,d*2] <-  rdamp$CCA$eig[1]/rdamp$CA$eig[3]
  }
ENVrand <- CAO_climate[mask_distance,climate_variables]
ENVrand$random <- runif(sum(mask_distance))
rdamp <- rda(CAO_prc[mask_distance,] ~ random,ENVrand)
sig.matr[i+1,d*2-1] <-  rdamp$CCA$eig[1]/rdamp$CA$eig[2]
sig.matr[i+1,d*2] <-  rdamp$CCA$eig[1]/rdamp$CA$eig[3]
}
SHL.sig.matr <- sig.matr
View(SHL.sig.matr)
write.csv(SHL.sig.matr,paste0(basedrive,'/sirius/plots/pollen_characterization/SHL_significance_of_variables_in_modern_training_set.csv'))

SHL.signif.matr <- read.csv(file= paste0(basedrive,'/sirius/plots/pollen_characterization/SHL_significance_of_variables_in_modern_training_set.csv'))



# Consider using anova() # for significance test...
d=6
mask_distance <- distGeo(coord_SHL[-3],cbind(CAO_climate$Longitude,CAO_climate$Latitude)) < (dist[d]*1e+3)
test <- rda(sqrt(CAO_prc[mask_distance,]) ~ ., CAO_climate[mask_distance,climate_variables], na.rm=T)
anova(test, by="term") # a
 


## clutering
mask_distance <- distGeo(coord_SHL[-3],cbind(CAO_climate$Longitude,CAO_climate$Latitude)) < (3000*1e+3)
dists <- vegdist(CAO_prc[mask_distance,])
clu <- hclust(dists)
plot(clu) #mah

#for (d in seq(length(dist))){
#   print(dist[d])
#   mask_distance <- EMPD_selected_subsets$distances_to_MNT < dist[d]*1e+3
#   for (i in seq(length(climate_variables))){
#     rdamp <- rda(EMPD_prc[mask_distance,] ~ get(climate_variables[i]), EMPD_climate_meta[mask_distance,climate_variables], na.rm=T)
#     sig.matr[i,d] <-  rdamp$CCA$eig[1]/rdamp$CA$eig[2]
#   }
# }
# MNT.sig.matr <- sig.matr
# View(t(MNT.sig.matr))
# 
# 
# 
# 
# mask_distance <- TUL_meta$`distances from NAMPD sites` < distance_to_site

# data(varespec)
# data(varechem)
# ## Common but bad way: use all variables you happen to have in your
# ## environmental data matrix
# vare.cca <- cca(varespec, varechem)
# vare.cca
# plot(vare.cca)
# ## Formula interface and a better model
# vare.cca <- cca(varespec ~ Al + P*(K + Baresoil), data=varechem)
# vare.cca
# plot(vare.cca)
# 
# vare.cca <- cca(NAMPD_prc, NAMPD_climate)
# plot(vare.cca)
# test <- cca(CAO_prc[mask_distance,] ~ MPWA +MTWA, CAO_climate[mask_distance,])
# plot(test)
