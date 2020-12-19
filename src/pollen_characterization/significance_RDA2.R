# RDA significance 2

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'


library(vegan)
library(geosphere)
load(paste0(basedrive, "/sirius/datasets/SHL_Cao_reconstructions/SHL_moderndata.RData"))
CAO_climate <- mod.clim
CAO_prc <- mod.poll
SHL_prc <- foss.poll
SHL_time <- foss.time
rm(mod.poll.meta,mod.poll,foss.poll,foss.time,mod.clim)
coord_SHL <- c(126.6,42.2833,797)
climate_variables <-  c("Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")
dist <- seq(1000,4000,50) #km
nsamples <- rep(NA, length(dist))
sig.matr <- matrix(nrow = (length(climate_variables)+1),ncol= length(dist))
rownames(sig.matr) <- c(climate_variables,"random")
colnames(sig.matr) <- paste0('km',dist)
CAO.dist.df.envs <- list()
for (d in seq(length(dist))){
  print(dist[d])
  mask_distance <- distGeo(coord_SHL[-3],cbind(CAO_climate$Longitude,CAO_climate$Latitude)) < (dist[d]*1e+3)
  
  for (i in seq(length(climate_variables))){
    # sqrt!!! ansombe trasf
    rdamp <- rda(sqrt(CAO_prc[mask_distance,]) ~ get(climate_variables[i]), CAO_climate[mask_distance,climate_variables], na.rm=T)
    nsamples[d] <- dim(CAO_prc[mask_distance,])[1]
    sig.matr[i,d] <-  rdamp$CCA$eig[1]/rdamp$CA$eig[2]
  }
  ENVrand <- CAO_climate[mask_distance,climate_variables]
  ENVrand$random <- runif(sum(mask_distance))
  rdamp <- rda(CAO_prc[mask_distance,] ~ random,ENVrand)
  sig.matr[i+1,d] <-  rdamp$CCA$eig[1]/rdamp$CA$eig[2]
}
SHL.sig.matr <- sig.matr


write.csv2(SHL.sig.matr,paste0(basedrive,'/sirius/plots/pollen_characterization/SHL.sig.matr.csv'))

SHL.sig.matr <- read.csv2(file= paste0(basedrive,'/sirius/plots/pollen_characterization/SHL.sig.matr.csv'), header = T)
SHL.sig.matr <- read.csv2(file= paste0(basedrive,'/sirius/plots/pollen_characterization/SHL.sig.matr.csv'), row.names = 1, header = T)

colSums(SHL.sig.matr>1)
dims
rands <- as.vector(as.matrix(SHL.sig.matr[15,]))
rands*nsamples

mrda <-as.matrix(SHL.sig.matr[-15,])
View(mrda/(rands*500))
colSums(mrda/(rands*500)>1)
