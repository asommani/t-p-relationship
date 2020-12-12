# SHL autocorrelation

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

library(rioja)
library(geosphere)
load(paste0(basedrive, "/sirius/datasets/SHL_Cao_reconstructions/SHL_moderndata.RData"))
coord_SHL <- c(126.6,42.2833,797)


mp <- mod.poll
mc <- mod.clim
fp <- foss.poll
fcoord <- coord_SHL
site_code <- 'SHL'


modern.pollen.distances <- as.matrix(paldist(mp/100,dist.method="sq.chord"))/2

for (i in seq(dim(mc)[[1]])){ #accually could have been half the time shorter considering only the upper matrix
  print(i)
  if (i==1 ){ dists <- distGeo(mc[i,c("Longitude","Latitude")], mc[,c("Longitude","Latitude")])}
  else {
    dists_row <- distGeo(mc[i,c("Longitude","Latitude")], mc[,c("Longitude","Latitude")])
    dists <- rbind(dists, dists_row)
}
}

cor(c(modern.pollen.distances),c(dists))
