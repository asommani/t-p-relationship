# randtf plot for SHL without deglaciation (0-10) 
library(rioja)
library(palaeoSig)
library(geosphere)
library(ggplot2)
library(gridExtra)
#Set the directory
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
projectdir <- paste0(basedrive,"/sirius/temp/randomtf")
plotsdir <- paste0(projectdir,"/plots_randomtf")
if (!file.exists(plotsdir)){
  
  dir.create(file.path(plotsdir))
}
deglaciation_for_SHL <- list()
distances <- c(3500000,3000000,2500000,2000000,1500000,1000000)
envs <- c("Tann","Pann","MTWT","MPWT","MTDR","MPDR","MTWA","MPWA","MTCO","MPCO", "Tjja","Pjja","Tdjf","Pdjf","Tmam","Pmam","Tson","Pson")
timelimits <- c(0,10000)
coord_SHL <- c(126.6,42.2833,797)

### Load SHL related data
load(paste0(basedrive, "/sirius/datasets/SHL_Cao_reconstructions/SHL_moderndata.RData"))
SHL_foss.time <- foss.time
SHL_prc <- foss.poll
CAO_climate <- mod.clim
CAO_prc <- mod.poll
rm(mod.poll.meta,mod.poll,foss.poll,foss.time,mod.clim)


fp <- SHL_prc
mclim <- CAO_climate
mp <- CAO_prc
coords <- coord_SHL

# fp , mp , mclim, distances, envs, nrand, coord, timelimits
nrand <- 999

listofrandtfperdistances <- list()
for (d in seq(length(distances))){
  
  modelslist <- list()
  mask_dist <- distGeo(coords[-3],cbind(mclim$Longitude,mclim$Latitude)) < distances[d]
  mask_nonzeropoll <- colSums(mp[mask_dist,]) != 0
  time_mask <- as.numeric(rownames(fp)) > timelimits[1] & as.numeric(rownames(fp)) < timelimits[2]
  
  for (comp in c(1:3)){
    print(paste0("WAPLScomp: ",comp))
    modelslist[[comp]] <- randomTF(
      sqrt(mp[mask_dist,mask_nonzeropoll]), #modern pollen
      mclim[mask_dist,envs], #modern climate
      sqrt(fp[time_mask,]), #fossil pollen
      fun = WAPLS,
      col = comp,
      n = nrand)
  }
  print("MAT")
  modelslist[[4]] <- randomTF(
    sqrt(mp[mask_dist,mask_nonzeropoll]), #modern pollen
    mclim[mask_dist,envs], #modern climate
    sqrt(fp[time_mask,]), #fossil pollen
    fun = MAT,
    n = nrand)
  
  names(modelslist) <- c("WA","WAPLS2","WAPLS3","MAT")
  listofrandtfperdistances[[d]] <- modelslist
}

names(listofrandtfperdistances) <- as.character(distances*0.001)
save(listofrandtfperdistances,file = paste0(projectdir,"/SHL_holocene_without_deglaciation.RData"))
