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

distances <- c(1200,1600,seq(2000,3500,by=300),4000,5000)*1000
envs <- c("Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")
ens <- c("Tann","Pann","MTWT","MPWT","MTDR","MPDR","MTWA","MPWA","MTCO","MPCO", "Tjja","Pjja","Tdjf","Pdjf","Tmam","Pmam","Tson","Pson")
#timelimits <- c(0,10000)
#nameofplot <- "SHL_holocene_without_deglaciation"
timelimits <- c(14700,73500)
nameofplot <- "SHL_MIS2-4"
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

d_to_shl <- distGeo(coords[-3],cbind(mclim$Longitude,mclim$Latitude))
sorted <- sort(d_to_shl, index=T)
d_to_shl
even_sample_divitions <- seq(1,5192, by =5192/11)
ceiling(sorted$x[even_sample_divitions])
sorted$x[even_sample_divitions][-1]- sorted$x[even_sample_divitions[-1]-1]


nsamples_per_dist <- rep(NA, length(distances))
for (d in seq(length(distances))){
  mask_dist <- distGeo(coords[-3],cbind(mclim$Longitude,mclim$Latitude)) < distances[d]
  nsamples_per_dist[d] <- sum(mask_dist)
}
nsamples_per_dist[-1] - nsamples_per_dist[-length(nsamples_per_dist)]
plot(distances, nsamples_per_dist)


# fp , mp , mclim, distances, envs, nrand, coord, timelimits
nrand <- 999

listofrandtfperdistances <- list()
for (d in seq(length(distances))){
  
  modelslist <- list()
  mask_dist <- distGeo(coords[-3],cbind(mclim$Longitude,mclim$Latitude)) < distances[d]
  mask_nonzeropoll <- colSums(mp[mask_dist,]) != 0
  time_mask <- as.numeric(rownames(fp)) > timelimits[1] & as.numeric(rownames(fp)) < timelimits[2]
  print(paste0(distances[d],'km ,', sum(mask_dist),' samples'))
  
  print("WA")
  modelslist[[1]] <- randomTF(
    sqrt(mp[mask_dist,mask_nonzeropoll]), #modern pollen
    mclim[mask_dist,envs], #modern climate
    sqrt(fp[time_mask,]), #fossil pollen
    fun = WA, mono=T,ord = cca,
    n = nrand)
  
  for (comp in c(2:3)){
    print(paste0("WAPLScomp: ",comp))
    modelslist[[comp]] <- randomTF(
      sqrt(mp[mask_dist,mask_nonzeropoll]), #modern pollen
      mclim[mask_dist,envs], #modern climate
      sqrt(fp[time_mask,]), #fossil pollen
      fun = WAPLS,
      col = comp,ord = cca,
      n = nrand)
  }
  print("MAT")
  modelslist[[4]] <- randomTF(
    sqrt(mp[mask_dist,mask_nonzeropoll]), #modern pollen
    mclim[mask_dist,envs], #modern climate
    sqrt(fp[time_mask,]), #fossil pollen
    fun = MAT,ord = cca,
    n = nrand)
  
  names(modelslist) <- c("WA","WAPLS2","WAPLS3","MAT")
  listofrandtfperdistances[[d]] <- modelslist
}

names(listofrandtfperdistances) <- as.character(distances*0.001)
save(listofrandtfperdistances,file = paste0(projectdir,"/", nameofplot,".Rdata"))



plist <- list()
for (t in seq(length(listofrandtfperdistances))){ #time periods
  indexp <- t
  for (m in seq(length(listofrandtfperdistances[[t]]))){#models
    plist[[indexp]] <-  autoplot(listofrandtfperdistances[[t]][[m]],envs) +
      ggtitle(paste0(names(listofrandtfperdistances)[t],"km, ",names(listofrandtfperdistances[[t]])[m],", ", timelimits[1]*0.001,"-",timelimits[2]*0.001,"ka, n random: ",length(listofrandtfperdistances[[t]][[m]]$sim.ex)))
    indexp <- indexp + length(listofrandtfperdistances)
  }
}

nooftrasnfun <- length(listofrandtfperdistances[[1]])
pdf(paste0(plotsdir,"/",nameofplot,'.pdf'),bg= "transparent", width = 6.66667*length(plist)/nooftrasnfun, height = 12, onefile = TRUE)
do.call(grid.arrange, c(plist,ncol=length(plist)/nooftrasnfun, top="Modern sample size",left="Transfer function"))  
dev.off()




### func 
