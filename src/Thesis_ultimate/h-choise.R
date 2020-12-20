#### 
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"

library(palaeoSig)
library(rioja)
library(sp)
library(gstat)
library(tidyverse)
library(geosphere)
# suppress warnings from MAT about duplicate samples (presumably 100% N. pachyderma)
MAT <- function(...){
  suppressWarnings(rioja::MAT(...))
}

### SHL
load(paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/SHL_moderndata.RData"))
source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))
########
mc <- CAO_climate
mp <- CAO_prc
fcoord <-coord_SHL 
fp <- SHL_prc
site <-'SHL'
#########
####h
xd <- c(seq(1200,4250,50),4550)*1000
vmranges <- rep(NA, length(xd))
for (d in seq(length(xd))){
  print(d)
  mdata <- space_restriction_on_mp_and_mc(mp= mp,mc=mc, fcoord  = fp, dist=xd[d])
  modwa <- crossval(WA(sqrt(mdata$mp), mdata$mc$Pann, mono = TRUE))
  #residuals of the WA model
  wa.resid <- residuals(modwa, cv = TRUE)
  #detrend to remove edge effects (loess with span = 0.1) 
  detrended_resid <- resid(loess(wa.resid[, 1] ~  mdata$mc$Pann, span = 0.1))
  #copy meta data and add coordinate system
  mod.clim_c <- mdata$mc
  coordinates(mod.clim_c) <- ~ Longitude + Latitude
  proj4string(mod.clim_c) <- CRS("+proj=longlat +datum=WGS84")
  #variogram of the detrended residuals of the WA model 
  # variogram from the library `gstats
  v <- variogram(detrended_resid ~ 1, data = mod.clim_c)
  #Fitting a spherical variogram (partial sill, range and nugget are approximately estimated from the empirical variogram)
  vm <- fit.variogram(v, vgm(psill = NA, "Sph",nugget =  0.5))
  vmranges[d] <- vm$range[2]
}

function(xd,
