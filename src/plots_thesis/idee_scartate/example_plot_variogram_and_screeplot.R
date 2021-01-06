## variogram and ncomponent to use example
### plot of fossil reconstructions
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
library(palaeoSig)
library(rioja)
library(sp)
library(gstat)
library(tidyverse)

source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
miny = mis_transitions[2];maxy = mis_transitions[5]
xlims <- c(maxy,miny)
climate_variables <-  c("MI","Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")
Ts <-  c("Tann","Tdjf","Tjja","Tmam","Tson","MTWA","MTCO","MTWT","MTDR")
Ps <-  c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")
defaultpar <- par()
options(warn=-1)

s<-'SHL'
fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
ft <- as.numeric(rownames(fp))
fcoord <- foss.meta[[s]]$coord
mp <- modern.poll.db[[s]]
mc <- modern.clim.db[[s]]
#dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=50)
dist <- 2000
v <- 'Tann'
mdata <- space_restriction_on_mp_and_mc(mp,mc, fcoord, dist=2000)
mod<- crossval(WA(sqrt(mdata$mp), mdata$mc[,v], mono = TRUE))

wa.resid <- residuals(mod, cv = TRUE)
#detrend to remove edge effects (loess with span = 0.1) 
detrended_resid <- resid(loess(wa.resid[, 1] ~  mdata$mc[,v], span = 0.1))
#copy meta data and add coordinate system
mod.clim_c <- mdata$mc
coordinates(mod.clim_c) <- ~ Longitude + Latitude
proj4string(mod.clim_c) <- CRS("+proj=longlat +datum=WGS84")
#variogram of the detrended residuals of the WA model 
# variogram from the library `gstats
variogr <- variogram(detrended_resid ~ 1, data = mod.clim_c)
#Fitting a spherical variogram (partial sill, range and nugget are approximately estimated from the empirical variogram)
vm <- fit.variogram(variogr, vgm(psill = NA, "Sph",nugget =  0.5))
print(paste0(dist,'km ~ h: ',round(vm$range[2],0) ))
plot(variogr, vm)
vm$range[2]
geodist <- fields::rdist.earth(select(mdata$mc, Longitude, Latitude), miles = FALSE)
mod_h <- crossval(WAPLS(sqrt(mdata$mp), mdata$mc[,v]), cv.method = "h-block", h.dist = geodist, h.cutoff = vm$range[2])
screeplot(mod_h)
#plot(c( vm$range[2], vm$range[2]),c(0,8), xlim=range(variogr$dist),ylim= range(variogr$gamma),type='l')



