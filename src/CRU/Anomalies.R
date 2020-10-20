# Climatology difference

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

plotdrive = paste0(basedrive,"/sirius/plots/CRU_plots")

source(paste0(basedrive,"/sirius/src/functions/stat_fun.R"))
source(paste0(basedrive,"/sirius/src/functions/plot_color_schemes.R"))
source(paste0(basedrive,"/sirius/src/CRU/CRU_funs.R"))
library(ncdf4)
library(raster) # package for raster manipulation
library(rgdal) # package for geospatial analysis
library(ggplot2) # package for plotting
library(RColorBrewer)
library(plot.matrix)
library(viridis)
library(zoo)

tmp.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/tmp_annual_1901-2019.rds"))
lon <- as.numeric(dimnames(tmp.annual)[[1]])
lat <- as.numeric(dimnames(tmp.annual)[[2]])
years <-as.numeric(dimnames(tmp.annual)[[3]])

pre.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/pre_annual_1901-2019.rds"))
pet.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/pet_annual_1901-2019.rds"))
vap.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/vap_annual_1901-2019.rds"))
cld.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/cld_annual_1901-2019.rds"))
RH.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/RH_annual_1901-2019.rds"))
es.annual <- readRDS(file = paste0(basedrive,"/sirius/data/CRU/es_annual_1901-2019.rds"))
MI.annual <- pre.annual/pet.annual

minyear_climatology1 <- 1901
maxyear_climatology1 <- 1930
minyear_climatology2 <- 1990
maxyear_climatology2 <- 2019
#  alt+cmd+E   : run from line to end
##########

#### just run: alt+cmd+E
titleclim <- paste0(maxyear_climatology2,"_",minyear_climatology2, "_difference_", maxyear_climatology1,"_",minyear_climatology1)
miny1 <- minyear_climatology1 - 1900
maxy1 <- maxyear_climatology1 - 1900
miny2 <- minyear_climatology2 - 1900
maxy2 <- maxyear_climatology2 - 1900
print(c(miny1,maxy1))
print(c(miny2,maxy2))

cld.mean <- apply(cld.annual[,,c(miny2:maxy2)],c(1,2),mean, na.rm=TRUE) - apply(cld.annual[,,c(miny1:maxy1)],c(1,2),mean, na.rm=TRUE)
tmp.mean <- apply(tmp.annual[,,c(miny2:maxy2)],c(1,2),mean, na.rm=TRUE) - apply(tmp.annual[,,c(miny1:maxy1)],c(1,2),mean, na.rm=TRUE)
pre.mean <- apply(pre.annual[,,c(miny2:maxy2)],c(1,2),mean, na.rm=TRUE) - apply(pre.annual[,,c(miny1:maxy1)],c(1,2),mean, na.rm=TRUE)
vap.mean <-apply(vap.annual[,,c(miny2:maxy2)],c(1,2),mean, na.rm=TRUE)- apply(vap.annual[,,c(miny1:maxy1)],c(1,2),mean, na.rm=TRUE)
pet.mean <- apply(pet.annual[,,c(miny2:maxy2)],c(1,2),mean, na.rm=TRUE)-apply(pet.annual[,,c(miny1:maxy1)],c(1,2),mean, na.rm=TRUE)
es.mean <- apply(es.annual[,,c(miny2:maxy2)],c(1,2),mean, na.rm=TRUE)-apply(es.annual[,,c(miny1:maxy1)],c(1,2),mean, na.rm=TRUE)
MI.mean <- apply(MI.annual[,,c(miny2:maxy2)],c(1,2),mean, na.rm=TRUE)-apply(MI.annual[,,c(miny1:maxy1)],c(1,2),mean, na.rm=TRUE)

RH.mean1 <- apply(RH.annual[,,c(miny1:maxy1)],c(1,2),mean, na.rm=TRUE)
RH.mean2 <- apply(RH.annual[,,c(miny2:maxy2)],c(1,2),mean, na.rm=TRUE)
RH.mean1[which(RH.mean1 >100, arr.ind = T)] <- 101
RH.mean2[which(RH.mean2 >100, arr.ind = T)] <- 101

#hist(RH.mean) # I have artificially added lot's of 101
RH.mean.for.plot <- RH.mean2- RH.mean1



larghe= 8.2


pdf(paste0(plotdrive,"/Anomalies/",titleclim,"_anomaly.pdf"),width = larghe, height = larghe*1.13)
par(mfrow=c(4,2))
par(family = 'serif')
par(mar=c(2.1,2.1,3.1,2.1))
#par(c(1, 1, 1, 3))
cutsp= seq(-3,3,by=0.5)

plot_CRU_slices(tmp.mean, colp=col_ipcc_temperature(13)[-7], moveticks = cutsp,
                title = paste0("Mean annual temperature anomaly \n",titleclim), colorbarlab = "[°C]")

cutsp= c(-960,-480,-240,-120,-60,-30,0,30,60,120,240,480,960)
plot_CRU_slices(pre.mean, colp=col_ipcc_precip(13)[-7],moveticks = cutsp, title = paste0("Mean annual precipitation anomaly \n",titleclim),colorbarlab = "[mm/yr]")

cutsp= seq(-3,3,by=0.5)
plot_CRU_slices(vap.mean, colp=col_ipcc_temperature(13)[-7], moveticks = cutsp,
                title = paste0("Mean annual water vapor pressure anomaly \n",titleclim), colorbarlab = "[hPa]")

cutsp= c(-160,-100,-70,-50,-30,-10,0,10,30,50,70,100,160)
plot_CRU_slices(pet.mean, colp = col_ipcc_precip(13)[-7],moveticks = cutsp,
                title = paste0("Mean annual potential evapotranspiration anomaly \n",titleclim), colorbarlab = "[mm/yr]")

cutsp= seq(-4.2,4.2,length.out = 13)
plot_CRU_slices(es.mean, colp=col_ipcc_temperature(13)[-7], moveticks = cutsp,
                title = paste0("Mean annual saturation vapor pressure anomaly \n",titleclim), colorbarlab = "[hPa]")

cutsp= c(0,0.05,0.1,0.2,0.50,0.75,1.5,3.1,-0.05,-0.1,-0.2,-0.50,-0.75,-1.5,-3.1)
plot_CRU_slices(MI.mean, colp = col_ipcc_precip(15)[-7],moveticks = cutsp,
                title = paste0("Mean annual climatic moisture index anomaly \n",titleclim), colorbar="MI")

#max(RH.mean.for.plot,na.rm=T)
cutsp= c(0,0.5,1,2,4,8,16,33,-0.5,-1,-2,-4,-8,-16,-33)
plot_CRU_slices(RH.mean.for.plot, col_ipcc_temperature(15)[-7],moveticks = cutsp,
                title=paste0("Mean annual relative humidity anomaly \n",titleclim), colorbarlab = "%")

max(cld.mean,na.rm=T)
cutsp= c(-10,-5,-3,-2,-1,-0.5,0,0.5,1,2,3,5,10)
plot_CRU_slices(cld.mean, colp = col_ipcc_precip(13)[-7],moveticks = cutsp,
                title = paste0("Mean annual cloud cover anomaly \n",titleclim), colorbarlab = "%")
dev.off()



pdf(paste0(plotdrive,"/Anomalies/",titleclim,"_zonal_anomaly_T_P_VAP_PET.pdf"),width = 7.5, height = 8.4375)
cexs =1.2
par(mfrow=c(2,2))
par(family='serif')
test<- apply(tmp.mean, 2, mean, na.rm=T)
plot(seq(-89.5,90,0.5),test,"l", main="Zonal temperature distribution on land anomaly",
     xaxt="n", ylab="[°C]", cex.axis = 1.1, xlab="Latitude",cex.lab=cexs)
axis(1, at = seq(-90, 90, by = 30), cex.axis=1.1)

test<- apply(pre.mean, 2, mean, na.rm=T)
plot(seq(-89.5,90,0.5),test,"l", main="Zonal precipitation distribution on land anomaly",
     xaxt="n", ylab="[mm/yr]", cex.axis = 1.1, xlab="Latitude",cex.lab=cexs)
axis(1, at = seq(-90, 90, by = 30), cex.axis=1.1)

test<- apply(vap.mean, 2, mean, na.rm=T)
test[347:348] <- NaN
plot(seq(-89.5,90,0.5),test,"l", main="Zonal vapor pressure distribution \n on land anomaly",
     xaxt="n", ylab="[hPa]", cex.axis = 1.1, xlab="Latitude",cex.lab=cexs)
axis(1, at = seq(-90, 90, by = 30), cex.axis=1.1)

test<- apply(pet.mean, 2, mean, na.rm=T)
test[347:348] <- NaN
plot(seq(-89.5,90,0.5),test,"l", main="Zonal potential evapotranspiration \n distribution on land anomaly",
     xaxt="n", ylab="[mm/yr]", cex.axis = 1.1, xlab="Latitude",cex.lab=cexs)
axis(1, at = seq(-90, 90, by = 30), cex.axis=1.1)
dev.off()


