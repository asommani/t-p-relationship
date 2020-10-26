# Do anomalies

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

plotdrive = paste0(basedrive,"/sirius/plots/CRU_plots")

source(paste0(basedrive,"/sirius/src/functions/stat_fun.R"))
source(paste0(basedrive,"/sirius/src/functions/plot_color_schemes.R"))
source(paste0(basedrive,"/sirius/src/functions/CRU_funs.R"))
library(ncdf4)
library(raster) # package for raster manipulation
library(rgdal) # package for geospatial analysis
library(ggplot2) # package for plotting
library(RColorBrewer)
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
MI.annual<-readRDS(file = paste0(basedrive,"/sirius/data/CRU/MI_annual_1901-2019.rds"))
#MI.annual <- pre.annual/pet.annual
#dimnames(MI.annual) <- dimnames(tmp.annual)
#saveRDS(MI.annual, file = paste0(basedrive,"/sirius/data/CRU/MI_annual_1901-2019.rds"))

wi= rep(rep(cos(lat*pi/180), each=length(lon)), dim(tmp.annual)[3])
scaledT <- weighted.scaling(tmp.annual,wi)
scaledP <- weighted.scaling(pre.annual,wi)
scaledV <- weighted.scaling(vap.annual,wi)


#######  Global plots
glob_plots <- F
if (glob_plots){
source(paste0(basedrive,"/sirius/src/CRU/Plot_global_means_and_variability.R"))
source(paste0(basedrive,"/sirius/src/CRU/Plot_scaled_global_trends.R"))
}

#Latitudinal 
lat_plots <- F
if(lat_plots){
source(paste0(basedrive,"/sirius/src/CRU/Plot_zonal_means_variability.R"))
}    

####### 


########## CLIMATOLOGY
minyear_climatology <- 1961
maxyear_climatology <- 1990
spacial_corrs <- F

#  alt+cmd+E   : run from line to end
##########

#### just run: alt+cmd+E
titleclim <- paste0(maxyear_climatology,"-",minyear_climatology)
miny <- minyear_climatology - 1900
maxy <- maxyear_climatology - 1900
print(c(miny,maxy))
cld.mean <- apply(cld.annual[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)
tmp.mean <- apply(tmp.annual[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)
pre.mean <- apply(pre.annual[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)
vap.mean <- apply(vap.annual[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)
pet.mean <- apply(pet.annual[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)
RH.mean <- apply(RH.annual[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)
es.mean <- apply(es.annual[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)
MI.mean <- apply(MI.annual[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)

#hist(RH.mean) # I have artificially added lot's of 101
RH.mean.for.plot <- RH.mean
RH.mean.for.plot[which(RH.mean.for.plot >100, arr.ind = T)] <- 101

MI.mean.for.plot <- MI.mean
MI.mean.for.plot[which(MI.mean.for.plot >4, arr.ind = T)] <- 4.1


larghe= 8.2

pdf(paste0(plotdrive,"/Climatologies/",titleclim,"_climatology.pdf"),width = larghe, height = larghe*1.13)
par(mfrow=c(4,2))
par(family = 'serif')
par(mar=c(2.1,2.1,3.1,2.1))
#par(c(1, 1, 1, 3))
plot_CRU_slices(tmp.mean, colp=col_ipcc_temperature(255),
                title = paste0("Mean annual temperature ",titleclim), colorbarlab = "[°C]")
cutsp=c(0,100,200,300,400,500,600,700,1000,2000,3000,4000,10000) #set breaks
plot_CRU_slices(pre.mean, colp=col_ipcc_sequential_blue(13), moveticks = cutsp, title = paste0("Mean annual precipitation ",titleclim),colorbarlab = "[mm/yr]")
plot_CRU_slices(vap.mean, 
                title = paste0("Mean annual water vapor pressure ",titleclim), colorbarlab = "[hPa]")
plot_CRU_slices(pet.mean, colp = colorRampPalette(brewer.pal(9,"Spectral")[-1])(255),
                title = paste0("Mean annual potential evapotranspiration ",titleclim), colorbarlab = "[mm/yr]")
plot_CRU_slices(es.mean, 
                title = paste0("Mean annual saturation vapor pressure ",titleclim), colorbarlab = "[hPa]")
plot_CRU_slices(MI.mean.for.plot, 
                title = paste0("Mean annual climatic moisture index ",titleclim), colorbar="MI")
plot_CRU_slices(RH.mean.for.plot, 
                title=paste0("Mean annual relative humidity ",titleclim), colorbarlab = "%")
plot_CRU_slices(cld.mean, colp=colorRampPalette(brewer.pal(9,"Greys")[-9])(255), 
                title = paste0("Mean annual cloud cover ",titleclim), colorbarlab = "%")
dev.off()


# T-P spacial corrs global and for the pollen sites 
if (spacial_corrs){
        source(paste0(basedrive,"/sirius/src/CRU/spacial_corrs.R"))
}

pdf(paste0(plotdrive,"/Climatologies/",titleclim,"_zonal_T_P_VAP_PET.pdf"),width = 7.5, height = 8.4375)
cexs =1.2
par(mfrow=c(2,2))
par(family='serif')
test<- apply(tmp.mean, 2, mean, na.rm=T)
plot(seq(-89.5,90,0.5),test,"l", main="Zonal temperature distribution on land",
     xaxt="n", ylab="[°C]", cex.axis = 1.1, xlab="Latitude",cex.lab=cexs)
axis(1, at = seq(-90, 90, by = 30), cex.axis=1.1)

test<- apply(pre.mean, 2, mean, na.rm=T)
plot(seq(-89.5,90,0.5),test,"l", main="Zonal precipitation distribution on land",
     xaxt="n", ylab="[mm/yr]", cex.axis = 1.1, xlab="Latitude",cex.lab=cexs)
axis(1, at = seq(-90, 90, by = 30), cex.axis=1.1)

test<- apply(vap.mean, 2, mean, na.rm=T)
test[347:348] <- NaN
plot(seq(-89.5,90,0.5),test,"l", main="Zonal vapor pressure distribution \n on land",
     xaxt="n", ylab="[hPa]", cex.axis = 1.1, xlab="Latitude",cex.lab=cexs)
axis(1, at = seq(-90, 90, by = 30), cex.axis=1.1)

test<- apply(pet.mean, 2, mean, na.rm=T)
test[347:348] <- NaN
plot(seq(-89.5,90,0.5),test,"l", main="Zonal potential evapotranspiration \n distribution on land",
     xaxt="n", ylab="[mm/yr]", cex.axis = 1.1, xlab="Latitude",cex.lab=cexs)
axis(1, at = seq(-90, 90, by = 30), cex.axis=1.1)
dev.off()


