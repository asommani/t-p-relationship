# Do T-P correlations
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
library(zoo)
library(corrplot)
library(nest)
smooth <- function(x,lowpass){gaussdetr(zoo(x, order.by = c(1901:2019)),lowpass)$Xsmooth}


tmp.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/tmp_annual_1901-2019.rds"))
lon <- as.numeric(dimnames(tmp.annual)[[1]])
lat <- as.numeric(dimnames(tmp.annual)[[2]])
pre.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/pre_annual_1901-2019.rds"))
vap.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/vap_annual_1901-2019.rds"))
es.annual <- readRDS(file = paste0(basedrive,"/sirius/data/CRU/es_annual_1901-2019.rds"))




wi= rep(rep(cos(lat*pi/180), each=length(lon)), dim(tmp.annual)[3])
scaledT <- weighted.scaling(tmp.annual,wi)
scaledP <- weighted.scaling(pre.annual,wi)
scaledV <- weighted.scaling(vap.annual,wi)

#weighted_global_mean(tmp.annual,wi) mean


## Zonal correlations
ts_latitudes <-apply(tmp.annual,c(2,3),mean,na.rm=T)
ps_latitudes <-apply(pre.annual,c(2,3),mean,na.rm=T)
vap_latitudes <-apply(vap.annual,c(2,3),mean,na.rm=T)

ts_lons <- apply(tmp.annual,c(1,3),weighted.mean,cos(lat*pi/180),na.rm=T)
ps_lons <- apply(pre.annual,c(1,3),weighted.mean,cos(lat*pi/180),na.rm=T)
vap_lons <- apply(vap.annual,c(1,3),weighted.mean,cos(lat*pi/180),na.rm=T)

latcorrVAP_P<- correlation_vect_latitudinal_element_wise(vap_latitudes,ps_latitudes)
latcorrVAP_T<- correlation_vect_latitudinal_element_wise(vap_latitudes,ts_latitudes)
latcorrT_P<- correlation_vect_latitudinal_element_wise(ts_latitudes,ps_latitudes)

loncorrT_P <- correlation_vect_latitudinal_element_wise(ts_lons,ps_lons)
mean(loncorrT_P)
loncorrV_T <- correlation_vect_latitudinal_element_wise(ts_lons,vap_lons)
mean(loncorrV_T)
loncorrP_V <- correlation_vect_latitudinal_element_wise(ps_lons,vap_lons)
mean(loncorrP_V)


mean(latcorrT_P,na.rm=T) #0.033 very small as well 
wmTP<- weighted.mean(latcorrT_P,cos(lat*pi/180),na.rm=T) #-0.0124... when I weight it the annual values gets negative along the latitudes!

mean(latcorrVAP_T,na.rm=T) #0.92 # even more positive!
wmVT<- weighted.mean(latcorrVAP_T,cos(lat*pi/180),na.rm=T) #0.93

mean(latcorrVAP_P,na.rm=T) # 0.095 
wmVP<-weighted.mean(latcorrVAP_P,cos(lat*pi/180),na.rm=T) #0.056 # when I weight it it gets smaller... 


########## Lats and Lons
########
pdf(paste0(plotdrive,"/Correlations/zonal_and_longitudinal_annual_correlations_1901-2019.pdf"),width = 10, height = 5)
par(mfcol=c(2,3))
par(mar=c(4.1,4.1,3.1,1.1))

plot(dimnames(ts_latitudes)[[1]],latcorrT_P,type="l", 
     main=paste0("Zonal Tann-Pann corr. r: ", 
                 round(wmTP,3)),
     xlim=c(-80,80),ylim=c(-0.9,0.9),xlab="Latitude",ylab="Correlation",
     xaxt="n")
axis(1, at =c(-80,-60,-40,-20,0,20,40,60,80))
axis(2, at =c(-0.75,-0.5,-0.25,0,0.25,0.5,0.75), labels = F)
abline(h=c(-0.75,-0.5,-0.25,0.25,0.5,0.75), v=c(-80,-60,-40,-20,0,20,40,60,80), col="gray", lty=3)
abline(h=0, col="coral", lty=3)

plot(dimnames(ts_lons)[[1]],loncorrT_P,type="l", 
     main=paste0("Longitudinal Tann-Pann corr. r: ", 
                 round(mean(loncorrT_P,na.rm=T),3)),
     xlim=c(-180,180),ylim=c(-0.9,0.9),xlab="Longitude",ylab="Correlation",
     xaxt="n")
axis(1, at =c(-180,-135,-90,-45,0,45,90,135,180))
axis(2, at =c(-0.75,-0.5,-0.25,0,0.25,0.5,0.75), labels = F)
abline(h=c(-0.75,-0.5,-0.25,0.25,0.5,0.75), v=c(-180,-135,-90,-45,0,45,90,135,180), col="gray", lty=3)
abline(h=0, col="coral", lty=3)


plot(dimnames(ts_latitudes)[[1]],latcorrVAP_P,type="l", 
     main=paste0("Zonal Pann-Vann corr. r: ", 
                 round(wmVP ,3)),
     xlim=c(-80,80),ylim=c(-0.9,0.9),xlab="Latitude",ylab="Correlation",
     xaxt="n")
axis(1, at =c(-80,-60,-40,-20,0,20,40,60,80))
axis(2, at =c(-0.75,-0.5,-0.25,0,0.25,0.5,0.75), labels = F)
abline(h=c(-0.75,-0.5,-0.25,0.25,0.5,0.75), v=c(-80,-60,-40,-20,0,20,40,60,80), col="gray", lty=3)
abline(h=0, col="coral", lty=3)


plot(dimnames(ts_lons)[[1]],loncorrP_V,type="l", 
     main=paste0("Longitudinal Pann-Vann corr. r: ", 
                 round(mean(loncorrP_V,na.rm=T),3)),
     xlim=c(-180,180),ylim=c(-0.9,0.9),xlab="Longitude",ylab="Correlation",
     xaxt="n")
axis(1, at =c(-180,-135,-90,-45,0,45,90,135,180))
axis(2, at =c(-0.75,-0.5,-0.25,0,0.25,0.5,0.75), labels = F)
abline(h=c(-0.75,-0.5,-0.25,0.25,0.5,0.75), v=c(-180,-135,-90,-45,0,45,90,135,180), col="gray", lty=3)
abline(h=0, col="coral", lty=3)

plot(dimnames(ts_latitudes)[[1]],latcorrVAP_T,type="l", 
     main=paste0("Zonal Tann-Vann corr. r: ", 
                 round(wmVT,3)),
     xlim=c(-80,80),ylim=c(-0.9,0.9),xlab="Latitude",ylab="Correlation",
     xaxt="n")
axis(1, at =c(-80,-60,-40,-20,0,20,40,60,80))
axis(2, at =c(-0.75,-0.5,-0.25,0,0.25,0.5,0.75), labels = F)
abline(h=c(-0.75,-0.5,-0.25,0.25,0.5,0.75), v=c(-80,-60,-40,-20,0,20,40,60,80), col="gray", lty=3)
abline(h=0, col="coral", lty=3)

plot(dimnames(ts_lons)[[1]],loncorrV_T,type="l", 
     main=paste0("Longitudinal Tann-Vann corr. r: ", 
                 round(mean(loncorrV_T,na.rm=T),3)),
     xlim=c(-180,180),ylim=c(-0.9,0.9),xlab="Longitude",ylab="Correlation",
     xaxt="n")
axis(1, at =c(-180,-135,-90,-45,0,45,90,135,180))
axis(2, at =c(-0.75,-0.5,-0.25,0,0.25,0.5,0.75), labels = F)
abline(h=c(-0.75,-0.5,-0.25,0.25,0.5,0.75), v=c(-180,-135,-90,-45,0,45,90,135,180), col="gray", lty=3)
abline(h=0, col="coral", lty=3)
dev.off()
#####

#### Zonal lon per timescale
#######
pdf(paste0(plotdrive,"/Correlations/zon_lat_T-P_per_timeseries_2019.pdf"),width = 6.5, height = 2.4*6)
par(mfrow= c(6,2))

latcorrT_P<- correlation_vect_latitudinal_element_wise(ts_latitudes,ps_latitudes)
wmTP<- weighted.mean(latcorrT_P,cos(lat*pi/180),na.rm=T) #-0.0124... when I weight it the annual values gets negative along the latitudes!

plot(dimnames(ts_latitudes)[[1]],latcorrT_P,type="l", 
     main=paste0("Zonal Tann-Pann corr. r: ", 
                 round(wmTP,3)),
     xlim=c(-80,80),ylim=c(-0.9,0.9),xlab="Latitude",ylab="Correlation",
     xaxt="n")
axis(1, at =c(-80,-60,-40,-20,0,20,40,60,80))
axis(2, at =c(-0.75,-0.5,-0.25,0,0.25,0.5,0.75), labels = F)
abline(h=c(-0.75,-0.5,-0.25,0.25,0.5,0.75), v=c(-80,-60,-40,-20,0,20,40,60,80), col="gray", lty=3)
abline(h=0, col="coral", lty=3)

loncorrT_P <- correlation_vect_latitudinal_element_wise(ts_lons,ps_lons)
mean(loncorrT_P)

plot(dimnames(ts_lons)[[1]],loncorrT_P,type="l", 
     main=paste0("Longitudinal Tann-Pann corr. r: ", 
                 round(mean(loncorrT_P,na.rm=T),3)),
     xlim=c(-180,180),ylim=c(-0.9,0.9),xlab="Longitude",ylab="Correlation",
     xaxt="n")
axis(1, at =c(-180,-135,-90,-45,0,45,90,135,180))
axis(2, at =c(-0.75,-0.5,-0.25,0,0.25,0.5,0.75), labels = F)
abline(h=c(-0.75,-0.5,-0.25,0.25,0.5,0.75), v=c(-180,-135,-90,-45,0,45,90,135,180), col="gray", lty=3)
abline(h=0, col="coral", lty=3)

for (lowpass in c(2,5,10,20,50)){
     tsmooth<- aperm(apply(ts_latitudes,1, smooth,lowpass),c(2,1))
     psmooth<- aperm(apply(ps_latitudes,1, smooth,lowpass),c(2,1))
     latcorrT_P <- correlation_vect_latitudinal_element_wise(tsmooth,psmooth)
     wmTP<- weighted.mean(latcorrT_P,cos(lat*pi/180),na.rm=T)

plot(dimnames(ts_latitudes)[[1]],latcorrT_P,type="l", 
     main=paste0("Zonal T-P corr.\n timescale: ",lowpass," years, r: ", 
                 round(wmTP,3)),
     xlim=c(-80,80),ylim=c(-0.9,0.9),xlab="Latitude",ylab="Correlation",
     xaxt="n")
axis(1, at =c(-80,-60,-40,-20,0,20,40,60,80))
axis(2, at =c(-0.75,-0.5,-0.25,0,0.25,0.5,0.75), labels = F)
abline(h=c(-0.75,-0.5,-0.25,0.25,0.5,0.75), v=c(-80,-60,-40,-20,0,20,40,60,80), col="gray", lty=3)
abline(h=0, col="coral", lty=3)

tsmooth<- aperm(apply(ts_lons,1, smooth,lowpass),c(2,1))
psmooth<- aperm(apply(ps_lons,1, smooth,lowpass),c(2,1))
loncorrT_P <- correlation_vect_latitudinal_element_wise(tsmooth,psmooth)

plot(dimnames(ts_lons)[[1]],loncorrT_P,type="l", 
     main=paste0("Longitudinal T-P corr.\n timescale: ",lowpass," years, r: ", 
                 round(mean(loncorrT_P,na.rm=T),3)),
     xlim=c(-180,180),ylim=c(-0.9,0.9),xlab="Longitude",ylab="Correlation",
     xaxt="n")
axis(1, at =c(-180,-135,-90,-45,0,45,90,135,180))
axis(2, at =c(-0.75,-0.5,-0.25,0,0.25,0.5,0.75), labels = F)
abline(h=c(-0.75,-0.5,-0.25,0.25,0.5,0.75), v=c(-180,-135,-90,-45,0,45,90,135,180), col="gray", lty=3)
abline(h=0, col="coral", lty=3)

}
dev.off()
#######

#### Global:
wi <- rep(cos(lat*pi/180), each=length(lon))

ts_global <- apply(tmp.annual, 3, weighted_global_mean, wi) 
ps_global_sum <- apply(pre.annual, 3, sum, na.rm = T) 
ps_global <- apply(pre.annual, 3, weighted_global_mean, wi) 
vap_global <- apply(vap.annual, 3, weighted_global_mean, wi) 


dfglob <- data.frame(ts_global,vap_global,ps_global_sum, ps_global)
print(cor(dfglob))
pdf(paste0(plotdrive,"/Correlations/global_annual_correlations_1901-2019.pdf"),width = 4, height = 4)
par(mar=c(1.1,4.1,4.1,3.1))
corrplot(cor(dfglob), method= 'number', col= corrcol)
dev.off()


lowpass = 1
zts <- gaussdetr(zoo(ts_global, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
zps <- gaussdetr(zoo(ps_global, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
zpsum <- gaussdetr(zoo(ps_global_sum, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
cor(zts,zps)#,zpsum))

lowpasses <- c(1:50)
tp_corr_per_timescale <- rep(NA, length(lowpasses))
tpsum_corr_per_timescale <- rep(NA, length(lowpasses))

for(l in seq(length(lowpasses))){
  lowpass <- lowpasses[l]
  zts <- gaussdetr(zoo(ts_global, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
  zps <- gaussdetr(zoo(ps_global, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
  zpsum <- gaussdetr(zoo(ps_global_sum, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth

  tp_corr_per_timescale[l] <- cor(zts,zps)
  tpsum_corr_per_timescale[l] <- cor(zts,zpsum)
}


pdf(paste0(plotdrive,"/Correlations/global_t-P_corr_per_timeseries_1901-2019.pdf"),width = 6, height = 6.8)
par(mar=c(4.1, 4.1, 4.1, 2.1))
par(mfrow=c(2,1))
plot(lowpasses,tp_corr_per_timescale, main ="Global T-Pmean corr 1901-2019 \n per timescale (Gauss. smooth)", xlab="timescale",ylab="correlation")
plot(lowpasses,tpsum_corr_per_timescale, main ="Global T-Psum corr 1901-2019 \n per timescale (Gauss. smooth)", xlab="timescale",ylab="correlation")
dev.off()


# same only for last 40 years

lowpasses <- c(1:15)
tp_corr_per_timescale <- rep(NA, length(lowpasses))
tpsum_corr_per_timescale <- rep(NA, length(lowpasses))
for(l in seq(length(lowpasses))){
  lowpass <- lowpasses[l]
  zts <- gaussdetr(zoo(ts_global[80:119], order.by = as.numeric(names(ts_global[80:119]))),lowpass)$Xsmooth
  zps <- gaussdetr(zoo(ps_global[80:119], order.by = as.numeric(names(ts_global[80:119]))),lowpass)$Xsmooth
  zpsum <- gaussdetr(zoo(ps_global_sum[80:119], order.by = as.numeric(names(ts_global[80:119]))),lowpass)$Xsmooth
  
  tp_corr_per_timescale[l] <- cor(zts,zps)
  tpsum_corr_per_timescale[l] <- cor(zts,zpsum)
}


pdf(paste0(plotdrive,"/Correlations/global_t-P_corr_per_timeseries_1980-2019.pdf"),width = 6, height = 6.8)
par(mar=c(4.1, 4.1, 4.1, 2.1))
par(mfrow=c(2,1))
plot(lowpasses,tp_corr_per_timescale, main ="Global T-Pmean corr 1980-2019 \n per timescale (Gauss. smooth)", xlab="timescale",ylab="correlation")
plot(lowpasses,tpsum_corr_per_timescale, main ="Global T-Psum corr 1980-2019 \n per timescale (Gauss. smooth)", xlab="timescale",ylab="correlation")
dev.off()


#### word wide!:

corr.annual <- correlation_array_nc_element_wise(tmp.annual,pre.annual)

timescales <- c(5,10,20)
plist <- list()
tlist <- list()
corrlist <- list()
for (i in seq(length(timescales))){
  print(i)
  plist[[i]] <- aperm(apply(pre.annual,c(1,2),smooth,timescales[i]),c(2,3,1))
  tlist[[i]] <- aperm(apply(tmp.annual,c(1,2),smooth,timescales[i]),c(2,3,1))
  corrlist[[i]] <- correlation_array_nc_element_wise(tlist[[i]],plist[[i]])
}
names(corrlist) <- timescales
names(tlist) <- timescales
names(plist) <- timescales

pdf(paste0(plotdrive,"/Correlations/T-P_cors_different_timescales_1901-2019.pdf"),width = 5, height = 7*(4/3))
par(mfrow=c(4,1))
par(mar=c(2.1,2.1,3.1,2.1))
plot_CRU_slices(corr.annual, colp = col_ipcc_temperature(255), 
                title = paste0("Annual mean T-P correlation for 1901-2019 \n weighted mean value: "
                               ,round(mean(corr.annual,na.rm=T),3)), colNAs = "gray")
for (i in seq(length(timescales))){
  plot_CRU_slices(corrlist[[i]], colp = col_ipcc_temperature(255), 
                  title = paste0(timescales[i],"yr timescale (Gauss. smooth) mean T-P correlation for 1901-2019 \n weighted mean value: "
                                 ,round(weighted_global_mean(corrlist[[i]]),3)), colNAs = "gray")
}
dev.off()















