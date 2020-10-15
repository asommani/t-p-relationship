# Do climatologies for 1901-2019 and 1961-1990

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

plotdrive = paste0(basedrive,"/sirius/plots/CRU_plots")

source(paste0(basedrive,"/sirius/src/functions/plot_color_schemes.R"))
source(paste0(basedrive,"/sirius/src/CRU/CRU_funs.R"))
library(ncdf4)
library(raster) # package for raster manipulation
library(rgdal) # package for geospatial analysis
library(ggplot2) # package for plotting
library(RColorBrewer)
library(plot.matrix)
library(viridis)

tmp.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/tmp_annual_1901-2019.rds"))
lon <- as.numeric(dimnames(tmp.annual)[[1]])
lat <- as.numeric(dimnames(tmp.annual)[[2]])
years <-as.numeric(dimnames(tmp.annual)[[3]])
pre.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/pre_annual_1901-2019.rds"))
pet.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/pet_annual_1901-2019.rds"))
vap.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/vap_annual_1901-2019.rds"))
cld.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/cld_annual_1901-2019.rds"))


#es.annual <- apply(tmp.annual, c(1,2), es)
#es.annual <- aperm(es.annual, c(2,3,1))
#RH.annual <- vap.annual/es.annual
#dim(RH.annual)
#sum(RH.annual>1, na.rm=T)/sum(RH.annual>=0, na.rm=T)*100
# 25.86% !!
#RH.annual[which(RH.annual >1, arr.ind = T)] <- 1.2


####### Zonal longitudinal and global averages!
####### 
#### Global temperature on land 
library(zoo)
ts_global <- apply(tmp.annual,3,mean,na.rm=T)
ps_global <- apply(pre.annual,3,mean,na.rm=T)
vap_global <- apply(vap.annual,3,mean,na.rm=T)
par(family="serif")


sd_as_vect <- function(matrix){return(sqrt(var(as.vector(matrix),na.rm=T)))}
ts_global_sd <- apply(tmp.annual,3,sd_as_vect)
ps_global_sd <- apply(pre.annual,3,sd_as_vect)
vap_global_sd <- apply(vap.annual,3,sd_as_vect)

pdf(paste0(plotdrive,"/Global_T-P-Vapor_on_land_timeseries_with_five_yr_movave.pdf"), width = 6.8, height = 8.6)
cexs.ax=1.8
cexs.main = 1.8
cexs = 1.8
par(mfrow=c(3,1))
par(mar=c(4.1,5.1,4.1,1.1))
par(family='serif')
plot(c(1901:2019),ts_global, type='l', xlab="year", ylab="[°C]",
     main= paste0("Global mean annual temperature on land"),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)

lines(c(1903:2017),rollmean(ts_global,5), type="l", col="brown")

plot(c(1901:2019),vap_global, type='l', xlab="year", ylab="[hPa]",
     main= paste0("Global mean annual vapor pressure on land ")
     ,col="darkorange4",
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
lines(c(1903:2017),rollmean(vap_global,5), type="l", col="goldenrod2")

plot(c(1901:2019),ps_global,type='l', col="darkslateblue", xlab="year", ylab="[mm/yr]",
     main=paste0("Global annual precipitation on land  \n corr T-Vap: ", 
                round(cor(ts_global,vap_global),2),", corr P-Vap: ",
                round(cor(ps_global,vap_global),2), ", corr P-T: ",
                round(cor(ts_global,ps_global),2)),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)

lines(c(1903:2017),rollmean(ps_global,5), type="l", col="dodgerblue2")

dev.off()


pdf(paste0(plotdrive,"/Global_variability_of_T-P-Vapor_on_land_timeseries_with_five_yr_movave.pdf"), width = 6.8, height = 8.6)
cexs.ax=1.8
cexs.main = 1.8
cexs = 1.8
par(mfrow=c(3,1))
par(mar=c(4.1,5.1,4.1,1.1))
par(family='serif')
plot(c(1901:2019),ts_global_sd, type='l', xlab="year", ylab="[°C]",
     main= paste0("Global standard deviation of mean annual temperature on land per year"),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)

lines(c(1903:2017),rollmean(ts_global_sd,5), type="l", col="brown")
abline(h=mean(ts_global_sd), col="grey20",lty=3)

plot(c(1901:2019),vap_global_sd, type='l', xlab="year", ylab="[hPa]",
     main= paste0("Global standard deviation of mean annual vapor pressure on land per year")
     ,col="darkorange4",
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
lines(c(1903:2017),rollmean(vap_global_sd,5), type="l", col="goldenrod2")
abline(h=mean(vap_global_sd), col="grey20",lty=3)

plot(c(1901:2019),ps_global_sd,type='l', col="darkslateblue", xlab="year", ylab="[mm/yr]",
     main=paste0("Global standard deviation of annual precipitation on land per year \n corr sd T-Vap: ", 
                 round(cor(ts_global_sd,vap_global_sd),2),", corr sd P-Vap: ",
                 round(cor(ps_global_sd,vap_global_sd),2), ", corr sd P-T: ",
                 round(cor(ts_global_sd,ps_global_sd),2)),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)

lines(c(1903:2017),rollmean(ps_global_sd,5), col="dodgerblue2")
abline(h=mean(ps_global_sd), col="grey20",lty=3)

dev.off()




# pdf(paste0(plotdrive,"/Global_T-P_on_land_timeseries_with_five_yr_movave.pdf"),width = 7, height = 8)
# par(mfrow=c(2,1))
# plot(c(1901:2019),ts_global, type='l', xlab="year", ylab="[°C]",
#      main= paste0("Global mean annual temperature on land. Cor T-P: ", round(cor(ts_global,ps_global),2)))
# lines(c(1903:2017),rollmean(ts_global), type="l", col="brown")
# plot(c(1901:2019),ps_global,type='l', col="darkslateblue", xlab="year", ylab="[mm/year]",
#      main="Global annual precipitation on land")
# lines(c(1903:2017),rollmean(ps_global,5), type="l", col="dodgerblue2")
# dev.off()


#Latitudinal 
ts_latitudes <- apply(tmp.annual,c(2,3),mean,na.rm=T)
ps_latitudes <- apply(pre.annual,c(2,3),mean,na.rm=T)
vap_latitudes <- apply(vap.annual,c(2,3),mean,na.rm=T)
ts_latitudes <-  apply(ts_latitudes, 2, rev)
ps_latitudes <-  apply(ps_latitudes, 2, rev)
vap_latitudes <-  apply(vap_latitudes, 2, rev)

ts_latitudes_sd <- apply(tmp.annual,c(2,3),sd,na.rm=T)
ps_latitudes_sd <- apply(pre.annual,c(2,3),sd,na.rm=T)
vap_latitudes_sd <- apply(vap.annual,c(2,3),sd,na.rm=T)
ts_latitudes_sd <-  apply(ts_latitudes_sd, 2, rev)
ps_latitudes_sd <-  apply(ps_latitudes_sd, 2, rev)
vap_latitudes_sd <-  apply(vap_latitudes_sd, 2, rev)

ts_sd_lat_means <- apply(ts_latitudes_sd,1,mean,na.rm=T)
vap_sd_lat_means <- apply(vap_latitudes_sd,1,mean,na.rm=T)
ps_sd_lat_means <- apply(ps_latitudes_sd,1,mean,na.rm=T)

pdf(paste0(plotdrive,"/zonal_T_P_vap_variability_timeseries.pdf"),width = 7, height = 10)
par(mfrow=c(3,1))
par(family='serif')
par(mar=c(2.1,2.1,3.1,4.1))
plot(ts_latitudes_sd/ts_sd_lat_means,border=NA, col=colorRampPalette(brewer.pal(11,"Spectral"))(120), main = "Latitudinal standard deviation of mean annual temperature per year \n normalized per latitude")
plot(vap_latitudes_sd/vap_sd_lat_means,border=NA, col=colorRampPalette(brewer.pal(11,"Spectral"))(120), main = "Latitudinal standard deviation of mean annual vapor pressure per year \n normalized per latitude")
n <- ps_latitudes_sd/ps_sd_lat_means
n[which(n>2, arr.ind = T)] <- NA
plot(n,border=NA, col=colorRampPalette(brewer.pal(11,"Spectral"))(120), main = "Latitudinal standard deviation of annual precipitation per year \n normalized per latitude" )
plot(ts_latitudes_sd,border=NA, col=colorRampPalette(brewer.pal(11,"Spectral"))(120), main = "Latitudinal standard deviation of mean annual temperature per year")
plot(vap_latitudes_sd,border=NA, col=colorRampPalette(brewer.pal(11,"Spectral"))(120), main = "Latitudinal standard deviation of mean annual vapor pressure per year")
plot(ps_latitudes_sd,border=NA, col=colorRampPalette(brewer.pal(11,"Spectral"))(120), main = "Latitudinal standard deviation of annual precipitation per year" )


dev.off()

plot(vap_latitudes_sd[180,])


pdf(paste0(plotdrive,"/zonal_T_P_timeseries.pdf"),width = 8, height = 10)
par(mfrow=c(2,1))
par(mar=c(2.1,2.1,3.1,4.1))
plot(ts_latitudes,border=NA, col=colorRampPalette(brewer.pal(11,"Spectral"))(120), main = "Latitudinal mean annual temperature" )
plot(ps_latitudes,border=NA, col=colorRampPalette(brewer.pal(11,"Spectral"))(120), main = "Latitudinal annual precipitation" )
dev.off()


latcorrVAP_P<- correlation_vect_latitudinal_element_wise(vap_latitudes,ps_latitudes)
latcorrVAP_T<- correlation_vect_latitudinal_element_wise(vap_latitudes,ts_latitudes)
latcorr<- correlation_vect_latitudinal_element_wise(ts_latitudes,ps_latitudes)

mean(latcorr, na.rm=T) #0.03
mean(latcorrVAP_T, na.rm=T) #0.92
mean(latcorrVAP_P, na.rm=T) #0.09

# long T -P 
ts_lons <- apply(tmp.annual,c(1,3),mean,na.rm=T)
ps_lons <- apply(pre.annual,c(1,3),mean,na.rm=T)
ts_lons <-  apply(ts_lons, 2, rev)
ps_lons <-  apply(ps_lons, 2, rev)
loncorr <- correlation_vect_latitudinal_element_wise(ts_lons,ps_lons)
mean(loncorr, na.rm=T) #0.102

pdf(paste0(plotdrive,"/longitudinal_T_P_timeseries.pdf"),width = 8, height = 10)
par(mfrow=c(2,1))
par(mar=c(2.1,2.1,3.1,4.1))
plot(ts_lons,border=NA, col=colorRampPalette(brewer.pal(11,"Spectral"))(120), main = "Latitudinal mean annual temperature" )
plot(ps_lons,border=NA, col=colorRampPalette(brewer.pal(11,"Spectral"))(120), main = "Latitudinal annual precipitation" )
dev.off()



pdf(paste0(plotdrive,"/zonal_and_latitudinal_annual_T-P_correlations_1901-2019.pdf"),width = 7, height = 8)
par(mfrow=c(2,1))
par(mar=c(4.1,4.1,3.1,1.1))

plot(dimnames(ts_latitudes)[[1]],latcorr,type="l", 
     main=paste0("Zonal correlation between mean annual \n temperature and precipitaion 1901-2019. Mean corr: ", 
                 round(mean(latcorr,na.rm=T),3)),
     xlim=c(-80,80),ylim=c(-0.9,0.9),xlab="Latitude",ylab="Correlation",
     xaxt="n")
axis(1, at =c(-80,-60,-40,-20,0,20,40,60,80))
axis(2, at =c(-0.75,-0.5,-0.25,0,0.25,0.5,0.75), labels = F)
abline(h=c(-0.75,-0.5,-0.25,0.25,0.5,0.75), v=c(-80,-60,-40,-20,0,20,40,60,80), col="gray", lty=3)
abline(h=0, col="coral", lty=3)

plot(dimnames(ts_lons)[[1]],loncorr,type="l", 
     main=paste0("Longitudinal correlation between mean annual \n temperature and precipitaion 1901-2019. Mean corr: ", 
                 round(mean(loncorr,na.rm=T),3)),
     xlim=c(-180,180),ylim=c(-0.9,0.9),xlab="Longitude",ylab="Correlation",
     xaxt="n")
axis(1, at =c(-180,-135,-90,-45,0,45,90,135,180))
axis(2, at =c(-0.75,-0.5,-0.25,0,0.25,0.5,0.75), labels = F)
abline(h=c(-0.75,-0.5,-0.25,0.25,0.5,0.75), v=c(-180,-135,-90,-45,0,45,90,135,180), col="gray", lty=3)
abline(h=0, col="coral", lty=3)
dev.off()



pdf(paste0(plotdrive,"/zonal_correlations_between_Temp_Prec_and_Vapor.pdf"),width = 7, height = 8)
cexs.ax=1.8
cexs.main = 1.8
cexs = 1.8
par(mar=c(4.1,5.1,4.1,1.1))
par(mfrow=c(3,1))
par(family='serif')
plot(dimnames(ts_latitudes)[[1]],latcorr,type="l", 
     main=paste0("Zonal correlation between mean annual \n temperature and precipitaion 1901-2019. Mean corr: ", 
                 round(mean(latcorr,na.rm=T),3)),
     xlim=c(-80,80),ylim=c(-0.9,0.9),xlab="Latitude",ylab="Correlation",
     xaxt="n", cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
axis(1, at =c(-80,-60,-40,-20,0,20,40,60,80),cex.axis=cexs.ax)
axis(2, at =c(-0.75,-0.5,-0.25,0,0.25,0.5,0.75), labels = F)
abline(h=c(-0.75,-0.5,-0.25,0.25,0.5,0.75), v=c(-80,-60,-40,-20,0,20,40,60,80), col="gray", lty=3)
abline(h=0, col="coral", lty=3)

plot(dimnames(ts_latitudes)[[1]],latcorrVAP_P,type="l", 
     main=paste0("Zonal correlation between mean annual \n precipitation and vapor pressure 1901-2019. Mean corr: ", 
                 round(mean(latcorrVAP_P,na.rm=T),3)),
     xlim=c(-80,80),ylim=c(-0.9,0.9),xlab="Latitude",ylab="Correlation",
     xaxt="n", cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
axis(1, at =c(-80,-60,-40,-20,0,20,40,60,80),cex.axis=cexs.ax)
axis(2, at =c(-0.75,-0.5,-0.25,0,0.25,0.5,0.75), labels = F)
abline(h=c(-0.75,-0.5,-0.25,0.25,0.5,0.75), v=c(-80,-60,-40,-20,0,20,40,60,80), col="gray", lty=3)
abline(h=0, col="coral", lty=3)

plot(dimnames(ts_latitudes)[[1]],latcorrVAP_T,type="l", 
     main=paste0("Zonal correlation between mean annual \n temperature and vapor pressure 1901-2019. Mean corr: ", 
                 round(mean(latcorrVAP_T,na.rm=T),3)),
     xlim=c(-80,80),ylim=c(-1,1),xlab="Latitude",ylab="Correlation",
     xaxt="n", cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
axis(1, at =c(-80,-60,-40,-20,0,20,40,60,80),cex.axis=cexs.ax)
axis(2, at =c(-0.75,-0.5,-0.25,0,0.25,0.5,0.75), labels = F)
abline(h=c(-0.75,-0.5,-0.25,0.25,0.5,0.75), v=c(-80,-60,-40,-20,0,20,40,60,80), col="gray", lty=3)
abline(h=0, col="coral", lty=3)
dev.off()



####### 


#### CLIMATOLOGY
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

es.mean <- apply(tmp.mean, c(1,2), es) #saturation vapor pressure
MI.mean <- pre.mean/pet.mean
RH.mean <- vap.mean*100/es.mean

#hist(RH.mean) # I have artificially added lot's of 101
RH.mean.for.plot <- RH.mean
RH.mean.for.plot[which(RH.mean.for.plot >100, arr.ind = T)] <- 101

MI.mean.for.plot <- MI.mean
MI.mean.for.plot[which(MI.mean.for.plot >4, arr.ind = T)] <- 4.1


larghe= 8.2

pdf(paste0(plotdrive,"/",titleclim,"_climatology.pdf"),width = larghe, height = larghe*1.13)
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
                title = paste0("Annual potential evapotranspiration ",titleclim), colorbarlab = "[mm/yr]")
plot_CRU_slices(es.mean, 
                title = paste0("Mean annual saturation vapor pressure ",titleclim), colorbarlab = "[hPa]")
plot_CRU_slices(MI.mean.for.plot, 
                title = paste0("Mean annual climatic moisture index ",titleclim), colorbar="MI")
plot_CRU_slices(RH.mean.for.plot, 
                title=paste0("Mean annual relative humidity ",titleclim), colorbarlab = "%")
plot_CRU_slices(cld.mean, colp=colorRampPalette(brewer.pal(9,"Greys")[-9])(255), 
                title = paste0("Mean annual cloud cover ",titleclim), colorbarlab = "%")
dev.off()


if (spacial_corrs){
        source(paste0(basedrive,"/sirius/src/CRU/spacial_corrs.R"))
}

pdf(paste0(plotdrive,"/",titleclim,"_zonal_T_P_VAP_PET.pdf"),width = 7.5, height = 8.4375)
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


