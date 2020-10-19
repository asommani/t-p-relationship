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
MI.annual<-readRDS(file = paste0(basedrive,"/sirius/data/CRU/MI_annual_1901-2019.rds"))

#MI.annual <- pre.annual/pet.annual
#dimnames(MI.annual) <- dimnames(tmp.annual)
#saveRDS(MI.annual, file = paste0(basedrive,"/sirius/data/CRU/MI_annual_1901-2019.rds"))

#MI annual ?
####### Zonal longitudinal and global averages!
####### 
#### Global temperature on land 


### do a weighted mean (by latitudes) of the global values!!
wi <- rep(cos(lat*pi/180), each=length(lon))

ts_global <- apply(tmp.annual, 3, weighted_global_mean, wi) 
ps_global_sum <- apply(pre.annual, 3, sum, na.rm = T) 

ps_global <- apply(pre.annual, 3, weighted_global_mean, wi) 
vap_global <- apply(vap.annual, 3, weighted_global_mean, wi) 
RH_global <- apply(RH.annual , 3, weighted_global_mean,wi)
es_global <- apply(es.annual, 3, weighted_global_mean,wi)
cloud_global <- apply(cld.annual, 3, weighted_global_mean,wi)


ts_global_sd <- apply(tmp.annual, 3, weighted_global_sd, wi) 
ps_global_sd <- apply(pre.annual, 3, weighted_global_sd, wi) 
vap_global_sd <- apply(vap.annual, 3, weighted_global_sd, wi) 

source(paste0(basedrive,"/sirius/src/CRU/Plot_global_means_and_variability.R"))

#ts_global_wrong <- apply(tmp.annual,3,mean,na.rm=T)
#ps_global_wrong <- apply(pre.annual,3,mean,na.rm=T)
#vap_global_wrong <- apply(vap.annual,3,mean,na.rm=T)
# ts_global_sd_wrong <- apply(tmp.annual,3,sd_as_vect)
# ps_global_sd_wrong <- apply(pre.annual,3,sd_as_vect)
# vap_global_sd_wrong <- apply(vap.annual,3,sd_as_vect)

fitCC <- F
if(fitCC){
### Fitting CC 
plot(rollmean(ts_global,50),rollmean(vap_global,50),'l',ylim=c(12,16))
x <- seq(from=13,to=13.7,length.out=100)
model <- lm(log(es(x)) ~ x) #check if it works

lines(x,es(x), col='blue', type='l')
lines(x,exp(model$coefficients[1]+model$coefficients[2]*x), col='red')
# same as:
#lines(x, exp(predict(model,data.frame(x=x))))
exp(model$coefficients[1])+model$coefficients[2]
# > 6.47%
#6.1094*exp(17.625/(243.04)) = 6.568907 !
model2 <- lm(log(rollmean(vap_global,50)) ~ rollmean(ts_global,50)) #fit the observations
lines(rollmean(ts_global,50),exp(model2$coefficients[1]+model2$coefficients[2]*rollmean(ts_global,50)), col='red')
a <- exp(model2$coefficients[1]) #6.66 (CC is 6.11)
b <- model2$coefficients[2] #0.0495 (CC is ~ 0.68/0/69)
# 1 degree change:
a*exp(b) # 7%  # woah! it's more or less ok


cor(RH_global,ps_global)
cor(RH_global,vap_global)

lmts <- lm(ts_global/sum(ts_global) ~ c(1901:2019))
lmts$coefficients[2]

lmvap <- lm(vap_global/sum(vap_global) ~ c(1901:2019))
lmvap$coefficients[2]/lmts$coefficients[2] # vap increasing as 0.6  T increase

lmRH <- lm(RH_global/sum(RH_global) ~ c(1901:2019))
lmRH$coefficients[2]/lmts$coefficients[2] #RH increasin as 0.17 Tincrease


lmpsum <- lm(ps_global_sum/sum(ps_global_sum) ~ c(1901:2019))
lmpsum$coefficients[2]/lmts$coefficients[2] #total prec increasing as 0.4 T increase
lmpsum$coefficients[2]/lmvap$coefficients[2] #total prec increasing as 0.67 vap increase  

#4% T ? 

lmps <- lm(ps_global/sum(ps_global) ~ c(1901:2019))
lmps$coefficients[2]/lmts$coefficients[2] # pecipitation incresing as 0.3 T increase
lmps$coefficients[2]/lmvap$coefficients[2] # pecipitation incresing as 0.5 with vap increase 
lmps$coefficients[2]/lmRH$coefficients[2] #p increasing as 1.8 with RH increase

plot(ts_global,type='l')

lmes <- lm(es_global/sum(es_global)~ c(1901:2019))
lmes$coefficients[2]/lmts$coefficients[2]  #es increasing as 0.65 T increase

elm <- lm(log(vap_global) ~ ts_global) #check if it works
exp(elm$coefficients[1]+elm$coefficients[2]) # 7.4 incease with T

elmes <- lm(log(es_global) ~ ts_global)
exp(elmes$coefficients[1]+elmes$coefficients[2]) #11.9 for es ... ? huuge!

elmestheo <- lm(log(es(seq(12.59680,14.38973,length.out = 200))) ~seq(12.59680,14.38973,length.out = 200)) 
exp(elmestheo$coefficients[1]+elmestheo$coefficients[2]) #6.8% increase per T... yep all good 

###### trying to use a non linear model to fit clausius clapeyron...
#library(minpack.lm)
#test
# fit <- nlsLM(es(x) ~ fit_cc(a,b,c,x), start = list(a =6, b = 17,c=240), trace = T, control = list(warnOnly = T, minFactor = 1/2048))
# #fit obs
# y <- rollmean(vap_global,50)
# x <- rollmean(ts_global,50)
# data.df = data.frame(x= rollmean(ts_global,50), y=rollmean(vap_global,50))
# fit2 <- nlsLM(y ~ fit_cc(a,b,c,x), start=list(a =5, b = 10,c=200), trace = T,
#       control = list(warnOnly = T, minFactor = 1/(2048)**2,maxiter=500), lower = c(1,1,1), upper = c(20,100,400))
# fit2
# 2.083*exp(2.843/(7.451+14))
# 1.484*exp(3.277/(5.051+14))
# 5.942*exp(5.140/(75.073+14))
# 4.4178*exp(17.088/(192.761+14))
# different: ~ 4.798% incease in 1 deg 
# it's better to always use the real approx with minpack.lm!
#lines(x, predict(fit),col="green")
#lines(x, predict(fit2),col="green")
}


#Latitudinal 
ts_latitudes <- apply(tmp.annual,c(2,3),mean,na.rm=T)
ps_latitudes <- apply(pre.annual,c(2,3),mean,na.rm=T)
vap_latitudes <- apply(vap.annual,c(2,3),mean,na.rm=T)
es_latitudes <- apply(es.annual,c(2,3),mean,na.rm=T)


ts_latitudes <-  apply(ts_latitudes, 2, rev)
ps_latitudes <-  apply(ps_latitudes, 2, rev)
vap_latitudes <-  apply(vap_latitudes, 2, rev)
es_latitudes <-  apply(es_latitudes, 2, rev)

ts_latitudes_sd <- apply(tmp.annual,c(2,3),sd,na.rm=T)
ps_latitudes_sd <- apply(pre.annual,c(2,3),sd,na.rm=T)
vap_latitudes_sd <- apply(vap.annual,c(2,3),sd,na.rm=T)
ts_latitudes_sd <-  apply(ts_latitudes_sd, 2, rev)
ps_latitudes_sd <-  apply(ps_latitudes_sd, 2, rev)
vap_latitudes_sd <-  apply(vap_latitudes_sd, 2, rev)

ts_sd_lat_means <- apply(ts_latitudes_sd,1,mean,na.rm=T)
vap_sd_lat_means <- apply(vap_latitudes_sd,1,mean,na.rm=T)
ps_sd_lat_means <- apply(ps_latitudes_sd,1,mean,na.rm=T)



percents <- rep(NA,360)
for (i in seq(360)){
        if (!all(is.na(vap_latitudes[i,]))){
                elmes <- lm(log(vap_latitudes[i,]) ~ ts_latitudes[i,])
                percents[i] <- exp(elmes$coefficients[1]+elmes$coefficients[2]) 
        }
}
weighted.mean(percents,cos(lat*pi/180),na.rm=T) #5.63 for vap

percents <- array(dim=c(720,360))
ptm <- proc.time() # ci mette 1 minuto
for (i in seq(720)){
        for (j in seq(360)){
                if (!all(is.na(vap.annual[i,j,]))){
                        elmes <- lm(log(vap.annual[i,j,]) ~ tmp.annual[i,j,])
                        percents[i,j] <- exp(elmes$coefficients[1]+elmes$coefficients[2]) 
                }
        }
}
proc.time() - ptm
plot_CRU_slices(percents)
weighted_global_mean(percents) #6.44 !! per vap evaluated grid per grid!! (theoretical is ~ 6.8%)


percents <- rep(NA,360)
for (i in seq(360)){
        if (!all(is.na(es_latitudes[i,]))){
                elmes <- lm(log(es_latitudes[i,]) ~ ts_latitudes[i,])
                percents[i] <- exp(elmes$coefficients[1]+elmes$coefficients[2]) 
        }
}
weighted.mean(percents,cos(lat*pi/180),na.rm=T) #8.23 for es?


percents <- array(dim=c(720,360))
ptm <- proc.time() # ci mette 1 minuto
for (i in seq(720)){
        for (j in seq(360)){
                if (!all(is.na(es.annual[i,j,]))){
                        elmes <- lm(log(es.annual[i,j,]) ~ tmp.annual[i,j,])
                        percents[i,j] <- exp(elmes$coefficients[1]+elmes$coefficients[2]) 
                }
        }
}
proc.time() - ptm
plot_CRU_slices(percents)
weighted_global_mean(percents) #8.390076


# Zonal variability timeseries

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


# Zonal mean timeseries 

pdf(paste0(plotdrive,"/zonal_T_P_timeseries.pdf"),width = 8, height = 10)
par(mfrow=c(2,1))
par(mar=c(2.1,2.1,3.1,4.1))
plot(ts_latitudes,border=NA, col=colorRampPalette(brewer.pal(11,"Spectral"))(120), main = "Latitudinal mean annual temperature" )
plot(ps_latitudes,border=NA, col=colorRampPalette(brewer.pal(11,"Spectral"))(120), main = "Latitudinal annual precipitation" )
dev.off()


## Zonal correlations

latcorrVAP_P<- correlation_vect_latitudinal_element_wise(vap_latitudes,ps_latitudes)
latcorrVAP_T<- correlation_vect_latitudinal_element_wise(vap_latitudes,ts_latitudes)
latcorr<- correlation_vect_latitudinal_element_wise(ts_latitudes,ps_latitudes)

mean(latcorr, na.rm=T) #0.03
mean(latcorrVAP_T, na.rm=T) #0.92
mean(latcorrVAP_P, na.rm=T) #0.09

# long T -P  Is not weighted for the latitudes!!!
ts_lons <- apply(tmp.annual,c(1,3),mean,na.rm=T)
ps_lons <- apply(pre.annual,c(1,3),mean,na.rm=T)
ts_lons <-  apply(ts_lons, 2, rev)
ps_lons <-  apply(ps_lons, 2, rev)
loncorr <- correlation_vect_latitudinal_element_wise(ts_lons,ps_lons)
mean(loncorr, na.rm=T) #0.102

# pdf(paste0(plotdrive,"/longitudinal_T_P_timeseries.pdf"),width = 8, height = 10)
# par(mfrow=c(2,1))
# par(mar=c(2.1,2.1,3.1,4.1))
# plot(ts_lons,border=NA, col=colorRampPalette(brewer.pal(11,"Spectral"))(120), main = "Latitudinal mean annual temperature" )
# plot(ps_lons,border=NA, col=colorRampPalette(brewer.pal(11,"Spectral"))(120), main = "Latitudinal annual precipitation" )
# dev.off()

# latitudinal is not weighted, however maybe for correlation doesn't matter 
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


