## CC fit on CRU
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

plotdrive <- paste0(basedrive,'/sirius/plots/Precipitation_T-P_CC/hystorical')

source(paste0(basedrive,"/sirius/src/functions/CC_funs.R"))
source(paste0(basedrive,"/sirius/src/functions/funs_T-P.R"))
source(paste0(basedrive,"/sirius/src/functions/stat_fun.R"))
source(paste0(basedrive,"/sirius/src/functions/plot_color_schemes.R"))
source(paste0(basedrive,"/sirius/src/functions/CRU_funs.R"))
library(ncdf4)
library(raster) # package for raster manipulation
library(rgdal) # package for geospatial analysis
library(ggplot2) # package for plotting
library(RColorBrewer)
library(plot.matrix)
library(viridis)
library(zoo)
library(nest)

### Annual means arrays Load stuff
#####
tmp.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/tmp_annual_1901-2019.rds"))
lon <- as.numeric(dimnames(tmp.annual)[[1]])
lat <- as.numeric(dimnames(tmp.annual)[[2]])
years <-as.numeric(dimnames(tmp.annual)[[3]])

pre.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/pre_annual_1901-2019.rds"))
pet.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/pet_annual_1901-2019.rds"))
vap.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/vap_annual_1901-2019.rds"))
RH.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/RH_annual_1901-2019.rds"))
es.annual <- readRDS(file = paste0(basedrive,"/sirius/data/CRU/es_annual_1901-2019.rds"))
MI.annual<-readRDS(file = paste0(basedrive,"/sirius/data/CRU/MI_annual_1901-2019.rds"))
cld.annual <- readRDS(file = paste0(basedrive,"/sirius/data/CRU/cld_annual_1901-2019.rds"))

# wi= rep(rep(cos(lat*pi/180), each=length(lon)), dim(tmp.annual)[3])
# scaledT <- weighted.scaling(tmp.annual,wi)
# scaledP <- weighted.scaling(pre.annual,wi)
# scaledV <- weighted.scaling(vap.annual,wi)

ts_latitudes <-apply(tmp.annual,c(2,3),mean,na.rm=T)
ps_latitudes <-apply(pre.annual,c(2,3),mean,na.rm=T)
vap_latitudes <-apply(vap.annual,c(2,3),mean,na.rm=T)
es_latitudes <-apply(tmp.annual,c(2,3),mean,na.rm=T)

ts_lons <- apply(tmp.annual,c(1,3),weighted.mean,cos(lat*pi/180),na.rm=T)
ps_lons <- apply(pre.annual,c(1,3),weighted.mean,cos(lat*pi/180),na.rm=T)
vap_lons <- apply(vap.annual,c(1,3),weighted.mean,cos(lat*pi/180),na.rm=T)

wi <- rep(cos(lat*pi/180), each=length(lon))
ts_global <- apply(tmp.annual, 3, weighted_global_mean, wi) 
ps_global_sum <- apply(pre.annual, 3, sum, na.rm = T) 
ps_global <- apply(pre.annual, 3, weighted_global_mean, wi) 
vap_global <- apply(vap.annual, 3, weighted_global_mean, wi) 
es_global <- apply(es.annual, 3, weighted_global_mean, wi)
RH_global <- apply(RH.annual, 3, weighted_global_mean, wi)
MI_global <- apply(MI.annual, 3, weighted_global_mean, wi)
PET_global <- apply(pet.annual, 3, weighted_global_mean, wi)
cld_global <- apply(cld.annual, 3, weighted_global_mean, wi)
#####

### Vap T CC fit on global mean
#####
pdf(paste0(plotdrive,"/Vap-Tann_global_mean_log_trans_CC.pdf"),width = 5, height = 5)
plot(ts_global,log(vap_global), main = 'Global mean tann-vapann',xlab='tann °C',ylab='log(vap) [hPa]')
lm <- lm(log(vap_global)~ ts_global) 
lines(ts_global,predict(lm),col="blue")
steep <- round(exp(lm$coefficients[1]+lm$coefficients[2]),2)
fitcoef <- summary(lm)$coefficients
errofit <- round(sqrt( (fitcoef[1,2]/fitcoef[1,1])**2 + (fitcoef[2,2]/fitcoef[2,1])**2) * steep,2)
lmes <- lm(log(es(ts_global))~ ts_global) 
essteep <- round(exp(lmes$coefficients[1]+lmes$coefficients[2]),2)
esfitcoef <- summary(lmes)$coefficients
eserrofit <- round(sqrt( (esfitcoef[1,2]/esfitcoef[1,1])**2 + (esfitcoef[2,2]/esfitcoef[2,1])**2) * essteep,2)
text(14,2.56,paste0("~",steep," ± ",errofit," %/C"),col='blue')
text(14,2.55,paste0("CC: ",essteep," %/C"),col='red')
#text(14,2.55,paste0("CC: ~",essteep," ± ",eserrofit,"%/C"),col='red')
dev.off()
#####

### figures as Li2013a, figure 2:
######
pdf(paste0(plotdrive,"/CC_Eq_evap_on_global_means.pdf"),width = 9.6, height = 7)
par(mfrow=c(2,2))
par(mar=c(4,4,3,1))
# Vap
yp <- prc.anom(vap_global)
xt <- ts_global-mean(ts_global)
plot(xt,yp, main = 'Global mean vap-tann',xlab='Temperature anomaly [°C]',ylab='Vapor pressure anomaly [%]')
lm <- lm(yp~ xt)
fitcoef <- summary(lm)$coefficients
lines(xt,predict(lm),col="blue")
steep <- round(fitcoef[2,1],2)
errofit <- round(fitcoef[2,2],2)
text(0.8,-1.5,paste0("~",steep," ± ",errofit," %/C"),col='blue')
lmes <- lm(prc.anom(es(ts_global)) ~ xt) 
lines(xt,predict(lmes),col="red")
text(0.8,-2.2,paste0("CC: ",round(lmes$coefficients[2],2)," %/C"),col='red')
lmeq <- lm(prc.anom(eq_evap(ts_global)) ~ xt) 
lines(xt,predict(lmeq),col=3)
text(0.8,-2.9,paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/C"),col=3)

# RH
yp <- prc.anom(RH_global)
xt <- ts_global-mean(ts_global)
plot(xt,yp, main = 'Global mean RH-tann',xlab='Temperature anomaly [°C]',ylab='Relative humidity anomaly [%]')
lm <- lm(yp~ xt)
fitcoef <- summary(lm)$coefficients
lines(xt,predict(lm),col="blue")
steep <- round(fitcoef[2,1],2)
errofit <- round(fitcoef[2,2],2)
text(0.8,-0.5,paste0("~",steep," ± ",errofit," %/C"),col='blue')
lmes <- lm(prc.anom(es(ts_global)) ~ xt) 
lines(xt,predict(lmes),col="red")
text(0.8,-0.8,paste0("CC: ",round(lmes$coefficients[2],2)," %/C"),col='red')
lmeq <- lm(prc.anom(eq_evap(ts_global)) ~ xt) 
lines(xt,predict(lmeq),col=3)
text(0.8,-1.1,paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/C"),col=3)

# Prec
yp <- prc.anom(ps_global_sum)
xt <- ts_global-mean(ts_global)
plot(xt,yp, main = 'Global mean Pann(sum)-tann',xlab='Temperature anomaly [°C]',ylab='Precip (sum) anomaly [%]')
lm <- lm(yp~ xt)
fitcoef <- summary(lm)$coefficients
lines(xt,predict(lm),col="blue")
steep <- round(fitcoef[2,1],2)
errofit <- round(fitcoef[2,2],2)
text(0.8,-1.5,paste0("~ ",steep," ± ",errofit," %/C"),col='blue')
lmes <- lm(prc.anom(es(ts_global)) ~ xt) 
lines(xt,predict(lmes),col="red")
text(0.8,-2.2,paste0("CC: ",round(lmes$coefficients[2],2)," %/C"),col='red')
lmeq <- lm(prc.anom(eq_evap(ts_global)) ~ xt) 
lines(xt,predict(lmeq),col=3)
text(0.8,-2.9,paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/C"),col=3)


yp <- prc.anom(ps_global)
xt <- ts_global-mean(ts_global)
plot(xt,yp, main = 'Global mean Pann-tann',xlab='Temperature anomaly [°C]',ylab='Precipitation anomaly [%]')
lm <- lm(yp~ xt)
fitcoef <- summary(lm)$coefficients
lines(xt,predict(lm),col="blue")
steep <- round(fitcoef[2,1],2)
errofit <- round(fitcoef[2,2],2)
text(0.7,-2,paste0("~ ",steep," ± ",errofit," %/C"),col='blue')
lmes <- lm(prc.anom(es(ts_global)) ~ xt) 
lines(xt,predict(lmes),col="red")
text(0.7,-3,paste0("CC: ",round(lmes$coefficients[2],2)," %/C"),col='red')
lmeq <- lm(prc.anom(eq_evap(ts_global)) ~ xt) 
lines(xt,predict(lmeq),col=3)
text(0.8,-4,paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/C"),col=3)
dev.off()
# ES
# yp <- prc.anom(es_global)
# xt <- ts_global-mean(ts_global)
# plot(xt,yp, main = 'Global mean es-tann',xlab='Temperature anomaly [°C]',ylab='Saturation vapor pressure anomaly [%]')
# lm <- lm(yp~ xt)
# fitcoef <- summary(lm)$coefficients
# lines(xt,predict(lm),col="blue")
# steep <- round(fitcoef[2,1],2)
# errofit <- round(fitcoef[2,2],2)
# text(0.8,-1.5,paste0("~",steep," ± ",errofit," %/C"),col='blue')
# lines(xt,predict(lmes),col="red")
# text(0.8,-2.2,paste0("CC: ",round(lmes$coefficients[2],2)," %/C"),col='red')


# interestingly MI stays constant globally
# yp <- prc.anom(MI_global)
# xt <- ts_global-mean(ts_global)
# plot(xt,yp, main = 'Global mean RH-tann',xlab='Temperature anomaly [°C]',ylab='Moisture Index anomaly [%]')
# lm <- lm(yp~ xt)
# fitcoef <- summary(lm)$coefficients
# lines(xt,predict(lm),col="blue")
# steep <- round(fitcoef[2,1],2)
# errofit <- round(fitcoef[2,2],2)
# text(0.8,-0.5,paste0("~",steep," ± ",errofit," %/C"),col='blue')
#########

#### Lat an Lon means for Prec, and Lat for VAP
######
percents_lat <- rep(NA,360)
for (i in seq(360)){
  if (!all(is.na(vap_latitudes[i,]))){
    elmes <- lm(log(vap_latitudes[i,]) ~ ts_latitudes[i,])
    percents_lat[i] <- exp(elmes$coefficients[1]+elmes$coefficients[2]) 
  }
}
vapmeanlat <- weighted.mean(percents_lat,cos(lat*pi/180),na.rm=T) #5.63 for vap
# sqrt(var.wtd(percents_lat,cos(lat*pi/180),type='bias'))
# sqrt(var.wtd(percents_lat,cos(lat*pi/180),type='freq'))
# sqrt(var.wtd(percents_lat,cos(lat*pi/180),type='anal'))

percents_lat[348] <- NA # outlier
plot(lat,percents_lat, main = 'Vapor pressure %/C per latitude',type='l')
text(-50,8,paste0("mean: ",round(vapmeanlat,2)," %/C"))
percents <- array(dim=c(720,360))
vap.annual[vap.annual==0]<-1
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
percents[percents>1e+01] <- NA

pdf(paste0(plotdrive,"/Vap_Tann_log_fit_latitudes_world_wide.pdf"),width = 6, height = 7)
par(mfrow=c(2,1))
plot(lat,percents_lat, main = 'Vapor pressure %/C per latitude',type='l')
text(-50,8,paste0("mean: ",round(vapmeanlat,2)," %/C"))
plot_CRU_slices(percents,colorbarlab = "",title = paste0("Vapor pressure %/C log fit, mean: ",round(weighted_global_mean(percents),2)))
dev.off()

####
#prec lat yearly
percents_lat_one_year <- rep(NA,360)
ccpercents_lat_one_year <- rep(NA,360)
eqevpercents_lat_one_year <- rep(NA,360)
for (i in seq(360)){
  if (!all(is.na(ps_latitudes[i,])))
    {
    yp <- prc.anom(ps_latitudes[i,])
    xt <- ts_latitudes[i,]-mean(ts_latitudes[i,])
    lm <- lm(yp~ xt)
    fitcoef <- summary(lm)$coefficients
    percents_lat_one_year[i] <-fitcoef[2,1] 
    lmes <- lm(prc.anom(es(ts_latitudes[i,])) ~ xt)
    ccpercents_lat_one_year[i] <- lmes$coefficients[2]
    lmeq <- lm(prc.anom(eq_evap(ts_latitudes[i,])) ~ xt) 
    eqevpercents_lat_one_year[i] <- lmeq$coefficients[2]
  }
}
psmeanlat <- weighted.mean(percents_lat_one_year,cos(lat*pi/180),na.rm=T) #5.63 for vap

pdf(paste0(plotdrive,"/Lat_prec_change_per_year_proof_that_prec_circulates_mostly_meridionally.pdf"),width = 6, height = 5)
plot(lat,percents_lat_one_year, main = 'Precipitation %/C per latitude',type='l',ylim=c(-12,10))
lines(lat,ccpercents_lat_one_year,col='red')
lines(lat,eqevpercents_lat_one_year,col=3)
text(-50,9,paste0("meanlat: ",round(psmeanlat,2)," %/C"))
text(50,10,paste0("CC"),col='red')
text(80,5,paste0("Eq. Ev"),col=3)
abline(h=psmeanlat, lty=3, col='grey')
dev.off()


# with 50 yr smooth
pdf(paste0(plotdrive,"/Lat_prec_change_smoothed_CC-eq_vap.pdf"),width = 10, height = 7)
lowpasses <- c(1,3,5,10,15,20,30,40,50)
par(mfrow = c(3,3))
par(mar = c(3,3.2,3,1))
for (l in seq(length(lowpasses))){
percents_lat <- rep(NA,360)
ccpercents_lat <- rep(NA,360)
eqevpercents_lat <- rep(NA,360)
for (i in seq(360)){
  if (!all(is.na(ps_latitudes[i,]))){
    lowpass <- lowpasses[l]
    zps <- as.numeric( gaussdetr(zoo(ps_latitudes[i,], order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth )
    zts <- as.numeric( gaussdetr(zoo(ts_latitudes[i,], order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth )
    zps[zps==0] <- 1
    yp <- prc.anom(zps)
    xt <- zts-mean(zts)
    lm <- lm(yp~ xt)
    fitcoef <- summary(lm)$coefficients
    percents_lat[i] <-fitcoef[2,1] 
    lmes <- lm(prc.anom(es(zts)) ~ xt)
    ccpercents_lat[i] <- lmes$coefficients[2]
    lmeq <- lm(prc.anom(eq_evap(zts)) ~ xt) 
    eqevpercents_lat[i] <- lmeq$coefficients[2]
  }
}
psmeanlat <- weighted.mean(percents_lat,cos(lat*pi/180),na.rm=T) #5.63 for vap
#percents_lat[348] <- NA # outlier
plot(lat,percents_lat, main = paste0('Prec. %/C per lat, yrmean= ',lowpass),type='l',xlab='',ylab='',ylim=c(-20,10))
lines(lat,ccpercents_lat,col='red')
lines(lat,eqevpercents_lat,col=3)
text(60,-10,paste0("mean: ",round(psmeanlat,2),"%/°C"))
text(60,-13,paste0("CC"),col='red')
text(60,-16,paste0("Eq. Ev"),col=3)
abline(h=psmeanlat, lty=3, col='grey')
mtext('P. anomaly [%/°C]',side=2,padj=-2.8, cex=0.8)
mtext('lat',side=1,padj=2.8, cex=0.8)
}
dev.off()


### same for longitudes:
# with 50 yr smooth
pdf(paste0(plotdrive,"/lon_prec_change_smoothed_CC-ev_vap_meridional_transport_more_significant.pdf"),width = 10, height = 7)
lowpasses <- c(1,3,5,10,15,20,30,40,50)
par(mfrow = c(3,3))
par(mar = c(3,3.2,3,1))
for (l in seq(length(lowpasses))){
  percents_lon <- rep(NA,360)
  ccpercents_lon <- rep(NA,360)
  eqevpercents_lon <- rep(NA,360)
  for (i in seq(720)){
    if (!all(is.na(ps_lons[i,]))){
      lowpass <- lowpasses[l]
      zps <- as.numeric( gaussdetr(zoo(ps_lons[i,], order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth )
      zts <- as.numeric( gaussdetr(zoo(ts_lons[i,], order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth )
      zps[zps==0] <- 1
      yp <- prc.anom(zps)
      xt <- zts-mean(zts)
      lm <- lm(yp~ xt)
      fitcoef <- summary(lm)$coefficients
      percents_lon[i] <-fitcoef[2,1] 
      lmes <- lm(prc.anom(es(zts)) ~ xt)
      ccpercents_lon[i] <- lmes$coefficients[2]
      lmeq <- lm(prc.anom(eq_evap(zts)) ~ xt) 
      eqevpercents_lon[i] <- lmeq$coefficients[2]
    }
  }
  psmeanlon <- mean(percents_lon,na.rm=T) #5.63 for vap
  #percents_lon[348] <- NA # outlier
  plot(lon,percents_lon, main = paste0('Prec. %/C per lon, yrmean= ',lowpass),type='l',xlab='',ylab='',ylim=c(-20,10))
  lines(lon,ccpercents_lon,col='red')
  lines(lon,eqevpercents_lon,col=3)
  text(60,-10,paste0("mean: ",round(psmeanlon,2)," %/°C"))
  text(60,-13,paste0("CC"),col='red')
  text(60,-16,paste0("Eq. Ev"),col=3)
  abline(h=psmeanlon, lty=3, col='grey')
  mtext('P. anomaly [%/°C]',side=2,padj=-2.8, cex=0.8)
  mtext('lon',side=1,padj=2.8, cex=0.8)
}
dev.off()
#####


## World wide mean trends
#######
#### Prec world wide 1 year
percents_per_one_year <- array(dim=c(720,360))
pre.annual[pre.annual==0]<-1
ptm <- proc.time() # ci mette 1 minuto
for (i in seq(720)){
  for (j in seq(360)){
    if (!all(is.na(pre.annual[i,j,]))){
      yp <- prc.anom(pre.annual[i,j,])
      xt <- tmp.annual[i,j,]-mean(tmp.annual[i,j,])
      lm <- lm(yp~ xt)
      percents_per_one_year[i,j] <- lm$coefficients[2]
    }
  }
}
proc.time() - ptm
wtmeanp1 <- weighted_global_mean(percents_per_one_year)
percents_per_one_year_per_map <- percents_per_one_year
percents_per_one_year_per_map[abs(percents_per_one_year_per_map)>2e+01] <- NA
#pdf(paste0(plotdrive,"/World_wide_prec_changes.pdf"),width = 6, height = 7)
plot_CRU_slices(percents_per_one_year,colorbarlab = "",title = paste0("Precipitation %/C fit, mean: ",round(weighted_global_mean(percents_per_one_year),2)))
#dev.off()


### it takes very long
lowpasses <- c(30) # do only one mean
pre.annual[pre.annual==0]<-1
list_perc <- list()
for (l in seq(length(lowpasses))){
percents <- array(dim=c(720,360))
ptm <- proc.time() # ci mette 1 minuto
for (i in seq(720)){
  print(i)
  for (j in seq(360)){
    if (!all(is.na(pre.annual[i,j,]))){
      lowpass <- lowpasses[l]
      zps <- as.numeric( gaussdetr(zoo(pre.annual[i,j,], order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth )
      zts <- as.numeric( gaussdetr(zoo(tmp.annual[i,j,], order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth )
      zps[zps==0] <- 1
      yp <- prc.anom(zps)
      xt <- zts-mean(zts)
      lm <- lm(yp~ xt)
      percents[i,j] <- lm$coefficients[2]
    }
  }
}
proc.time() - ptm
list_perc[[l]] <- percents
}


pdf(paste0(plotdrive,"/World_wide_lowpasses_prec_changes.pdf"),width = 5.5, height = 6)
par(mfrow = c(2,1))
par(mar = c(3,3,3,1))
plot_CRU_slices(percents_per_one_year_per_map,colorbarlab = "",title = paste0("Prec %/C fit, mean: ",round(weighted_global_mean(percents_per_one_year),2),' yrmean: 1'))
for (l in seq(length(lowpasses))){
percents <- list_perc[[l]]
wtmean <- weighted_global_mean(percents)
percents[abs(percents)>2e+01] <- NA
plot_CRU_slices(percents,colorbarlab = "",title = paste0("Prec %/C, mean: ",round(wtmean,2)," yrmean: ",lowpass))
}
dev.off()
######


#### Global mean smoothed averages increase per T:
#####
plot_smoothed_glob_means <- function(yglobmean, titlep, ylabp,lowpasses =c(1,3,5,10,15,20,30,40,50),parp=c(3,3)){
par(mfrow = parp)
par(mar = c(3,3.2,3,1))
for (l in seq(length(lowpasses))){
lowpass <- lowpasses[l]
zps <- as.numeric( gaussdetr(zoo(yglobmean, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth )
zts <- as.numeric( gaussdetr(zoo(ts_global, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth )
yp <- prc.anom(zps)
xt <- zts-mean(zts)
lm <- lm(yp~ xt)
fitcoef <- summary(lm)$coefficients
steep <- round(fitcoef[2,1],2)
errofit <- round(fitcoef[2,2],2)
lmes <- lm(prc.anom(es(xt)) ~ xt) 
lmeq <- lm(prc.anom(eq_evap(xt)) ~ xt) 

plot(xt,yp, main = paste0(titlep,' Lowp: ',lowpass) ,xlab='',ylab='',ylim=c(-4,4))
lines(xt,predict(lm),col="blue")
text(0.6,-1.8,paste0(steep," ± ",errofit," %/C"),col='blue')
lines(xt,predict(lmes),col="red")
text(0.6,-2.5,paste0("CC: ",round(lmes$coefficients[2],2)," %/C"),col='red')
lines(xt,predict(lmeq),col=3)
text(0.6,-3.2,paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/C"),col=3)
mtext(ylabp,side=2,padj=-2.8, cex=0.8)
mtext('T. anomaly',side=1,padj=2.8, cex=0.8)
}
}



pdf(paste0(plotdrive,"/global_means_lowpass_CC_eq.ev_fit.pdf"),width = 10, height = 7)
titlep <- 'Global mean P.(sum)-T'
ylabp <- 'P. anomaly [%/°C]'
plot_smoothed_glob_means(ps_global_sum,titlep,ylabp)

titlep <- 'Global mean P.-T.'
ylabp <- 'P. anomaly [%/°C]'
plot_smoothed_glob_means(ps_global,titlep,ylabp)

titlep <- 'Global mean Vap.-T.'
ylabp <- 'Vap. anomaly [%/°C]'
plot_smoothed_glob_means(vap_global,titlep,ylabp)

titlep <- 'Global mean PET-T.'
ylabp <- 'PET anomaly [%/°C]'
plot_smoothed_glob_means(PET_global,titlep,ylabp)

titlep <- 'Global mean Cloud-T.'
ylabp <- 'Cloud anomaly [%/°C]'
plot_smoothed_glob_means(cld_global,titlep,ylabp)

titlep <- 'Global mean MI-T.'
ylabp <- 'MI anomaly [%/°C]'
plot_smoothed_glob_means(MI_global,titlep,ylabp)

titlep <- 'Global mean RH-T.'
ylabp <- 'RH anomaly [%/°C]'
plot_smoothed_glob_means(RH_global,titlep,ylabp)

titlep <- 'Global mean Es-T.'
ylabp <- 'Es anomaly [%/°C]'
plot_smoothed_glob_means(es_global,titlep,ylabp)
dev.off()
#####



#### Global SD smooth increases per T:
#####
ts_global_sd <- apply(tmp.annual, 3, weighted_global_sd, wi) 
ps_global_sd <- apply(pre.annual, 3, weighted_global_sd, wi) 
vap_global_sd <- apply(vap.annual, 3, weighted_global_sd, wi) 
# As is just a ration, the type of sd is not important
# ts_global_sd_B <- apply(tmp.annual, 3, weighted_global_sd, wi,type='freq') 
# ps_global_sd_B <- apply(pre.annual, 3, weighted_global_sd, wi,type='freq') 
# vap_global_sd_B <- apply(vap.annual, 3, weighted_global_sd, wi,type='freq') 

plot_sd_ratio_temp_change <- function(ysd, titlep, ylabp,lowpasses =c(1,3,5,10,15,20,30,40,50),parp=c(3,3)){
par(mfrow = parp)
par(mar = c(3,3.2,3,1))
for (l in seq(length(lowpasses))){
  lowpass <- lowpasses[l]
  zps <- as.numeric( gaussdetr(zoo(ysd, order.by = as.numeric(names(ysd))),lowpass)$Xsmooth )
  zts <- as.numeric( gaussdetr(zoo(ts_global, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth )
  
  yp <- zps/mean(zps)
  xt <- zts-mean(zts)
  lm <- lm(yp~ xt)
  fitcoef <- summary(lm)$coefficients
  steep <- round(fitcoef[2,1]*100,2)
  errofit <- round(fitcoef[2,2]*100,2)
  plot(xt,yp, main = paste0(titlep,' Lowp: ',lowpass) ,xlab='',ylab='',ylim=c(0.94,1.08))
  lines(xt,predict(lm),col="blue")
  text(0,1.06,paste0(steep," ± ",errofit," %/C"),col='blue')
  mtext(ylabp,side=2,padj=-2.8, cex=0.8)
  mtext('T. anomaly',side=1,padj=2.8, cex=0.8)
}
}

# plot_sd_ratio_temp_change(ps_global_sd,'','',lowpasses = 1,parp=c(1,1))
# plot_sd_ratio_temp_change(ts_global_sd,'','',lowpasses = 1,parp=c(1,1))
# plot_sd_ratio_temp_change(vap_global_sd,'','',lowpasses = 1,parp=c(1,1))


pdf(paste0(plotdrive,"/global_SD_lowpass_fit.pdf"),width = 10, height = 7)
titlep <- 'P. SD ratio change - Tanom'
ylabp <- 'ratio to meanSD'
plot_sd_ratio_temp_change(ps_global_sd,titlep = titlep,ylabp = ylabp)
titlep <- 'T. SD ratio change - Tanom'
plot_sd_ratio_temp_change(ts_global_sd,titlep = titlep,ylabp = ylabp)
titlep <- 'Vap SD ratio change - Tanom'
plot_sd_ratio_temp_change(vap_global_sd,titlep = titlep,ylabp = ylabp)
dev.off()
##############

### Same for latitudes:
#############
ts_latitudes_sd <- apply(apply(tmp.annual,c(2,3),sd,na.rm=T),2,rev)
ps_latitudes_sd <- apply(apply(pre.annual,c(2,3),sd,na.rm=T),2,rev)
vap_latitudes_sd <- apply(apply(vap.annual,c(2,3),sd,na.rm=T),2,rev)
# ts_sd_lat_means <- apply(ts_latitudes_sd,1,mean,na.rm=T) # temporal mean of standard dev?
# vap_sd_lat_means <- apply(vap_latitudes_sd,1,mean,na.rm=T)
# ps_sd_lat_means <- apply(ps_latitudes_sd,1,mean,na.rm=T)

pdf(paste0(plotdrive,"/Lat_SD_Prec_change_per_T.pdf"),width = 10, height = 7)
lowpasses <- c(1,3,5,10,15,20,30,40,50)
par(mfrow = c(3,3))
par(mar = c(3,3.2,3,1))
for (l in seq(length(lowpasses))){
  percents_lat <- rep(NA,360)
  ccpercents_lat <- rep(NA,360)
  eqevpercents_lat <- rep(NA,360)
  for (i in seq(360)){
    if (!( all(is.na(ps_latitudes_sd[i,])) || all(is.na(ts_latitudes[i,])))){
      lowpass <- lowpasses[l]
      zps <- as.numeric( gaussdetr(zoo(ps_latitudes_sd[i,], order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth )
      zts <- as.numeric( gaussdetr(zoo(ts_latitudes[i,], order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth )
      zps[zps==0]<-1
      yp <- zps/mean(zps)
      xt <- zts-mean(zts)
      lm <- lm(yp~ xt)
      fitcoef <- summary(lm)$coefficients
      percents_lat[i] <-fitcoef[2,1]*100
    }
  }
  psmeanlat <- weighted.mean(percents_lat,cos(lat*pi/180),na.rm=T) #5.63 for vap
  #percents_lat[348] <- NA # outlier
  plot(lat,percents_lat, main = paste0('Zonal SD P. ratio change %/°C, yrmean= ',lowpass),type='l',xlab='',ylab='')
  text(-50,14,paste0("mean: ",round(psmeanlat,2),"%/°C"),col='red')
  abline(h=psmeanlat, lty=3, col='grey')
  mtext('Prec. SD ratio change [%/°C]',side=2,padj=-2.8, cex=0.8)
  mtext('lat',side=1,padj=2.8, cex=0.8)
}
dev.off()
#####

### Same for Longitudes:
#######
ts_lon_sd <- apply(apply(tmp.annual,c(1,3),var.wtd,wi=cos(lat*pi/180)),2,rev)
ps_lon_sd <- apply(apply(pre.annual,c(1,3),var.wtd,wi=cos(lat*pi/180)),2,rev)

pdf(paste0(plotdrive,"/Lon_SD_Prec_change_per_T.pdf"),width = 10, height = 7)
lowpasses <- c(1,3,5,10,15,20,30,40,50)
par(mfrow = c(3,3))
par(mar = c(3,3.2,3,1))
for (l in seq(length(lowpasses))){
  percents_lon <- rep(NA,360)
  ccpercents_lon <- rep(NA,360)
  eqevpercents_lon <- rep(NA,360)
  for (i in seq(720)){
    if (!( all(is.na(ps_lon_sd[i,])) || all(is.na(ts_lons[i,])))){
      lowpass <- lowpasses[l]
      zps <- as.numeric( gaussdetr(zoo(ps_lon_sd[i,], order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth )
      zts <- as.numeric( gaussdetr(zoo(ts_lons[i,], order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth )
      zps[zps==0]<-1
      yp <- zps/mean(zps)
      xt <- zts-mean(zts)
      lm <- lm(yp~ xt)
      fitcoef <- summary(lm)$coefficients
      percents_lon[i] <-fitcoef[2,1]*100
    }
  }
  psmeanlon <- mean(percents_lon)
  #percents_lat[348] <- NA # outlier
  plot(lon,percents_lon, main = paste0('Merid. SD P. ratio change %/°C, yrmean= ',lowpass),type='l',xlab='',ylab='',ylim=c(-24,78))
  text(100,70,paste0("mean: ",round(psmeanlon,2),"%/°C"),col='red')
  abline(h=psmeanlon, lty=3, col='grey')
  mtext('Prec. SD ratio change [%/°C]',side=2,padj=-2.8, cex=0.8)
  mtext('lon',side=1,padj=2.8, cex=0.8)
}
dev.off()
#####


# fitCC <- F
# if(fitCC){
#   ### old investigative code
#   ### Fitting CC 
#   plot(rollmean(ts_global,50),rollmean(vap_global,50),'l',ylim=c(12,16))
#   x <- seq(from=13,to=13.7,length.out=100)
#   model <- lm(log(es(x)) ~ x) #check if it works
#   
#   lines(x,es(x), col='blue', type='l')
#   lines(x,exp(model$coefficients[1]+model$coefficients[2]*x), col='red')
#   # same as:
#   #lines(x, exp(predict(model,data.frame(x=x))))
#   exp(model$coefficients[1])+model$coefficients[2]
#   # > 6.47%
#   #6.1094*exp(17.625/(243.04)) = 6.568907 !
#   model2 <- lm(log(rollmean(vap_global,50)) ~ rollmean(ts_global,50)) #fit the observations
#   lines(rollmean(ts_global,50),exp(model2$coefficients[1]+model2$coefficients[2]*rollmean(ts_global,50)), col='red')
#   a <- exp(model2$coefficients[1]) #6.66 (CC is 6.11)
#   b <- model2$coefficients[2] #0.0495 (CC is ~ 0.68/0/69)
#   # 1 degree change:
#   a*exp(b) # 7%  # woah! it's more or less ok
#   
#   
#   cor(RH_global,ps_global)
#   cor(RH_global,vap_global)
#   
#   lmts <- lm(ts_global/sum(ts_global) ~ c(1901:2019))
#   lmts$coefficients[2]
#   
#   lmvap <- lm(vap_global/sum(vap_global) ~ c(1901:2019))
#   lmvap$coefficients[2]/lmts$coefficients[2] # vap increasing as 0.6  T increase
#   
#   lmRH <- lm(RH_global/sum(RH_global) ~ c(1901:2019))
#   lmRH$coefficients[2]/lmts$coefficients[2] #RH increasin as 0.17 Tincrease
#   
#   
#   lmpsum <- lm(ps_global_sum/sum(ps_global_sum) ~ c(1901:2019))
#   lmpsum$coefficients[2]/lmts$coefficients[2] #total prec increasing as 0.4 T increase
#   lmpsum$coefficients[2]/lmvap$coefficients[2] #total prec increasing as 0.67 vap increase  
#   
#   #4% T ? 
#   
#   lmps <- lm(ps_global/sum(ps_global) ~ c(1901:2019))
#   lmps$coefficients[2]/lmts$coefficients[2] # pecipitation incresing as 0.3 T increase
#   lmps$coefficients[2]/lmvap$coefficients[2] # pecipitation incresing as 0.5 with vap increase 
#   lmps$coefficients[2]/lmRH$coefficients[2] #p increasing as 1.8 with RH increase
#   
#   plot(ts_global,type='l')
#   
#   lmes <- lm(es_global/sum(es_global)~ c(1901:2019))
#   lmes$coefficients[2]/lmts$coefficients[2]  #es increasing as 0.65 T increase
#   
#   elm <- lm(log(vap_global) ~ ts_global) #check if it works
#   exp(elm$coefficients[1]+elm$coefficients[2]) # 7.4 incease with T
#   
#   elmes <- lm(log(es_global) ~ ts_global)
#   exp(elmes$coefficients[1]+elmes$coefficients[2]) #11.9 for es ... ? huuge!
#   
#   elmestheo <- lm(log(es(seq(12.59680,14.38973,length.out = 200))) ~seq(12.59680,14.38973,length.out = 200)) 
#   exp(elmestheo$coefficients[1]+elmestheo$coefficients[2]) #6.8% increase per T... yep all good 
#   
#   ###### trying to use a non linear model to fit clausius clapeyron...
#   #library(minpack.lm)
#   #test
#   # fit <- nlsLM(es(x) ~ fit_cc(a,b,c,x), start = list(a =6, b = 17,c=240), trace = T, control = list(warnOnly = T, minFactor = 1/2048))
#   # #fit obs
#   # y <- rollmean(vap_global,50)
#   # x <- rollmean(ts_global,50)
#   # data.df = data.frame(x= rollmean(ts_global,50), y=rollmean(vap_global,50))
#   # fit2 <- nlsLM(y ~ fit_cc(a,b,c,x), start=list(a =5, b = 10,c=200), trace = T,
#   #       control = list(warnOnly = T, minFactor = 1/(2048)**2,maxiter=500), lower = c(1,1,1), upper = c(20,100,400))
#   # fit2
#   # 2.083*exp(2.843/(7.451+14))
#   # 1.484*exp(3.277/(5.051+14))
#   # 5.942*exp(5.140/(75.073+14))
#   # 4.4178*exp(17.088/(192.761+14))
#   # different: ~ 4.798% incease in 1 deg 
#   # it's better to always use the real approx with minpack.lm!
#   #lines(x, predict(fit),col="green")
#   #lines(x, predict(fit2),col="green")
# }
