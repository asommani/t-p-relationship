## CC fit on CRU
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

### Annual means arrays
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

wi= rep(rep(cos(lat*pi/180), each=length(lon)), dim(tmp.annual)[3])
scaledT <- weighted.scaling(tmp.annual,wi)
scaledP <- weighted.scaling(pre.annual,wi)
scaledV <- weighted.scaling(vap.annual,wi)


## Global variables
#######
ts_global <- apply(tmp.annual, 3, weighted_global_mean) 
ps_global_sum <- apply(pre.annual, 3, sum, na.rm = T) 
ps_global <- apply(pre.annual, 3, weighted_global_mean) 
pet_global <- apply(pet.annual,3, weighted_global_mean)
pet_global_sum <- apply(pet.annual,3,sum, na.rm = T)
vap_global <- apply(vap.annual, 3, weighted_global_mean) 
RH_global <- apply(RH.annual , 3, weighted_global_mean)
es_global <- apply(es.annual, 3, weighted_global_mean)
ts_global_sd <- apply(tmp.annual, 3, weighted_global_sd, wi) 
ps_global_sd <- apply(pre.annual, 3, weighted_global_sd, wi) 
vap_global_sd <- apply(vap.annual, 3, weighted_global_sd, wi) 
pet_global_sd <- apply(pet.annual,3, weighted_global_sd,wi)
RH_global_sd <- apply(RH.annual , 3, weighted_global_sd,wi)

### Scaled global values
tsg_scal <- apply(scaledT, 3, weighted_global_mean) 
psg_scal <- apply(scaledP, 3, weighted_global_mean) 
vapg_scal <- apply(scaledV, 3, weighted_global_mean) 
tsg_scal_sd <- apply(scaledT, 3, weighted_global_sd) 
psg_scal_sd <- apply(scaledP, 3, weighted_global_sd) 
vapg_scal_sd <- apply(scaledV, 3, weighted_global_sd) 
###########




#Latitudinal 
ts_latitudes <-apply(tmp.annual,c(2,3),mean,na.rm=T)
ps_latitudes <-apply(pre.annual,c(2,3),mean,na.rm=T)
vap_latitudes <-apply(vap.annual,c(2,3),mean,na.rm=T)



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
