#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

plotdrive = paste0(basedrive,"/sirius/plots/CRU_plots/Es_reconstruction")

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




nc_tmp <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.tmp.dat.nc'))

lon <- ncvar_get(nc_tmp, "lon")
lat <- ncvar_get(nc_tmp, "lat")
time <- ncvar_get(nc_tmp,"time") #monthly means from 1901 to 2019
tmp.array <- ncvar_get(nc_tmp,"tmp")
nc_close(nc_tmp)
rm(nc_tmp)

#names(tmp.array) <- list(lon,lat,time)
#names(dtr.array) <- list(lon,lat,time)

assessTmeanerror <- F
assessTrangeerror <- F

if (assessTmeanerror || assessTrangeerror){
  #tmn Minimum 2 m temperature
  nc_tmn <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.tmn.dat.nc'))
  #tmx Maximum 2 m temperature 
  nc_tmx <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.tmx.dat.nc'))
  tmn.array <- ncvar_get(nc_tmn,nc_tmn$var$tmn$name)
  tmx.array <- ncvar_get(nc_tmx,"tmx")
  nc_close(nc_tmn,nc_tmx)
  rm(nc_tmn,nc_tmx)
  # assessing error between dtr (day range) and Tmax-Tmin
  if (assessTrangeerror){
  # diurnal temp range
    nc_dtr <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.dtr.dat.nc'))
    dtr.array <- ncvar_get(nc_dtr,"dtr")
    nc_close(nc_dtr)
    rm(nc_dtr)
    
  trange <- tmx.array - tmn.array
  diff <- c(trange-dtr.array)
  pdf(paste0(plotdrive,"/Error_by_considering_only_range_instead_of_Tmax-Tmin.pdf"), width = 6, height = 4)
  par(mfrow=c(1,1))
  hist(diff, breaks=200, main="Difference in temperature between dtr and tmx-tmn")
  dev.off()
  }
  # Assessing error of simply taking a sine around the mean (i.e. treating Tmean as the middle point between Tmax and Tmin)
  if (assessTmeanerror){
  names(tmn.array) <- list(lon,lat,time)
  names(tmx.array) <- list(lon,lat,time)
  tmpmean_xn_all <- (tmn.array+tmx.array)/2
  rm(nc_tmn,nc_tmx,tmn.array,tmx.array)
  
  nonsym <- which(tmp.array != tmpmean_xn_all, arr.ind = T)
  tmpdiff <- tmp.array - tmpmean_xn_all
  rm(tmp.array,tmpmean_xn_all)
  
  pdf(paste0(plotdrive,"/Error_by_considering_only_Tmean_and_Trange.pdf"), width = 6.8, height = 8.6)
  par(mfrow=c(3,1))
  
  hist(tmpdiff,breaks=200, xlim=c(-0.058,0.058),main=paste0('error in mean T, max error: ',round(max(tmpdiff,na.rm = T),2),',min: ',round(min(tmpdiff,na.rm = T),2)))
  #max(tmpdiff)
  #min(tmpdiff)
  hist(nonsym[,1], breaks=200, xaxt='n',
       main="Longitudes with Tmean != mean of Tmax and Tmin",xlab='Longitide') #longitudes
  axis(1, at=seq(0,720,by=120), labels=seq(-180,180,by=60))
  
  hist(nonsym[,2], breaks=100,xaxt='n',
       main="Latitudes with Tmean != mean of Tmax and Tmin",xlab='Latitude') #latiduted
  axis(1, at=seq(0,360,by=60), labels=seq(-90,90,by=30))
  
  dev.off()
  
  tr <- 1428
  ir <- 720
  jr <- 360
  dtr <- dtr.array[,,1428]
  nonnas <- which(!is.na(dtr),arr.ind=T)
  nonnas <- nonnas[1000:1200,]
  
  #inspection on how to do the correction:
  t <- 1420
  i <- nonnas[1,1]
  j <- nonnas[1,2]
  tmp <- tmp.array[i,j,t]
  dtr <- dtr.array[i,j,t]
  
  p <- seq(0,pi, length.out = 20)
  mean(es(dtr*0.5*cos(p)+tmp),na.rm=T)
  #dayly change
  plot(p,dtr*0.5*cos(p)+tmp,'l')
  mean(dtr*0.5*cos(p)+tmp)==tmp
  max(dtr*0.5*cos(p)+tmp)-min(dtr*0.5*cos(p)+tmp)==dtr
  plot(p,es(dtr*0.5*cos(p)+tmp),'l')
  mean(es(dtr*0.5*cos(p)+tmp),na.rm=T)
  es(tmp) #correct for the nonlinearity of es
  dtr*0.5*cos(p)+tmp #returns a vecot of 86400 lenght, on which I want do do a mean
  
  c <-rep(NA, 1000)
  s <-seq(10,86400,length.out = 1000)
  for (i in seq(1:1000)){
    p <- seq(0,pi, length.out = s[i])
    c[i] <- mean(es(dtr*0.5*cos(p)+tmp))
  }
  plot(s,c,'l')
  plot(s,c,'l', xlim=c(0,2000),ylim=c(12.04,12.06)) #1000 or 500 are enoughh!!
  
  
  es.monthly <- array(dim=dim(tmp.array))
  timesteps <- 20
  oscillation <- 0.5*cos(seq(0,pi, length.out = timesteps))
  ptm <- proc.time()
  for (j in 220) #seq(length(lat))
  {
    es.monthly[,j,] <- apply(es(array(dtr.array[,j,],dim=c(720,1428,timesteps))*array(rep(oscillation,each=720*1428),dim = c(720,1428,timesteps))+array(tmp.array[,j,],dim=c(720,1428,timesteps))),
                             c(1,2),mean)
  }
  proc.time() - ptm 
  
  #7 lon, 4 lat #14 year
  # a original array
  lonsteps <- 3 #720
  latsteps <-2 #360
  yearsteps <- 4 #1428
  timesteps <- 5 #20?
  
  atmp <- array(c(1:(lonsteps*latsteps*yearsteps)),dim=c(lonsteps,latsteps,yearsteps))
  j <- 1
  adtr <- array(c(1:((lonsteps*latsteps*yearsteps)+10)),dim=c(lonsteps,latsteps,yearsteps))
  
  adtr[,j,] # 3 x 4 x - want to broadcast to 3x4x5 and then do the mean along 3rd dimention. 
  
  btmp<- array(atmp[,j,],dim=c(3,4,5))
  bdtr<- array(atmp[,j,],dim=c(3,4,5))
  
  array(tmp.array[,j,],dim=c(720,1428,timesteps))
  #apply(es(array(dtr.array[,j,],dim=c(720,1428,timesteps))*array(rep(oscillation,each=720*1428),dim = c(720,1428,timesteps))+array(tmp.array[,j,],dim=c(720,1428,timesteps))),
  #      c(1,2),mean)
  
  parr <- array(rep(oscillation,each=lonsteps*yearsteps),dim = c(lonsteps,yearsteps,timesteps))
  es(bdtr*parr+btmp)
  apply(es(btmp*parr+btmp),c(1,2),mean)
  
  # ptm <- proc.time()
  # for (t in 1428) {
  #   for (j in seq(jr)){
  #     for (i in seq(ir)){
  #       
  #       tmp <- tmp.array[i,j,t]
  #       dtr <- dtr.array[i,j,t]
  #       if(is.na(tmp) || is.na(dtr)){
  #         es.monthly[i,j,t] <- NA
  #       } else {
  #         es.monthly[i,j,t]<- mean(es(dtr*0.5*cos(p)+tmp))
  #       }
  #     }
  #   }
  # }
  # proc.time() - ptm #437.590 sex ~ 7 minuti
  # #Per fare tutto così ci metterei...
  # (437.590*1428)/60 # 10414 minuti...
  # 10414/60 #173 ore...
  # 173/24 # 7 giorni...
  # # decisamente no.
  
  }
}

##### Do es from monthly Tmonth
# es.monthly_fromTmontmeans <- apply(tmp.array, c(1,2), es)
# es.monthly_fromTmontmeans <- aperm(es.monthly_fromTmontmeans, c(2,3,1))
# es.annual_fromTmontmeans <- annual_mean_values(es.monthly_fromTmontmeans) #takes time
#saveRDS(es.monthly_fromTmontmeans, file = paste0(basedrive,"/sirius/datasets/Modern_climates/CRU/outputs_not_used/es_monthly_fromTmontmeans_1901-2019.rds"))
#saveRDS(es.annual_fromTmontmeans, file = paste0(basedrive,"/sirius/datasets/Modern_climates/CRU/outputs_not_used/es_annual_fromTmontmeans_1901-2019.rds"))

# Do es from reconstructed T diurnal range
#es.monthly <- readRDS(file=  paste0(basedrive,"/sirius/datasets/Modern_climates/CRU/outputs_not_used/es_monthly_reconstructed_from_diurnal_range_1901-2019.rds"))
#es.annual <- annual_mean_values(es.monthly) #takes time
#dimnames(es.annual)<- dimnames(tmp.annual)
#saveRDS(es.annual, file = paste0(basedrive,"/sirius/data/CRU/es_annual_1901-2019.rds"))

es.annual <- readRDS(file = paste0(basedrive,"/sirius/data/CRU/es_annual_1901-2019.rds"))
tmp.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/tmp_annual_1901-2019.rds"))
vap.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/vap_annual_1901-2019.rds"))

lon <- as.numeric(dimnames(tmp.annual)[[1]])
lat <- as.numeric(dimnames(tmp.annual)[[2]])
years <-as.numeric(dimnames(tmp.annual)[[3]])

############ Assessing error on global e_s for differen e_s means
#### Global temperature on land 
wi <- rep(cos(lat*pi/180), each=length(lon))

ts_global <- apply(tmp.annual, 3, weighted_global_mean, wi)
vap_global <- apply(vap.annual, 3, weighted_global_mean, wi)
es_global <- apply(es.annual, 3, weighted_global_mean, wi)

es_global_from_Tglob <- es(ts_global)

es.annual_from_Tann <- apply(tmp.annual, c(1,2), es)
es.annual_from_Tann <- aperm(es.annual_from_Tann, c(2,3,1))
es_global_from_Tann <- apply(es.annual_from_Tann, 3, weighted_global_mean, wi)

es.annual_fromTmontmeans <- readRDS(file=  paste0(basedrive,"/sirius/datasets/Modern_climates/CRU/outputs_not_used/es_annual_fromTmontmeans_1901-2019.rds")) #averaged from the montlhy values, converted from Tmonth
es_global_from_Tmonth <- apply(es.annual_fromTmontmeans, 3, weighted_global_mean, wi)

cexs.ax<-1.3 ; cexs<-1.2; cexs.main <- 1.3
par(mfrow=c(1,1))
par(mar=c(4.1,4.1,3,1))

pdf(paste0(plotdrive,"/Global_vap_and_es_by_different_means.pdf"), width = 6, height =7 )
plot(c(1901:2019),vap_global, type='l', xlab="year", ylab="[hPa]", ylim=c(12,25),
     main= paste0("Global vap and e_s means")
     ,col="darkorange4",
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(vap_global), col="darkorange4",lty=3)
# lines(c(1903:2017),rollmean(es_global_from_Tglob,5), type="l", col="blue")
# lines(c(1903:2017),rollmean(es_global_from_Tann,5), type="l", col="red")
# lines(c(1903:2017),rollmean(es_global_from_Tmonth,5), type="l", col="green")
# lines(c(1903:2017),rollmean(es_global,5), type="l", col="purple")
lines(c(1901:2019),es_global_from_Tglob, type="l", col="blue")
lines(c(1901:2019),es_global_from_Tann, type="l", col="red")
lines(c(1901:2019),es_global_from_Tmonth, type="l", col="green")
lines(c(1901:2019),es_global, type="l", col="purple")
abline(h=mean(es_global_from_Tglob), col="blue",lty=3)
abline(h=mean(es_global_from_Tann), col="red",lty=3)
abline(h=mean(es_global_from_Tmonth), col="green",lty=3)
abline(h=mean(es_global), col="purple",lty=3)
legend("topleft", legend = c("e_s by daily range means","e_s by monthly means","e_s by annual means","e_s by global means","Water vapor"),col=c("purple","green","red","blue","darkorange4") ,lty=1,bty = 'n')
dev.off()
meansgl <- c( mean(es_global),mean(es_global_from_Tmonth) ,mean(es_global_from_Tann), mean(es_global_from_Tglob))
meansgl
#>21.64029 20.95283 19.68978 15.18440
meansgl[-4]-meansgl[-1]
#>0.6874564 1.2630525 4.5053767
sd(es_global);sd(es_global_from_Tmonth) ;sd(es_global_from_Tann); sd(es_global_from_Tglob)

par(mar=c(2,2,4,2))
par(mfrow=c(2,2))
b<-50
xlimi <- c(14,23)
hist(es_global, breaks=b,xlim=xlimi); hist(es_global_from_Tann, breaks=b,xlim=xlimi);hist(es_global_from_Tmonth, breaks=b,xlim=xlimi);hist(es_global_from_Tglob, breaks=b,xlim=xlimi);
hist(es.annual); hist(es.annual_fromTmontmeans); hist(es.annual_from_Tann)

rm(es_global,es_global_from_Tann,es_global_from_Tmonth,es_global_from_Tglob)
rm(es.annual_from_Tann)


# big  arrays 3GB each
#es.monthly_fromTmontmeans <- readRDS(file = paste0(basedrive,"/sirius/datasets/Modern_climates/CRU/outputs_not_used/es_monthly_fromTmontmeans_1901-2019.rds"))
#es.monthly <- readRDS(file=  paste0(basedrive,"/sirius/datasets/Modern_climates/CRU/outputs_not_used/es_monthly_reconstructed_from_diurnal_range_1901-2019.rds"))
# es_diff <- es.monthly - es.monthly_fromTmontmeans
# rm(es.monthly,es.monthly_fromTmontmeans)
# es_diff_mean_glob <- apply(es_diff,c(1,2),mean,na.rm=T)
# weighted_global_mean(es_diff_mean_glob)
# rm(es_diff,es_diff_mean_glob)
#>0.6874564 #same as for the global T... .make sense x,D
#>



### Let's check the RH in the climatology

minyear_climatology <- 1901
maxyear_climatology <- 2019
titleclim <- paste0(maxyear_climatology,"-",minyear_climatology)

miny <- minyear_climatology - 1900
maxy <- maxyear_climatology - 1900

vap.mean <- apply(vap.annual[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)
tmp.mean <- apply(tmp.annual[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)
es.mean <- apply(es.annual[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)

es.mean.from_Tmonth <-  apply(es.annual_fromTmontmeans[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)
### Depending on the mean I do, e_s changes dignificantly -> it's non linear !!!
par(mfrow=c(2,1))
hist(es.mean)
hist(es.mean.from_Tmonth)
mean(es.mean, na.rm=T)
sd(es.mean, na.rm=T)
mean(es.mean.from_Tmonth, na.rm=T) 
sd(es.mean.from_Tmonth, na.rm=T)


plot_CRU_slices(es.mean, 
                title = paste0("Mean annual saturation vapor pressure ",titleclim), colorbarlab = "[hPa]")
plot_CRU_slices(es.mean.from_Tmonth, 
                title = paste0("Mean annual saturation vapor pressure ",titleclim), colorbarlab = "[hPa]")
par(mfrow=c(1,1))
plot_CRU_slices(es.mean - es.mean.from_Tmonth, 
                title = paste0("Mean annual saturation vapor pressure ",titleclim), colorbarlab = "[hPa]")
# even more correction in the dry and hot regions

RH.mean <- vap.mean*100/es.mean
RH.mean_Tmonth <- vap.mean*100/es.mean.from_Tmonth

max(RH.mean,na.rm = T) #392.85
max(RH.mean_Tmonth,na.rm = T) # 399.79
sum(RH.mean>100, na.rm = T) #202
sum(RH.mean_Tmonth>100, na.rm = T) #222

# cool! reconstructing the dayly temperature variation I have corrected for RH even more!

#library(maptools)
#data(wrld_simpl)
RH.mean.for.plot <- RH.mean
RH.mean.for.plot[which(RH.mean.for.plot <100, arr.ind = T)] <- NA
quartz()
plot_CRU_slices(RH.mean.for.plot, colp = "magenta",
                title=paste0("Mean annual relative humidity ",titleclim), colorbarlab = "%")
#plot(wrld_simpl, add = TRUE)

# only some super small places in the land of nothing have now RH > 100 cool!

# check the nonlinearity per RH!
RH.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/RH_annual_1901-2019.rds"))
RH.mean_rigor <- apply(RH.annual[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)
sum(RH.mean_rigor>100, na.rm = T) #384 #GNAAaah
max(RH.mean_rigor,na.rm = T) #392.85 #porcocane

# cheking new nas
RH.mean.for.plot <- RH.mean_rigor
RH.mean.for.plot[which(RH.mean_rigor<100, arr.ind = T)] <- NA
RH.mean.for.plot[which(RH.mean>100, arr.ind = T)] <- NA
sum(!is.na(RH.mean.for.plot))
# mean(RH.mean_rigor,na.rm=T)
# mean(RH.mean,na.rm=T)
plot_CRU_slices(RH.mean.for.plot, colp = 'magenta',
                title = paste0("Mean annual saturation vapor pressure ",titleclim), colorbarlab = "[hPa]")

pdf(paste0(plotdrive,"/RH_by_differen_means.pdf"), width = 6, height = 10)
par(mfrow=c(3,1))
# inspecting the difference!
rh_insp <- RH.mean_rigor - RH.mean
rh_insp[which(RH.mean_rigor >100, arr.ind = T)] <- NA
#rh_insp[which(rh_insp 5, arr.ind = T)] <- NA
plot_CRU_slices(rh_insp, 
                title = paste0("RH diff from annual and monthly mean",titleclim), colorbarlab = "%")
RH.mean.for.plot <- RH.mean
RH.mean.for.plot[which(RH.mean>100, arr.ind = T)] <- NA
plot_CRU_slices(RH.mean.for.plot, 
                title = paste0("RH from annual ",titleclim), colorbarlab = "%")
RH.mean.for.plot <- RH.mean_rigor
RH.mean.for.plot[which(RH.mean_rigor>100, arr.ind = T)] <- NA
plot_CRU_slices(RH.mean.for.plot, 
                title = paste0("RH from month ",titleclim), colorbarlab = "%")
dev.off()
# from here: https://sublimemaps.micro.blog/uploads/2019/f6e18c90e5.jpg
# the rigouros RH seems more reasonable!

# inspecting the new oversaturated
rh_insp <- RH.mean_rigor - RH.mean
rh_insp[which(RH.mean >100, arr.ind = T)] <- NA
rh_insp[which(RH.mean_rigor < 100, arr.ind = T)] <- NA
plot_CRU_slices(rh_insp, 
                title = paste0("Mean annual saturation vapor pressure ",titleclim), colorbarlab = "[hPa]")

# inspecting the old oversaturated
rh_insp <- RH.mean_rigor - RH.mean
rh_insp[which(RH.mean < 100, arr.ind = T)] <- NA
#rh_insp[which(RH.mean_rigor < 100, arr.ind = T)] <- NA
plot_CRU_slices(rh_insp, 
                title = paste0("Mean annual saturation vapor pressure ",titleclim), colorbarlab = "[hPa]")

