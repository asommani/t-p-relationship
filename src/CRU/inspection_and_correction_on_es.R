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


assessTmeanerror <- F
assessTrangeerror <- F

# I will correct by just using the diurnal temp range.
nc_tmp <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.tmp.dat.nc'))
#tmn Minimum 2 m temperature
#nc_tmn <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.tmn.dat.nc'))
#tmx Maximum 2 m temperature (
#nc_tmx <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.tmx.dat.nc'))
nc_dtr <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.dtr.dat.nc'))

lon <- ncvar_get(nc_tmp, "lon")
lat <- ncvar_get(nc_tmp, "lat")
time <- ncvar_get(nc_tmp,"time") #monthly means from 1901 to 2019
tmp.array <- ncvar_get(nc_tmp,"tmp")
dtr.array <- ncvar_get(nc_dtr,"dtr")
nc_close(nc_dtr)
nc_close(nc_tmp)
rm(nc_dtr,nc_tmp)

#names(tmp.array) <- list(lon,lat,time)
#names(dtr.array) <- list(lon,lat,time)



if (assessTmeanerror || assessTrangeerror){
  nc_tmn <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.tmn.dat.nc'))
  nc_tmx <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.tmx.dat.nc'))
  tmn.array <- ncvar_get(nc_tmn,nc_tmn$var$tmn$name)
  tmx.array <- ncvar_get(nc_tmx,"tmx")
}
# assessing error between dtr (day range) and Tmax-Tmin
if (assessTrangeerror){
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


# tmp <- tmp.array[,,1428]
# tmn <- tmn.array[,,1428]
# tmx <- tmx.array[,,1428]
# 
# tmpmean_xn <- (tmn+tmx)/2
# sum(tmp != tmpmean_xn, na.rm=T)
# which(tmx >-50, arr.ind=T)->nonnas
# which(tmp != tmpmean_xn, arr.ind = T) ->nonsym
# row <-nonsym[1,][1]
# col <-nonsym[1,][2]
# 
# tmpdiff <- tmp[which(tmp != tmpmean_xn, arr.ind = T)] - tmpmean_xn[which(tmp != tmpmean_xn, arr.ind = T)]
# 
# pdf(paste0(plotdrive,"/Error_by_considering_only_Tmean_and_Trange.pdf"), width = 6.8, height = 8.6)
# par(mfrow=c(3,1))
# hist(tmpdiff,breaks=200,xlim=c(-0.058,0.058), main=paste0('error in mean T, max error: ',round(max(tmpdiff),2),',min: ',round(min(tmpdiff),2)))
# max(tmpdiff)
# min(tmpdiff)
# # ok the temperature difference is really minimal!!!
# # I will simply do with a basic sinusoid!
# # using the amplitude of dtr!
# hist(nonsym[,1], breaks=200, xaxt='n',
#      main="Longitudes with Tmean != mean of Tmax and Tmin",xlab='Longitide') #longitudes
# axis(1, at=seq(0,720,by=120), labels=seq(-180,180,by=60))
# 
# hist(nonsym[,2], breaks=200,xaxt='n',
#      main="Latitudes with Tmean != mean of Tmax and Tmin",xlab='Latitude') #latiduted
# axis(1, at=seq(0,360,by=60), labels=seq(-90,90,by=30))
# 
# dev.off()
}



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
apply(es(array(dtr.array[,j,],dim=c(720,1428,timesteps))*array(rep(oscillation,each=720*1428),dim = c(720,1428,timesteps))+array(tmp.array[,j,],dim=c(720,1428,timesteps))),
c(1,2),mean)

parr <- array(rep(oscillation,each=lonsteps*yearsteps),dim = c(lonsteps,yearsteps,timesteps))
es(bdtr*parr+btmp)
apply(es(btmp*parr+btmp),c(1,2),mean)



# fday <- function(dtr,tmp,p){
#   #p <- seq(0,pi, length.out = 1000)
#   es_timeseries <- es(dtr*0.5*cos(p)+tmp)
#   return(mean(es_timeseries,na.rm=T))}

fdayes <- function(dtr,tmp,p){return(es(dtr*0.5*cos(p)+tmp))}

f2(tmp,dtr,p)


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


##### ES from monthly T
#es.monthly <- apply(tmp.array, c(1,2), es)
#es.monthly <- aperm(es.monthly, c(2,3,1))
#es.annual <- annual_mean_values(es.monthly) 
#saveRDS(es.annual, file = paste0(basedrive,"/sirius/data/CRU/es_annual_1901-2019.rds"))
es.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/es_annual_1901-2019.rds")) #averaged from the montlhy values, converted from Tmonth


tmp.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/tmp_annual_1901-2019.rds"))
vap.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/vap_annual_1901-2019.rds"))

lon <- as.numeric(dimnames(tmp.annual)[[1]])
lat <- as.numeric(dimnames(tmp.annual)[[2]])
years <-as.numeric(dimnames(tmp.annual)[[3]])

####### Zonal longitudinal and global averages!
####### 
#### Global temperature on land 
ts_global <- apply(tmp.annual,3,mean,na.rm=T)


es_global_from_Tglob <- es(ts_global)

es.annual_from_Tann <- apply(tmp.annual, c(1,2), es)
es.annual_from_Tann <- aperm(es.annual_from_Tann, c(2,3,1))
es_global_from_Tann <- apply(es.annual_from_Tann, 3 ,mean,na.rm=T)

es_global_from_Tmonth <- apply(es.annual,3,mean,na.rm=T) # from CRU_temp-Pre-cor_plots

plot(c(1901:2019),vap_global, type='l', xlab="year", ylab="[hPa]", ylim=c(10.3,18.0),
     main= paste0("Global mean annual vapor pressure on land ")
     ,col="darkorange4",
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
lines(c(1903:2017),rollmean(es_global_from_Tglob,5), type="l", col="blue")
lines(c(1903:2017),rollmean(es_global_from_Tann,5), type="l", col="red")
lines(c(1903:2017),rollmean(es_global_from_Tmonth,5), type="l", col="green")

mean(es_global_from_Tmonth- es_global_from_Tann)
sd(es_global_from_Tmonth- es_global_from_Tann)

mean(es_global_from_Tmonth- es_global_from_Tglob)
sd(es_global_from_Tmonth- es_global_from_Tglob)

hist(es_global_from_Tann)
hist(es_global_from_Tmonth)
hist(es_global_from_Tglob)
hist(es.annual)
hist(es.annual_from_Tann)

minyear_climatology <- 1901
maxyear_climatology <- 2019
titleclim <- paste0(maxyear_climatology,"-",minyear_climatology)

miny <- minyear_climatology - 1900
maxy <- maxyear_climatology - 1900

tmp.mean <- apply(tmp.annual[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)
es.mean.from_Tann <- apply(tmp.mean, c(1,2), es) #saturation vapor pressure

es.mean.from_Tmonth <-  apply(es.annual[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)
### Depending on the mean I do, e_s changes dignificantly -> it's non linear !!!

hist(es.mean.from_Tann)
hist(es.mean.from_Tmonth)
mean(es.mean.from_Tann, na.rm=T)
sd(es.mean.from_Tann, na.rm=T)
mean(es.mean.from_Tmonth, na.rm=T) # the true mean value should be around 17 (see exponential distribution)
sd(es.mean.from_Tmonth, na.rm=T)


plot_CRU_slices(es.mean.from_Tann, 
                title = paste0("Mean annual saturation vapor pressure ",titleclim), colorbarlab = "[hPa]")
plot_CRU_slices(es.mean.from_Tmonth, 
                title = paste0("Mean annual saturation vapor pressure ",titleclim), colorbarlab = "[hPa]")
plot_CRU_slices(es.mean.from_Tmonth - es.mean.from_Tann, 
                title = paste0("Mean annual saturation vapor pressure ",titleclim), colorbarlab = "[hPa]")
# by averaging over the year instead of the month I had underestimated es in the dry regions


vap.mean <- apply(vap.annual[,,c(miny:maxy)],c(1,2),mean, na.rm=TRUE)

RH.mean_Tmonth <- vap.mean*100/es.mean.from_Tmonth
RH.mean_Tann <- vap.mean*100/es.mean.from_Tann
max(RH.mean_Tann,na.rm = T)
max(RH.mean_Tmonth,na.rm = T) # the ouliers are way smaller now!!
sum(RH.mean_Tann>100, na.rm = T)
sum(RH.mean_Tmonth>100, na.rm = T) #only 222 now! :)

# It's way better to use the monthly averag es! (altough not completely right nevertheless)

RH.mean.for.plot <- RH.mean_Tmonth
RH.mean.for.plot[which(RH.mean.for.plot <100, arr.ind = T)] <- NA
plot_CRU_slices(RH.mean.for.plot, 
                title=paste0("Mean annual relative humidity ",titleclim), colorbarlab = "%")
# only some super small places in the land of nothing have now RH > 100 cool!

### Idea! further correction of the es_monthly via sinusoid over Tmax (tmx) and Tmin (tmn)

