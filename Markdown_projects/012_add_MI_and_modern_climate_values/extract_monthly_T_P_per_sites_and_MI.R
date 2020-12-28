### Extract Tmonth Pmonth for the sites 

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

library(ncdf4)
library(geosphere)

coord_MNT <- c(15.605,40.931,656)
coord_SHL <- c(126.6,42.2833,797)
coord_TUL <- c(-81.504,27.586, 36) #lon, lat, elevation
coord_LIT <- c(-123.584,44.168, 217)
coord_FAR <- c(-122.519,45.886, 200)
sites <- c('SHL','MNT','TUL','FAR','LIT')
fcordinate <- list(coord_SHL,coord_MNT,coord_TUL,coord_FAR,coord_LIT)
rm(coord_FAR,coord_LIT,coord_MNT,coord_SHL,coord_TUL)
names(fcordinate) <- sites

nc_pre <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.pre.dat.nc'))
nc_tmp <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.tmp.dat.nc'))
#nc_vap <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.vap.dat.nc'))
lon <- ncvar_get(nc_pre, "lon")
lat <- ncvar_get(nc_pre, "lat")
time <- ncvar_get(nc_pre,"time") #monthly means from 1901 to 2019
pre.array <- ncvar_get(nc_pre,"pre") # 'mm/month'
tmp.array <- ncvar_get(nc_tmp,"tmp") # 'degree Celcius'
monthsnames <- c("jan","feb" ,"mar","apr","may" ,"jun","jul" ,"aug","sep"  , "oct"  ,  "nov"   ,"dec")
monthyears <- paste0(rep(c(1901:2019),each=12),'-', monthsnames)
dimnames(pre.array) <- list(lon,lat,monthyears)
dimnames(tmp.array) <- list(lon,lat,monthyears)
nc_close(nc_pre)
nc_close(nc_tmp)
rm(nc_pre,nc_tmp)
MI.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/MI_annual_1901-2019.rds"))
dim(MI.annual)

set_of_CRU_points <- as.matrix(data.frame(lon = rep(lon, each = length(lat)), lat = rep(lat, length(lon))))
MI.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/MI_annual_1901-2019.rds"))

Extractedmonthly_and_MI <- list(array(dim = c(length(sites),length(time)), dimnames = list(sites,monthyears)),array(dim = c(length(sites),length(time)), dimnames = list(sites,monthyears)), array(dim = c(length(sites),length(c(1901:2019))), dimnames = list(sites,c(1901:2019))))
names(Extractedmonthly_and_MI) <- c('Tmonth','Pmonth','MI')


for (s in sites){
print(s)
geodist <- distGeo(fcordinate[[s]][-3],set_of_CRU_points)
closest.indx <- which.min(geodist)
print(paste0(round(min(geodist)*0.001,1),' km'))
set_of_CRU_points[closest.indx,]
Extractedmonthly_and_MI[['Pmonth']][s,] <- pre.array[as.character(set_of_CRU_points[closest.indx,1]),as.character(set_of_CRU_points[closest.indx,2]),] 
print(mean(Extractedmonthly_and_MI[['Pmonth']][s,]))
Extractedmonthly_and_MI[['Tmonth']][s,] <- tmp.array[as.character(set_of_CRU_points[closest.indx,1]),as.character(set_of_CRU_points[closest.indx,2]),] 
print(mean(Extractedmonthly_and_MI[['Tmonth']][s,] ))
Extractedmonthly_and_MI[['MI']][s,] <- MI.annual[as.character(set_of_CRU_points[closest.indx,1]),as.character(set_of_CRU_points[closest.indx,2]),]
print(mean(Extractedmonthly_and_MI[['MI']][s,] ))
}


saveRDS(Extractedmonthly_and_MI, file= paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/Monthly_tmp_pre_and_annual_MI_for_fossil_sites_1901-2019.rds'))

