#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = "/Users/annarella/Dropbox"
Monticchio_coord <- c(15.605,40.931,656) #longx,laty,altz
read_montly_climate_data_from_climate_explorer <- function(filepath){
  climatetable <- read.delim(filepath,skip=1, header = FALSE, sep = '')
  rownames(climatetable) <- climatetable$V1
  climatetable <- climatetable[,-1]
  colnames(climatetable) <- c('jan','feb','mar','apr','may','jun','jul','aug','sep','oct','nov','dec')
  climatetable[which(climatetable == -999.9, arr.ind = TRUE)] <- NA
  return(climatetable)
}

precip_candelaaero <- read_montly_climate_data_from_climate_explorer(
  paste0(basedrive,'/sirius/datasets/Modern_climates/Climexpl_Monticchio/mean_montly_precipitation_Candela_Aero.txt'))
precip_potenza <- read_montly_climate_data_from_climate_explorer(
  paste0(basedrive,'/sirius/datasets/Modern_climates/Climexpl_Monticchio/mean_montly_precipitation_Potenza.txt'))

temp_candelaaero <- read_montly_climate_data_from_climate_explorer(
  paste0(basedrive,'/sirius/datasets/Modern_climates/Climexpl_Monticchio/mean_montly_temperature_Candela_Aero.txt'))
temp_potenza <- read_montly_climate_data_from_climate_explorer(
  paste0(basedrive,'/sirius/datasets/Modern_climates/Climexpl_Monticchio/mean_montly_temperature_Potenza.txt'))

Tann_candel <- rowMeans(temp_candelaaero[apply(is.na(temp_candelaaero),1,sum) == 0,]) #removing annual means with na
Tann_potenza <- rowMeans(temp_potenza[apply(is.na(temp_potenza),1,sum) == 0,]) #removing annual means with na
Pann_candel <- rowSums(precip_candelaaero[apply(is.na(precip_candelaaero),1,sum) == 0,]) #removing annual means with na
Pann_potenza <- rowSums(precip_potenza[apply(is.na(precip_potenza),1,sum) == 0,]) #removing annual means with na

all(names(Pann_candel)%in%names(Pann_potenza))
Panns <- data.frame(Pann_potenza = round(Pann_potenza,0), Pann_candel = rep("", length(names(Pann_potenza))), row.names = names(Pann_potenza), stringsAsFactors = FALSE)
Panns[names(Pann_candel), 'Pann_candel'] <- round(Pann_candel,0)

all(names(Tann_candel)%in%names(Tann_potenza))
Tanns <- data.frame(Tann_potenza = round(Tann_potenza,0), Tann_candel = rep("", length(names(Tann_potenza))), row.names = names(Tann_potenza), stringsAsFactors = FALSE)
Tanns[names(Tann_candel), 'Tann_candel'] <- round(Tann_candel,0)

mean(Tann_candel)
mean(Tann_potenza)
sd(Tann_candel)
sd(Tann_potenza)

mean(Pann_candel)
mean(Pann_potenza)
sd(Pann_candel)
sd(Pann_potenza)

mmt_candel <- colMeans(temp_candelaaero, na.rm = TRUE)
msdt_candel <- apply(temp_candelaaero,2,sd, na.rm=TRUE)
mmp_candel <- colMeans(precip_candelaaero, na.rm = TRUE)
msdp_candel <- apply(precip_candelaaero,2,sd, na.rm=TRUE)

mmt_pot <- colMeans(temp_potenza, na.rm = TRUE)
msdt_pot <- apply(temp_potenza,2,sd, na.rm=TRUE)
mmp_pot <- colMeans(precip_potenza, na.rm = TRUE)
msdp_pot <- apply(precip_potenza,2,sd, na.rm=TRUE)

pdf(paste0(basedrive,"/sirius/temp/plots/Mean_month_T_climate_expl_Monticchio.pdf"),width = 7, height  = 5.2) 
plot(c(1:12), mmt_candel, 'o',ylim=c(0,25),main= 'Mean monthly temperature of sites close to Monticchio', ylab = 'Temp. [C]',xlab= 'Month')
arrows(c(1:12),mmt_candel-msdt_candel,c(1:12),mmt_candel+msdt_candel, length=0.05, angle=90, code=3)
lines(c(1:12), mmt_pot, 'o', col='blue')
arrows(c(1:12),mmt_pot-msdt_pot,c(1:12),mmt_pot+msdt_pot, length=0.05, angle=90, code=3,col='blue')
legend('topleft', legend=c('Candela (521m)','Potenza (843m)'), col=c('black','blue'),pch=19, bty='n')
dev.off()

pdf(paste0(basedrive,"/sirius/temp/plots/Mean_month_P_climate_expl_Monticchio.pdf"),width = 7, height  = 5.2) 
plot(c(1:12), mmp_candel, 'o',ylim=c(1,140), main= 'Mean monthly precipitation of sites close to Monticchio', ylab = 'Prec. [mm]',xlab= 'Month')
arrows(c(1:12),mmp_candel-msdp_candel,c(1:12),mmp_candel+msdp_candel, length=0.05, angle=90, code=3)
lines(c(1:12), mmp_pot, 'o', col='blue')
arrows(c(1:12),mmp_pot-msdp_pot,c(1:12),mmp_pot+msdp_pot, length=0.05, angle=90, code=3,col='blue')
legend('topleft', legend=c('Candela (521m)','Potenza (843m)'), col=c('black','blue'),pch=19, bty='n')
dev.off()


mmt_both = (mmt_candel + mmt_pot)*0.5
msdt_both = (msdt_candel**2+ msdt_pot**2)**0.5
plot(c(1:12), mmt_both, 'o',ylim=c(0,25),main= 'Mean monthly temperature interpolated Monticchio', ylab = 'Temp. [C]',xlab= 'Month', col='orange')
arrows(c(1:12),mmt_both-msdt_both,c(1:12),mmt_both+msdt_both, length=0.05, angle=90, code=3,col='orange')

mmp_both = (mmp_candel + mmp_pot)*0.5
msdp_both = (msdp_candel**2+ msdp_pot**2)**0.5
plot(c(1:12), mmp_both, 'o',ylim=c(1,140),main= 'Mean monthly precip interpolated Monticchio', ylab = 'Prec. [mm]',xlab= 'Month', col='orange')
arrows(c(1:12),mmp_both-msdp_both,c(1:12),mmp_both+msdp_both, length=0.05, angle=90, code=3,col='orange')

pdf(paste0(basedrive,"/sirius/temp/plots/Mean_month_P_interp_Monticchio.pdf"),width = 7, height  = 5.2) 
plot(c(1:12), mmp_candel, 'o',ylim=c(1,140), main=  'Mean monthly precipitation, interpolated Monticchio', ylab = 'Prec. [mm]',xlab= 'Month')
arrows(c(1:12),mmp_candel-msdp_candel,c(1:12),mmp_candel+msdp_candel, length=0.05, angle=90, code=3)
lines(c(1:12), mmp_pot, 'o', col='blue')
arrows(c(1:12),mmp_pot-msdp_pot,c(1:12),mmp_pot+msdp_pot, length=0.05, angle=90, code=3,col='blue')
lines(c(1:12), mmp_both, 'o', col='orange')
arrows(c(1:12),mmp_both-msdp_both,c(1:12),mmp_both+msdp_both, length=0.05, angle=90, code=3,col='orange')
legend('topleft', legend=c('Candela (521m)','Potenza (843m)','Monticchio (656m)'), col=c('black','blue','orange'),pch=19, bty='n')
dev.off()

pdf(paste0(basedrive,"/sirius/temp/plots/Mean_month_T_interp_Monticchio.pdf"),width = 7, height  = 5.2) 
plot(c(1:12), mmt_candel, 'o',ylim=c(0,25),main= 'Mean monthly temperature, interpolated Monticchio', ylab = 'Temp. [C]',xlab= 'Month')
arrows(c(1:12),mmt_candel-msdt_candel,c(1:12),mmt_candel+msdt_candel, length=0.05, angle=90, code=3)
lines(c(1:12), mmt_pot, 'o', col='blue')
arrows(c(1:12),mmt_pot-msdt_pot,c(1:12),mmt_pot+msdt_pot, length=0.05, angle=90, code=3,col='blue')
lines(c(1:12), mmt_both, 'o', col='orange')
arrows(c(1:12),mmt_both-msdt_both,c(1:12),mmt_both+msdt_both, length=0.05, angle=90, code=3,col='orange')
legend('topleft', legend=c('Candela (521m)','Potenza (843m)','Monticchio (656m)'), col=c('black','blue','orange'),pch=19, bty='n')
dev.off()


#############################################################
#############
### Considering the means between the two sited (Monticchio is at )

mean(Tann_candel)
sd(Tann_candel)
mean(Tann_potenza)
sd(Tann_potenza)

mTann_Monticchio <- (mean(Tann_candel) + mean(Tann_potenza))/2
sdTann_Monticchio <- sqrt(sd(Tann_candel)**2+sd(Tann_potenza)**2)
mPann_Monticchio <- (mean(Pann_candel) + mean(Pann_potenza))/2
sdPann_Monticchio <- sqrt(sd(Pann_candel)**2+sd(Pann_potenza)**2)
mTjja_Monticchio <- mean(mmt_candel)

do_means_and_sd_for_monticchio <- function(months_to_take, type){
  if (type == 'T'){
    subcand <- temp_candelaaero[,months_to_take]
    subpot <- temp_potenza[,months_to_take]
    if (is.null(dim(subcand))){
      mean = (mean(subcand, na.rm = TRUE) +  mean(subpot, na.rm = TRUE))/2
      sd = sqrt(sd(subcand,na.rm=TRUE)**2+sd(subpot,na.rm=TRUE)**2)
    } else {
    ## removing rows with 0 and do annual mean od those months
    subcandmeans <- rowMeans(subcand[apply(is.na(subcand),1,sum) == 0,])
    subpotmeans <- rowMeans(subpot[apply(is.na(subpot),1,sum) == 0,])
    mean = (mean(subcandmeans) +mean(subpotmeans)) /2
    sd = sqrt(sd(subcandmeans)**2 + sd(subpotmeans)**2)
    }
  } else if (type == 'P'){
    subcand <- precip_candelaaero[,months_to_take]
    subpot <- precip_potenza[,months_to_take]
    if (is.null(dim(subcand))){
      mean = (mean(subcand, na.rm = TRUE) +  mean(subpot, na.rm = TRUE))/2
      sd = sqrt(sd(subcand,na.rm=TRUE)**2+sd(subpot,na.rm=TRUE)**2)
    } else {
      subcandsums <- rowSums(subcand[apply(is.na(subcand),1,sum) == 0,])
      subpotsums <- rowSums(subpot[apply(is.na(subpot),1,sum) == 0,])
      mean = (mean(subcandsums) + mean(subpotsums)) /2
      sd = sqrt(sd(subcandsums)**2 + sd(subpotsums)**2)
    }
  }
return(c(mean,sd)) 
}

# august is the warmest month in Monticchio nowdays
# November the wettest
Monticchio <- list()
Monticchio$Longitude <- 15.605
Monticchio$Latitude <- 40.931
Monticchio$Altitude <- 656

months_to_extract <- list(c(1:12),c(12,1,2),c(3:5),c(6:8),c(9:11),1,2,3,4,5,6,7,8,9,10,11,12)
Temp_monticchio <- list()
Prec_monticchio <- list()
for (i in c(1:length(months_to_extract))){
  Temp_monticchio[[i]]<- do_means_and_sd_for_monticchio(months_to_extract[[i]], type='T')
  Prec_monticchio[[i]]<- do_means_and_sd_for_monticchio(months_to_extract[[i]], type='P')
  
}
names(Temp_monticchio) <- c('Tann','Tdjf','Tmam','Tjja','Tson','Tjan','Tfeb','Tmar','Tapr','Tmay','Tjun','Tjul','Taug','Tsep','Toct','Tnov','Tdec')
names(Prec_monticchio) <- c('Pann','Pdjf','Pmam','Pjja','Pson','Pjan','Pfeb','Pmar','Papr','Pmay','Pjun','Pjul','Paug','Psep','Poct','Pnov','Pdec')

Monticchio$Temp_ClimExpl <- data.frame(Temp_monticchio, row.names= c('T','sd'))
Monticchio$Prec_ClimExpl <- data.frame(Prec_monticchio, row.names= c('P','sd'))

### coefficient of variations of precipitarions (CV = sd/mu)
Monticchio$Prec_ClimExpl <- rbind(Monticchio$Prec_ClimExpl,Monticchio$Prec_ClimExpl[2,]/Monticchio$Prec_ClimExpl[1,])
rownames(Monticchio$Prec_ClimExpl) <- c('P','sd', 'CV')
#############################################
### load crudata

#Precipitation
#latitude, longitude, 12 monthly means of precip, 12 monthly CVs of precip (Coefficient of Variation)
cruelev <- read.table(paste0(basedrive,'/sirius/datasets/Modern_climates/crudata/grid_10min_elv.dat'))
colnames(cruelev) <- c('Latitude','Longitude','Elevation')

cruprecip <- read.table(paste0(basedrive,'/sirius/datasets/Modern_climates/crudata/grid_10min_pre.dat'))
colnames(cruprecip) <- c('Latitude','Longitude','Pjan','Pfeb','Pmar','Papr','Pmay','Pjun','Pjul','Paug','Psep','Poct','Pnov','Pdec',paste0('CV ',c('Pjan','Pfeb','Pmar','Papr','Pmay','Pjun','Pjul','Paug','Psep','Poct','Pnov','Pdec')))
#Temperature
#latitutde, longitude, 12 monthly values
crutemp <- read.table(paste0(basedrive,'/sirius/datasets/Modern_climates/crudata/grid_10min_tmp.dat'))
colnames(crutemp) <- c('Latitude','Longitude','Tjan','Tfeb','Tmar','Tapr','Tmay','Tjun','Tjul','Taug','Tsep','Toct','Tnov','Tdec')

View(crutemp[crutemp$Latitude > Monticchio$Latitude - 1 & crutemp$Latitude <  Monticchio$Latitude + 1,])

deg = 0.2
mask <- (crutemp$Latitude > Monticchio$Latitude - deg & crutemp$Latitude <  Monticchio$Latitude + deg) & (crutemp$Longitude > Monticchio$Longitude - deg & crutemp$Longitude <  Monticchio$Longitude + deg)
View(crutemp[mask,])




### The length of cruelev is different from crutemp!
all(cruelev$Latitude == cruprecip$Latitude)
all(c(cruelev$Latitude, cruelev$Longitude) %in% c(cruprecip$Latitude, cruprecip$Longitude))
all(c(cruelev$Latitude, cruelev$Longitude) %in% c(crutemp$Latitude, crutemp$Longitude))


which(cruelev$Latitude[-c(566263:566268)] != crutemp$Latitude)

View(cruelev[230627:230635,])
View(crutemp[230627:230635,])

########################################

# vectordestination <- function(lonlatpoint, travelvector) {
#   Rearth <- 6372795
#   Dd <- travelvector$magnitude / Rearth
#   Cc <- travelvector$direction
#   
#   if (class(lonlatpoint) == "SpatialPoints") {
#     lata <- coordinates(lonlatpoint)[1,2] * (pi/180)
#     lona <- coordinates(lonlatpoint)[1,1] * (pi/180)
#   }
#   else {
#     lata <- lonlatpoint[2] * (pi/180)
#     lona <- lonlatpoint[1] * (pi/180)
#   }
#   latb <- asin(cos(Cc) * cos(lata) * sin(Dd) + sin(lata) 
#                * cos(Dd))
#   dlon <- atan2(cos(Dd) - sin(lata) * sin(latb), sin(Cc) 
#                 * sin(Dd) * cos(lata))
#   lonb <- lona - dlon + pi/2
#   
#   lonb[lonb >  pi] <- lonb[lonb >  pi] - 2 * pi
#   lonb[lonb < -pi] <- lonb[lonb < -pi] + 2 * pi
#   
#   latb <- latb * (180 / pi)
#   lonb <- lonb * (180 / pi)
#   
#   cbind(longitude = lonb, latitude = latb)
# }
# 
# mycirc<-function(pt,radi){
#   circlevector<-as.data.frame(cbind(direction = seq(0, 2*pi, by=2*pi/100), magnitude = radi))
#   mycircl<-vectordestination(pt,circlevector)
#   circ<-list()
#   circ$y<-mycircl[,2]
#   circ$x<-mycircl[,1]
#   return(circ)
# }
#####################################
##find 1 km distance:
unkm <- mycirc(c(Monticchio$Longitude, Monticchio$Latitude),5*1000)
indexforlong <- which(round(unkm$y,3) == Monticchio$Latitude)[1]
indexforlat <- which(round(unkm$x,3) == Monticchio$Longitude)[1]
difflong <- abs(unkm$x[indexforlong] - Monticchio$Longitude)
difflat <- abs(unkm$y[indexforlat] - Monticchio$Latitude)



library(graphics)
library(raster)
library(rgdal) #for axes plotting
library(grDevices)
mondo <- brick(paste0(basedrive,"/sirius/naturalearth/HYP_HR_SR_OB_DR/HYP_HR_SR_OB_DR.tif"))
deg = 0.2
mask <- (crutemp$Latitude > Monticchio$Latitude - deg & crutemp$Latitude <  Monticchio$Latitude + deg) & (crutemp$Longitude > Monticchio$Longitude - deg & crutemp$Longitude <  Monticchio$Longitude + deg)

options(scipen = 999)
Candela <- c(15.50,41.10) #long, lat
Potenza <- c(15.80,40.63)

deg = 0.4
maskelev <- (cruelev$Latitude > Monticchio$Latitude - deg & cruelev$Latitude <  Monticchio$Latitude + deg) & (cruelev$Longitude > Monticchio$Longitude - deg & cruelev$Longitude <  Monticchio$Longitude + deg)
mask <- (crutemp$Latitude > Monticchio$Latitude - deg & crutemp$Latitude <  Monticchio$Latitude + deg) & (crutemp$Longitude > Monticchio$Longitude - deg & crutemp$Longitude <  Monticchio$Longitude + deg)
deg.map = 0.5

## Fancy plot
#pdf(paste0(basedrive,"/sirius/temp/plots/Modern_climate_stations_Monticchio.pdf"),width = 7, height  = 7) 
plotRGB(mondo,ext = extent(Monticchio$Longitude-deg.map,Monticchio$Longitude+deg.map,Monticchio$Latitude-deg.map,Monticchio$Latitude+deg.map), interpolate= TRUE, axes=TRUE, xlab="Longitude", main="CRU sites next to Monticchio")
points(x = Monticchio$Longitude,y = Monticchio$Latitude,cex=1,col="Maroon")
points(x = crutemp[mask,]$Longitude,y=crutemp[mask,]$Latitude)
lines(mycirc(c(Monticchio$Longitude, Monticchio$Latitude),2.5*1000),col="magenta")
lines(mycirc(c(Monticchio$Longitude, Monticchio$Latitude),12.5*1000),col="blue")
lines(mycirc(c(Monticchio$Longitude, Monticchio$Latitude),15*1000),col="red")
lines(mycirc(c(Monticchio$Longitude, Monticchio$Latitude),17.5*1000),col="lightgoldenrod1")
text(Candela[1],Candela[2],col='blue',labels='Candela (521 m)\n 21 km', offset=0.5, pos=3)
points(Candela[1],Candela[2],col='blue')
points(Potenza[1],Potenza[2],col='blue')
text(Potenza[1],Potenza[2],col='blue',labels='Potenza (843 m) 37 km', offset=0.5, pos=3)
text(Monticchio$Longitude,Monticchio$Latitude,col='Maroon',labels='Monticchio \n 656 m', offset=0.7, pos=3)
legend('topright', legend=c("2.5 km","12.5 km","15.0 km", "17.5 km",'CRU'),col=c("magenta",'blue', "red",'lightgoldenrod1','black'), lty=c(1,1,1,1,0),pch = c(26,26,26,26,1), cex=0.8,bg='white')
legendkmpoint <- c(16.05,40.50)
arrows(legendkmpoint[1],legendkmpoint[2],legendkmpoint[1]-difflong,legendkmpoint[2], length=0.05, angle=90, code=3,col='black')
arrows(legendkmpoint[1],legendkmpoint[2],legendkmpoint[1],legendkmpoint[2]+difflat, length=0.05, angle=90, code=3,col='black')
text(legendkmpoint[1],legendkmpoint[2],col='black',labels='5 km', offset=0.5, pos=1)
text(x= cruelev[maskelev,]$Longitude,y=cruelev[maskelev,]$Latitude,col='black',labels= paste0(cruelev[maskelev,]$Elevation*1000,' m'), offset=0.5, pos=1, cex=0.8)
#dev.off()
#################################################


#### I choose this one:
deg = 0.1
maskT <- (crutemp$Latitude > Monticchio$Latitude - deg & crutemp$Latitude <  Monticchio$Latitude + deg) & (crutemp$Longitude > Monticchio$Longitude - deg & crutemp$Longitude <  Monticchio$Longitude + deg)
CRU_site_T <- as.numeric(crutemp[maskT,c(-1,-2)])
maskP <- (cruprecip$Latitude > Monticchio$Latitude - deg & cruprecip$Latitude <  Monticchio$Latitude + deg) & (cruprecip$Longitude > Monticchio$Longitude - deg & cruprecip$Longitude <  Monticchio$Longitude + deg)
CRU_site_P <- as.numeric(cruprecip[maskP,c(3:14)])
CRU_site_PCV <- as.numeric((cruprecip[maskP,c(15:26)])*0.01) # CV given in percentages
#Coefficient of Variation = The Coefficient Variation is simply the standard deviation divided by the average annual rainfall.
CRU_site_Psd <- CRU_site_P*CRU_site_PCV

CRU_Ts <- c(mean(CRU_site_T),mean(CRU_site_T[c(12,1,2)]),mean(CRU_site_T[c(3:5)]),mean(CRU_site_T[c(6:8)]),mean(CRU_site_T[c(9:11)]),CRU_site_T)
names(CRU_Ts) <- colnames(Monticchio$Temp_ClimExpl)
Monticchio$Temp_CRU <- CRU_Ts
rm(CRU_site_T,CRU_Ts)



CRU_Ps <- c(sum(CRU_site_P),sum(CRU_site_P[c(12,1,2)]),sum(CRU_site_P[c(3:5)]),sum(CRU_site_P[c(6:8)]),sum(CRU_site_P[c(9:11)]),CRU_site_P)
names(CRU_Ps) <- colnames(Monticchio$Prec_ClimExpl)

#sd_ann = sqrt(sum(sds**2))
CRU_sds <- c(sqrt(sum(CRU_site_Psd**2)),sqrt(sum(CRU_site_Psd[c(1,2,12)]**2)),sqrt(sum(CRU_site_Psd[c(3:5)]**2)),sqrt(sum(CRU_site_Psd[c(6:8)]**2)),sqrt(sum(CRU_site_Psd[c(9:11)]**2)),CRU_site_Psd)
CRU_CVs <- round(CRU_sds/CRU_Ps,3)

Prec_CRU <- as.data.frame(rbind(CRU_Ps,CRU_sds,CRU_CVs))
rownames(Prec_CRU) <- rownames(Monticchio$Prec_ClimExpl)
Monticchio$Prec_CRU <- Prec_CRU


# Do Plot of location gridpoints and station:
#######
#pdf(paste0(basedrive,"/sirius/temp/plots/Modern_climate_stations_Monticchio_annual_means.pdf"),width = 7, height  = 7) 
deg = 0.4
maskelev <- (cruelev$Latitude > Monticchio$Latitude - deg & cruelev$Latitude <  Monticchio$Latitude + deg) & (cruelev$Longitude > Monticchio$Longitude - deg & cruelev$Longitude <  Monticchio$Longitude + deg)
maskP2 <- (cruprecip$Latitude > Monticchio$Latitude - deg & cruprecip$Latitude <  Monticchio$Latitude + deg) & (cruprecip$Longitude > Monticchio$Longitude - deg & cruprecip$Longitude <  Monticchio$Longitude + deg)
rowSums(cruprecip[maskP2,c(3:14)])
maskT2 <- (crutemp$Latitude > Monticchio$Latitude - deg & crutemp$Latitude <  Monticchio$Latitude + deg) & (crutemp$Longitude > Monticchio$Longitude - deg & crutemp$Longitude <  Monticchio$Longitude + deg)
plotRGB(mondo,ext = extent(Monticchio$Longitude-deg.map,Monticchio$Longitude+deg.map,Monticchio$Latitude-deg.map,Monticchio$Latitude+deg.map), interpolate= TRUE, axes=TRUE, xlab="Longitude", main="CRU sites next to Monticchio")
points(x = Monticchio$Longitude,y = Monticchio$Latitude,cex=1,col="Brown",pch=20)
points(x = crutemp[maskT2,]$Longitude,y=crutemp[maskT2,]$Latitude,pch=20)
text(Candela[1],Candela[2],col='Brown',labels='Candela (521 m) Tann=13.9C, Pann=419mm', offset=0.5, pos=3, cex=0.8)
points(Candela[1],Candela[2],col='Brown',pch=20)
points(Potenza[1],Potenza[2],col='Brown',pch=20)
text(Potenza[1],Potenza[2],col='Brown',labels='Potenza (843 m) Tann=11.4C, Pann=613mm', offset=0.3, pos=3, cex=0.8)
text(Monticchio$Longitude,Monticchio$Latitude,col='Brown',labels='Monticchio (656 m) Tann=12.6C, Pann=526mm', offset=0.7, pos=3,cex=0.8)
legendkmpoint <- c(16.05,40.50)
arrows(legendkmpoint[1],legendkmpoint[2],legendkmpoint[1]-difflong,legendkmpoint[2], length=0.05, angle=90, code=3,col='black')
arrows(legendkmpoint[1],legendkmpoint[2],legendkmpoint[1],legendkmpoint[2]+difflat, length=0.05, angle=90, code=3,col='black')
text(legendkmpoint[1],legendkmpoint[2],col='black',labels='5 km', offset=0.5, pos=1)
text(x = crutemp[maskT2,]$Longitude,y=crutemp[maskT2,]$Latitude,col='Maroon',labels= paste0(round(rowMeans(crutemp[maskT2,c(3:14)]),1),'C'), offset=0.5, pos=1, cex=0.8)
text(x = cruprecip[maskP2,]$Longitude,y=cruprecip[maskP2,]$Latitude,col='blue',labels= paste0(round(rowSums(cruprecip[maskP2,c(3:14)]),1),'mm'), offset=1.1, pos=1, cex=0.8)
text(x= cruelev[maskelev,]$Longitude,y=cruelev[maskelev,]$Latitude,col='black',labels= paste0(cruelev[maskelev,]$Elevation*1000,' m'), offset=1.7, pos=1, cex=0.8)
#dev.off()
#####

#########################
########################3
## Add MTWA and MTCO 
load(paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_modernclimate.Rdata'))

# Add 'MTWA','MTCO','MTWT','MTDR' in Temp CRU
names <- names(Monticchio$Temp_CRU)
names <- append(names,c('MTWA','MTCO','MTWT','MTDR'))
Monticchio$Temp_CRU <- append(Monticchio$Temp_CRU,
                              c(Monticchio$Temp_CRU[which.max(Monticchio$Temp_CRU)], #MTWA
                                Monticchio$Temp_CRU[which.min(Monticchio$Temp_CRU)], #MTCO
                                Monticchio$Temp_CRU[5+which.max(Monticchio$Prec_CRU[1,-c(1:5)])], #MTWT,
                                Monticchio$Temp_CRU[5+which.min(Monticchio$Prec_CRU[1,-c(1:5)])] #MTDR
                                ))
names(Monticchio$Temp_CRU) <- names
Monticchio$Temp_CRU

# Add 'MTWA','MTCO','MTWT','MTDR' in Temp_ClimExpl
Monticchio$Temp_ClimExpl$MTWA<- Monticchio$Temp_ClimExpl[,which.max(Monticchio$Temp_ClimExpl[1,])] # MTWA
Monticchio$Temp_ClimExpl$MTCO<- Monticchio$Temp_ClimExpl[,which.min(Monticchio$Temp_ClimExpl[1,])] # MTCO
Monticchio$Temp_ClimExpl$MTWT <- Monticchio$Temp_ClimExpl[,5+which.max(Monticchio$Prec_ClimExpl[1,-c(1:5)])] # MTWT
Monticchio$Temp_ClimExpl$MTDR <- Monticchio$Temp_ClimExpl[,5+which.min(Monticchio$Prec_ClimExpl[1,-c(1:5)])] # MTDR
Monticchio$Temp_ClimExpl

# Add 'MPWA','MPCO', 'MPWT','MPDR' in Prec_ClimExpl
Monticchio$Prec_ClimExpl$MPWA<- Monticchio$Prec_ClimExpl[,5+which.max(Monticchio$Temp_ClimExpl[1,-c(1:5)])]
Monticchio$Prec_ClimExpl$MPCO <- Monticchio$Prec_ClimExpl[,5+which.min(Monticchio$Temp_ClimExpl[1,-c(1:5)])]
Monticchio$Prec_ClimExpl$MPWT <- Monticchio$Prec_ClimExpl[,5+which.max(Monticchio$Prec_ClimExpl[1,-c(1:5)])]
Monticchio$Prec_ClimExpl$MPDR <- Monticchio$Prec_ClimExpl[,5+which.min(Monticchio$Prec_ClimExpl[1,-c(1:5)])]
Monticchio$Prec_ClimExpl

# Add 'MPWA','MPCO', 'MPWT','MPDR' in Prec_CRU
Monticchio$Prec_CRU$MPWA<- Monticchio$Prec_CRU[,5+which.max(Monticchio$Temp_CRU[-c(1:5)])]
Monticchio$Prec_CRU$MPCO <- Monticchio$Prec_CRU[,5+which.min(Monticchio$Temp_CRU[-c(1:5)])]
Monticchio$Prec_CRU$MPWT <- Monticchio$Prec_CRU[,5+which.max(Monticchio$Prec_CRU[1,-c(1:5)])]
Monticchio$Prec_CRU$MPDR <- Monticchio$Prec_CRU[,5+which.min(Monticchio$Prec_CRU[1,-c(1:5)])]
Monticchio$Prec_CRU


#save(Monticchio, file=paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_modernclimate.Rdata'))
