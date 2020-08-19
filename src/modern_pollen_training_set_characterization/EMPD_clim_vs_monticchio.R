# Do map of Monticchio vs EMPD climates

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.

# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

library(maps)
library(geosphere)
library(graphics)
library(raster)
library(rgdal) #for axes plotting
library(grDevices)
library(scales)

# Loading data
load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))
load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_modernclimate.RData"))
source(file=paste0(basedrive,"/sirius/scr/SHL/Original_Kira_e_miei_appunti/functions/circlevector.R"))

mondo <- brick(paste0(basedrive,"/sirius/naturalearth/HYP_HR_SR_OB_DR/HYP_HR_SR_OB_DR.tif"))

min(Monticchio$Temp_ClimExpl[1,])
#MTWA is august in Monticchio
#MTCO is january#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.

# Restrict Temperature
###### 
nsdt <- 5
mtwa_max <- round(Monticchio$Temp_ClimExpl$Taug[1]+(Monticchio$Temp_ClimExpl$Taug[2]*nsdt),0)
print(mtwa_max)
mtwa_min <- round(Monticchio$Temp_ClimExpl$Taug[1] - (Monticchio$Temp_ClimExpl$Taug[2]*nsdt),0)
print(mtwa_min)
mtco_min <- round(Monticchio$Temp_ClimExpl$Tjan[1] - (Monticchio$Temp_ClimExpl$Tjan[2]*nsdt),0)
print(mtco_min)
mtco_max <- round(Monticchio$Temp_ClimExpl$Tjan[1] + (Monticchio$Temp_ClimExpl$Tjan[2]*nsdt),0)
print(mtco_max)

tdjf_max <- round(Monticchio$Temp_ClimExpl$Tdjf[1]+(Monticchio$Temp_ClimExpl$Tdjf[2]*nsdt),0)
print(tdjf_max)
tdjf_min <- round(Monticchio$Temp_ClimExpl$Tdjf[1] - (Monticchio$Temp_ClimExpl$Tdjf[2]*nsdt),0)
print(tdjf_min)

tjja_max <- round(Monticchio$Temp_ClimExpl$Tjja[1]+(Monticchio$Temp_ClimExpl$Tjja[2]*nsdt),0)
print(tjja_max) # 28
tjja_min <- round(Monticchio$Temp_ClimExpl$Tjja[1] - (Monticchio$Temp_ClimExpl$Tjja[2]*nsdt),0)
print(tjja_min) # 13

mask.MTWA.max <- EMPD_climate_meta$MTWA > mtwa_max
sum(mask.MTWA.max) # 1
mask.MTWA.min <- EMPD_climate_meta$MTWA < mtwa_min
sum(mask.MTWA.min) # 452

mask.Tjja.min <- EMPD_climate_meta$Tjja < tjja_min
sum(mask.Tjja.min) # 1561  <- interesting!
mask.Tjja.max <- EMPD_climate_meta$Tjja > tjja_max
sum(mask.Tjja.max) # 43
rm(mask.Tjja.max,mask.Tjja.min,tjja_max,tjja_min)


mask.MTCO.min <- EMPD_climate_meta$MTCO < mtco_min
sum(mask.MTCO.min) # 2173
mask.MTCO.max <- EMPD_climate_meta$MTCO > mtco_max
sum(mask.MTCO.max) # 5
rm(mask.MTCO.max,mask.MTCO.min,mtco_max,mtco_min)

mask.Tdjf.min <- EMPD_climate_meta$Tdjf < tdjf_min
sum(mask.Tdjf.min) # 2725
mask.Tdjf.max <- EMPD_climate_meta$Tdjf > tdjf_max
sum(mask.Tdjf.max) # 63
rm(mask.Tdjf.max,mask.Tdjf.min,tdjf_max,tdjf_min)
# Tdjf too restrictive
######

# Restric Precipitation
##### 
nsdp <- 4 
pann_max <- round(Monticchio$Prec_ClimExpl$Pann[1]+(Monticchio$Prec_ClimExpl$Pann[2]*nsdp),0)
print(pann_max) #1316 mm
pann_min <- round(Monticchio$Prec_ClimExpl$Pann[1]-(Monticchio$Prec_ClimExpl$Pann[2]*nsdp),0)
print(pann_min) # 0 #nothing to worry about 
rm(pann_min)
mask.Pann.max <- EMPD_climate_meta$Pann > pann_max
sum(mask.Pann.max) # 390
#####
# Restrict location
medlat = 50
medlong = 39
medlong2 = -7
mediterrenean_mask <- (EMPD_climate_meta$Latitude < medlat)&(EMPD_climate_meta$Longitude < medlong)&(EMPD_climate_meta$Longitude > medlong2)

bettermask <- (EMPD_climate_meta$Latitude < 55)&(EMPD_climate_meta$Longitude < 48)

### Restrict by radii

### Let's simply import a package:

distances <- rep(0,dim(EMPD_climate_meta)[1])

for (i in c(1:dim(EMPD_climate_meta)[1])){
  distances[i] <- distGeo(c(EMPD_climate_meta$Longitude[i],EMPD_climate_meta$Latitude[i]),c(Monticchio$Longitude,Monticchio$Latitude))
}
kmtorestrict <- 1500
maskdistance <- distances <= 1500*1000


maskdist2000 <- distances <= 2000*1000
####### Restrict to Mediterranean
#plot(c(round(min(EMPD_climate_meta$Longitude)-5,0), round(max(EMPD_climate_meta$Longitude)+5,0)), c(round(min(EMPD_climate_meta$Latitude)-3,0), round(max(EMPD_climate_meta$Latitude)+3,0)), type = "n", xlab="longitude [°E]", ylab="latitude [°N]", main="Restriction to Mediterranean")
#map(database = "world", add = TRUE, col = "black", interior = FALSE)
pdf(paste0(basedrive,"/sirius/temp/EMPD_restrictions_maps.pdf"),width = 12, height  = 7)
extent <- c(round(min(EMPD_climate_meta$Longitude)-1,0), round(max(EMPD_climate_meta$Longitude),0), round(min(EMPD_climate_meta$Latitude)-3,0), round(max(EMPD_climate_meta$Latitude)+3,0))
plotRGB(mondo,ext = extent(extent), interpolate= TRUE, axes=TRUE, xlab="Longitude",ylab="Latitude")
points(EMPD_climate_meta$Longitude,EMPD_climate_meta$Latitude,pch=20,col='gray35')
points(Monticchio$Longitude,Monticchio$Latitude,cex=2,pch=3,col="maroon",lwd=3)
abline(v=48,col='darkblue')
abline(h=55,col='darkblue')
abline(v=medlong,h=medlat,col='darkred')
abline(v=medlong2,col='darkred')

points(EMPD_climate_meta$Longitude[mask.MTWA.max],EMPD_climate_meta$Latitude[mask.MTWA.max],pch=20,col='red')
points(EMPD_climate_meta$Longitude[mask.MTWA.min],EMPD_climate_meta$Latitude[mask.MTWA.min],pch=20,col='cyan')
points(EMPD_climate_meta$Longitude[mask.Pann.max],EMPD_climate_meta$Latitude[mask.Pann.max],pch=20,col='blue')
#points(EMPD_climate_meta$Longitude[mediterrenean_mask],EMPD_climate_meta$Latitude[mediterrenean_mask],pch=3,col='black')
#points(EMPD_climate_meta$Longitude[EMPD_selected_subsets$bettermask],EMPD_climate_meta$Latitude[EMPD_selected_subsets$bettermask],pch=3,col='red')

lines(mycirc(c(Monticchio$Longitude,Monticchio$Latitude),800*1000),col="coral")
lines(mycirc(c(Monticchio$Longitude,Monticchio$Latitude),1500*1000),col="magenta")
lines(mycirc(c(Monticchio$Longitude,Monticchio$Latitude),2000*1000),col="darkgoldenrod1")
lines(mycirc(c(Monticchio$Longitude,Monticchio$Latitude),2500*1000),col="mediumpurple1")
lines(mycirc(c(Monticchio$Longitude,Monticchio$Latitude),3000*1000),col="navajowhite")

# it works!!
#points(EMPD_climate_meta$Longitude[maskdistance],EMPD_climate_meta$Latitude[maskdistance],pch=20,col='chartreuse')
legend('bottomright', legend=c('CentralEurope ','mediterranean',paste0('MTWA > ',mtwa_max,' °C'),paste0('MTWA < ',mtwa_min,' °C'),paste0('Pann >',pann_max,' mm'),'800 km','1500 km','2000 km','2500km','3000km'),
       col = c('darkblue','darkred','red','cyan','blue','coral','magenta','darkgoldenrod1',"mediumpurple1","navajowhite"),
       lty=c(1,1,0,0,0,1,1,1,1),pch= c(26,26,20,20,20,26,26,26,26) ,cex=0.9,bg='white',box.col = alpha('black',0.2))
dev.off()
#########################


EMPD_selected_subsets$maskdist1500 <- maskdistance
EMPD_selected_subsets$maskdist2000 <- maskdist2000
EMPD_selected_subsets$maskmediterraneo <- mediterrenean_mask
EMPD_selected_subsets$bettermask <- bettermask
EMPD_selected_subsets$distances_to_MNT <- distances

#save(MNT_prc,MNT_foss.time,EMPD_climate_meta,EMPD_prc,EMPD_selected_subsets, file=paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))


##############
# Do one subset with everything before urals:longitude < 55
# kmtorestrict <- 1500
# circlepoints <- mycirc(c(Monticchio$Longitude,Monticchio$Latitude),kmtorestrict*1000)
# coords <- cbind(circlepoints$x,circlepoints$y)
# colnames(coords) <- c('x','y')
# mask1500km <- EMPD_climate_meta$Longitude

# doesn't work ):
# #mask1500km  <- EMPD_climate_meta$Latitude <= circlepoints$y[c(1:which.max(circlepoints$x),which.min(circlepoints$x):length(circlepoints$x))] &
#   EMPD_climate_meta$Latitude >= circlepoints$y[c(which.max(circlepoints$x):which.min(circlepoints$x))] &
#   EMPD_climate_meta$Longitude <= circlepoints$x[c(which.max(circlepoints$y):which.min(circlepoints$y))] &
#   EMPD_climate_meta$Longitude >= circlepoints$x[c(which.min(circlepoints$y):length(circlepoints$y))]
# 

### function:
# subset per radii
# MP_longs <- EMPD_climate_meta$Longitude
# MP_lats <- EMPD_climate_meta$Latitude
# lon_foss_site <- Monticchio$Longitude
# lat_foss_site <- Monticchio$Latitude
# maxkmdistance <- 1500
# 
# booelian_per_radius <- function(MP_longs,MP_lats,lon_foss_site,lat_foss_site, maxkmdistance){
#   Rearth <- 6372795
#   radii <- maxkmdistance*1000
#   dd <- radii/Rearth
#   lonfoss <- lon_foss_site * (pi/180) #convert in radiants
#   latfoss <- lat_foss_site * (pi/180)
#   MP_longs_rad <- MP_longs * (pi/180)
#   MP_lats_rad <- MP_lats * (pi/180)
#   lat_diff <- MP_lats_rad - latfoss
#   lon_diff <- MP_longs_rad - lonfoss
#   ########## GNAAAAAA 
# }



