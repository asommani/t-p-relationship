#checking NAMPD
#is in the package analogue!
library(analogue)
#https://cran.r-project.org/web/packages/analogue/analogue.pdf
# on the "Pollen function of the manual, it says that I can download the dasasets from these sites:
#http://www.lpc.uottawa.ca/data/modern/index.html
#https://williamspaleolab.github.io/datavis/
#downloaded in STACY_tesi/datasets/NAMPD

#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'



?Pollen

data(Pollen)

data(Climate)

data(Biome)

data(Location)


library(maps)
library(graphics)
library(raster)
library(rgdal) #for axes plotting
library(grDevices)

mondo <- brick(paste0(basedrive,"/sirius/naturalearth/HYP_HR_SR_OB_DR/HYP_HR_SR_OB_DR.tif"))


range(Location$Latitude) #25.0080 82.1667
range(Location$Longitude) #-166.4700  -14.6667

load(paste0(basedrive,"/sirius/datasets/ACER_data/MT_sites.Rda"))


svg(filename=paste0(basedrive,"/sirius/temp/NAMPD_sites.svg"),width=14,height = 7.5)
plotRGB(mondo,ext = extent(-170,-10,20,84), interpolate= TRUE, axes=TRUE, xlab="Latitude",ylab="Longitude", main="North American Modern Pollen Database sites, Fossil ACER sites", cex.main=2, cex.lab=1.8)
points(x = Location$Longitude,y = Location$Latitude,cex=0.5,col="gray15")
#points(x = jitter(as.numeric(EMPD_metadata$Longitude), factor = 1),y = jitter(as.numeric(EMPD_metadata$Latitude)),cex=0.5,col="gray15")
points(MT_sites$long,MT_sites$lat,cex=2,pch=3,col="maroon4",lwd=3)
dev.off()








