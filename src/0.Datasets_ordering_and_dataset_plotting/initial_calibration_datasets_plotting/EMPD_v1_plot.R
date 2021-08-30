# checking neotoma

#https://www.rdocumentation.org/packages/neotoma/versions/1.7.4
#https://cran.r-project.org/web/packages/neotoma/neotoma.pdf
# library(neotoma)
# ?neotoma
# 
# vignette(neotoma)
#it is very hard to understand.
#I have simply downloaded EMPDv1 from here http://wp.unil.ch/davisgroup/research/
#found the linkf from here
# https://epdweblog.org/european-modern-pollen-database/

#install.packages("readxl")
library("readxl")
library(maps)
library(graphics)
library(raster)
library(rgdal) #for axes plotting
library(grDevices)

#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive="/Users/annarella/OneDrive/STACY_Tesi"




######## Plot map of moden sites distributions
EMPD_metadata<- read_excel(paste0(basedrive,"/sirius/datasets/EMPD_data/EMPDv1/EMPD_Metadata_Beta_v2b.xls"))

#range(EMPD_metadata$Longitude) # "-0.033333000000000002" "93.471944444444446"
#range(EMPD_metadata$Latitude) # "29.399999999999999" "79.774166666666673"

#mondo <- brick("/mnt/ssh/dumbledore/stacywork/sirius/naturalearth/HYP_HR_SR_OB_DR/HYP_HR_SR_OB_DR.tif")
mondo <- brick(paste0(basedrive,"/sirius/naturalearth/HYP_HR_SR_OB_DR/HYP_HR_SR_OB_DR.tif"))

#quartz()
#plotRGB(mondo)

load(paste0(basedrive, "/sirius/datasets/ACER_data/ACER_subsets/ACER_european.Rda"))
Monticchio <- ACER_european[ACER_european$site_id == 37,]

svg(filename=paste0(basedrive, "/sirius/temp/EMPD_sites.svg"),width=12.5,height = 8)
plotRGB(mondo,ext = extent(-15,98,25,85), interpolate= TRUE, axes=TRUE, xlab="Latitude",ylab="Longitude", main="European Modern Pollen Database sites, Monticchio Lake",cex.main=2, cex.lab=1.8)
points(x = EMPD_metadata$Longitude,y = EMPD_metadata$Latitude,cex=0.5,col="gray15")
#points(x = jitter(as.numeric(EMPD_metadata$Longitude), factor = 1),y = jitter(as.numeric(EMPD_metadata$Latitude)),cex=0.5,col="gray15")
points(Monticchio$long,Monticchio$lat,cex=2,pch=3,col="maroon4",lwd=3)
dev.off()

png(filename=paste0(basedrive, "/sirius/plots/Monticchio/EMPD_sites.png"),width=1250,height = 800)
plotRGB(mondo,ext = extent(-15,98,25,85), interpolate= TRUE, axes=TRUE, xlab="Latitude",ylab="Longitude", main="European Modern Pollen Database sites, Monticchio Lake")
points(x = EMPD_metadata$Longitude,y = EMPD_metadata$Latitude,cex=0.5,col="gray15")
#points(x = jitter(as.numeric(EMPD_metadata$Longitude), factor = 1),y = jitter(as.numeric(EMPD_metadata$Latitude)),cex=0.5,col="gray15")
points(Monticchio$long,Monticchio$lat,cex=2,pch=3,col="maroon4",lwd=3)
dev.off()

