#### Check samples between 2000km and 2500km
library(geosphere)
library(graphics)
library(raster)
library(rgdal) #for axes plotting
library(grDevices)
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
projectdir <- paste0(basedrive,"/sirius/temp")
plotsdir <- paste0(projectdir,"/plots_randomtf")
if (!file.exists(plotsdir)){
  
  dir.create(file.path(plotsdir))
}


load(paste0(basedrive, "/sirius/datasets/SHL_Cao_reconstructions/SHL_moderndata.RData"))
coord_SHL <- c(126.6,42.2833,797)

SHL_foss.time <- foss.time
SHL_prc <- foss.poll
CAO_climate <- mod.clim
CAO_prc <- mod.poll
rm(mod.poll.meta,mod.poll,foss.poll,foss.time,mod.clim)
fp <- SHL_prc
mclim <- CAO_climate
mp <- CAO_prc
coords <- coord_SHL


mask_dist <- distGeo(coords[-3],cbind(mclim$Longitude,mclim$Latitude)) < 2000000
mask_nonzeropoll <- colSums(mp[mask_dist,]) != 0
dim(mp[mask_dist,mask_nonzeropoll])
mp2000 <- mp[mask_dist,mask_nonzeropoll]
mask_dist <- distGeo(coords[-3],cbind(mclim$Longitude,mclim$Latitude)) < 2500000
mask_nonzeropoll <- colSums(mp[mask_dist,]) != 0
dim(mp[mask_dist,mask_nonzeropoll])
mp2500 <- mp[mask_dist,mask_nonzeropoll]

library(ggplot2)
library(rioja)
library(vegan)
library(scales)
library(ggfortify)

pcafp <- prcomp(x = sqrt(fp), scale = TRUE) # base
pcafpt <- prcomp(x= t(fp), scale=TRUE)
df.relp <- data.frame(Taxas = colnames(fp))
autoplot(pcafpt, data = df.relp,  colour = 'Taxas', label= TRUE, label.size=3, shape=3)
screeplot(pcafp)
screeplot(pcafpt)
source(file=paste0(basedrive,"/sirius/src/SHL/Original_Kira_e_miei_appunti/functions/circlevector.R"))

extent <- c(80,180,20,83)
mondo <- brick(paste0(basedrive,"/sirius/naturalearth/HYP_HR_SR_OB_DR/HYP_HR_SR_OB_DR.tif"))
plotRGB(mondo,ext = extent(extent), interpolate= TRUE, axes=F, xlab="Longitude",ylab="Latitude")
points(CAO_climate$Longitude,CAO_climate$Latitude, col=alpha("gray10",0.5), pch=1)
points(coord_SHL[1],coord_SHL[2],col="red", pch=12, lwd = 2, cex=2)
lines(mycirc(c(coord_SHL[1],coord_SHL[2]),2500*1000),col="red")
lines(mycirc(c(coord_SHL[1],coord_SHL[2]),2000*1000),col="blue")
abline(h = 60, col = "green")
abline(h = 30, col = "yellow")
abline(h = 41, col = "yellow")

'%!in%' <- function(x,y)!('%in%'(x,y))

sort(colSums(mp2500)[setdiff(colnames(mp2500),colnames(mp2000))], decreasing = T)
mclimdiff <- mclim[setdiff(rownames(mp2500),rownames(mp2000)),]
print("Siberian sites difference:")
sum(mclimdiff$Latitude > 60)
print("Himalayan sites difference:")
sum(mclimdiff$Latitude > 30 & mclimdiff$Latitude < 41)
print("South east asia:")
sum(mclimdiff$Latitude < 30)
print("total number of different samples between 2500-2000km:") 
dim(mclimdiff)[1]


