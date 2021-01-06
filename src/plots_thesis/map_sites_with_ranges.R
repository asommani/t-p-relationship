# Basedrvie 
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'

library(maps)
library(scales)
library(rioja)
library(geosphere)
library(graphics)
library(raster)
library(rgdal) #for axes plotting
library(grDevices)

load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))

load(paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/SHL_moderndata_no_MI.RData"))

load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/NAMPD_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/FAR_data_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/LIT_data_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/TUL_data_for_reconstruciton.RData"))

source(file=paste0(basedrive,"/sirius/src/SHL/Original_Kira_e_miei_appunti/functions/circlevector.R"))
coord_MNT <- c(15.605,40.931,656)
coord_SHL <- c(126.6,42.2833,797)
mondo <- brick(paste0(basedrive,"/sirius/naturalearth/HYP_HR_SR_OB_DR/HYP_HR_SR_OB_DR.tif"))


cexi = 1.5

pdf(paste0(basedrive,"/sirius/plots/plot_thesis/map_of_sites.pdf"),bg= "transparent", width = 16, height = 6)
par(mar =c(4.1, 4.1, 6.1, 1),xpd=T, cex.axis=cexi, cex.lab=cexi)
extent <- c(-168,180,20,83)
plotRGB(mondo,ext = extent(extent), interpolate= TRUE, axes=F, xlab="Longitude",ylab="Latitude")
points(EMPD_climate_meta$Longitude,EMPD_climate_meta$Latitude, col=alpha("gray10",0.5))
points(NAMPD_climate$Longitude,NAMPD_climate$Latitude, col=alpha("gray10",0.5), pch=5)

masklat <- CAO_climate$Latitude>25

points(CAO_climate$Longitude[masklat],CAO_climate$Latitude[masklat], col=alpha("gray10",0.5), pch=2)

points(coord_MNT[1],coord_MNT[2],col="khaki1", pch=3, lwd = 2, cex=2.5)
points(LIT_meta[[1]][1],LIT_meta[[1]][2], col="magenta", pch=4, lwd = 2, cex=2.5)
points(FAR_meta[[1]][1],FAR_meta[[1]][2], col="maroon", pch=9, lwd = 2, cex=2.5)
points(TUL_meta[[1]][1],TUL_meta[[1]][2], col="orange", pch=7, lwd = 2, cex=2.5)
points(coord_SHL[1],coord_SHL[2],col="red", pch=12, lwd = 2, cex=2.5)

linewd<-1.8
mcirc <- mycirc(c(coord_SHL[1],coord_SHL[2]),3500*1000)
mask <- mcirc$y < 19.5
mcirc$y[mask] <-NA
lines(mcirc$x,mcirc$y,col="red",lwd=linewd)
lines(mycirc(c(coord_SHL[1],coord_SHL[2]),1500*1000),col="red",lwd=linewd)

mcirc <- mycirc(c(coord_MNT[1],coord_MNT[2]),3000*1000)
mask <- mcirc$y < 19.5
mcirc$y[mask] <-NA
lines(mcirc$x,mcirc$y,col="khaki1",lwd=linewd)
lines(mycirc(c(coord_MNT[1],coord_MNT[2]),1500*1000),col="khaki1",lwd=linewd)

res <- mycirc(c(FAR_meta[[1]][1],FAR_meta[[1]][2]),3500*1000)
maskr <- res$y < 19.5
res$y[maskr] <- NA
#lines(res$x[c(1:88,91:101)],res$y[c(1:88,91:101)],col="maroon",lwd=linewd)
lines(res$x,res$y,col="maroon",lwd=linewd)
lines(mycirc(c(FAR_meta[[1]][1],FAR_meta[[1]][2]),2000*1000),col="maroon",lwd=linewd)


mcirc <- mycirc(c(LIT_meta[[1]][1],LIT_meta[[1]][2]),3500*1000)
mask <- mcirc$y < 19.5
mcirc$y[mask] <-NA
lines(mcirc$x,mcirc$y,col="magenta",lwd=linewd)
#lines(mycirc(c(LIT_meta[[1]][1],LIT_meta[[1]][2]),3500*1000),col="magenta")
lines(mycirc(c(LIT_meta[[1]][1],LIT_meta[[1]][2]),2000*1000),col="magenta",lwd=linewd)


mcirc <- mycirc(c(TUL_meta[[1]][1],TUL_meta[[1]][2]),2300*1000)
mask <- mcirc$y < 19.5
mcirc$y[mask] <-NA
lines(mcirc$x,mcirc$y,col="orange",lwd=linewd)
#lines(mycirc(c(TUL_meta[[1]][1],TUL_meta[[1]][2]),3500*1000),col="orange")
mcirc <- mycirc(c(TUL_meta[[1]][1],TUL_meta[[1]][2]),2000*1000)
mask <- mcirc$y < 19.5
mcirc$y[mask] <-NA
lines(mcirc$x,mcirc$y,col="orange",lwd=linewd)

#x <- c(-90:-10)
#lines(x, -x+8,col="forestgreen")

legend(x=-165,y=119,cex = cexi, legend = c("Fargher Lake (FAR)","Little Lake (LIT)","Lake Tulane (TUL)","Lago Grande di Monticchio (MNT)","Sihailongwan Lake (SHL)"), col = c("maroon","magenta","orange","yellow","red"), pch  = c(9,4,7,3,12), bty='n')

legend(x=-50,y=119, cex = cexi,legend = c("3500-2000 km from Fargher Lake","3500-2000 km from Little Lake","2300-2000 km from Lake Tulane","3000-1500 km from Lago Grande di Monticchio","3500-1500 km from Sihailongwan Lake"), col = c("maroon","magenta","orange","yellow","red"), lty  = 1, bty='n')
#legend("top", legend = c("Fargher Lake","Little Lake","Lake Tulane","Lago Grande di Monticchio","NAMPD samples (North American Modern Pollen Database)","EMPD samples (European Modern Pollen Database"), col = c("maroon","magenta","orange","yellow","gray10","gray10"), pch  = c(9,4,7,3,5,1), bty='n')
legend(x=95,y=119,cex = cexi, legend = c("NAMPD samples","EMPD samples","Cao et al. + Siberia expanded"), col = c("gray10","gray10","gray10"), pch  = c(5,1,2), bty='n')
dev.off()

