### MAT videos
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
library(ggfortify)
library(PaleoSpec)
library(rioja)
library(palaeoSig)
library(sp)
library(gstat)
library(tidyverse)
library(magick)
library(maps)

defaultpar <- par()

#load(file= paste0(basedrive, "/sirius/datasets/Events/EVENTS.Rdata"))
#import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
# import functions
source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))
source(paste0(basedrive,'/sirius/src/functions/analogs_even_spac_rmin_rmax_funs.R'))

for (s in sites){
fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
fcoord <- foss.meta[[s]]$coord
mp <- modern.poll.db[[s]]
mc <- modern.clim.db[[s]]
dist <- training_ranges[[s]][2]
mdata <- space_restriction_on_mp_and_mc(mp= mp,mc=mc, fcoord  = fcoord, dist=dist,abovelat = 25) #aall of the sites
mod <- MAT(mdata$mp, mdata$mc[,'Tann'],lean=F,k=10)
matpred <- predict(mod,fp , k=10, sse=FALSE, lean=F)
medians <- analogues_median(matpred)
coords <- analogues_coordinates(matpred,mdata$mc)
names(medians)<- dimnames(coords)[[1]]

# prepare the images
ylims <- c(min(mdata$mc$Latitude)-5,max(mdata$mc$Latitude)+5)
xlims <- c(min(mdata$mc$Longitude)-5,max(mdata$mc$Longitude)+5)
for (t in dimnames(coords)[[1]]){
  png(paste0(basedrive,'/sirius/plots/MAT_video/',s,'/',t,'.png'),width = 700, height = 700)
  map(xlim = xlims, ylim=ylims, interior = FALSE) #% using map! (since I don't have the function addland())
  points(mdata$mc$Longitude,mdata$mc$Latitude,cex=0.5)
  points(fcoord[1],fcoord[2],cex=3,pch=3,col="maroon",lwd=4)
  points(coords[t,,1],coords[t,,2],cex=1.8, col= 'red4', pch=21, bg='red')
  text(xlims[2]-15,ylims[1]+10,paste0(t,' ka'), cex=2, col='blue')
  text(xlims[2]-15,ylims[1]+5,paste0('M_sq = ',round(medians[t],2)), cex=1.8,col='blue')
  map.axes()
  dev.off()
}
######### Do the gifs, it takes some time
imgs <- paste0(basedrive,'/sirius/plots/MAT_video/',s,'/',dimnames(coords)[[1]],'.png')
img_list <- lapply(imgs, image_read)
## join the images together
img_joined <- image_join(img_list)
## animate at 3 frames per second
img_animated <- image_animate(img_joined, fps = 4)
image_write(image = img_animated, path = paste0(basedrive,'/sirius/plots/MAT_video/',s,'.gif'))

}







for (s in sites){
  fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
  fcoord <- foss.meta[[s]]$coord
  mp <- modern.poll.db[[s]]
  mc <- modern.clim.db[[s]]
  dist <- training_ranges[[s]][2]
  mdata <- space_restriction_on_mp_and_mc(mp= mp,mc=mc, fcoord  = fcoord) #aall of the sites
  mod <- MAT(mdata$mp, mdata$mc[,'Tann'],lean=F,k=10)
  matpred <- predict(mod,fp , k=10, sse=FALSE, lean=F)
  medians <- analogues_median(matpred)
  coords <- analogues_coordinates(matpred,mdata$mc)
  names(medians)<- dimnames(coords)[[1]]
  
  # prepare the images
  ylims <- c(min(mdata$mc$Latitude)-5,max(mdata$mc$Latitude)+5)
  xlims <- c(min(mdata$mc$Longitude)-5,max(mdata$mc$Longitude)+5)
  for (t in dimnames(coords)[[1]]){
    png(paste0(basedrive,'/sirius/plots/MAT_video/all_range/',s,'/',t,'.png'),width = 700, height = 700)
    map(xlim = xlims, ylim=ylims, interior = FALSE) #% using map! (since I don't have the function addland())
    points(mdata$mc$Longitude,mdata$mc$Latitude,cex=0.5)
    points(fcoord[1],fcoord[2],cex=3,pch=3,col="maroon",lwd=4)
    points(coords[t,,1],coords[t,,2],cex=1.8, col= 'red4', pch=21, bg='red')
    text(xlims[2]-15,ylims[1]+10,paste0(t,' ka'), cex=2, col='blue')
    text(xlims[2]-15,ylims[1]+5,paste0('M_sq = ',round(medians[t],2)), cex=1.8,col='blue')
    map.axes()
    dev.off()
  }
  ######### Do the gifs, it takes some time
  imgs <- paste0(basedrive,'/sirius/plots/MAT_video/all_range/',s,'/',dimnames(coords)[[1]],'.png')
  img_list <- lapply(imgs, image_read)
  ## join the images together
  img_joined <- image_join(img_list)
  ## animate at 3 frames per second
  img_animated <- image_animate(img_joined, fps = 4)
  image_write(image = img_animated, path = paste0(basedrive,'/sirius/plots/MAT_video/all_range/',s,'.gif'))
  
}

