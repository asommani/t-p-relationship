### Determine ranges for fossil datasets
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
library(rioja)
library(vegan)
library(geosphere)
library(tidyverse)

source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))
source(paste0(basedrive,'/sirius/src/functions/analogs_even_spac_rmin_rmax_funs.R'))

#import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
# foss.meta
# foss.poll
# foss.times
# modern.poll.db
# modern.clim.db
mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
miny = mis_transitions[2];maxy = mis_transitions[5]

### First guess (loose) done the cvs on those:
training_ranges_first_guess <- list()
training_ranges_first_guess[['SHL']]  <- c(1500,3500)
training_ranges_first_guess[['MNT']]  <- c(1500,3000)
training_ranges_first_guess[['TUL']] <- c(2000,3000)
training_ranges_first_guess[['FAR']] <-c(1500,3500)
training_ranges_first_guess[['LIT']] <-c(1500,3500)

saveRDS(training_ranges_first_guess, file=paste0(basedrive,'/sirius/data/Processed_data/ranges/training_ranges_first_guess.rds'))

##### second guess (more narrow)
training_ranges <- list()
training_ranges[['SHL']]  <- c(1500,3500)
training_ranges[['MNT']]  <- c(1500,3000)
training_ranges[['TUL']] <- c(2000,2300) # this one, there is a lot of spacial autocorrelation between 2300-2500 --> probably giving the significance in randTF
training_ranges[['FAR']] <-c(2000,3500)
training_ranges[['LIT']] <-c(2000,3500)
saveRDS(training_ranges, file=paste0(basedrive,'/sirius/data/Processed_data/ranges/training_ranges.rds'))



###########
pdf(paste0(basedrive,'/sirius/plots/determine_training_range/sampleveness.pdf'),height=8.2,width=13)
options(scipen = 999)
ranges <- list()
ranges[[length(sites)]]<- list()
names(ranges) <- sites
cexi = 1.1
par(mfrow=c(2,3))
for (s in sites){
fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
fcoord <- foss.meta[[s]]$coord
mp <- modern.poll.db[[s]]
mc <- modern.clim.db[[s]]

d_to_s <- distGeo(fcoord[-3],cbind(mc$Longitude,mc$Latitude))
minmaxdists  <- ceiling(range(d_to_s)*0.001)
minmaxdists
dists_ranges <- seq(800,minmaxdists[2],100)*1000
smpldist <- get_no_of_smpl_per_distance( mc,fcoord, dists_ranges)

par(mar =c(4.1, 4.1, 3.1, 1))
plot((smpldist$dists*0.001),smpldist$nsmpl, cex.axis = cexi*1.35,ylab = '',xlab='', cex.lab = cexi*1.1)
mtext(s, side = 3, cex = cexi*1.1,padj = -0.4, adj = 0)
mtext('No.smpls', side = 2, cex = cexi, 2.6)
mtext('Km', side = 1, cex = cexi,2.4)
axis(1, at = seq(500,7000,by=1000), labels=F)
abline(v = seq(500,7000,by=500),h=seq(500,7000,by=500),  lty = 3, col = "gray80")
ranges[[s]] <- list(range= minmaxdists,smpldists = smpldist)
}
dev.off()


#### sq:
if (file.exists(paste0(basedrive,'/sirius/data/Processed_data/ranges/quantiles_and_sq_distances.Rdata'))){
  load( file=paste0(basedrive,'/sirius/data/Processed_data/ranges/quantiles_and_sq_distances.Rdata'))
  pdf(paste0(basedrive,'/sirius/plots/determine_training_range/sq_distances_MIS24_coarser.pdf'),height=7.5,width=12)
  cexi = 1.2
  par(mfrow=c(3,3))
  par(mar = c(4.1, 5.1, 0.3, 0.3))
  ranges_dists <- seq(500,4500, by=500)
  for (s in sites){
    for (d in ranges_dists){
      print(d)
      quantiles <- allsites_quantandmedian_per_dist[[s]][[as.character(d)]]$quantiles
      medians <-  allsites_quantandmedian_per_dist[[s]][[as.character(d)]]$medians
      plot_sq(mediantop10 = medians, mpquantiles = quantiles, cexi=cexi, site_code = s, dist=d)
    }
  }
  dev.off()
  
}else{
pdf(paste0(basedrive,'/sirius/plots/determine_training_range/sq_distances_MIS24_coarser.pdf'),height=7.5,width=12)
allsites_quantandmedian_per_dist <-  list()
allsites_quantandmedian_per_dist[[length(sites)]] <- list()
names(quantandmedian_per_dist) <- sites
cexi = 1.2
par(mfrow=c(3,3))
par(mar = c(4.1, 5.1, 0.3, 0.3))
for (s in sites){
  fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
  fcoord <- foss.meta[[s]]$coord
  mp <- modern.poll.db[[s]]
  mc <- modern.clim.db[[s]]
  print(s)
  ranges_dists <- seq(500,4500, by=500)
  quantandmedian_per_dist <-  list()
  quantandmedian_per_dist[[length(ranges_dists)]] <- list()
  names(quantandmedian_per_dist) <- ranges_dists
  for (d in ranges_dists){
    print(d)
    mdata <- space_restriction_on_mp_and_mc(mp=mp ,mc=mc, fcoord  = fcoord, dist=d,abovelat = 25)
    mod <- MAT(mdata$mp, mdata$mc[,'Tann'],lean=F,k=10) # 'Tann', equivalent to any other variable for the distances!
    quantiles <- analogues_quantiles(mod)
    matpred <- predict(mod,fp , k=10, sse=FALSE, lean=F)
    medians <- analogues_median(matpred)
    plot_sq(mediantop10 = medians, mpquantiles = quantiles, cexi=cexi, site_code = s, dist=d)
    quantandmedian_per_dist[[as.character(d)]] <- list(quantiles=quantiles,medians=medians)
  }
  allsites_quantandmedian_per_dist[[s]] <- quantandmedian_per_dist
}
dev.off()
save(allsites_quantandmedian_per_dist, file=paste0(basedrive,'/sirius/data/Processed_data/ranges/quantiles_and_sq_distances.Rdata'))
}

# pdf(paste0(basedrive,'/sirius/plots/determine_training_range/sq_distances_MIS24.pdf'),height=7.5,width=14)
# cexi = 1.2
# par(mfrow=c(3,4))
# par(mar = c(4.1, 5.1, 0.3, 0.3))
# for (s in sites){
#   fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
#   fcoord <- foss.meta[[s]]$coord
#   mp <- modern.poll.db[[s]]
#   mc <- modern.clim.db[[s]]
# print(s)
# for (d in seq(400,4800, by=400)){
#   print(d)
#   mdata <- space_restriction_on_mp_and_mc(mp=mp ,mc=mc, fcoord  = fcoord, dist=d,abovelat = 25)
#   mod <- MAT(mdata$mp, mdata$mc[,'Tann'],lean=F,k=10) # 'Tann', equivalent to any other variable for the distances!
#   quantiles <- analogues_quantiles(mod)
#   matpred <- predict(mod,fp , k=10, sse=FALSE, lean=F)
#   medians <- analogues_median(matpred)
#   plot_sq(mediantop10 = medians, mpquantiles = quantiles, cexi=cexi, site_code = s, dist=d)
# }
# }
# dev.off()


