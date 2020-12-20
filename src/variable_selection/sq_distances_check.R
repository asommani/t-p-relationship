#SQ distances

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

library(rioja)
library(vegan)
options(scipen=999)
source(paste0(basedrive,'/sirius/src/pollen_characterization/functions_pollen_charact.R'))
source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))

load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/NAMPD_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/FAR_data_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/LIT_data_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/TUL_data_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/SHL_moderndata.RData"))
mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)

#######3
mc <- CAO_climate
mp <- CAO_prc
fcoord <-coord_SHL 
fp <- SHL_prc
site <-'SHL'
##########


cexi = 1.5
d <- 2000
miny = mis_transitions[2];maxy = mis_transitions[5]
my.method <- sq_distances(dist=d,mp=mp,mc=mc,fp=fp,fcoord=fcoord, site_code=site,cexi=cexi, min_year = miny,max_year = maxy,
             return.out = T, do.plot = F)
plot_sq(mediantop10 = my.method$mediantop10, mpquantiles = my.method$mpquantiles, cexi=cexi, site_code = site_code, dist=dist) 

#----> check that the distances I get in my.methods are the same as the MAT one!!!!!



### Do same with all of the time series
# miny = 0;maxy = 200000
# pdf(paste0(basedrive,'/sirius/plots/pollen_characterization/SQ_distances_in_proxy_sites.pdf'),height=7.4,width=13)
# par(mfrow=c(3,4))
# par(mar = c(4.1, 5.1, 0.3, 0.3))
# source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_sites_SQ.R'))
# dev.off()
