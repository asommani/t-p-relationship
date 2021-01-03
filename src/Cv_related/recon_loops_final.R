# run the cvs
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"

source(paste0(basedrive,'/sirius/src/functions/Cvs_models.R'))
library(geosphere)

#import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
miny = mis_transitions[2];maxy = mis_transitions[5]


for (s in sites){
  print(s)
  fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
  fcoord <- foss.meta[[s]]$coord
  mp <- modern.poll.db[[s]]
  mc <- modern.clim.db[[s]]
  dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=50)
  vars <- varstoreconstr_list[[s]]
  # run the CVs
  CVs_models(vars= vars, fcoord=fcoord,site=s, mod.clim = mc , mod.poll = mp, xd = dists)
}