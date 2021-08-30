#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
library(maps)

load(paste0(basedrive, "/sirius/datasets/SHL_Cao_reconstructions/SHL_moderndata_betuladiff.RData")) 
thres <- 0
bs <- mod.poll$Betula..shrub.>thres
bt <- mod.poll$Betula..tree. >thres
bu <- mod.poll$Betula..undiff..>thres
as <- mod.poll$Alnus..shrub.>thres
at <- mod.poll$Alnus..tree.>thres
au <- mod.poll$Alnus..undiff..>thres


sum(foss.poll$Betula..shrub.) #9.3
sum(foss.poll$Betula..tree.) #21187.52
# No undiff in SHL!!

png(paste0(basedrive,'/sirius/plots/SHL/betula_CAO.png'))
map(xlim = c(70,185), ylim=c(15,85), interior = FALSE) #% using map! (since I don't have the function addland())
points(mod.clim$Longitude[bu],mod.clim$Latitude[bu],cex=0.5, col=adjustcolor('black',0.3))
points(mod.clim$Longitude[bt],mod.clim$Latitude[bt],cex=0.5, col=adjustcolor('green',0.3))
points(mod.clim$Longitude[bs],mod.clim$Latitude[bs],cex=0.5, col=adjustcolor('orange',0.3))
legend('bottomright', legend = c('tree','shrub','undif'),col=c('green','orange','black'), pch=1, bty='n')
dev.off()
#Mainly undiff in the modern pollen dataset ---> unification!



sum(foss.poll$Alnus..shrub.) #5178.98
sum(foss.poll$Alnus..tree.) #82.14

png(paste0(basedrive,'/sirius/plots/SHL/alnus_CAO.png'))
map(xlim = c(70,185), ylim=c(15,85), interior = FALSE) #% using map! (since I don't have the function addland())
points(mod.clim$Longitude[at],mod.clim$Latitude[at],cex=0.5, col=adjustcolor('green',0.3))
points(mod.clim$Longitude[as],mod.clim$Latitude[as],cex=0.5, col=adjustcolor('orange',0.3))
points(mod.clim$Longitude[au],mod.clim$Latitude[au],cex=0.5,col= adjustcolor('black',0.3))
legend('bottomright', legend = c('tree','shrub','undif'),col=c('green','orange','black'), pch=1, bty='n')
#also Mainly undiff ---> unification!
dev.off()
bets <-c('Betula..shrub.','Betula..tree.','Betula..undiff..') #no undiff in the fossil poll
alns <- c('Alnus..shrub.','Alnus..tree.','Alnus..undiff..') #no undiff in the fossil poll

foss.poll_old <- foss.poll
mod.poll_old <- mod.poll
bets_mod <- rowSums(mod.poll_old[,bets])
bets_foss <- rowSums(foss.poll_old[,bets[-3]])
alns_mod <- rowSums(mod.poll_old[,alns])
alns_foss <- rowSums(foss.poll_old[,alns[-3]])

SHL_prc <- foss.poll_old[,!(colnames(foss.poll_old) %in% c(bets,alns))]
CAO_prc <- mod.poll_old[,!(colnames(mod.poll_old) %in% c(bets,alns))]

CAO_prc <- cbind(alns_mod,bets_mod,CAO_prc)
colnames(CAO_prc)[1:2] <- c(alns[3],bets[3])
SHL_prc <- cbind(alns_foss,bets_foss,SHL_prc)
colnames(SHL_prc)[1:2] <- c(alns[3],bets[3])

SHL_foss.time <- foss.time
CAO_climate <- mod.clim
coord_SHL <- c(126.6,42.2833,797)


save(CAO_prc,CAO_climate, SHL_prc,SHL_foss.time,coord_SHL, file= paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/SHL_moderndata.RData"))
