### LOAD all off the final datasets
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

load(file= paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/CAO_for_reconstruciton.Rdata"))
load(file= paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/EMPD_for_reconstruciton.Rdata"))
load(file= paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/NAMPD_for_reconstruciton.RData"))

sites <- c('SHL','MNT','TUL','FAR','LIT')
modern.clim.db <- list(CAO_climate,EMPD_climate,NAMPD_climate,NAMPD_climate,NAMPD_climate)
rm(CAO_climate,EMPD_climate,NAMPD_climate)
names(modern.clim.db) <- sites

modern.poll.db <- list(CAO_prc,EMPD_prc,NAMPD_prc,NAMPD_prc,NAMPD_prc)
rm(CAO_prc,EMPD_prc,NAMPD_prc)
names(modern.poll.db) <- sites

load(file= paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/SHL_for_reconstruciton.Rdata"))
load(file= paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/MNT_for_reconstruciton.Rdata"))
load(file= paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/TUL_for_reconstruciton.RData"))
load(file= paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/FAR_for_reconstruciton.RData"))
load(file= paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/LIT_for_reconstruciton.RData"))

foss.poll <- list(SHL_prc,MNT_prc,TUL_prc,FAR_prc,LIT_prc)
rm(SHL_prc,MNT_prc,TUL_prc,FAR_prc,LIT_prc)
names(foss.poll) <- sites

foss.meta <- list(SHL_meta,MNT_meta,TUL_meta,FAR_meta,LIT_meta)
rm(SHL_meta,MNT_meta,TUL_meta,FAR_meta,LIT_meta)
names(foss.meta) <- sites

foss.times <- list(SHL_foss.time,MNT_foss.time,TUL_foss.time,FAR_foss.time,LIT_foss.time)
rm(SHL_foss.time,MNT_foss.time,TUL_foss.time,FAR_foss.time,LIT_foss.time)
names(foss.times) <- sites

# training ranges
training_ranges <- readRDS(file=paste0(basedrive,'/sirius/data/Processed_data/ranges/training_ranges.rds'))

varstoreconstr_list <- list(
SHL = c('MI','Tann','Pann','Pson'), # no other significant variables when partitioning either on Mi or Pson
MNT = c('MI','Tann','Pann','Pjja','Tmam'),
TUL =  c('MI','Tann','Pann'),
FAR =  c('MI','Tann','Pann','Pdjf'),
LIT =  c('MI','Tann','Pann','Tdjf')
)
firstlist <- list(c('Pson'),c('Pjja','Tmam'),c('Pdjf'),c('Tdjf'))
names(firstlist) <- sites[-3]


all_recons <- list()
for (s in sites){
all_recons[[s]] <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))
}
MI_corrections <- readRDS(file=paste0(basedrive,'/sirius/data/Processed_data/recons/MI_corrections.rds'))
AP_list <- readRDS(file=paste0(basedrive,"/sirius/data/Processed_data/Pollen_calibation_fossil/AP_list.rds"))

mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
miny = mis_transitions[2];maxy = mis_transitions[5]
xlims <- c(maxy,miny)
climate_variables <-  c("MI","Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")
Ts <-  c("Tann","Tdjf","Tjja","Tmam","Tson","MTWA","MTCO","MTWT","MTDR")
Ps <-  c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")


## Climate models
load(file= paste0(basedrive, "/sirius/datasets/Events/EVENTS.Rdata"))

lclimatem_wfilt<- readRDS(file= paste0(basedrive,'/sirius/data/Processed_data/Clim_models/lclimatem_wfilt.rds'))

lfiltar<- readRDS(file= paste0(basedrive,'/sirius/data/Processed_data/Analysis/lfiltar.rds'))













# AP_list <- list()
# load(paste0(basedrive,"/sirius/datasets/MT_fossil_data/AP_list_corrected.RData"))
# for(s in sites){
#  AP_list[[s]] <- AP_corrected[[s]][['pcnt_arb_pollen']]
#   names(AP_list[[s]]) <- AP_corrected[[s]][['foss.time']]
# }
# saveRDS(AP_list,file=paste0(basedrive,"/sirius/data/Processed_data/Pollen_calibation_fossil/AP_list.rds"))


# distance of foss sites from the sea:
# list(
# SHL = round(distGeo(foss.meta$SHL$coord[-3],c( 129.652, 41.484))*0.001,0)#268 km
# # elev: 797 m
# ,
# MNT= round(distGeo(foss.meta$MNT$coord[-3],c( 16.198,41.370))*0.001,0) # 70 km (both sides equidistant)
# # elev: 656 m
# ,
# TUL = round(distGeo(foss.meta$TUL$coord[-3],c( -82.474,27.720))*0.001,0) # 97 km (both sides equidistant, peninsula)  
# # elev: 36 m
# # washington 
# ,
# FAT = round(distGeo(foss.meta$FAR$coord[-3],c( -123.963,45.895))*0.001,0) # 112 km
# # elev: 200 m
# #oregon
# ,
# LIT = round(distGeo(foss.meta$LIT$coord[-3],c(-124.115,44.186))*0.001,0) #43 km 
# #elev: 216 m
# )

# LIT, TUL, MNT temp dominated
# SHL, FAR precip dominated 
