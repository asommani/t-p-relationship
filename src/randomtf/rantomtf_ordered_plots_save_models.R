### Do plots for random tf

# Load Libraries
library(vegan)
library(rioja)
library(palaeoSig)
library(geosphere)
library(ggplot2)
library(gridExtra)

#Set the directory
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
projectdir <- paste0(basedrive,"/sirius/datasets/randtf_outputs")
plotsdir <- paste0(basedrive,"/sirius/plots/randomtf/randTF_all_sites_more_distances_CCA")
if (!file.exists(plotsdir)){
  
  dir.create(file.path(plotsdir))
}


# Load data 
### Load SHL related data
load(paste0(basedrive, "/sirius/datasets/SHL_Cao_reconstructions/SHL_moderndata.RData"))
SHL_foss.time <- foss.time
SHL_prc <- foss.poll
CAO_climate <- mod.clim
CAO_prc <- mod.poll
rm(mod.poll.meta,mod.poll,foss.poll,foss.time,mod.clim)
load(paste0(basedrive,"/sirius/datasets/SHL_data/stationdata/jingyudata.RData"))
names(JingyuClim) <- c("MTCO","MTWA","Tann","Pann","Tjja","Pjja")
coord_SHL <- c(126.6,42.2833,797)
coord_MNT <- c(15.605,40.931,656)

### Load Europe
load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))

### Load North America
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/NAMPD_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/FAR_data_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/LIT_data_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/TUL_data_for_reconstruciton.RData"))

### Others
load(paste0(basedrive, "/sirius/datasets/Events/EVENTS.Rdata"))

#####################
# Make useful lists for loops
sites <- c("SHL","MNT","TUL","LIT", "FAR")
fplist <- list(SHL_prc,MNT_prc,TUL_prc,LIT_prc,FAR_prc)
names(fplist) <- paste0(sites,"_prc")
mplist <- list(CAO_prc, EMPD_prc, NAMPD_prc, NAMPD_prc, NAMPD_prc)
names(mplist) <- paste0(sites,"_modern_pollen_all")
mclimlist <- list(CAO_climate,EMPD_climate_meta,NAMPD_climate,NAMPD_climate,NAMPD_climate)
names(mclimlist) <- paste0(sites,"_modern_climate_all")
coord_list <- list(coord_SHL, coord_MNT, TUL_meta$coordinate, LIT_meta$coordinate, FAR_meta$coordinate)

### Eperiment setting

envs <- c("Tann","Pann","MTWT","MPWT","MTDR","MPDR","MTWA","MPWA","MTCO","MPCO", "Tjja","Pjja","Tdjf","Pdjf","Tmam","Pmam","Tson","Pson")
nrand <- 999
timerestrictions <- list(c(0,100500),c(mis_transitions[2],mis_transitions[5]), c(0,mis_transitions[2]))

source(paste0(basedrive,"/sirius/src/randomtf/fun_run_lots_of_randomtf_for_all_foss_sites.R"))
source(paste0(basedrive,"/sirius/src/randomtf/do_grid_plots_for_rand_tf_all.R"))

All_randomTF_3500000 <- create_big_list_of_randomTF_for_all_five_sites(distance_to_site = 3500000,timerestrictions,nrand= nrand,
                                                                       fplist = fplist, mplist = mplist, mclimlist = mclimlist, coord_list = coord_list)


All_randomTF_3000000 <- create_big_list_of_randomTF_for_all_five_sites(distance_to_site = 3000000,timerestrictions,nrand= nrand,
                                                                       fplist = fplist, mplist = mplist, mclimlist = mclimlist, coord_list = coord_list)


All_randomTF_2500000 <- create_big_list_of_randomTF_for_all_five_sites(distance_to_site = 2500000,timerestrictions,nrand= nrand,
                                                                       fplist = fplist, mplist = mplist, mclimlist = mclimlist, coord_list = coord_list)


All_randomTF_2000000 <- create_big_list_of_randomTF_for_all_five_sites(distance_to_site = 2000000,timerestrictions,nrand= nrand,
                                                                       fplist = fplist, mplist = mplist, mclimlist = mclimlist, coord_list = coord_list)


All_randomTF_1500000 <- create_big_list_of_randomTF_for_all_five_sites(distance_to_site = 1500000,timerestrictions,nrand= nrand,
                                                                       fplist = fplist, mplist = mplist, mclimlist = mclimlist, coord_list = coord_list)


All_randomTF_1000000 <- create_big_list_of_randomTF_for_all_five_sites(distance_to_site = 1000000,timerestrictions,nrand= nrand,
                                                                       fplist = fplist, mplist = mplist, mclimlist = mclimlist, coord_list = coord_list)



#save(All_randomTF_1000000,All_randomTF_1500000,All_randomTF_2000000, All_randomTF_2500000, All_randomTF_3000000, All_randomTF_3500000, file = paste0(projectdir,"/randomtf_lists_cca.RData"))

##################################
Do_the_plots:
  
for (i in c(1:5)){
  do_randomtf_grid_plots_per_sites(All_randomTF_3500000,i=i, envs = envs,"3500km",plotsdir = plotsdir)
  do_randomtf_grid_plots_per_sites(All_randomTF_3000000,i=i, envs = envs,"3000km",plotsdir = plotsdir)
   do_randomtf_grid_plots_per_sites(All_randomTF_2500000,i=i, envs = envs,"2500km",plotsdir = plotsdir)
   do_randomtf_grid_plots_per_sites(All_randomTF_2000000,i=i, envs = envs,"2000km",plotsdir = plotsdir)
   do_randomtf_grid_plots_per_sites(All_randomTF_1500000,i=i, envs = envs,"1500km",plotsdir = plotsdir)
   do_randomtf_grid_plots_per_sites(All_randomTF_1000000,i=i, envs = envs,"1000km",plotsdir = plotsdir)
}


