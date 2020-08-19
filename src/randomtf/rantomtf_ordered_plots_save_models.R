### Do plots for random tf

# Load Libraries
library(rioja)
library(palaeoSig)
library(geosphere)
library(ggplot2)
library(gridExtra)

#Set the directory
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
projectdir <- paste0(basedrive,"/sirius/temp/randomtf")
plotsdir <- paste0(projectdir,"/plots_randomtf")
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

####### Commented out, done a function out of it!
#######
# list_mask_distances <- list(distGeo(coord_SHL[-3],cbind(CAO_climate$Longitude,CAO_climate$Latitude)) < distance_to_site
#                             ,EMPD_selected_subsets$distances_to_MNT < distance_to_site
#                             ,TUL_meta$`distances from NAMPD sites` < distance_to_site
#                             ,LIT_meta$`distances from NAMPD sites` < distance_to_site
#                             ,FAR_meta$`distances from NAMPD sites` < distance_to_site
#                             )
# names(list_mask_distances) <- paste0(sites,"_mask_distance")
# list_mask_nonzeropollen <- list(colSums(CAO_prc[list_mask_distances[[1]],]) != 0
#                                 ,colSums(EMPD_prc[list_mask_distances[[2]],]) != 0
#                                 ,colSums(NAMPD_prc[list_mask_distances[[3]],]) != 0
#                                 ,colSums(NAMPD_prc[list_mask_distances[[4]],]) != 0
#                                 ,colSums(NAMPD_prc[list_mask_distances[[5]],]) != 0)
# names(list_mask_nonzeropollen) <- paste0(sites,"_mask_nonzeropollen")
# 
# 
# 
# mplist_masked <- list()
# mclimlist_masked <- list()
# for (i in c(1:5)){
#   mclimlist_masked[[i]] <- mclimlist[[i]][list_mask_distances[[i]],envs]
#   mplist_masked[[i]] <- mplist[[i]][list_mask_distances[[i]],list_mask_nonzeropollen[[i]]]
# }
# 
# 
# 
# ptm <- proc.time()
# 
# All_randomTF <- list()
# for (i in c(1:5)){
#   singlesite <- list()
#   print(paste0("site: ",sites[i]))
#   if (sites[i] == "SHL" | sites[i] == "TUL"){
#     for (timeranges in c(1:3)){
#       timelimits <- timerestrictions[[timeranges]]
#       print(paste0("timerange: ",timeranges))
#       modelslist <- list()
#       time_mask <- as.numeric(rownames(fplist[[i]])) > timelimits[1] & as.numeric(rownames(fplist[[i]])) < timelimits[2]
# 
#       for (comp in c(1:3)){
#         print(paste0("WAPLScomp: ",comp))
#         
#       modelslist[[comp]] <- randomTF(
#           sqrt(mplist_masked[[i]]), #modern pollen
#           mclimlist_masked[[i]], #modern climate
#           sqrt(fplist[[i]][time_mask,]), #fossil pollen
#           fun = WAPLS,
#           col = comp,
#           n = nrand)
#       }
#       print("MAT")
#       modelslist[[4]] <- randomTF(
#         sqrt(mplist_masked[[i]]), #modern pollen
#         mclimlist_masked[[i]], #modern climate
#         sqrt(fplist[[i]][time_mask,]), #fossil pollen
#         fun = MAT,
#         n = round(nrand/2))
#       names(modelslist) <- c("WA","WAPLS2","WAPLS3","MAT")
#       singlesite[[timeranges]] <- modelslist
#     }
#     
#     names(singlesite) <- c("All_ts","LGP","Holo")
#     
#   } else{
#     for (timeranges in c(1:2)){
#       print(paste0("timerange: ",timeranges))
#       modelslist <- list()
#       timelimits <- timerestrictions[[timeranges]]
#       time_mask <- as.numeric(rownames(fplist[[i]])) > timelimits[1] & as.numeric(rownames(fplist[[i]])) < timelimits[2]
#       
#       for (comp in c(1:3)){
#       print(paste0("WAPLScomp: ",comp))
#       modelslist[[comp]] <- randomTF(
#           sqrt(mplist_masked[[i]]), #modern pollen
#           mclimlist_masked[[i]], #modern climate
#           sqrt(fplist[[i]][time_mask,]), #fossil pollen
#           fun = WAPLS,
#           col = comp,
#           n = nrand)
#       }
#       print("MAT")
#       
#       modelslist[[4]] <- randomTF(
#         sqrt(mplist_masked[[i]]), #modern pollen
#         mclimlist_masked[[i]], #modern climate
#         sqrt(fplist[[i]][time_mask,]), #fossil pollen
#         fun = MAT,
#         n = round(nrand/2))
#       names(modelslist) <- c("WA","WAPLS2","WAPLS3","MAT")
#       singlesite[[timeranges]] <- modelslist
#     }
#     
#     names(singlesite) <- c("All_ts","LGP")
#   }
#   All_randomTF[[i]] <- singlesite
# }
# names(All_randomTF) <- sites
# 
# proc.time() - ptm 
#######
source(paste0(projectdir,"/fun_run_lots_of_randomtf_for_all_foss_sites.R"))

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



save(All_randomTF_1000000,All_randomTF_1500000,All_randomTF_2000000, All_randomTF_2500000, All_randomTF_3000000, All_randomTF_3500000, file = paste0(projectdir,"/randomtf_lists.RData"))

##################################
Do_the_plots:
  
for (i in c(1:5)){
  do_randomtf_grid_plots_per_sites(All_randomTF_3500000,i=i, envs = envs,"3500km",plotsdir = plotsdir)
  # do_randomtf_grid_plots_per_sites(All_randomTF_3000000,i=i, envs = envs,"3000km",plotsdir = plotsdir)
  # do_randomtf_grid_plots_per_sites(All_randomTF_2500000,i=i, envs = envs,"2500km",plotsdir = plotsdir)
  # do_randomtf_grid_plots_per_sites(All_randomTF_2000000,i=i, envs = envs,"2000km",plotsdir = plotsdir)
  # do_randomtf_grid_plots_per_sites(All_randomTF_1500000,i=i, envs = envs,"1500km",plotsdir = plotsdir)
  # do_randomtf_grid_plots_per_sites(All_randomTF_1000000,i=i, envs = envs,"1000km",plotsdir = plotsdir)
}


