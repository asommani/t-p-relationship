# Fossil pollen caracterization
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

library(ggplot2)
library(rioja)
library(vegan)
library(scales)
library(ggfortify)
library(gridExtra)
library(geosphere)
library(limma)

options(scipen=999)
load(paste0(basedrive, "/sirius/datasets/SHL_Cao_reconstructions/SHL_moderndata.RData"))
CAO_climate <- mod.clim
CAO_prc <- mod.poll
SHL_prc <- foss.poll
rm(mod.poll.meta,mod.poll,foss.time,mod.clim)
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/NAMPD_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/FAR_data_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/LIT_data_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/TUL_data_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/datasets/MT_fossil_data/SHL_fossil.RData"))
rm(SHL_foss.time)
load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))
#rm(EMPD_climate_meta,EMPD_prc,EMPD_selected_subsets, MNT_foss.time)
load(paste0(basedrive, "/sirius/datasets/MT_fossil_data/LIT_fossil.RData"))
rm(LIT_foss.poll.cnt, LIT_foss.time)
load(paste0(basedrive, "/sirius/datasets/MT_fossil_data/TUL_fossil.RData"))
rm(TUL_foss.poll.cnt,TUL_foss.time)
load(paste0(basedrive, "/sirius/datasets/MT_fossil_data/FAR_fossil.RData"))
rm(FAR_foss.poll.cnt, FAR_foss.time)

fp_list <- list(SHL_foss.poll,MNT_prc,TUL_foss.poll.prc,FAR_foss.poll.prc,LIT_foss.poll.prc)
names(fp_list) <- c("SHL","MNT","TUL","FAR","LIT")
# fp <- foss.poll
# mp <- mod.poll
# mcl <- mod.clim

pdf(paste0(basedrive,'/sirius/plots/pollen_characterization/PCA_with_ages_of_proxy_sites.pdf'),height=6,width=10)
for (i in c(1:5)){
grid.arrange(
pca_plot_variance_expl_with_ages(fp_list[[i]], title= names(fp_list)[i])
,pca_plot_variance_expl_with_ages(restrict_to_last_glacial(fp_list[[i]]),title= names(fp_list)[i])
)
}
dev.off()


### Do clustering with modern pollen
####### Monticchio!

# nope the amlost emty samples in the modern data weren't the reason of the distant cluastering
# on the constrary, if I remove them the distance increase!

plotLGP <- T
plotall <- T
plotholocene <- F
modern_pollen <- EMPD_prc
modern_climate <- EMPD_climate_meta
fossil_pollen <- MNT_prc
site_coord <- coord_MNT
site_code <- "MNT"
save_name <-"MNT"
above_latitude <- 0
remove_the_artic_cycle <- F
source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_clusterings.R'))
save_name <-"MNT_higher_lats"
above_latitude <- site_coord[2]-5
source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_clusterings.R'))
save_name <-"MNT_higher_lats_no_artic_cycle"
remove_the_artic_cycle <- T
source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_clusterings.R'))

plotholocene <- T
modern_pollen <- CAO_prc
modern_climate <- CAO_climate
fossil_pollen <- SHL_prc
site_coord <- coord_SHL
site_code <- "SHL"
save_name <-"SHL"
above_latitude <- 0
remove_the_artic_cycle <- F
source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_clusterings.R'))
above_latitude <- site_coord[2]-5
save_name <-"SHL_higher_lats"
remove_the_artic_cycle <- F
source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_clusterings.R'))
save_name <-"SHL_higher_lats_no_artic_cycle"
remove_the_artic_cycle <- T
source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_clusterings.R'))

plotholocene <- T
modern_pollen <- NAMPD_prc
modern_climate <- NAMPD_climate
fossil_pollen <- TUL_prc
site_coord <- TUL_meta$coordinate
site_code <- "TUL"
save_name <-"TUL"
above_latitude <- 0
remove_the_artic_cycle <- F
source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_clusterings.R'))
save_name <-"TUL_higher_lats"
above_latitude <- site_coord[2]-5
source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_clusterings.R'))
save_name <-"TUL_higher_lats_no_artic_cycle"
remove_the_artic_cycle <- T
source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_clusterings.R'))

plotholocene <- F
modern_pollen <- NAMPD_prc
modern_climate <- NAMPD_climate
fossil_pollen <- FAR_prc
site_coord <- FAR_meta$coordinate
site_code <- "FAR"
save_name <-"FAR"
above_latitude <- 0
remove_the_artic_cycle <- F
source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_clusterings.R'))
save_name <-"FAR_higher_lats"
above_latitude <- site_coord[2]-5
source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_clusterings.R'))
save_name <-"FAR_higher_lats_no_artic_cycle"
remove_the_artic_cycle <- T
source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_clusterings.R'))

plotholocene <- F
modern_pollen <- NAMPD_prc
modern_climate <- NAMPD_climate
fossil_pollen <- LIT_prc
site_coord <-LIT_meta$coordinate
site_code <- "LIT"
save_name <-"LIT"
above_latitude <- 0
remove_the_artic_cycle <- F
source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_clusterings.R'))
save_name <-"LIT_higher_lats"
above_latitude <- site_coord[2]-5
source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_clusterings.R'))
save_name <-"LIT_higher_lats_no_artic_cycle"
remove_the_artic_cycle <- T
source(paste0(basedrive,'/sirius/src/pollen_characterization/plot_clusterings.R'))