### Prepare file with 'mod.poll' (data.frame), 'mod.clim' (data.frame), 'selected.subsets' (list), 'foss.poll' (data.frame), 'foss.time', (data.frame)
# for monticchio.

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'


#mod.poll
load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/For_creating_moderndata/EMPD_prc.RData"))
#mod.clim
load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/For_creating_moderndata/MNT_prc.RData"))

# MNT_foss.time
load(paste0(basedrive, "/sirius/datasets/MT_fossil_data/MNT_fossil.Rdata"))
rm(MNT_foss.poll.cnt,MNT_foss.poll.prc)

load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_all_good.Rdata')) 
load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_all_in_range.Rdata')) 
load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_selected_in_range.Rdata')) 

EMPD_selected_subsets <- list(in_range_for_MNT= EMPD_all_in_range$SampleName, selected_for_MNT = EMPD_selected_in_range$SampleName)
rm(EMPD_all_in_range,EMPD_selected_in_range)

#####################
###### Create EMPD climate meta
# 
# EMPD_climate_meta <- read.table(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/tab-delimited/climate.tsv'), sep = '\t', header = TRUE)
# EMPD_climate_meta <- EMPD_climate_meta[!is.na(rowSums(EMPD_climate_meta[,-1])),]
# EMPD_climate_meta <- droplevels(EMPD_climate_meta)
# EMPD_all_good <- droplevels(EMPD_all_good)
# all(EMPD_climate_meta$samplename %in% EMPD_all_good$SampleName)
# 
# rownames(EMPD_climate_meta) <- EMPD_climate_meta$samplename
# EMPD_climate_meta <- EMPD_climate_meta[as.vector(EMPD_all_good$SampleName),]
# 
# all(rownames(EMPD_climate_meta) == rownames(EMPD_prc))
# all(rownames(EMPD_climate_meta) == EMPD_all_good$SampleName)
# EMPD_climate_meta$Longitude = EMPD_all_good$Longitude
# EMPD_climate_meta$Latitude = EMPD_all_good$Latitude
# EMPD_climate_meta$Elevation = EMPD_all_good$Elevation
# EMPD_climate_meta$Country = EMPD_all_good$Country
# EMPD_climate_meta$LocReliability = EMPD_all_good$LocationReliability
# 
# save(EMPD_climate_meta, file = paste0(basedrive, "/sirius/temp/EMPD_climate_meta_all.RData"))
##################
##### Load EMPD climate meta
load(paste0(basedrive, "/sirius/datasets/EMPD_data/EMPD_climate_meta_all.RData"))

#### Considering only sites in sele for MNT
EMPD_climate_meta  <- EMPD_climate_meta[as.vector(EMPD_selected_subsets$in_range_for_MNT),]
EMPD_prc <- EMPD_prc[as.vector(EMPD_selected_subsets$in_range_for_MNT),]
EMPD_prc <- EMPD_prc[,which(colSums(EMPD_prc) != 0)]

'%!in%' <- function(x,y)!('%in%'(x,y))

sum(colnames(EMPD_prc) %!in% colnames(MNT_prc))
#View(colSums(EMPD_prc[, colnames(EMPD_prc) %in% colnames(MNT_prc)]))


save(MNT_prc,MNT_foss.time,EMPD_prc,EMPD_climate_meta,EMPD_selected_subsets, file = paste0(basedrive, "/sirius/temp/MNT_moderndata.RData"))
#################################
##\12/02/20
### I want to have the first columns of EMPD, to be the dame as Monticchio, to be sure that is training in the same way,
# and then to have the rest of the column ordered either by variance or occurrence.

load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.Rdata"))
#colnames(EMPD_prc) %in% colnames(MNT_prc)
'%!in%' <- function(x,y)!('%in%'(x,y))
EMPD_notinmnt <- EMPD_prc[,colnames(EMPD_prc) %!in% colnames(MNT_prc)]
occ.sorted <- sort(colSums(EMPD_notinmnt), decreasing = TRUE, index.return=TRUE)
#sort(apply(EMPD_notinmnt[,occ.sorted$ix],2,var), decreasing = TRUE)[1:20]
#test <- data.frame(occ = occ.sorted$x, var = apply(EMPD_notinmnt[,occ.sorted$ix],2,var))
EMPD_noinm_occsorted <- EMPD_notinmnt[,occ.sorted$ix]
rm(EMPD_notinmnt)      
#View(EMPD_noinm_occsorted)      
EMPD_prc <- EMPD_prc[,c(colnames(MNT_prc),colnames(EMPD_noinm_occsorted))]

save(MNT_prc,MNT_foss.time,EMPD_prc,EMPD_climate_meta,EMPD_selected_subsets, file = paste0(basedrive, "/sirius/temp/MNT_moderndata.RData"))


occ.sorted2 <- sort(colSums(EMPD_prc), decreasing = TRUE, index.return=TRUE)
test <- data.frame(occ = occ.sorted2$x, var = apply(EMPD_prc[,occ.sorted2$ix],2,var),in_MNT = colnames(EMPD_prc) %in% colnames(MNT_prc))



