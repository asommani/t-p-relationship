### Merge the EMPD following the harmonization I have decided to do.
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/For_creating_moderndata/sub_MNT-EMPD_harmonization.RData"))

load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_Pollen_raw_percentages.Rdata'))
load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_Pollen_raw_conts.Rdata'))

'%!in%' <- function(x,y)!('%in%'(x,y))
#### standard functions ###
do_percentages <- function(foss.poll.cnt){
  znorm <- rowSums(foss.poll.cnt)
  foss.poll.prc <- (foss.poll.cnt/znorm)*100 # (divition is along the rows)
  #print(sum(round(rowSums(foss.poll.prc),0) == 100) == dim(foss.poll.prc)[1])  #check
  return(foss.poll.prc)
}
######
all(EMPD_Pollen_raw_percentages == do_percentages(EMPD_Pollen_raw_conts))

####
# Aggregating function
aggregate_EMPD <- function(EMPD_Pollen_raw, sub_EMPD_taxae){
  EMPD <- matrix(0,nrow = dim(EMPD_Pollen_raw)[1],ncol = length(unique(sub_EMPD_taxae$harm_for_MNT)))
  colnames(EMPD) <- unique(sub_EMPD_taxae$harm_for_MNT)
  rownames(EMPD) <- rownames(EMPD_Pollen_raw)
  
  for (raw_name in colnames(EMPD_Pollen_raw)){
    pvector_to_add <- EMPD_Pollen_raw[,raw_name]
    mapped_name <- sub_EMPD_taxae[sub_EMPD_taxae$taxa_acc_varname == raw_name,]$harm_for_MNT
    EMPD[,mapped_name] <- EMPD[,mapped_name] + pvector_to_add
  }
  return(as.data.frame(EMPD))
}

######
EMPD_cnt <- aggregate_EMPD(EMPD_Pollen_raw_conts, sub_EMPD_taxae)
EMPD_prc <- aggregate_EMPD(EMPD_Pollen_raw_percentages, sub_EMPD_taxae)


all(EMPD_prc == do_percentages(EMPD_cnt)) # FALSE
all(round(EMPD_prc,2) == round(do_percentages(EMPD_cnt),2)) #TRUE :) 
#they differ in the approximation of the periodic numbers


sum(round(rowSums(EMPD_prc),0) == 100) == dim(EMPD_prc)[1]
#sum(round(rowSums(EMPD_prc2),0) == 100) == dim(EMPD_prc)[1] #both true
#it's the same!

# I actually care only for the percentages one. 
save(EMPD_prc, file = paste0(basedrive, "/sirius/temp/EMPD_prc.RData"))
#################

###############
#### Aggregate Monticchio
############


load(paste0(basedrive, "/sirius/datasets/MT_fossil_data/MNT_fossil.Rdata"))
rm(MNT_foss.poll.cnt)

aggregate_MNT <- function(MNT_Pollen_raw, sub_MNT_harmoniz){
  
  sub_MNT_harmoniz <- droplevels(sub_MNT_harmoniz) #annoying factors to remove
  
  names_to_keep <- colnames(MNT_Pollen_raw)[colnames(MNT_Pollen_raw) %in% sub_MNT_harmoniz$MNT_names]
  MNT_Pollen_raw <- MNT_Pollen_raw[,names_to_keep] #I have removed the taxa too rare. 
  MNT <- matrix(0,nrow = dim(MNT_Pollen_raw)[1],ncol = length(unique(sub_MNT_harmoniz$harm_for_EMPD)))
  colnames(MNT) <- unique(sub_MNT_harmoniz$harm_for_EMPD)
  rownames(MNT) <- rownames(MNT_Pollen_raw)
  
  for (raw_name in colnames(MNT_Pollen_raw)){
    
    pvector_to_add <- MNT_Pollen_raw[,raw_name]
    mapped_name <- as.vector(sub_MNT_harmoniz[sub_MNT_harmoniz$MNT_names == raw_name,]$harm_for_EMPD)
    MNT[,mapped_name] <- MNT[,mapped_name] + pvector_to_add
  }
  return(as.data.frame(MNT))
}


MNT_prc <- aggregate_MNT(MNT_foss.poll.prc,sub_MNT_harmoniz)

save(MNT_prc, file = paste0(basedrive, "/sirius/temp/MNT_prc.RData"))


