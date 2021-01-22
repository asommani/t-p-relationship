##########################################################################################################################
# Extrac fossil data from fossil sites
##########################################################################################################################

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'

library(pollenpcn)
load.configuration(path= paste0(basedrive,"/sirius/pollenpcn-data")) 
ACER <- ACERdataset()
load(paste0(basedrive,"/sirius/datasets/ACER_data/MT_sites.Rda"))
ID_to_extract <- c(MT_sites$site_id[-1])


#View(ACER$db$pollen_data)

################################################
# Create SHL fossil dataset:
load(paste0(basedrive,"/sirius/datasets/SHL_data/moderndata.RData"))
#save(foss.poll,foss.time, file = "/Users/annarella/Dropbox/sirius/temp/fossil_data/SHL_fossil.Rdata")
SHL_foss.poll <- foss.poll
SHL_foss.time <- foss.time
load("/Users/annarella/Dropbox/sirius/datasets/MT_fossil_data/SHL_fossil.Rdata")

save(SHL_foss.poll,SHL_foss.time, file = "/Users/annarella/Dropbox/sirius/datasets/MT_fossil_data/SHL_fossil.Rdata")
rm(foss.poll,foss.time)
################################################

########################################################
# Create Monticchio, ID = 37 
# Create Tulane, ID = 24
# Create Little Lake, ID = 27 
# Create Fargher Lake , ID = 7
#######################################################

ID = 37 #Monticchio


 
do_raw_fossil_matrices <- function(ID,ACER,basedrive){
                                      mask <- which(ACER$db$pollen_data$site_id == ID)
                                      db.ACER.foss.poll <- ACER$db$pollen_data[mask,]
                                      no.samples <- as.numeric(table(db.ACER.foss.poll$taxon)[1])
                                      all(table(db.ACER.foss.poll$taxon == no.samples)) #check they all have the same occurency
                                      
                                      ######## Do matrix
                                      foss.poll <- matrix(db.ACER.foss.poll$taxon_count, nrow = no.samples)
                                      foss.poll <- as.data.frame(foss.poll)
                                      colnames(foss.poll) <- unique(db.ACER.foss.poll$taxon)
                                      
                                      foss.time <- ACER$db$sample_dating[ACER$db$sample_dating$site_id == ID,] #taking all of it
                                      
                                      if (ID == 24){ # For lake tulane, only the first 191 observation have a counted pollen 
                                         foss.time <- foss.time[1:191,]
                                         rownames(foss.poll) <- foss.time$original_age
                                     }
                                      
                                      rownames(foss.poll) <- foss.time$original_age 
                                       
                                      ### remove empty taxa (make no difference in the % calculation)
                                      if ( length(which(colSums(foss.poll)==0)) != 0){
                                      foss.poll_no_zeros <- foss.poll[,c(-which(colSums(foss.poll)==0))]
                                      foss.poll <- foss.poll_no_zeros
                                      rm(foss.poll_no_zeros)
                                      }
                                      
                                      foss.poll.cnt <- foss.poll
                                      rm(foss.poll)
                                      ########## get %
                                      znorm <- rowSums(foss.poll.cnt)
                                      foss.poll.prc <- (foss.poll.cnt/znorm)*100 # (divition is along the rows)
                                      print(sum(round(rowSums(foss.poll.prc),0) == 100) == dim(foss.poll.prc)[1]) #check
                                      
                                      
                                      if (ID == 37){
                                      MNT_foss.poll.cnt <- foss.poll.cnt
                                      MNT_foss.poll.prc <- foss.poll.prc
                                      MNT_foss.time <- foss.time  
                                      rm(foss.poll.cnt,foss.poll.prc,foss.time)
                                      save(MNT_foss.poll.cnt, MNT_foss.poll.prc, MNT_foss.time, file = "/Users/annarella/Dropbox/sirius/temp/MNT_fossil_raw.Rdata")
                                      rm(MNT_foss.poll.cnt,MNT_foss.poll.prc,MNT_foss.time)
                                      
                                      }
                                      if (ID == 24){
                                        TUL_foss.poll.cnt <- foss.poll.cnt
                                        TUL_foss.poll.prc <- foss.poll.prc
                                        TUL_foss.time <- foss.time  
                                        rm(foss.poll.cnt,foss.poll.prc,foss.time)
                                        save(TUL_foss.poll.cnt, TUL_foss.poll.prc, TUL_foss.time, file = "/Users/annarella/Dropbox/sirius/temp/TUL_fossil_raw.Rdata")
                                        rm(TUL_foss.poll.cnt,TUL_foss.poll.prc,TUL_foss.time)
                                      }
                                      
                                      if (ID == 27){
                                        LIT_foss.poll.cnt <- foss.poll.cnt
                                        LIT_foss.poll.prc <- foss.poll.prc
                                        LIT_foss.time <- foss.time  
                                        rm(foss.poll.cnt,foss.poll.prc,foss.time)
                                        save(LIT_foss.poll.cnt, LIT_foss.poll.prc, LIT_foss.time, file = "/Users/annarella/Dropbox/sirius/temp/LIT_fossil_raw.Rdata")
                                        rm(LIT_foss.poll.cnt,LIT_foss.poll.prc,LIT_foss.time)
                                        
                                      }
                                      
                                      if (ID == 7){
                                        FAR_foss.poll.cnt <- foss.poll.cnt
                                        FAR_foss.poll.prc <- foss.poll.prc
                                        FAR_foss.time <- foss.time  
                                        rm(foss.poll.cnt,foss.poll.prc,foss.time)
                                        save(FAR_foss.poll.cnt, FAR_foss.poll.prc, FAR_foss.time, file = "/Users/annarella/Dropbox/sirius/temp/FAR_fossil_raw.Rdata")
                                        rm(FAR_foss.poll.cnt,FAR_foss.poll.prc,FAR_foss.time)
}

}


for (ID in strtoi(ID_to_extract)){
print(ID)
do_raw_fossil_matrices(ID,ACER,basedrive)
}
load("/Users/annarella/Dropbox/sirius/temp/MNT_fossil_raw.Rdata")
load("/Users/annarella/Dropbox/sirius/temp/TUL_fossil_raw.Rdata")
load("/Users/annarella/Dropbox/sirius/temp/FAR_fossil_raw.Rdata")
load("/Users/annarella/Dropbox/sirius/temp/LIT_fossil_raw.Rdata")




#################################
## check how much



#########################################################################
# Remove acquatic pollen from fossil datasets
###########################################################################


load("/Users/annarella/Dropbox/sirius/datasets/MT_fossil_data/Raw_without_any_taxa_variables_removed/MNT_fossil_raw.Rdata")
load("/Users/annarella/Dropbox/sirius/datasets/MT_fossil_data/Raw_without_any_taxa_variables_removed/TUL_fossil_raw.Rdata")
load("/Users/annarella/Dropbox/sirius/datasets/MT_fossil_data/Raw_without_any_taxa_variables_removed/FAR_fossil_raw.Rdata")
load("/Users/annarella/Dropbox/sirius/datasets/MT_fossil_data/Raw_without_any_taxa_variables_removed/LIT_fossil_raw.Rdata")



load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/p_var_expanded.Rdata')) #yo
GroupID <- read.table(file = paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/postgres/scripts/tables/GroupID.tsv'), sep = '\t', header = TRUE)

acquaticgroupID <- GroupID[GroupID$higher_groupid == 'AQUA',]

acquaticpollen <- p_var_expanded[p_var_expanded$groupid %in% acquaticgroupID$groupid,]
Taxa_harmonized_ACER <- read.csv(file = paste0(basedrive,'/sirius/datasets/ACER_data/Taxa_harmonised/Taxa_harmonised.csv'), sep = '\t', header = TRUE)

aquatic_plants_in_acer<- Taxa_harmonized_ACER[Taxa_harmonized_ACER$ACER.revised.names %in% acquaticpollen$acc_varname,]$ACER.revised.names
aquatic_plants_in_acer <- droplevels(aquatic_plants_in_acer)

####
foss.poll.cnt<-MNT_foss.poll.cnt
foss.poll.cnt<-TUL_foss.poll.cnt
foss.poll.cnt<-FAR_foss.poll.cnt
foss.poll.cnt<-LIT_foss.poll.cnt

colnames(foss.poll.cnt)[which(colnames(foss.poll.cnt) %in% aquatic_plants_in_acer)]
length(colnames(foss.poll.cnt)[which(colnames(foss.poll.cnt) %in% aquatic_plants_in_acer)])
colnames(foss.poll.cnt)[which(colnames(foss.poll.cnt) %in% c("Unknown","Indeterminable",'Potamogeton','Bryophyta'))]
############
remove_aquatic_taxae_and_unknown <- function(foss.poll.cnt){
  if (length(which(colnames(foss.poll.cnt) %in% aquatic_plants_in_acer))>=1){
  foss.poll.cnt <- foss.poll.cnt[,-which(colnames(foss.poll.cnt) %in% aquatic_plants_in_acer)]
  }
  if (length(which(colnames(foss.poll.cnt) %in% c("Unknown","Indeterminable",'Potamogeton','Bryophyta')))>=1){
  foss.poll.cnt <- foss.poll.cnt[,-which(colnames(foss.poll.cnt) %in% c("Unknown","Indeterminable",'Potamogeton','Bryophyta'))]
  }
  return(foss.poll.cnt)
}

do_percentages <- function(foss.poll.cnt){
  znorm <- rowSums(foss.poll.cnt)
  foss.poll.prc <- (foss.poll.cnt/znorm)*100 # (divition is along the rows)
  print(sum(round(rowSums(foss.poll.prc),0) == 100) == dim(foss.poll.prc)[1])  #check
  return(foss.poll.prc)
}




colnames(MNT_foss.poll.cnt)[33]
colnames(MNT_foss.poll.cnt)[33] <- "Taxus"
colnames(MNT_foss.poll.cnt)[33]

colnames(MNT_foss.poll.prc)[33]
colnames(MNT_foss.poll.prc)[33] <- "Taxus"
colnames(MNT_foss.poll.prc)[33]



MNT_foss.poll.cnt <- remove_aquatic_taxae_and_unknown(MNT_foss.poll.cnt)
MNT_foss.poll.prc <- do_percentages(MNT_foss.poll.cnt)

LIT_foss.poll.cnt <- remove_aquatic_taxae_and_unknown(LIT_foss.poll.cnt)
LIT_foss.poll.prc <- do_percentages(LIT_foss.poll.cnt)

FAR_foss.poll.cnt <- remove_aquatic_taxae_and_unknown(FAR_foss.poll.cnt)
FAR_foss.poll.prc <- do_percentages(FAR_foss.poll.cnt)

TUL_foss.poll.cnt <- remove_aquatic_taxae_and_unknown(TUL_foss.poll.cnt)
TUL_foss.poll.prc <- do_percentages(TUL_foss.poll.cnt)



remove_ridicoulous_taxae <- function(foss.poll.cnt){
  if (length(which(colnames(foss.poll.cnt) %in% c("Woody taxa", 'Herbs')))>=1){
    foss.poll.cnt <- foss.poll.cnt[,-which(colnames(foss.poll.cnt) %in% c("Woody taxa", 'Herbs'))]
  }
  return(foss.poll.cnt)
}  

MNT_foss.poll.cnt <- remove_ridicoulous_taxae(MNT_foss.poll.cnt)
MNT_foss.poll.prc <- remove_ridicoulous_taxae(MNT_foss.poll.prc)
TUL_foss.poll.cnt <- remove_ridicoulous_taxae(TUL_foss.poll.cnt)
TUL_foss.poll.prc <- remove_ridicoulous_taxae(TUL_foss.poll.prc)
LIT_foss.poll.cnt <- remove_ridicoulous_taxae(LIT_foss.poll.cnt)
LIT_foss.poll.prc <- remove_ridicoulous_taxae(LIT_foss.poll.prc)
FAR_foss.poll.cnt <- remove_ridicoulous_taxae(FAR_foss.poll.cnt)
FAR_foss.poll.prc <- remove_ridicoulous_taxae(FAR_foss.poll.prc)

save(MNT_foss.poll.cnt, MNT_foss.poll.prc, MNT_foss.time, file = paste0(basedrive,"/sirius/datasets/MT_fossil_data/MNT_fossil.Rdata"))
save(TUL_foss.poll.cnt, TUL_foss.poll.prc, TUL_foss.time, file = paste0(basedrive,"/sirius/datasets/MT_fossil_data/TUL_fossil.Rdata"))
save(LIT_foss.poll.cnt, LIT_foss.poll.prc, LIT_foss.time, file = paste0(basedrive,"/sirius/datasets/MT_fossil_data/LIT_fossil.Rdata"))
save(FAR_foss.poll.cnt, FAR_foss.poll.prc, FAR_foss.time, file = paste0(basedrive,"/sirius/datasets/MT_fossil_data/FAR_fossil.Rdata"))

#####################################################################

### Load the cleaned ones:
load(paste0(basedrive,"/sirius/datasets/MT_fossil_data/SHL_fossil.Rdata"))
load(paste0(basedrive,"/sirius/datasets/MT_fossil_data/MNT_fossil.Rdata"))
load(paste0(basedrive,"/sirius/datasets/MT_fossil_data/TUL_fossil.Rdata"))
load(paste0(basedrive,"/sirius/datasets/MT_fossil_data/LIT_fossil.Rdata"))
load(paste0(basedrive,"/sirius/datasets/MT_fossil_data/FAR_fossil.Rdata"))

############################################################################

### Load the dirty ones:
# load("/Users/annarella/Dropbox/sirius/datasets/MT_fossil_data/Raw_without_any_taxa_variables_removed/MNT_fossil_raw.Rdata")
# load("/Users/annarella/Dropbox/sirius/datasets/MT_fossil_data/Raw_without_any_taxa_variables_removed/TUL_fossil_raw.Rdata")
# load("/Users/annarella/Dropbox/sirius/datasets/MT_fossil_data/Raw_without_any_taxa_variables_removed/FAR_fossil_raw.Rdata")
# load("/Users/annarella/Dropbox/sirius/datasets/MT_fossil_data/Raw_without_any_taxa_variables_removed/LIT_fossil_raw.Rdata")
# 
# 











###################################
## Check for "Woody type" in MNT  (SOLVED)
# colSums(MNT_foss.poll.cnt)
# which(colnames(MNT_foss.poll.cnt) == "Woody taxa")
# sum(colSums(MNT_foss.poll.cnt)[1:48])
# colSums(MNT_foss.poll.cnt)[49]
# 
# sum(colSums(MNT_foss.poll.cnt)[19:48])
# 
# plot(rownames(MNT_foss.poll.cnt),rowSums(MNT_foss.poll.cnt[,1:48])/rowSums(MNT_foss.poll.cnt[,-49]), 'l')
# # Yes, removing "Woody type" from Monticchio: it is a weird sum for only a short period of frew taxae.
# 
# sum(MNT_foss.poll.cnt[,which(colnames(MNT_foss.poll.cnt) == "Indeterminable")])*100/sum(MNT_foss.poll.cnt)
# # 2180, 1.042%
# sum(MNT_foss.poll.cnt[,which(colnames(MNT_foss.poll.cnt) == "Unknown")])*100/sum(MNT_foss.poll.cnt)
# # 306, 0.146%
# 
# sum(LIT_foss.poll.cnt[,which(colnames(LIT_foss.poll.cnt) == "Indeterminable")])*100/sum(LIT_foss.poll.cnt)
# # 480, 0.594%
# sum(LIT_foss.poll.cnt[,which(colnames(LIT_foss.poll.cnt) == "Unknown")])*100/sum(LIT_foss.poll.cnt)
# # 33, 0.041%
# 
# sum(FAR_foss.poll.cnt[,which(colnames(FAR_foss.poll.cnt) == "Indeterminable")])*100/sum(FAR_foss.poll.cnt)
# # 429, 0.716%
# sum(FAR_foss.poll.cnt[,which(colnames(FAR_foss.poll.cnt) == "Unknown")])*100/sum(FAR_foss.poll.cnt)
# # 36, 0.060%
# sum(TUL_foss.poll.cnt[,which(colnames(TUL_foss.poll.cnt) == "Indeterminable")])*100/sum(TUL_foss.poll.cnt)
# # 1113, 0.823%
# sum(TUL_foss.poll.cnt[,which(colnames(TUL_foss.poll.cnt) == "Unknown")])*100/sum(TUL_foss.poll.cnt)
# # 408, 0.304 %
#                              
#                              
######

##########################
#23/01/2020
# Correct for wrong name in MNT dataset
##########################
#load("/Users/annarella/Dropbox/sirius/datasets/MT_fossil_data/Raw_without_any_taxa_variables_removed/MNT_fossil_raw.Rdata")
#save(MNT_foss.poll.cnt, MNT_foss.poll.prc, MNT_foss.time, file = "/Users/annarella/Dropbox/sirius/temp/MNT_fossil_raw.Rdata")

######
### Using CLAM when present as dates!
### only Little lake has it for all the samples.
load(paste0(basedrive,"/sirius/datasets/MT_fossil_data/LIT_fossil.Rdata"))
rownames(LIT_foss.poll.cnt) <- LIT_foss.time$CLAM_best
rownames(LIT_foss.poll.prc) <- LIT_foss.time$CLAM_best
save(LIT_foss.poll.cnt, LIT_foss.poll.prc, LIT_foss.time, file = paste0(basedrive,"/sirius/datasets/MT_fossil_data/LIT_fossil.Rdata"))

