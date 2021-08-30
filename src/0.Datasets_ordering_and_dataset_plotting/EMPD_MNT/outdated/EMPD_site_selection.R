####### Main script for selecting the interesting EMPD sites
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'

#### Function for selectin the right index, following the selection criteria out of the EMPD database
create_index_selected <- function(meta_EMPD){
  site_names_to_take <- c('Lago','Lagu','Fonte', 'Lac', 'Lleg', 'Lake', 'Delta', 'see') 
  index_EMPD <- grep('core', meta_EMPD$OriginalSampleName, ignore.case = TRUE)
  for (i in site_names_to_take){
    print(i)
    index_EMPD <- c(index_EMPD, grep(i, meta_EMPD$SiteName, ignore.case = TRUE))
  }
  
  index_EMPD <- c(index_EMPD, grep('core', meta_EMPD$SampleMethod, ignore.case = TRUE)) #taking the ones with 'core' in SampleMethod
  index_EMPD <- c(index_EMPD, grep('auger', meta_EMPD$SampleMethod, ignore.case = TRUE))
  
  index_EMPD <- c(index_EMPD, which(meta_EMPD$SampleType %in% c('core_top','sediment', 'epiphytic moss', 'peat', 'sphagnum peat')))
  #moss with restriction to sample context c('lake','wetland','wetland bog','wetland bog/treeless vegetation','wetland bog/scattered trees/shrubs','ephemeral lake/pond','riverine')
  index_EMPD <- c(index_EMPD,which(meta_EMPD$SampleType == 'moss' & meta_EMPD$SampleContext %in% c('lake','wetland','wetland bog','wetland bog/treeless vegetation','wetland bog/scattered trees/shrubs','ephemeral lake/pond','riverine')))
  # soil with restriction to sample contect c('lake', 'estuarine', 'ephemeral lake/pond','riverine', 'wetland', 'wetland bog')
  index_EMPD <- c(index_EMPD,which(meta_EMPD$SampleType == 'soil' & meta_EMPD$SampleContext %in% c('lake', 'estuarine', 'ephemeral lake/pond','riverine', 'wetland', 'wetland bog')))
  #'' with restriction to sample contect c('ephemeral lake/pond', 'estuarine', 'lake','terrestrial', 'wetland', 'wetland bog', 'lagoon')
  index_EMPD <- c(index_EMPD,which(meta_EMPD$SampleType == '' & meta_EMPD$SampleContext %in% c('ephemeral lake/pond', 'estuarine', 'lake','terrestrial', 'wetland', 'wetland bog', 'lagoon')))
  index_EMPD <- unique(index_EMPD)
  return(index_EMPD)
}


#read all the sheet
meta_EMPD_dirty <- read.csv(file =paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/meta.tsv'),sep = '\t', header = TRUE)

# remove sites with low reliability and nan climate
meta_EMPD_all_good <- meta_EMPD_dirty[which(meta_EMPD_dirty$LocationReliability != "X"),]
meta_EMPD_all_good <- meta_EMPD_all_good[which(meta_EMPD_all_good$Temperature != 'nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan'),]
rm(meta_EMPD_dirty)

#### Subset range: 
mask <- which(meta_EMPD_all_good$Longitude < 100 & meta_EMPD_all_good$Longitude > - 20 & meta_EMPD_all_good$Latitude < 70)

meta_EMPD <- meta_EMPD_all_good[mask,]
index_EMPD <- create_index_selected(meta_EMPD)
EMPD_selected_in_range <- meta_EMPD[index_EMPD,]
EMPD_all_in_range <-  meta_EMPD
rm(meta_EMPD,mask)

EMPD_all_good <- meta_EMPD_all_good
rm(meta_EMPD_all_good)

index_EMPD2 <- create_index_selected(EMPD_all_good)
EMPD_selected_all <- EMPD_all_good[index_EMPD2,]


# save(EMPD_all_good, file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_all_good.Rdata'))
# save(EMPD_all_in_range, file =paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_all_in_range.Rdata'))
# save(EMPD_selected_in_range, file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_selected_in_range.Rdata'))
# save(EMPD_selected_all, file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_selected_all.Rdata'))

#############################################################################################################
#Create dataset of pollen for EMPD_selected and climate variable dataset
#############################################################################################################

#Deciding which kind of taxa to take
GroupID <- read.table(file = paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/postgres/scripts/tables/GroupID.tsv'), sep = '\t', header = TRUE)

##############################################################################################################
########## Should I consider also acquatic ones? 
##############################################################################################################
# acquaticgroupID <- GroupID[GroupID$higher_groupid == 'AQUA',]
# 
# p_vars <- read.table(file = paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/tab-delimited/p_vars.tsv'), sep = '\t', header = TRUE)
# 
# acquaticpollen <- p_vars[p_vars$groupid %in% acquaticgroupID$groupid,]
# Taxa_harmonized_ACER <- read.csv(file = paste0(basedrive,'/sirius/datasets/ACER_data/Taxa_harmonised/Taxa_harmonised.csv'), sep = '\t', header = TRUE)
# 
# aquatic_plants_in_acer<- Taxa_harmonized_ACER[Taxa_harmonized_ACER$ACER.revised.names %in% acquaticpollen$acc_varname,]$ACER.revised.names
# options(scipen = +999)
# 
# check_if_has_acqua <- function(foss.poll){
#   str <- deparse(substitute(foss.poll))
#   if (sum(colnames(foss.poll) %in% aquatic_plants_in_acer) >= 1){
#     print(paste0(str, ' has acquatic pollen: ', sum(colnames(foss.poll) %in% aquatic_plants_in_acer), ' acquatic taxae'))
#     print('mean value:')
#     print(colSums(foss.poll[,colnames(foss.poll) %in% aquatic_plants_in_acer])/dim(MNT_foss.poll.prc)[1])
#     no.aq <- length(colnames(foss.poll[,colnames(foss.poll) %in% aquatic_plants_in_acer]))
#     if (no.aq %% 2 == 0){xmar = no.aq/2} else {xmar = no.aq%/%2 + 1}
#     
#     pdf(paste0(basedrive,'/sirius/temp/aquatic_taxa_',str,'.pdf'), width = 7, height = (xmar/2)*7)
#     par(mfrow = c(xmar,2))
#     for (j in colnames(foss.poll[,colnames(foss.poll) %in% aquatic_plants_in_acer])){
#       plot(rownames(foss.poll),foss.poll[,j], 'l', xlab = 'ya', ylab = '%', main = paste0(j, ' for ', str, ' dataset'))
#     }
#     dev.off()
#     
#     pdf(paste0(basedrive,'/sirius/temp/aquatic_taxa_full_scale_',str,'.pdf'), width = 7, height = (xmar/2)*7)
#     par(mfrow = c(xmar,2))
#     for (j in colnames(foss.poll[,colnames(foss.poll) %in% aquatic_plants_in_acer])){
#       plot(rownames(foss.poll),foss.poll[,j], 'l', xlab = 'ya', ylab = '%', main = paste0(j, ' for ', str, ' dataset'), ylim = c(0,100))
#     }
#     dev.off()
#   }
# }
# 
# 
# check_if_has_acqua(MNT_foss.poll.prc)
# check_if_has_acqua(TUL_foss.poll.prc)
# check_if_has_acqua(LIT_foss.poll.prc)
# check_if_has_acqua(FAR_foss.poll.prc)
# check_if_has_acqua(SHL_foss.poll)
# 
# 
# ## So together with nils we decided not to consider aquatic types of taxa (note: remove them from fossil pollen detasets, redo percentages)
# 
# ## curiosity: does Cao's pollen dataset has aquatic plants? 
# sum(colnames(mod.poll) %in% acquaticpollen$acc_varname)
# sum(colnames(SHL_foss.poll) %in% acquaticpollen$acc_varname)
# ## Nope, neither SHL nor Cao's have acquaticplants in it
# 
# generaltaxa_SHL <- unique(gsub("\\..*", '', colnames(SHL_foss.poll)))
# generaltaxa_Cao <- unique(gsub("\\..*", '', colnames(mod.poll)))
# general_acquaticpollen <- gsub(" .*$", '', acquaticpollen$acc_varname)
# general_acquaticpollen <- unique(gsub("\\-.*", '', general_acquaticpollen))
# general_acquaticpollen <- unique(gsub("\\/.*", '', general_acquaticpollen))
# 
# 
# sum(generaltaxa_SHL %in% general_acquaticpollen)
# sum(generaltaxa_Cao %in% general_acquaticpollen)
# 
# generaltaxa_SHL[which(generaltaxa_SHL %in% general_acquaticpollen)]
# 
# ## this is due to a misdefinition of Cyperaceae in the p_var table => Needs for correction.
# 
# ### !!! correction
# 
# p_vars[557,]$groupid <- 'HERB'
# 
# #just drop acc_var and notes, they are useless columns
# p_vars_corrected <- p_vars[,c(1,3,4,5)]

#save(p_vars_corrected, file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/p_vars_corrected.Rdata'))

#load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/p_vars_corrected.Rdata')) #yo

# What about NAMPD?
# library(analogue)
# data(Pollen)
# 
# general_acquaticpollen_upcase <- rep('a', length(general_acquaticpollen))
# for (i in c(1:length(general_acquaticpollen))){
#   general_acquaticpollen_upcase[i] <- toupper(general_acquaticpollen[i])
# }
# colnames(Pollen)[which(colnames(Pollen) %in% general_acquaticpollen_upcase)]
### apparent the only weird taxa in NAPD, I'll leave it there is SPHAGNUM

##########################################################################################################



# Taking only the ones with "percent_values = True", i.e.: Herbs, Trsh, Vacr, Lian, aqua
# If instead I take only the perc trues also 
GroupIDselected <- GroupID[GroupID$used_in_sum== 'True',]
GroupIDselected <- droplevels(GroupIDselected)
Groupstotake <- as.vector(GroupIDselected$groupid)

EMPD <- EMPD_all_good # metatable of the sites I want to extract

sites_to_extract <- as.vector(EMPD[,1])

list_of_sites <- vector("list", length(sites_to_extract))
names(list_of_sites) <- sites_to_extract


###########################################################################################
#### Correcting for names of taxas not listed in the p_var data.frame (all commented)
###### --> result: p_var_expanded
###########################################################################################
#tutti_i_nomi <- as.vector(p_vars_corrected$acc_varname)
#tutti_i_nomi <- c( tutti_i_nomi, as.vector(p_vars_corrected$original_varname))

#nomi_errati_con_original_name_tutti_i_nomi = 745
#nomi_errati_con_acc_name_p_vars_acc_varname = 390

# '%!in%' <- function(x,y)!('%in%'(x,y))
# 
# 
# nomi_di_merda <- c()
# for (i in c(1:length(sites_to_extract))){
#   if (!file.exists(paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/samples/',sites_to_extract[i],".tsv"))){
#     print(paste0('table',sites_to_extract[i],'not found'))
#   }
#   pollentable <- read.table(file = paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/samples/',sites_to_extract[i],".tsv"), sep = '\t', header = TRUE)
#   
#   if (all(pollentable$acc_varname %in% p_vars_corrected$acc_varname )){
#     #list_of_sites[[i]] <- pollentable[which(pollentable$original_varname %in% p_vars_selected_taxa$original_varname),] #extracting only taxa we want
#   } 
#   else if (!all(pollentable$acc_varname %in% p_vars_corrected$acc_varname)){
#     nomi_di_merda <- c(nomi_di_merda, as.vector(pollentable[which(pollentable$acc_varname %!in% p_vars_corrected$acc_varname),]$acc_varname))
#     #print(paste0('error with names for site no.',i, ' ', sites_to_extract[i]))}
#   }
# }
# 
# nomi_di_merda <-unique(nomi_di_merda)
# ## nomi_di_merda == vettore degli acc_varname che non risulatno essere nella lista p_vars_corrected...
# 
# ## piano: aggiungere gli nomi_di_merda a p_var_corrected con anche la categoria a cui appartengono..
# 
# ## faccio tutto coi vettori
# groupid_dm = rep('da_cercare',53)
# 
# groupid_dm[grep('Charc', nomi_di_merda)] <- 'CHAR'
# 
# groupid_dm[grep('Agri', nomi_di_merda)] <- 'HERB'
# 
# groupid_dm[grep('Aniso', nomi_di_merda)]<- 'HERB'
# 
# groupid_dm[grep('Arneb', nomi_di_merda)]<-'HERB'
# 
# groupid_dm[grep('Azoll', nomi_di_merda)]<-'AQPT'
# 
# groupid_dm[grep('Call', nomi_di_merda)]= 'TRSH'
# 
# groupid_dm[grep('Cepha', nomi_di_merda)]<- 'TRSH' #'Cephaloceraton histrix' ---> 'Taxaceae/Cephalotaxaceae/Cupressaceae'
# 
# groupid_dm[grep('Chrozo', nomi_di_merda)] <- 'HERB' #'Chrozophora ---> 'Euphorbiaceae'
# 
# groupid_dm[grep('Conio', nomi_di_merda)] <-'FUNG'
# 
# groupid_dm[grep('Corem', nomi_di_merda)] <- 'HERB'
# 
# groupid_dm[grep('Cornus', nomi_di_merda)]<- 'TRSH'
# 
# groupid_dm[grep('Cyno', nomi_di_merda)] <- 'HERB'
# 
# groupid_dm[grep('Cyti', nomi_di_merda)] <- 'HERB'
# 
# groupid_dm[grep('Dati', nomi_di_merda)]<-'HERB'
# 
# groupid_dm[grep('Flue', nomi_di_merda)] <-'TRSH'
# 
# groupid_dm[grep('Gent', nomi_di_merda)] <-'HERB'
# 
# groupid_dm[grep('Hern', nomi_di_merda)] <- 'HERB'
# 
# groupid_dm[grep('Homo', nomi_di_merda)] <- 'HERB'
# 
# groupid_dm[grep('Lava', nomi_di_merda)]<-'HERB'
# 
# groupid_dm[grep('Lego', nomi_di_merda)] <- 'HERB'
# 
# groupid_dm[grep('Leon', nomi_di_merda)] <-'HERB'
# 
# groupid_dm[grep('Linu', nomi_di_merda)] <- 'HERB'
# 
# groupid_dm[grep('Maia', nomi_di_merda)] <- 'HERB'
# 
# groupid_dm[grep('Mineral', nomi_di_merda)] <-'NOPO'
# 
# groupid_dm[grep('Nymp', nomi_di_merda)] <- 'NOPO'
# 
# groupid_dm[grep('Parr', nomi_di_merda)]<- 'TRSH'
# 
# groupid_dm[grep('Pediastr', nomi_di_merda)]<-'CHLO'
# 
# groupid_dm[grep('Phase', nomi_di_merda)]<- 'HERB'
# 
# groupid_dm[grep('Polyg', nomi_di_merda)]<- 'HERB'
# 
# groupid_dm[grep('Puni', nomi_di_merda)]<- 'TRSH'
# 
# groupid_dm[grep('Ranun', nomi_di_merda)]<- 'HERB'
# 
# groupid_dm[grep('Rosa', nomi_di_merda)]<- 'TRSH'
# 
# groupid_dm[grep('Rota', nomi_di_merda)]<- 'NOPO'
# 
# groupid_dm[grep('Sagi', nomi_di_merda)]<- 'HERB'
# 
# groupid_dm[grep('Salv', nomi_di_merda)]<- 'HERB'
# 
# groupid_dm[grep('Scan', nomi_di_merda)]<- 'HERB'
# 
# groupid_dm[grep('Sparg', nomi_di_merda)]<- 'AQUA'
# 
# groupid_dm[grep('Spart', nomi_di_merda)]<- 'TRSH'
# 
# groupid_dm[grep('Trich', nomi_di_merda)]<- 'VACR'
# 
# groupid_dm[grep('Vitex', nomi_di_merda)]<- 'TRSH'
# 
# groupid_dm[grep('Volum', nomi_di_merda)]<- 'NOPO'
# 
# groupid_dm[grep('Zygn', nomi_di_merda)]<- 'ALGA'
# 
# nomi_dm <- data.frame(var_ = c(4729:4781), original_varname=nomi_di_merda, acc_varname=nomi_di_merda, groupid = groupid_dm)
# View(nomi_dm)
# 
# 
# p_var_expanded <- rbind(p_vars_corrected,nomi_dm)
#save(p_var_expanded, file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/p_var_expanded.Rdata'))

##############################################################################
######### Implement the right taxa and samples to put in the matrix
########################################################
load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/p_var_expanded.Rdata')) #yo

p_vars_selected_taxa <- p_var_expanded[which(p_var_expanded$groupid %in% Groupstotake),]

for (i in c(1:length(sites_to_extract))){
  if (!file.exists(paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/samples/',sites_to_extract[i],".tsv"))){
    print(paste0('table',sites_to_extract[i],'not found'))
  }
  pollentable <- read.table(file = paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/samples/',sites_to_extract[i],".tsv"), sep = '\t', header = TRUE)
  
  if (all(pollentable$acc_varname %in% p_var_expanded$acc_varname )){
    list_of_sites[[i]] <- pollentable[which(pollentable$acc_varname %in% p_vars_selected_taxa$acc_varname),] #extracting only taxa we want
  } 
  else if (!all(pollentable$acc_varname %in% p_var_expanded$acc_varname)){
    print(paste0('error with acc_varname for site no.',i, ' ', sites_to_extract[i]))
  }
}

taxa_names_unique_untouched <- sort(unique(as.vector(p_vars_selected_taxa$acc_varname)))

save(p_vars_selected_taxa, file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/p_vars_selected_taxa.Rdata'))

###########################################################################################
######## Do EMPD matrix
#########################################################################################
# EMPD_Pollen <- matrix(0L, nrow = length(list_of_sites), ncol = length(taxa_names_unique_untouched))
# EMPD_Pollen <- as.data.frame(EMPD_Pollen)
# colnames(EMPD_Pollen) <- taxa_names_unique_untouched
# rownames(EMPD_Pollen) <- sites_to_extract
# 
# sum_of_perc <- rep(0, length(sites_to_extract))
# sum_of_counts <- rep(0, length(sites_to_extract))
# for (i in c(1:length(sites_to_extract))){
#   sum_of_perc[i] <- round(sum(list_of_sites[[i]]$percentage),1)
#   sum_of_counts[i] <- round(sum(list_of_sites[[i]]$count),1)
#   
# }
# 
# ### saving the count, and then doing the % because the one given are wrong
# 
# ##### Creating the counts matrix.
# 
# for (i in c(1:length(sites_to_extract))){
#   for (j in c(1:length(list_of_sites[[i]]$acc_varname))){
#     EMPD_Pollen[as.vector(list_of_sites[[i]]$samplename[1]),as.vector(list_of_sites[[i]]$acc_varname[j])] <- EMPD_Pollen[as.vector(list_of_sites[[i]]$samplename[1]),as.vector(list_of_sites[[i]]$acc_varname[j])] + list_of_sites[[i]]$count[j]
#   }
# }
# 
# # for (i in c(1:length(sites_to_extract))){
# #   for (j in c(1:length(list_of_sites[[i]]$acc_varname))){
# #     if(!is.na(list_of_sites[[i]]$count[j])){ #some percentages are wrongly given, so I will mainly take the counts and then convert to percentages
# #     EMPD_Pollen[as.vector(list_of_sites[[i]]$samplename[1]),as.vector(list_of_sites[[i]]$acc_varname[j])] <- EMPD_Pollen[as.vector(list_of_sites[[i]]$samplename[1]),as.vector(list_of_sites[[i]]$acc_varname[j])] + list_of_sites[[i]]$count[j]
# #     } else if (is.na(list_of_sites[[i]]$count[j])){ #there are some samples where only the percentages are given
# #       EMPD_Pollen[as.vector(list_of_sites[[i]]$samplename[1]),as.vector(list_of_sites[[i]]$acc_varname[j])] <- EMPD_Pollen[as.vector(list_of_sites[[i]]$samplename[1]),as.vector(list_of_sites[[i]]$acc_varname[j])] + list_of_sites[[i]]$percentage[j]
# #     }
# #   }
# # }
# 
# ### whoever, 
# samples_with_NA_counts <- which(is.na(rowSums(EMPD_Pollen)))
# View(EMPD_Pollen[samples_with_NA_counts,])
# # For this samples only the percentages where given,
# # I will then add the percentages for then (cause in the end I will consider percentages for all of them.)
# EMPD_Pollen[samples_with_NA_counts,] <- 0
# 
# for (i in samples_with_NA_counts){
#   for (j in c(1:length(list_of_sites[[i]]$acc_varname))){
#     EMPD_Pollen[as.vector(list_of_sites[[i]]$samplename[1]),as.vector(list_of_sites[[i]]$acc_varname[j])] <- EMPD_Pollen[as.vector(list_of_sites[[i]]$samplename[1]),as.vector(list_of_sites[[i]]$acc_varname[j])] + list_of_sites[[i]]$percentage[j]
#   }
# }

###############
###### (!!!) Remove taxae with zero counts.
# if(length(which(colSums(EMPD_Pollen) == 0)) != 0){
#   EMPD_Pollen <- EMPD_Pollen[,-which(colSums(EMPD_Pollen_raw_conts) == 0)]
#   
# }


####### ALL right, I have my big EMPD table with counts/percentages
### Let's save this mid-result:
#EMPD_Pollen_raw_conts <- EMPD_Pollen
# if(colnames(EMPD_Pollen_raw_conts)[1] == "*sum"){
#   EMPD_Pollen_raw_conts <- EMPD_Pollen_raw_conts[,-1]
# }

# 
# EMPD_Pollen_raw_conts <- EMPD_Pollen
# if(colnames(EMPD_Pollen_raw_conts)[1] == "*sum"){
#   EMPD_Pollen_raw_conts <- EMPD_Pollen_raw_conts[,-1]
# }
# 

#save(EMPD_Pollen_raw_conts, file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_Pollen_raw_conts.Rdata'))


### raw_counts:

load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_Pollen_raw_conts.Rdata')) #yo!

##################################################################
### Convert to percentages
#################################################################
# znorm <- as.vector(rowSums(EMPD_Pollen_raw_conts))
# EMPD_Pollen <- (EMPD_Pollen_raw_conts/znorm)*100 # (divition is along the rows)
# sum(round(rowSums(EMPD_Pollen),0) == 100) == dim(EMPD_Pollen)[1]  #check
# EMPD_Pollen_raw_percentages <- EMPD_Pollen
# save(EMPD_Pollen_raw_percentages, file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_Pollen_raw_percentages.Rdata'))


load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_Pollen_raw_percentages.Rdata')) #yo
