#### Use Martina's harmonization
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
library("readxl")
EMPD_Martina <- read_excel(paste0(basedrive,"/sirius/datasets/From_Martina/Kopie_von_EMPD_names.xlsx"))
MNT_Martina <- read_excel(paste0(basedrive,"/sirius/datasets/From_Martina/Kopie_von_MNT_names.xlsx"))
colnames(EMPD_Martina)[3]<- "my recommendation"
'%!in%' <- function(x,y)!('%in%'(x,y))

##MNT
# Renaming the 'Potentilla type', Potentilla because in EMPD is just given as Potentilla
MNT_Martina[which(MNT_Martina$`my recommendation` == 'Potentilla type'),]$`my recommendation` <- 'Potentilla'
# Removing the column 8 and moving my reccomendation next to MappedNames
MNT_Martina <- MNT_Martina[,c("Fullnames","MappedNames","my recommendation","groupid","occ.prc","by.Genus","by.Family","by.Order")]
# Removing the row 'Herbs' I have decided to remove them from the MNT_pollen
# because they are too generic, however, I keep the percentage (i.e. now the rows doesn't sum up to 100%)
MNT_Martina<- MNT_Martina[which(MNT_Martina$Fullnames != 'Herbs'),]

##EMPD
#Renaming 'Sanguisorba minor-type', 'Sanguisorba minor' because in the MNT is just given as 'Sanguisorba minor'.
EMPD_Martina[which(EMPD_Martina$`my recommendation` == 'Sanguisorba minor-type'),]$`my recommendation`<- 'Sanguisorba minor'

#Renaming Ericacear
EMPD_Martina[which(EMPD_Martina$`my recommendation` == 'Ericaceae (Vaccinium type)'),]$`my recommendation`<- 'Ericaceae'

#Removing weird taxa
if(length(grep("\\?.*",EMPD_Martina$`my recommendation`)) >= 1){
EMPD_Martina<-EMPD_Martina[-grep("\\?.*",EMPD_Martina$`my recommendation`),]
}
#add MappedNames where my recommendation is empty

fill_recommendation <- function(harm_table){
  for (i in c(1:dim(harm_table)[1])){
    if (is.na(harm_table$`my recommendation`[i])){
      harm_table$`my recommendation`[i] <- harm_table$MappedNames[i]
    }
  }
  return(harm_table)
}

MNT_Martina <- fill_recommendation(MNT_Martina)
##Check
##MNT_Martina[MNT_Martina$MappedNames != MNT_Martina$`my recommendation`,]
EMPD_Martina <- fill_recommendation(EMPD_Martina)

length(levels(factor(EMPD_Martina$MappedNames)))#543
length(levels(factor(EMPD_Martina$`my recommendation`))) #395

length(levels(factor(MNT_Martina$MappedNames)))#88
length(levels(factor(MNT_Martina$`my recommendation`))) #89

#######################
#### Aggregating the Matrices!

aggregate<- function(pollen_raw, harm_table){
  pollen <- matrix(0, nrow = dim(pollen_raw)[1], ncol = length(unique(harm_table$`my recommendation`)))
  colnames(pollen) <- unique(harm_table$`my recommendation`)
  rownames(pollen) <- rownames(pollen_raw)
  if (!all(colnames(pollen_raw) %in% harm_table$Fullnames)){
    return(print('Error, not all taxa in the mapping table'))
  } else {
    for (raw_name in colnames(pollen_raw)){
      pvector_to_add <- pollen_raw[,raw_name]
      mapped_name <- harm_table[harm_table$Fullnames == raw_name,]$`my recommendation`
      pollen[,mapped_name] <- pollen[,mapped_name] + pvector_to_add
    }
  return(as.data.frame(pollen))
  }
}

load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_Pollen_raw_percentages.Rdata'))
load(paste0(basedrive, "/sirius/datasets/MT_fossil_data/MNT_fossil.Rdata"))
rm(MNT_foss.poll.cnt, MNT_foss.time)
###in the MNT I will consider the occurrence with at least 0.98%
#i.e. the taxa that I have sent to Martina (in the MNT_Martina$Fullnames)
## Removing those taxa!
MNT_foss.poll.prc <- MNT_foss.poll.prc[,colnames(MNT_foss.poll.prc)[which(colnames(MNT_foss.poll.prc) %in% MNT_Martina$Fullnames)]]
## Removing werid taxa from EMPD
EMPD_Pollen_raw_percentages <- EMPD_Pollen_raw_percentages[,colnames(EMPD_Pollen_raw_percentages)[which(colnames(EMPD_Pollen_raw_percentages) %in% EMPD_Martina$Fullnames)]]

MNT_prc <- aggregate(MNT_foss.poll.prc, MNT_Martina)
EMPD_prc <- aggregate(EMPD_Pollen_raw_percentages, EMPD_Martina)
EMPD_prc <- EMPD_prc[,colSums(EMPD_prc) >= 0.9]
MNT_prc <- MNT_prc[,colSums(MNT_prc)>=0.9]

save(MNT_prc, file = paste0(basedrive, "/sirius/temp/MNT_prc.RData"))
save(EMPD_prc, file = paste0(basedrive, "/sirius/temp/EMPD_prc.RData"))
#######################3
##### creating moderndata.Rdata

#load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/For_creation_of_moderndata/EMPD_prc.RData"))
#load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/For_creation_of_moderndata/MNT_prc.RData"))
# MNT_foss.time
load(paste0(basedrive, "/sirius/datasets/MT_fossil_data/MNT_fossil.Rdata"))
rm(MNT_foss.poll.cnt,MNT_foss.poll.prc)

load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_all_in_range.Rdata')) 
load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_selected_in_range.Rdata')) 
EMPD_selected_subsets <- list(in_range_for_MNT= EMPD_all_in_range$SampleName, selected_for_MNT = EMPD_selected_in_range$SampleName)
rm(EMPD_all_in_range,EMPD_selected_in_range)
load(paste0(basedrive, "/sirius/datasets/EMPD_data/EMPD_climate_meta_all.RData"))

#### Considering only sites in range for MNT
EMPD_climate_meta  <- EMPD_climate_meta[as.vector(EMPD_selected_subsets$in_range_for_MNT),]
EMPD_prc <- EMPD_prc[as.vector(EMPD_selected_subsets$in_range_for_MNT),]
EMPD_prc <- EMPD_prc[,which(colSums(EMPD_prc) != 0)]

######
### I want to have the first columns of EMPD, to be the dame as Monticchio, to be sure that is training in the same way,
# and then to have the rest of the column ordered either by variance or occurrence.
EMPD_notinmnt <- EMPD_prc[,colnames(EMPD_prc) %!in% colnames(MNT_prc)]
occ.sorted <- sort(colSums(EMPD_notinmnt), decreasing = TRUE, index.return=TRUE)
EMPD_noinm_occsorted <- EMPD_notinmnt[,occ.sorted$ix]
rm(EMPD_notinmnt, occ.sorted)      
EMPD_prc <- EMPD_prc[,c(colnames(MNT_prc),colnames(EMPD_noinm_occsorted))]
rm(EMPD_noinm_occsorted)
save(MNT_prc,MNT_foss.time,EMPD_prc,EMPD_climate_meta,EMPD_selected_subsets, file = paste0(basedrive, "/sirius/temp/MNT_moderndata.RData"))

##########
load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))





