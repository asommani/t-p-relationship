####### Main script for harmonizing EMPD pollen with ACER pollen
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'


# EMPD pollen matrix - raw first version of penrcentages
load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_Pollen_raw_percentages.Rdata'))


load(paste0(basedrive,"/sirius/datasets/MT_fossil_data/MNT_fossil.Rdata"))
#load("/Users/annarella/Dropbox/sirius/datasets/SHL_data/moderndata.Rdata")

load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_all_good.Rdata')) 
load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_all_in_range.Rdata')) 
load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_selected_in_range.Rdata')) 


## Checking how many taxae I should't care for in case of a subselection
sum(colSums(EMPD_Pollen_raw_percentages[which(rownames(EMPD_Pollen_raw_percentages) %in% EMPD_all_in_range$SampleName),]) == 0)
#44 less taxae if I subselect in the range I am interested into
sum(colSums(EMPD_Pollen_raw_percentages[which(rownames(EMPD_Pollen_raw_percentages) %in% EMPD_selected_in_range$SampleName),]) == 0)
## 201 less taxae if I also restrict the context



### creade big data.frame of the EMPD pollen names
load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/EMPD_Pollen_raw_conts.Rdata'))
load(file=paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/p_vars_selected_taxa.Rdata'))


##################################################
###### Setting up EMPD_taxa
taxae <- colnames(EMPD_Pollen_raw_percentages)
groupid <- rep("", length(taxae))
all(taxae %in% p_vars_selected_taxa$acc_varname)
index_taxa_to_be_checked <- c()

for (i in c(1:length(taxae))){
  p_vars_index <- which(p_vars_selected_taxa$acc_varname == taxae[i])
  if (length(p_vars_index) == 1){
    groupid[i] <- as.vector(p_vars_selected_taxa[p_vars_index,]$groupid)
  } else {
    if (length(levels(droplevels(p_vars_selected_taxa[p_vars_index,]$groupid))) == 1){
      groupid[i] <- levels(droplevels(p_vars_selected_taxa[p_vars_index,]$groupid))
    } else { index_taxa_to_be_checked <- c(index_taxa_to_be_checked,i) }
  }
}
View(p_vars_selected_taxa[p_vars_selected_taxa$acc_varname %in% taxae[index_taxa_to_be_checked],])
groupid[102] <- "DWAR"
groupid[133] <- "TRSH"
rm(taxae)

is_in_range <- colSums(EMPD_Pollen_raw_percentages[which(rownames(EMPD_Pollen_raw_percentages) %in% EMPD_all_in_range$SampleName),]) != 0
is_in_selection <- colSums(EMPD_Pollen_raw_percentages[which(rownames(EMPD_Pollen_raw_percentages) %in% EMPD_selected_in_range$SampleName),]) != 0

EMPD_taxae <- data.frame(taxa_acc_varname = colnames(EMPD_Pollen_raw_percentages), taxa_occurence = colSums(EMPD_Pollen_raw_conts), norm_occurrence = colSums(EMPD_Pollen_raw_percentages), groupid = groupid, is_in_range = is_in_range, is_in_selection = is_in_selection)
rownames(EMPD_taxae)<- c(1:dim(EMPD_taxae)[1])
#############################

################################
## Setting up MNT_harmoniz
####
# how to reduce taxa, and group them in...
## Do it around what you need for monticchio.
MNT_names <- colnames(MNT_foss.poll.cnt)
#View(EMPD_taxae[!EMPD_taxae$is_in_range,])


library("readxl")
ACER_harm1 <- read_excel(paste0(basedrive,"/sirius/datasets/ACER_data/harmonization_MO/taxa/harmonized_taxa_1.xlsx"))
ACER_harm2 <- read_excel(paste0(basedrive,"/sirius/datasets/ACER_data/harmonization_MO/taxa/harmonized_taxa_2.xlsx"))



'%!in%' <- function(x,y)!('%in%'(x,y))
MNT_names[which(MNT_names %!in% ACER_harm1$taxon)]
MNT_names[which(MNT_names %!in% ACER_harm2$taxon)]
#all right, names make sense.


###removing one time "Taxus" from ACER_harm1,2 that is repeated twice (doing it by hand..)

options(scipen=999)

MNT_harmoniz <- data.frame(MNT_names = sort(MNT_names), harm1= ACER_harm1[which(ACER_harm1$taxon %in% sort(MNT_names)),]$taxon_harmonized, harm2=ACER_harm2[which(ACER_harm2$taxon %in% sort(MNT_names)),]$taxon_harmonized, occurence.prc = round(colSums(MNT_foss.poll.prc[,sort(MNT_names)]),2),occurence.cnt = round(colSums(MNT_foss.poll.cnt[,sort(MNT_names)]),0))
test <- data.frame(id = c(1:length(MNT_names)), taxa_fullname = MNT_names)
test <- test[order(test$taxa_fullname),]
MNT_harmoniz$id <- test$id
MNT_harmoniz <- MNT_harmoniz[order(MNT_harmoniz$harm2),]
rownames(MNT_harmoniz) <- c(1:dim(MNT_harmoniz)[1])


write.csv(MNT_harmoniz, file= paste0(basedrive, "/sirius/temp/MNT_taxa_names.csv"))

#######################################3
###### Chosing the harmonization to use 
which(as.vector(MNT_harmoniz$harm1) != as.vector(MNT_harmoniz$harm2))
#the two harmonization differs only in Frangula/Bruckenthalia

#View(MNT_harmoniz[which(as.vector(MNT_harmoniz$MNT_names) != as.vector(MNT_harmoniz$harm2)),])
#I think I would rather use harm 2 

################ Anyway, let's focus on the harmonization of EMPD


#removing the -type
#creating column var harm

EMPD_taxae$var_harm <- sub("\\-.*", "", as.vector(EMPD_taxae$taxa_acc_varname)) 
# removing the / (unclear ones)
EMPD_taxae$var_harm <- sub("\\/.*", "",as.vector(EMPD_taxae$var_harm))
EMPD_taxae <- EMPD_taxae[,c(1,7,c(2:6))]
library(stringr)
levels(EMPD_taxae$var_harm) <- c(levels(EMPD_taxae$var_harm),str_remove(as.vector(EMPD_taxae$var_harm[c(170:172,578)]), 'cf. '))
str_remove(as.vector(EMPD_taxae$var_harm[c(170:172,578)]), 'cf. ')
EMPD_taxae$var_harm[c(170:172,578)] <- str_remove(as.vector(EMPD_taxae$var_harm[c(170:172,578)]), 'cf. ')

EMPD_taxae$var_harm <- sub("\\ .*","", as.vector(EMPD_taxae$var_harm))
EMPD_taxae$var_harm <- sub("\\ .*","", as.vector(EMPD_taxae$var_harm))
EMPD_taxae$harm_for_MNT <- EMPD_taxae$var_harm
EMPD_taxae <- EMPD_taxae[,c("taxa_acc_varname", "var_harm" , "harm_for_MNT" ,"groupid"   , "taxa_occurence"  , "norm_occurrence" , "is_in_range" , "is_in_selection" )]

######################################
### Deciding weather to distinguish for cenaturea types.. . 
## All commented part, compressed
######################################
# plot(rownames(MNT_foss.poll.prc),MNT_foss.poll.prc[,"Centaurea nigra type"], 'l', col='brown')
# lines(rownames(MNT_foss.poll.prc),MNT_foss.poll.prc[,"Centaurea cyanus type"], 'l', col='blue')
# 
# 
# plot(rownames(MNT_foss.poll.prc),MNT_foss.poll.cnt[,"Centaurea nigra type"], 'l', col='brown')
# lines(rownames(MNT_foss.poll.prc),MNT_foss.poll.cnt[,"Centaurea cyanus type"], 'l', col='blue')
# 
# cor(MNT_foss.poll.cnt[,"Centaurea nigra type"],MNT_foss.poll.cnt[,"Centaurea cyanus type"])
# cor(MNT_foss.poll.prc[,"Centaurea nigra type"],MNT_foss.poll.prc[,"Centaurea cyanus type"])


# taxa_sub <- EMPD_Pollen_raw_percentages[which(rowSums(EMPD_Pollen_raw_percentages[,c(100:106)]) !=0),c(100:106)]
# 
# 
# rownames(EMPD_all_good) <- EMPD_all_good$SampleName
# 
# taxa = 1#Betula
# xtax1 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Longitude
# ytax1 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Latitude
# ztax1 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Elevation
# 
# 
# taxa = 3 #Betula nana
# xtax2 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Longitude
# ytax2 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Latitude
# ztax2 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Elevation
# 
# taxa =7 #Betulaceae
# xtax3 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Longitude
# ytax3 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Latitude
# ztax3 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Elevation
# 
# 
# library(maps)
# 
# 
quartz()
map(xlim = c(-30,180), ylim=c(24,83), interior = FALSE)
points(xtax1,ytax1,cex=0.5, col = 'blue')
points(xtax2,ytax2,cex=0.5, col = 'red')
legend('bottomright', legend = c('Betula undiff.','Betula nana'), col = c('Blue','Red'), pch = 1, bty='n' )
quartz.save(paste0(basedrive, "/sirius/temp/Plots/Betula.undiff-Bedula.nana.pdf"), type = 'pdf')
save(xtax1,ytax1,xtax2,ytax2,file = paste0(basedrive, "/sirius/temp/Plots/Betula.undiff-Bedula.nana.Rdata"))
#saving plot data... an useful habit I should think about developing
# 
# 
# #points(xtax3,ytax3,cex=0.5, col = 'gray')
# 
# 
# 
# ####################
# 
# # check for Alnus
# taxa_sub <- EMPD_Pollen_raw_percentages[which(rowSums(EMPD_Pollen_raw_percentages[,c(31:33)]) !=0),c(31:33)]
# 
# 
# rownames(EMPD_all_good) <- EMPD_all_good$SampleName
# 
# taxa = 1 #Alnus
# xtax1 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Longitude
# ytax1 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Latitude
# ztax1 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Elevation
# 
# 
# taxa = 2 #Alnus glutinosa
# xtax2 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Longitude
# ytax2 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Latitude
# ztax2 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Elevation
# 
# taxa =3 #Alnus viridis
# xtax3 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Longitude
# ytax3 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Latitude
# ztax3 <- EMPD_all_good[as.vector(rownames(taxa_sub[taxa_sub[taxa]!=0,])),]$Elevation
# 
# 
# 
# quartz()
# map(xlim = c(-30,180), ylim=c(24,83), interior = FALSE)
# points(xtax1,ytax1,cex=0.5, col = 'blue')
# points(xtax2,ytax2,cex=0.5, col = 'red')
# points(xtax3,ytax3,cex=0.5, col = 'green')

############################################################

# So decided to use harm2 for ACER & to use the short names of the taxae for EMPD




MNT_harmoniz <- MNT_harmoniz[,-which(colnames(MNT_harmoniz)== 'harm1')]
MNT_harmoniz$harm_for_EMPD <- MNT_harmoniz$harm2
MNT_harmoniz <- MNT_harmoniz[,c(5,1,2,6,4,3)]


View(MNT_harmoniz[as.vector(MNT_harmoniz$harm2) %!in% as.vector(EMPD_taxae$var_harm),])

# Correcting singularly the types that aren't represented in the ACER names:

# correctin the acer in more general names:
as.vector(MNT_harmoniz[as.vector(MNT_harmoniz$harm2) %!in% as.vector(EMPD_taxae$var_harm),]$harm2)
# "Anthemis"    "Cornaceae"    "Ericaceae"    "Fumana"       "Galium"       "Menyanthes"  
# "Polypodiales" "Scilla"       "Serratula"    "Sphagnum"


Polypodiales_order <- c('Woodsia','Woodsia mollis','Thelypteris','Sphaerostephanos','Pteris','Pteridium','Polystichum','Polypodium','Phegopteris','Matteuccia','Gymnocarpium','Dryopteris','Davallia','Cystopteris','Cryptogramma','Cheilanthes','Blechnum','Athyrium','Asplenium','Anogramma','Adiantum') 


#### correcting MNT names into more general ones rapresented in EMPD
# & for most frequently occurring MNT taxa!

levels(MNT_harmoniz$harm_for_EMPD) <- c(levels(MNT_harmoniz$harm_for_EMPD),'Fabaceae','Asteraceae subf. Cichorioideae','Matricaria','Rubiaceae','Bryophyte','Polypodiales','Cistaceae','Scilloideae','Asteraceae','Anthemideae')

MNT_harmoniz[MNT_harmoniz$harm2 == "Anthemis",]$harm_for_EMPD <- 'Anthemideae'
#MNT_harmoniz[MNT_harmoniz$harm2 == "Bryophyta",]$harm_for_EMPD <- 'Bryophyte'
MNT_harmoniz[MNT_harmoniz$harm2 == "Galium",]$harm_for_EMPD <- 'Rubiaceae'
MNT_harmoniz[MNT_harmoniz$harm2 %in% Polypodiales_order,]$harm_for_EMPD <- 'Polypodiales'
MNT_harmoniz[MNT_harmoniz$harm2 == "Scilla",]$harm_for_EMPD <-'Scilloideae'
MNT_harmoniz[MNT_harmoniz$harm2 == "Serratula",]$harm_for_EMPD <-'Asteraceae'
MNT_harmoniz[MNT_harmoniz$harm2 == "Leguminosae",]$harm_for_EMPD <- 'Fabaceae'
MNT_harmoniz[MNT_harmoniz$harm2 %in% c('Potentilla','Sanguisorba','Rosaceae','Filipendula','Prunus','Rosa','Rubus','Dryas','Sorbus'),]$harm_for_EMPD <- 'Rosaceae'
MNT_harmoniz[MNT_harmoniz$harm2 %in% c('Androsace','Primula','Lysimachia','Anagallis'),]$harm_for_EMPD <- 'Primulaceae'
MNT_harmoniz[MNT_harmoniz$MNT_names =='Asteraceae (Liguliflorae)',]$harm_for_EMPD <- 'Asteraceae subf. Cichorioideae'

write.csv(MNT_harmoniz, file= paste0(basedrive, "/sirius/temp/MNT_taxa_names_all_taxa.csv"))


### correctung EMPD into more general ones, as given in MNT

levels(EMPD_taxae$harm_for_MNT) <- c(levels(EMPD_taxae$harm_for_MNT), "Cornaceae","Rubiaceae",'Polypodiales',"Ericaceae",'Scilloideae','Cardamine')

EMPD_taxae[EMPD_taxae$var_harm == "Cornus",]$harm_for_MNT <- "Cornaceae" # Cornaceae is the family that contains the genera of "Cornus" and "Alangium" # no Alangium taxa in EMPD
EMPD_taxae[grep('Galium',EMPD_taxae$var_harm),]$harm_for_MNT <- "Rubiaceae"
EMPD_taxae[EMPD_taxae$var_harm %in% c('Erica','Calluna','Vaccinium'),]$harm_for_MNT <- "Ericaceae"
EMPD_taxae[EMPD_taxae$var_harm %in% Polypodiales_order,]$harm_for_MNT <- 'Polypodiales'
EMPD_taxae[EMPD_taxae$var_harm == "Ornithogalum",]$harm_for_MNT <-'Scilloideae'
EMPD_taxae[EMPD_taxae$var_harm == "Matricaria",]$harm_for_MNT <- 'Anthemideae'
EMPD_taxae[EMPD_taxae$var_harm %in% c('Lotus','Trifolium','Astragalus','Onobrychis','Vicia','Lathyrus'),]$harm_for_MNT <- 'Fabaceae'
EMPD_taxae[EMPD_taxae$var_harm %in% c('Potentilla','Sanguisorba','Rosaceae','Filipendula','Prunus','Rosa','Rubus','Dryas','Sorbus'),]$harm_for_MNT <- 'Rosaceae'
EMPD_taxae[EMPD_taxae$var_harm %in%  c('Androsace','Primula','Lysimachia','Anagallis'),]$harm_for_MNT <- 'Primulaceae'
EMPD_taxae[EMPD_taxae$taxa_acc_varname == 'Asteraceae subf. Carduoideae',]$harm_for_MNT <- 'Cirsium'
EMPD_taxae[EMPD_taxae$var_harm %in% c('Phyteuma','Campanula','Jasione'),]$harm_for_MNT <- 'Campanulaceae'

EMPD_taxae[EMPD_taxae$var_harm == "Juniperus",]$harm_for_MNT <- 'Cupressaceae'
EMPD_taxae[EMPD_taxae$var_harm %in% c('Pimpinella','Heracleum','Eryngium','Torilis','Bupleurum'),]$harm_for_MNT <- 'Apiaceae'

EMPD_taxae[EMPD_taxae$taxa_acc_varname == 'Asteraceae subf. Cichorioideae',]$harm_for_MNT <- 'Asteraceae subf. Cichorioideae'

EMPD_taxae[EMPD_taxae$var_harm %in% c("Herniaria",'Stellaria','Cerastium','Spergula','Gypsophila'),]$harm_for_MNT <- 'Caryophyllaceae'
EMPD_taxae[EMPD_taxae$var_harm %in% c('Cardamine','Hornungia'),]$harm_for_MNT <- 'Brassicaceae'
EMPD_taxae[EMPD_taxae$var_harm %in% c('Chelidonium','Papaver'),]$harm_for_MNT <- 'Papaveraceae'

write.csv(EMPD_taxae, file= paste0(basedrive, "/sirius/temp/EMPD_taxa_names_all_taxa.csv"))


################################################
# taxa not that are in MNT but I haven't found in EMPD, not even their family:
# Menyanthes
# Sphagnum
# Potamogeton # acquatic plant, to be removed (!!!!)
##################################################




########################  Should I do a big group with Asteraceae (non artemisia)?
# 
# ### I don't think so:  No the EMPD is specified enough I think
# ## But let's ask..
# ## c('Liguliflorae','Echinops type','Xanthium type','Saussurea type','Cirsium type','Anthemis type','Aster type','Tubuliflorae','Scabiosa','Centaurea scabiosa type','Centaurea jacea type','Centaurea nigra type')
# ## ^ are all taxa that are part of the family Asteraceae
# View(EMPD_taxae[EMPD_taxae$var_harm %in% c('Liguliflorae','Echinops','Xanthium','Saussurea','Cirsium','Anthemis','Aster','Tubuliflorae','Scabiosa','Centaurea','Matricaria','Asteraceae'),])
# View(MNT_harmoniz[MNT_harmoniz$harm2 %in% c('Liguliflorae','Echinops','Xanthium','Saussurea','Cirsium','Anthemis','Aster','Tubuliflorae','Scabiosa','Centaurea','Asteraceae'),])

### I don't know weather I should just do a big general Artemisia --> Ask (!!!)
#### Should I remove Bryophyte? They do spores not pollen. --> Ask  (!!!)

##############################
# EMPD_taxae <- read.csv(paste0(basedrive, "/sirius/temp/EMPD_taxa_names_all_taxa.csv"),header=TRUE)
# EMPD_taxae <- EMPD_taxae[,-1]
# MNT_harmoniz <- read.csv(paste0(basedrive, "/sirius/temp/MNT_taxa_names_all_taxa.csv"),header=TRUE)
# MNT_harmoniz <- MNT_harmoniz[,-1]
save(EMPD_taxae, MNT_harmoniz, file = paste0(basedrive, "/sirius/temp/EMPD_MNT_harmonization.RData"))
load(file = paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/For_creating_moderndata/EMPD_MNT_harmonization.RData"))

sub_MNT_harmoniz <- MNT_harmoniz[,c(1,4,6,5)]
sub_MNT_harmoniz <- droplevels(sub_MNT_harmoniz)

length(sub_MNT_harmoniz$harm_for_EMPD)
length(unique(sub_MNT_harmoniz$harm_for_EMPD))

occ.prc <- aggregate(sub_MNT_harmoniz$occurence.prc, by=list(Category=sub_MNT_harmoniz$harm_for_EMPD), FUN=sum)
occ.cnt <- aggregate(sub_MNT_harmoniz$occurence.cnt, by=list(Category=sub_MNT_harmoniz$harm_for_EMPD), FUN=sum)

MNT_names_to_send <- data.frame(Mapped_names = occ.prc$Category, occurrence.prc = occ.prc$x, occurence.cnt = occ.cnt$x)

MNT_names_to_send <- MNT_names_to_send[which(MNT_names_to_send$occurrence.prc >= 0.98),]

Taxa_to_remove <- occ.cnt[occ.cnt$Category %!in% MNT_names_to_send$Mapped_names,]$Category

Removed_MNT <- MNT_harmoniz[MNT_harmoniz$harm_for_EMPD %in% Taxa_to_remove,]

sub_MNT_harmoniz <- MNT_harmoniz[MNT_harmoniz$harm_for_EMPD %!in% Taxa_to_remove,c(1,2,4,5,6)]


EMPD_taxae[EMPD_taxae$groupid == 'UPHE',]$groupid <- 'HERB'
EMPD_taxae[EMPD_taxae$groupid %in% c('BRYO','MOSS','UPBR'),]$groupid <- 'VACR'
EMPD_taxae[EMPD_taxae$groupid == 'DWAR',]$groupid <- 'TRSH'

######## assing the groupid
taxae <- as.vector(sub_MNT_harmoniz$harm_for_EMPD)
groupid <- rep("", length(taxae))
all(taxae %in% EMPD_taxae$harm_for_MNT)
index_taxa_to_be_checked <- c()

for (i in c(1:length(taxae))){
  empd_index <- which(EMPD_taxae$harm_for_MNT == taxae[i])
  if (length(empd_index) == 1){
    groupid[i] <- as.vector(EMPD_taxae[empd_index,]$groupid)
  } else {
    if (length(levels(droplevels(EMPD_taxae[empd_index,]$groupid))) == 1){
      groupid[i] <- levels(droplevels(EMPD_taxae[empd_index,]$groupid))
    } else { index_taxa_to_be_checked <- c(index_taxa_to_be_checked,i) }
  }
}
#View(EMPD_taxae[EMPD_taxae$harm_for_MNT %in% taxae[index_taxa_to_be_checked],])
#View(sub_MNT_harmoniz[sub_MNT_harmoniz$harm_for_EMPD %in% taxae[index_taxa_to_be_checked],])
groupid[index_taxa_to_be_checked]<- c('TRSH','HERB','HERB','TRSH','TRSH','TRSH','HERB','HERB','TRSH')

sub_MNT_harmoniz$groupid <- groupid
sub_MNT_harmoniz <- sub_MNT_harmoniz[,c("id", "MNT_names", "harm_for_EMPD","groupid", "occurence.cnt", "occurence.prc")]

sub_EMPD_taxae <-  EMPD_taxae  #Decided to send martina all the Taxa #EMPD_taxae[EMPD_taxae$is_in_range,]
sub_EMPD_taxae <- sub_EMPD_taxae[,c("taxa_acc_varname", "harm_for_MNT","groupid","taxa_occurence","norm_occurrence","is_in_selection") ]

#View(sub_EMPD_taxae[sub_EMPD_taxae$harm_for_MNT %!in% sub_MNT_harmoniz$harm_for_EMPD, ])

#View(sub_MNT_harmoniz[grep('ceae', sub_MNT_harmoniz$harm_for_EMPD),])

Harm.name.is.Family <- rep(FALSE,dim(sub_MNT_harmoniz)[1])
Harm.name.is.Family[grep('ceae', sub_MNT_harmoniz$harm_for_EMPD)] <- TRUE
#I have this families...
# dont know wether I have grouped all the taxa in the EMPD in the right family...

Harm.name.is.Order <- rep(FALSE,dim(sub_MNT_harmoniz)[1])
Harm.name.is.Order[grep('Polypodiales', sub_MNT_harmoniz$harm_for_EMPD)] <- TRUE
Harm.name.is.Genus <- !(Harm.name.is.Family | Harm.name.is.Order)
#Harm.name.is.Genus[which(sub_MNT_harmoniz$harm_for_EMPD =='Bryophyte')]<- FALSE

sub_MNT_harmoniz$by.Genus <- Harm.name.is.Genus
sub_MNT_harmoniz$by.Family <- Harm.name.is.Family
sub_MNT_harmoniz$by.Order <- Harm.name.is.Order

sub_EMPD_taxae$mapped.to.MNT <- sub_EMPD_taxae$harm_for_MNT %in% sub_MNT_harmoniz$harm_for_EMPD

sub_MNT_harmoniz <- sub_MNT_harmoniz[sub_MNT_harmoniz$MNT_names != 'Herbs',]

save(sub_MNT_harmoniz,sub_EMPD_taxae, file = paste0(basedrive, "/sirius/temp/sub_MNT-EMPD_harmonization.RData"))
load(paste0(basedrive, "/sirius/temp/sub_MNT-EMPD_harmonization.RData"))

###### Betula != Betula nana !!
load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/For_creating_moderndata/sub_MNT-EMPD_harmonization.RData"))

sub_EMPD_taxae[sub_EMPD_taxae$taxa_acc_varname == 'Betula nana-type',]$harm_for_MNT <- 'Betula nana'
save(sub_MNT_harmoniz,sub_EMPD_taxae, file = paste0(basedrive, "/sirius/temp/sub_MNT-EMPD_harmonization.RData"))

