#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
library(corrplot)

source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))
source(paste0(basedrive,'/sirius/src/functions/randomtf.R'))

load(paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/SHL_moderndata.RData"))

climate_variables <-  c("Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")

corrcol <- rev((colorRampPalette(c("#67001F", "#B2182B", "#D6604D", "#F4A582",
                                   "#FDDBC7", "#FFFFFF", "#D1E5F0", "#92C5DE",
                                   "#4393C3", "#2166AC", "#053061")))(200))
colscorrslab <- c("black","blue")


###### Specific for each dataset:
mc <- CAO_climate
mp <- CAO_prc
fcoord <-coord_SHL 
fp <- SHL_prc
site <-'SHL'
################
# 0. determine the reconstruction distances range!
# from source(paste0(basedrive,'/sirius/src/functions/even_spacing_of_samples.R'))
# # from source(paste0(basedrive,'/sirius/src/functions/analogs.R'))

dists<-?

  
  
  
  
  
  
  
  
# 1. Perform randomTF
  # from source(paste0(basedrive,'/sirius/src/functions/randomtf.R'))

listofrandtfperdistances <- rantf_on_single_site(fp=fp,mp=mp,mclim=mc,coords = fcoord,datadir = paste0(basedrive,'/data/Processed_data/Var_select/randtf'),site = site,
                     distances = dists, return.out=T)
save(listofrandtfperdistances,file = paste0(basedrive,'/data/Processed_data/Var_select/randtf/', site,"_randomTF_MIS2-4.Rdata"))
plot_rantf_on_single_site(listofrandtfperdistances,plotname=paste0(basedrive,'/plots/randomtf/',site,'_randomTF_MIS2-4.pdf'))

#1. spermman correlation
mdata <- space_restriction_on_mp_and_mc(mp= mp,mc=mc, fcoord  = fcoord, abovelat = 25)

cors_matrx <- cor(mdata$mc[, climate_variables],mdata$mc[, climate_variables])


corrplot(cors_matrx,mar=c(1,0,2,0),
         title=paste0(""),col= corrcol, tl.col = colscorrslab)

abs(cors_matrx)<0.7
