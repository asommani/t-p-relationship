#######
# range determination by best variable significance?
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
library(corrplot)
library(geosphere)
library(palaeoSig)
require(vegan)
require(rioja)
library(scales)
library(ggfortify)
library(gridExtra)
source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))
source(paste0(basedrive,'/sirius/src/functions/randomtf.R'))

#import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))

climate_variables <-  c("MI","Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")
Ts <-  c("Tann","Tdjf","Tjja","Tmam","Tson","MTWA","MTCO","MTWT","MTDR")
Ps <-  c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")
auto <- F
mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
miny = mis_transitions[2];maxy = mis_transitions[5]


########
##### Make sure all of the sites have their randomtf done
# looping
for (s in sites){
  print(s)
  fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
  fcoord <- foss.meta[[s]]$coord
  mp <- modern.poll.db[[s]]
  mc <- modern.clim.db[[s]]
  dists <- seq(1500,4000, by=500)*1000
  
  if (file.exists(paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_randomTF_MIS2-4.Rdata"))){
    load(file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_randomTF_MIS2-4.Rdata")) 
  } else { 
    # take some time... 
    listofrandtfperdistances <- rantf_on_single_site(fp=fp,mp=mp,mclim=mc,coords = fcoord,datadir = paste0(basedrive,'/data/Processed_data/Var_select/randtf'),site = s,
                                                     distances = dists, envs = climate_variables)
    save(listofrandtfperdistances,file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_randomTF_MIS2-4.Rdata"))
    plot_rantf_on_single_site(listofrandtfperdistances,plotname=paste0(basedrive,'/sirius/plots/randomtf/',s,'_randomTF_MIS2-4.pdf'),envs = climate_variables)
  }
}
