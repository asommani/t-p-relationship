# curiosity_sig_var_conds_corrs_analysis

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"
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
# Ts <-  c("Tann","Tdjf","Tjja","Tmam","Tson","MTWA","MTCO","MTWT","MTDR")
# Ps <-  c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")
mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
miny = mis_transitions[2];maxy = mis_transitions[5]


firstlist <- list(c('MI','Pson'),c('Pjja'),c('Tdjf'),c('MI'),c('Tdjf'))
names(firstlist) <- sites

#SHL

for (s in sites){

for (f in firstlist[[s]]){
firstvar <- f
load(file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_conds/",s,'_',firstvar,'_sig_sig_variables_when_conditioned_randomTF_MIS2-4.Rdata'))
secondchoise <- names(sig.cond)
print(s);print(firstvar);print(secondchoise)
fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
fcoord <- foss.meta[[s]]$coord
mp <- modern.poll.db[[s]]
mc <- modern.clim.db[[s]]
dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=500)*1000
if (s=='TUL'){
  dists <-c(2000,2500)*1000
}

corrs_array <- array(dim=c(length(firstvar),length(secondchoise),length(dists)), dimnames= list(firstvar,secondchoise,dists*0.001))
for (d in seq(length(dists))){
  mdata <- space_restriction_on_mp_and_mc(mp= mp,mc=mc, fcoord  = fcoord, abovelat = 25, dist = dists[d]*0.001 )
  corrs_array[,,d] <- cor(mdata$mc[, firstvar],mdata$mc[, secondchoise],method='spearman')
}
corrs_mean <- apply(corrs_array, c(1,2), mean)
names(corrs_mean) <-  secondchoise
print('cors:')
print(corrs_mean)
secondchoise_def <-names(corrs_mean)[which(abs(corrs_mean) < 0.7)]
if (length(secondchoise_def)==0){
  print('no cor free sig second vars')}else{
print(paste0('con sig variables with few correlation:', secondchoise_def))}


##### see what append with pearson:
print('pearson')  
corrs_array <- array(dim=c(length(firstvar),length(secondchoise),length(dists)), dimnames= list(firstvar,secondchoise,dists*0.001))
for (d in seq(length(dists))){
  mdata <- space_restriction_on_mp_and_mc(mp= mp,mc=mc, fcoord  = fcoord, abovelat = 25, dist = dists[d]*0.001 )
  corrs_array[,,d] <- cor(mdata$mc[, firstvar],mdata$mc[, secondchoise],method='pearson')
}
corrs_mean <- apply(corrs_array, c(1,2), mean)
names(corrs_mean) <-  secondchoise
print('cors:')
print(corrs_mean)
secondchoise_def <-names(corrs_mean)[which(abs(corrs_mean) < 0.7)]
if (length(secondchoise_def)==0){
  print('no cor free sig second vars')} else{
  print(paste0('con sig variables with few correlation:', secondchoise_def))}




}#f
  
}#s

