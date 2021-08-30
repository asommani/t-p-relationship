### Determine ranges for fossil datasets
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
Ts <-  c("Tann","Tdjf","Tjja","Tmam","Tson","MTWA","MTCO","MTWT","MTDR")
Ps <-  c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")
auto <- F
mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
miny = mis_transitions[2];maxy = mis_transitions[5]


########
##### Done in: /src/determine_training_range/by_var_sig.R
# # looping
# for (s in sites){
#   print(s)
# fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
# fcoord <- foss.meta[[s]]$coord
# mp <- modern.poll.db[[s]]
# mc <- modern.clim.db[[s]]
# dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=500)*1000
# 
# if (file.exists(paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_randomTF_MIS2-4.Rdata"))){
#   load(file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_randomTF_MIS2-4.Rdata")) 
# } else { 
#   # take some time... 
#   listofrandtfperdistances <- rantf_on_single_site(fp=fp,mp=mp,mclim=mc,coords = fcoord,datadir = paste0(basedrive,'/data/Processed_data/Var_select/randtf'),site = s,
#                                                    distances = dists, envs = climate_variables)
#   save(listofrandtfperdistances,file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_randomTF_MIS2-4.Rdata"))
#   plot_rantf_on_single_site(listofrandtfperdistances,plotname=paste0(basedrive,'/sirius/plots/randomtf/',s,'_randomTF_MIS2-4.pdf'),envs = climate_variables)
# }
# }


########### site to analize:
for (s in sites){

fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
fcoord <- foss.meta[[s]]$coord
mp <- modern.poll.db[[s]]
mc <- modern.clim.db[[s]]
dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=500)*1000
if (s=='TUL'){
  #dists <- c(2000,2500)*1000
  dists <- c(2000,2300)*1000
  
}
## load the randtf check
## done from the script /determine_training_range/by_var_signif.R
load(file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_randomTF_MIS2-4.Rdata")) 
grab_right <- as.character(round(dists*0.001,0))

if (s != 'TUL'){
listofrandtfperdistances <- listofrandtfperdistances[grab_right]
} else { 
  if (file.exists(paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_randomTF_2300.Rdata"))){
    load(file=paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_randomTF_2300.Rdata"))
  } else{
    source(paste0(basedrive,'/sirius/src/functions/randomtf.R'))
    
    print(s)
  extratul <- rantf_on_single_site(fp=fp,mp=mp,mclim=mc,coords = fcoord,site = s,
                                                     distances = dists[2], envs = climate_variables)
  save(extratul,file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_randomTF_2300.Rdata"))
  } # 2300 missing
  listofrandtfperdistances<- list(listofrandtfperdistances[[grab_right[1]]],extratul[[1]])
  names(listofrandtfperdistances) <- grab_right
  } #if is TUL
# take best performing one!
envs <- names(listofrandtfperdistances[[1]]$WA$sig)
ndist <- length(names(listofrandtfperdistances))
trainedmodels <- c(paste0(rep(names(listofrandtfperdistances), each=2),'_',c("WA","WAPLS")), paste0(names(listofrandtfperdistances)[ndist],'_MAT'))
#  paste0(rep(names(listofrandtfperdistances), each=length(names(listofrandtfperdistances[[1]]))),'_',names(listofrandtfperdistances[[1]]))

randtf.sigs <- array( dim = c(length(trainedmodels) ,length(envs)), dimnames = list(trainedmodels,envs))

i = 1
for (d in names(listofrandtfperdistances)){
  for (m in c("WA","WAPLS")){
    randtf.sigs[i,envs] <- listofrandtfperdistances[[d]][[m]]$sig
    i <- i+1
  }
}
randtf.sigs[i,envs] <- listofrandtfperdistances[[ndist]][['MAT']]$sig
vars.signif <- apply(randtf.sigs, 2, weighted.mean, w= c(rep(1,dim(randtf.sigs)[1]-1),length(dists)))
print(sort(vars.signif))

tot.signif <- colSums(randtf.sigs[-length(trainedmodels),]<0.05)+(randtf.sigs[length(trainedmodels),]<0.05)*length(dists)
print(tot.signif)

that.are.significant <- sort(vars.signif[names(which(tot.signif>floor(3*length(dists)/2)))])
print(that.are.significant)

####################
#vars.signif1 <- colMeans(randtf.sigs)
if (length(that.are.significant)==0){print('no significant variables')} else{
  if (names(which.min(that.are.significant)) == "MI"){
    print("Moisture index most significant variable!")
    MImost_significant <- T
    firstvar <- names(sort(that.are.significant))[2]
    print(paste0("taking ",firstvar," as most significan variable other than MI") )
    firstthreesig <- names(sort(that.are.significant))[1:3]
    
  } else{
  ##!!!!!
    MImost_significant <- F
  firstvar <- names(which.min(that.are.significant))
  print(paste0('Most significant fist variable: ', firstvar))
  firstthreesig <- names(sort(that.are.significant))[1:3]
  ###
  }
}
print(firstvar)
print(firstthreesig)

if (firstvar %in% Ts){
  secondchoise <- c(Ps )
} else {secondchoise <- c(Ts)}
print(secondchoise)

relaxed.tot.signif <- colSums(randtf.sigs[-length(trainedmodels),]<0.1)+(randtf.sigs[length(trainedmodels),]<0.1)*length(dists)
relaxed.that.are.significant <- sort(vars.signif[names(which(relaxed.tot.signif> floor(3*length(dists)/2)))])
relaxed.that.are.significant

if (length( which(secondchoise %in% names(relaxed.that.are.significant)) )==0){
  print('no significant second variable can be reconstructed')
  secondvar_exists <- F
} else {secondchoise <- secondchoise[which(secondchoise %in% names(relaxed.that.are.significant))]
secondvar_exists <- T
}
print(secondvar_exists)

outputvars <- list(MImost_significant,firstvar,secondvar_exists,firstthreesig, vars.signif,randtf.sigs,that.are.significant,relaxed.that.are.significant)
names(outputvars) <- c('MImost_significant','firstvar','secondvar_exists','firstthreesig','vars.signif','randtf.sigs','that.are.significant','relaxed.that.are.significant')
saveRDS(outputvars, file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/selection_outs/', s,"_first_var_sel_outs_MIS2-4.Rdata"))


if (secondvar_exists){
############### 2. spermman correlation
corrs_array <- array(dim=c(length(firstvar),length(secondchoise),length(dists)), dimnames= list(firstvar,secondchoise,dists*0.001))
for (d in seq(length(dists))){
  mdata <- space_restriction_on_mp_and_mc(mp= mp,mc=mc, fcoord  = fcoord, abovelat = 25, dist = dists[d]*0.001 )
  corrs_array[,,d] <- cor(mdata$mc[, firstvar],mdata$mc[, secondchoise],method='spearman')
}
corrs_mean <- apply(corrs_array, c(1,2), mean)
names(corrs_mean) <-  secondchoise
secondchoise <-names(corrs_mean)[which(abs(corrs_mean) < 0.7)]
print(secondchoise)
if (length(secondchoise)==0){
 print('no small correlation second variables') 
} else {
########################## 3. Cond. out

if (file.exists( paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_conds/",s,"_cond_definitive_randomTF_MIS2-4.Rdata"))){
  load( paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_conds/",s,"_cond_definitive_randomTF_MIS2-4.Rdata"))
} else {
  print('training condi. rand tf')
  trainedmodels <- c(paste0(rep(dists*0.001, each=2),'_',c("WA","WAPLS")), paste0(max(dists)*0.001,'_MAT'))
  thedistances <- c(rep(dists, each=2),max(dists))
  rand_conditioned_array <- array( dim = c(length(trainedmodels) ,length(secondchoise)), dimnames = list(trainedmodels,secondchoise))
  plist <- rep(list(NA),length(trainedmodels))
  names(plist) <- trainedmodels
  print('sarting loop')
  onlyseconds <- T
  for (t in seq(length(trainedmodels))){
    train <- trainedmodels[t]
    thedi <- thedistances[t]
    print(train);print(thedi)
    save.image(paste0(basedrive,'/sirius/temp/conditioning.Rdata'))
    
    ### doing it with a bash script in loop because the randomtf partializing function is crap and fills the memory of R with a lot of
    ### hidden object (~5 GB per run) that cannot be directly cleaned from R, and are only ereased when R is closed
    
    system('bash /stacywork/sirius/src/variable_selection/randcom_memory.sh')
    load(paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_conds/",s,"_cond_randomTF_MIS2-4.Rdata"))
  }
  
  save(rand_conditioned_array,plist, file= paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_conds/",s,"_cond_definitive_randomTF_MIS2-4.Rdata"))
  
  plotorder <- c(c(1:length(dists)*2-1),c(1:length(dists))*2,length(trainedmodels))
  if (s %in% c('TUL','FAR','LIT')){plotorder <- plotorder[-length(plotorder)]}
  pdf(paste0(basedrive,'/sirius/plots/randomtf/',s,'_',firstvar,'_conditioned_randomTF_MIS2-4.pdf'),bg= "transparent", width = 6.66667*length(dists), height = 12, onefile = TRUE)
  do.call(grid.arrange, c(plist[plotorder],ncol=length(dists), top="Modern sample size",left="Transfer function"))
  dev.off()
}

'%!in%' <- function(x,y)!('%in%'(x,y))

if (s %!in% c('TUL','FAR','LIT')){
  tot.signif.cond <- colSums(rand_conditioned_array[-length(trainedmodels),]<0.05)+(rand_conditioned_array[length(trainedmodels),]<0.05)*length(dists)
  
} else { tot.signif.cond <- colSums(rand_conditioned_array<0.05)}

if (s %in% c('TUL','FAR','LIT')){
  sig.cond <-  colSums(rand_conditioned_array[,which(tot.signif.cond>= floor(dim(rand_conditioned_array)[1]/2))])
} else{
  sig.cond <- colSums(rand_conditioned_array[,which(tot.signif.cond>= floor(3*length(dists)/2))])
}
print(sig.cond)

# rand_conditioned_array[-5,] ->Tularr
# tot.signif.cond <- colSums(Tularr <0.05)
# sig.cond <- colSums(Tularr[,which(tot.signif.cond>=2)])

if (is.null(sig.cond)){print('no significant variables')} else {
  ##!!!!!
  print(paste0('Possible second variables: '))
  print(sig.cond)
  ###
}
names(sig.cond)

corrs_arrayP <- array(dim=c(length(firstvar),length(names(sig.cond)),length(dists)), dimnames= list(firstvar,names(sig.cond),dists*0.001))
for (d in seq(length(dists))){
  mdata <- space_restriction_on_mp_and_mc(mp= mp,mc=mc, fcoord  = fcoord, abovelat = 25, dist = dists[d]*0.001 )
  corrs_arrayP[,,d] <- cor(mdata$mc[, firstvar],mdata$mc[, names(sig.cond)],method='pearson')
}
corrs_meanP <- apply(corrs_arrayP, c(1,2), mean)
names(corrs_meanP) <-  names(sig.cond)


second.possibilities <- rbind(corrs_mean[names(sig.cond)], corrs_meanP, sig.cond,vars.signif[names(sig.cond)])
rownames(second.possibilities)<- c('Sp.corr','Pe.corr','Sig.after.Part.','Sig.before.Part.')
print(second.possibilities)

secondvar <- names(which.min(abs(corrs_meanP)))
print(secondvar)
  ### choosing the least correlated one
  #SHL: NA
  #MNT: secondvar <- 'Tmam'
outputvars <- list(secondvar,corrs_mean,sig.cond,rand_conditioned_array,second.possibilities)
names(outputvars) <- c('secondvar','corrs_mean','sig.cond','rand_conditioned_array','second.possibilities')
saveRDS(outputvars, file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/selection_outs/', s,"_second_var_sel_outs_MIS2-4.Rdata"))



}
}
#########

} ### loop on sites
