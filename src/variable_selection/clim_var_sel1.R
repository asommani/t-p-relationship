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

load(paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/SHL_moderndata.RData"))

climate_variables <-  c("MI","Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")

Ts <-  c("Tann","Tdjf","Tjja","Tmam","Tson","MTWA","MTCO","MTWT","MTDR")
Ps <-  c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")
auto <- F
###### Specific for each dataset:
mc <- CAO_climate
mp <- CAO_prc
fcoord <-coord_SHL 
fp <- time_restriction(fp = SHL_prc, min.year=14700, max.year=73500)
site <-'SHL'
dists <- seq(1500,3500,by=500)*1000 # determine the reconstruction distances ranges!

###########
##### 1. Perform randomTF

if (file.exists(paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', site,"_randomTF_MIS2-4.Rdata"))){
  load(file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', site,"_randomTF_MIS2-4.Rdata")) 
  } else { 
    # take some time... 
  listofrandtfperdistances <- rantf_on_single_site(fp=fp,mp=mp,mclim=mc,coords = fcoord,datadir = paste0(basedrive,'/data/Processed_data/Var_select/randtf'),site = site,
                                                            distances = dists)
  save(listofrandtfperdistances,file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', site,"_randomTF_MIS2-4.Rdata"))
  plot_rantf_on_single_site(listofrandtfperdistances,plotname=paste0(basedrive,'/sirius/plots/randomtf/',site,'_randomTF_MIS2-4.pdf'))
}

# take best performing one!
envs <- names(listofrandtfperdistances[[1]]$WA$sig)
ndist <- length(names(listofrandtfperdistances))
trainedmodels <- c(paste0(rep(names(listofrandtfperdistances), each=2),'_',c("WA","WAPLS2")), paste0(names(listofrandtfperdistances)[ndist],'_MAT'))
#  paste0(rep(names(listofrandtfperdistances), each=length(names(listofrandtfperdistances[[1]]))),'_',names(listofrandtfperdistances[[1]]))

randtf.sigs <- array( dim = c(length(trainedmodels) ,length(envs)), dimnames = list(trainedmodels,envs))

i = 1
for (d in names(listofrandtfperdistances)){
  for (m in c("WA","WAPLS2")){
    randtf.sigs[i,envs] <- listofrandtfperdistances[[d]][[m]]$sig
    i <- i+1
  }
}
randtf.sigs[i,envs] <- listofrandtfperdistances[[ndist]][['MAT']]$sig
vars.signif <- apply(randtf.sigs, 2, weighted.mean, w= c(rep(1,dim(randtf.sigs)[1]-1),length(dists)))


boolarr0 <- rbind(randtf.sigs, randtf.sigs[length(trainedmodels),])
for (i in seq(length(dists)-2)){
  boolarr0 <- rbind(boolarr0, randtf.sigs[length(trainedmodels),])
}
tot.signif <- colSums(boolarr0 <0.05)
that.are.significant <- sort(vars.signif[names(which(tot.signif> floor(3*length(dists)/2)))])

#vars.signif1 <- colMeans(randtf.sigs)
if (is.null(that.are.significant)){print('no significant variables')} else {
  ##!!!!!
  firstvar <- names(which.min(that.are.significant))
  print(paste0('Most significant fist variable: ', firstvar))
  ###
}

if (firstvar %in% Ts){
  secondchoise <- c(Ps )
} else {secondchoise <- c(Ts)}


relaxed.tot.signif <- colSums(boolarr0 <0.1)
relaxed.that.are.significant <- sort(vars.signif[names(which(relaxed.tot.signif> floor(3*length(dists)/2)))])
relaxed.that.are.significant

if (length( which(secondchoise %in% names(relaxed.that.are.significant)) )==0){
  print('no significant second variable can be reconstructed')
} else {secondchoise <- secondchoise[which(secondchoise %in% names(relaxed.that.are.significant))]}

outputvars <- list(firstvar,vars.signif,randtf.sigs,that.are.significant,relaxed.that.are.significant)
names(outputvars) <- c('firstvar','vars.signif','randtf.sigs','that.are.significant','relaxed.that.are.significant')
saveRDS(outputvars, file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/selection_outs/', site,"_first_var_sel_outs_MIS2-4.Rdata"))

############### 2. spermman correlation
corrs_array <- array(dim=c(length(firstvar),length(secondchoise),length(dists)), dimnames= list(firstvar,secondchoise,dists*0.001))
for (d in seq(length(dists))){
  mdata <- space_restriction_on_mp_and_mc(mp= mp,mc=mc, fcoord  = fcoord, abovelat = 25, dist = dists[d]*0.001 )
  corrs_array[,,d] <- cor(mdata$mc[, firstvar],mdata$mc[, secondchoise],method='spearman')
}
corrs_mean <- apply(corrs_array, c(1,2), mean)
names(corrs_mean) <-  secondchoise
secondchoise <-names(corrs_mean)[which(corrs_mean < 0.7)]

########################## 3. Cond. out

if (file.exists( paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', site,"_conds/",site,"_cond_definitive_randomTF_MIS2-4.Rdata"))){
  load( paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', site,"_conds/",site,"_cond_definitive_randomTF_MIS2-4.Rdata"))
} else {
  print('training condi. rand tf')
  trainedmodels <- c(paste0(rep(dists*0.001, each=2),'_',c("WA","WAPLS2")), paste0(max(dists)*0.001,'_MAT'))
  thedistances <- c(rep(dists, each=2),max(dists))
  rand_conditioned_array <- array( dim = c(length(trainedmodels) ,length(secondchoise)), dimnames = list(trainedmodels,secondchoise))
  plist <- rep(list(NA),length(trainedmodels))
  names(plist) <- trainedmodels
  print('sarting loop')
  
  for (t in seq(length(trainedmodels))){
    train <- trainedmodels[t]
    thedi <- thedistances[t]
    print(train);print(thedi)
    save.image(paste0(basedrive,'/sirius/temp/conditioning.Rdata'))
    
    ### doing it with a bash script in loop because the randomtf partializing function is crap and fills the memory of R with a lot of
    ### hidden object (~5 GB per run) that cannot be directly cleaned from R, and are only ereased when R is closed
    
    system('bash /stacywork/sirius/src/variable_selection/randcom_memory.sh')
    load(paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', site,"_conds/",site,"_cond_randomTF_MIS2-4.Rdata"))
  }
  save(rand_conditioned_array,plist, file= paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', site,"_conds/",site,"_cond_definitive_randomTF_MIS2-4.Rdata"))
  
  plotorder <- c(c(1:length(dists)*2-1),c(1:length(dists))*2,length(trainedmodels))
  pdf(paste0(basedrive,'/sirius/plots/randomtf/',site,'_',firstvar,'_conditioned_randomTF_MIS2-4.pdf'),bg= "transparent", width = 6.66667*length(dists), height = 12, onefile = TRUE)
  do.call(grid.arrange, c(plist[plotorder],ncol=length(dists), top="Modern sample size",left="Transfer function"))  
  dev.off()
  
}

boolarr <- rbind(rand_conditioned_array, rand_conditioned_array[length(trainedmodels),])
for (i in seq(length(dists)-2)){
  boolarr <- rbind(boolarr, rand_conditioned_array[length(trainedmodels),])
}
tot.signif <- colSums(boolarr <0.05)
sig.cond <- colSums(rand_conditioned_array[,which(tot.signif> floor(3*length(dists)/2))])

if (is.null(sig.cond)){print('no significant variables')} else {
  ##!!!!!
  print(paste0('Possible second variables: '))
  print(sig.cond)
  ###
}
names(sig.cond)
'MTCO' #-> second variable!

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

if (auto){
  ### choosing the least correlated one
  secondvar <- 'Tdjf'
}
outputvars <- list(secondvar,corrs_mean,sig.cond,rand_conditioned_array)
names(outputvars) <- c('secondvar','corrs_mean','sig.cond','rand_conditioned_array')
saveRDS(outputvars, file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/selection_outs/', site,"_second_var_sel_outs_MIS2-4.Rdata"))



# ###### NMDS
# NOPE! it take too much time and doesn't converge!
# array_NMDS <- array(dim=c(length(c(firstvar, secondchoise)),5,length(dists)), dimnames= list(c(firstvar,secondchoise),c('NMDS1',' NMDS2', 'R2','pval','dist'),dists*0.001))
# # takes some time ~40min
# 
# mdata <- space_restriction_on_mp_and_mc(mp= mp,mc=mc, fcoord  = fcoord, abovelat = 25, dist = mean(dists))
# ord <- metaMDS(mdata$mp, k=4)
# fit <- envfit(ord, mdata$mc[,c(firstvar,secondchoise)], perm = 99)
# dist.to.first.val <- as.matrix(dist(fit$vectors$arrows))[,firstvar]
# finalmat<- cbind(fit$vectors$arrows,fit$vectors$r,fit$vectors$pvals,dist.to.first.val)




# for (d in seq(length(dists))){
#   print(dists[d])
#   mdata <- space_restriction_on_mp_and_mc(mp= mp,mc=mc, fcoord  = fcoord, abovelat = 25, dist = dists[d]*0.001 )
# ord <- metaMDS(mdata$mp)
# fit <- envfit(ord, mdata$mc[,c(firstvar,secondchoise)], perm = 99)
# dist.to.first.val <- as.matrix(dist(fit$vectors$arrows))[,firstvar]
# array_NMDS[,,d] <- cbind(fit$vectors$arrows,fit$vectors$r,fit$vectors$pvals,dist.to.first.val)
# }
# NMDS_mean <- apply(array_NMDS, c(1,2), mean)
# 
# NMDS_mean <- NMDS_mean[order(NMDS_mean[,'R2'], decreasing = T),]
# 




