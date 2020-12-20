#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"
library(corrplot)
library(geosphere)
library(palaeoSig)

source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))
source(paste0(basedrive,'/sirius/src/functions/randomtf.R'))

load(paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/SHL_moderndata.RData"))

climate_variables <-  c("Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")

Ts <-  c("Tann","Tdjf","Tjja","Tmam","Tson","MTWA","MTCO","MTWT","MTDR")
Ps <-  c("Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")

corrcol <- rev((colorRampPalette(c("#67001F", "#B2182B", "#D6604D", "#F4A582",
                                   "#FDDBC7", "#FFFFFF", "#D1E5F0", "#92C5DE",
                                   "#4393C3", "#2166AC", "#053061")))(200))
colscorrslab <- c("black","blue")


###### Specific for each dataset:
mc <- CAO_climate
mp <- CAO_prc
fcoord <-coord_SHL 
fp <- time_restriction(fp = SHL_prc, min.year=14700, max.year=73500)
site <-'SHL'
################
# 0. determine the reconstruction distances range!
dists <- seq(1500,3500,by=500)*1000

# 1. Perform randomTF

# take some time... 
listofrandtfperdistances <- rantf_on_single_site(fp=fp,mp=mp,mclim=mc,coords = fcoord,datadir = paste0(basedrive,'/data/Processed_data/Var_select/randtf'),site = site,
                                                 distances = dists)

save(listofrandtfperdistances,file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', site,"_randomTF_MIS2-4.Rdata"))

#load(file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', site,"_randomTF_MIS2-4.Rdata"))
plot_rantf_on_single_site(listofrandtfperdistances,plotname=paste0(basedrive,'/sirius/plots/randomtf/',site,'_randomTF_MIS2-4.pdf'))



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
that.are.significant <- names(which(tot.signif> floor(3*length(dists)/2)))


#vars.signif1 <- colMeans(randtf.sigs)
if (is.null(that.are.significant)){print('no significant variables')} else {
  ##!!!!!
  firstvar <- names(which.min(vars.signif[that.are.significant]))
  print(paste0('Most significant variable: ', firstvar))
  ###
}

if (firstvar %in% Ts){
  secondchoise <- c(Ps )
} else {secondchoise <- c(Ts)}


### take time!
############=============> write better function that does it without saving all the useless stuff 
#################### important: plots, listof_conditioned_randtf[[d]][[m]]$sig
listof_conditioned_randtf <- rantf_conditioning(fp=fp,mp=mp,mclim=mc,coords = fcoord,site = site,
                                                distances = dists,firstvar = firstvar, envs = secondchoise)
# Don't save! it take lot of memory :( (40GB)

plot_rantf_on_single_site(listof_conditioned_randtf, envs=secondchoise,
                          plotname=paste0(basedrive,'/sirius/plots/randomtf/',site,'_conditioned_on_', firstvar,'_randomTF_MIS2-4.pdf'))

rand_conditioned_array <- array( dim = c(length(trainedmodels) ,length(secondchoise)), dimnames = list(trainedmodels,secondchoise))

i = 1
for (d in names(listof_conditioned_randtf)){
  for (m in c("WA","WAPLS2")){
    #p05ex <-quantile(listof_conditioned_randtf[[d]][[m]]$sim.ex, probs = 0.95)
    rand_conditioned_array[i,secondchoise] <- listof_conditioned_randtf[[d]][[m]]$sig
    i <- i+1
  }
}
rand_conditioned_array[i,secondchoise] <- listof_conditioned_randtf[[ndist]][['MAT']]$sig
#saveRDS(rand_conditioned_array,file=paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/',site,'_conditioned_on_', firstvar,'_randomTF_summary_MIS2-4.Rds'))

boolarr <- rbind(rand_conditioned_array, rand_conditioned_array[length(trainedmodels),])
for (i in seq(length(dists)-2)){
  boolarr <- rbind(boolarr, rand_conditioned_array[length(trainedmodels),])
}
tot.signif <- colSums(boolarr <0.05)
sig.cond <- colSums(rand_conditioned_array[,which(tot.signif> floor(3*length(dists)/2))])

if (is.null(sig.cond)){print('no significant variables')} else {
  ##!!!!!
  print(paste0('Possible second variables: '))
  print(names(sig.cond))
  ###
}
which.min(sig.cond)

'MTCO' #-> second variable!

#1. spermman correlation
corrs_array <- array(dim=c(length(firstvar),length(sig.cond),length(dists)), dimnames= list(firstvar,names(sig.cond),dists*0.001))
d <- dists[1]
for (d in seq(length(dists))){
  mdata <- space_restriction_on_mp_and_mc(mp= mp,mc=mc, fcoord  = fcoord, abovelat = 25, dist = dists[d]*0.001 )
  corrs_array[,,d] <- cor(mdata$mc[, firstvar],mdata$mc[, names(sig.cond)],method='spearman')
}
corrs_mean <- apply(corrs_array, c(1,2), mean)
names(corrs_mean) <-  names(sig.cond)
secondchoise <-names(corrs_mean)[which(corrs_mean < 0.7)]


###### NMDS
array_NMDS <- array(dim=c(length(c(firstvar, secondchoise)),5,length(dists)), dimnames= list(c(firstvar,secondchoise),c('NMDS1',' NMDS2', 'R2','pval','dist'),dists*0.001))
# takes some time ~40min

mdata <- space_restriction_on_mp_and_mc(mp= mp,mc=mc, fcoord  = fcoord, abovelat = 25, dist = mean(dists))
ord <- metaMDS(mdata$mp)
fit <- envfit(ord, mdata$mc[,c(firstvar,secondchoise)], perm = 99)
dist.to.first.val <- as.matrix(dist(fit$vectors$arrows))[,firstvar]
nmdsmat<- cbind(fit$vectors$arrows,fit$vectors$r,fit$vectors$pvals,dist.to.first.val)

outputvars <- list(firstvar,secondvar,nmdsmat,corrs_mean,sig.cond,vars.signif,that.are.significant,rand_conditioned_array,randtf.sigs)
names(outputvars) <- c('firstvar','secondvar','nmdsmat','corrs_mean','sig.cond','vars.signif','that.are.significant')
saveRDS(outputvars, file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/selection_outs/', site,"_var_sel_outs_MIS2-4.Rdata"))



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




