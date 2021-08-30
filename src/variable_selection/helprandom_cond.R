basedrive="/stacywork"
substrRight <- function(x, n){
  substr(x, nchar(x)-n+1, nchar(x))
}

library(geosphere)
library(palaeoSig)
require(vegan)
require(rioja)
library(scales)
library(ggfortify)
library(gridExtra)
require(palaeoSig)

load(paste0(basedrive,'/sirius/temp/conditioning.Rdata'))

mclim=mc;coords = fcoord
timelimits = c(14700,73500)
nrand <- 999




if (substrRight(train,2)=="WA"){
print(train)
  
mask_dist <- (distGeo(coords[-3],cbind(mclim$Longitude,mclim$Latitude)) < thedi) & (mclim$Latitude >25)
mask_nonzeropoll <- colSums(mp[mask_dist,]) != 0
time_mask <- as.numeric(rownames(fp)) > timelimits[1] & as.numeric(rownames(fp)) < timelimits[2]


modfirst <- WA(sqrt(mp[mask_dist,mask_nonzeropoll]), mclim[mask_dist,firstvar],mono=T)
rec1 <- predict(modfirst, sqrt(fp[time_mask,]))
rm(modfirst)

modelstemp <- randomTF(
  sqrt(mp[mask_dist,mask_nonzeropoll]), #modern pollen
  mclim[mask_dist,secondchoise], #modern climate
  sqrt(fp[time_mask,]), #fossil pollen
  fun = WA, mono=T,ord = cca,
  n = nrand,   condition = data.frame(rec1))
rm(".Random.seed" )
rm(rec1)

rand_conditioned_array[train,] <- modelstemp$sig[secondchoise]
plist[[train]] <-  autoplot(modelstemp,secondchoise) +
  ggtitle(paste0(thedi*0.001,"km, WA, ", timelimits[1]*0.001,"-",timelimits[2]*0.001,"ka, n random: ",nrand))
rm(modelstemp)
gc()
} else if (substrRight(train,2)=="LS"){
  print(train)
  
  mask_dist <- (distGeo(coords[-3],cbind(mclim$Longitude,mclim$Latitude)) < thedi) & (mclim$Latitude >25)
  mask_nonzeropoll <- colSums(mp[mask_dist,]) != 0
  time_mask <- as.numeric(rownames(fp)) > timelimits[1] & as.numeric(rownames(fp)) < timelimits[2]
  
  
  modfirst <- WAPLS(sqrt(mp[mask_dist,mask_nonzeropoll]), mclim[mask_dist,firstvar])
  rec1 <- predict(modfirst, sqrt(fp[time_mask,]))
  rm(modfirst)
  
  modelstemp <- randomTF(
    sqrt(mp[mask_dist,mask_nonzeropoll]), #modern pollen
    mclim[mask_dist,secondchoise], #modern climate
    sqrt(fp[time_mask,]), #fossil pollen
    fun = WAPLS,ord = cca,col = 2,
    n = nrand,   condition = data.frame(rec1))
  rm(".Random.seed" )
  rm(rec1)
  
  rand_conditioned_array[train,] <- modelstemp$sig[secondchoise]
  plist[[train]] <-  autoplot(modelstemp,secondchoise) +
    ggtitle(paste0(thedi*0.001,"km, WAPLS2, ", timelimits[1]*0.001,"-",timelimits[2]*0.001,"ka, n random: ",nrand))
  rm(modelstemp)
  gc()
} else if (substrRight(train,2)=="AT"){
  print(train)
  if (s %in% c('TUL','FAR','LIT')){
    rand_conditioned_array <- rand_conditioned_array[-length(trainedmodels),]
    plist <- plist[-length(trainedmodels)]
  } else{
    
  if (s %in% c('MNT')){
    thedi <- 2000000
    } #otherwise it fails
  mask_dist <- (distGeo(coords[-3],cbind(mclim$Longitude,mclim$Latitude)) < thedi) & (mclim$Latitude >25)
  mask_nonzeropoll <- colSums(mp[mask_dist,]) != 0
  time_mask <- as.numeric(rownames(fp)) > timelimits[1] & as.numeric(rownames(fp)) < timelimits[2]
  
  modfirst <- MAT(mp[mask_dist,mask_nonzeropoll], mclim[mask_dist,firstvar])
  rec1 <- predict(modfirst, fp[time_mask,])
  rm(modfirst)
  
  ## the only way to make it work is to sqrt the pollen... otherwise it doesn't work
  modelstemp <- randomTF(
    sqrt(mp[mask_dist,mask_nonzeropoll]), #modern pollen
    mclim[mask_dist,secondchoise], #modern climate
    sqrt(fp[time_mask,]), #fossil pollen   ####
    fun = MAT ,ord = cca,
    n = nrand, condition = data.frame(rec1))
  
  rm(rec1)
  gc()
  
  rand_conditioned_array[train,] <- modelstemp$sig[secondchoise]
  plist[[train]] <-  autoplot(modelstemp,secondchoise) +
    ggtitle(paste0(thedi*0.001,"km, MAT, ", timelimits[1]*0.001,"-",timelimits[2]*0.001,"ka, n random: ",nrand))
  rm(modelstemp)
  gc()
  }
}

if (onlyseconds){
save(rand_conditioned_array,plist,file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_conds/",s,"_cond_randomTF_MIS2-4.Rdata"))
} else{
  save(rand_conditioned_array,plist,file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_conds/",s,"_",firstvar,"_all_sig_var_cond_randomTF_MIS2-4.Rdata"))
  
}
print('done')




