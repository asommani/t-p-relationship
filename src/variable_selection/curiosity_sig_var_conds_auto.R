# auto script for curiosity sig var conds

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


firstlist <- list(c('MI','Pson'),c('Pjja'),c('Tdjf'),c('MI','MPCO','Pdfj'),c('Tdjf'))
names(firstlist) <- sites

for (s in sites){

fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
fcoord <- foss.meta[[s]]$coord
mp <- modern.poll.db[[s]]
mc <- modern.clim.db[[s]]
dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=500)*1000
if (s=='TUL'){
  dists <- c(2000,2500)*1000
  }
## load the randtf check
load(file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_randomTF_MIS2-4.Rdata")) 
grab_right <- as.character(round(dists*0.001,0))
listofrandtfperdistances <- listofrandtfperdistances[grab_right]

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

boolarr0 <- rbind(randtf.sigs, randtf.sigs[length(trainedmodels),])
for (i in seq(length(dists)-2)){
  boolarr0 <- rbind(boolarr0, randtf.sigs[length(trainedmodels),])
}
tot.signif <- colSums(boolarr0 <0.1)
that.are.significant <- sort(vars.signif[names(which(tot.signif>floor(3*length(dists)/2)))])
print(s)
print(dists)
print(that.are.significant)

for (f in firstlist[[s]]){
  firstvar <- f
  print(firstvar)

  
  ## run conditioning
  if (file.exists(paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_conds/",s,"_",firstvar,"_all_sig_var_cond_definitive_randomTF_MIS2-4.Rdata")
  )){
    load( paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_conds/",s,"_",firstvar,"_all_sig_var_cond_definitive_randomTF_MIS2-4.Rdata"))
  } else {
    secondchoise <- names(that.are.significant)
    print('training condi. rand tf')
    trainedmodels <- c(paste0(rep(dists*0.001, each=2),'_',c("WA","WAPLS")), paste0(max(dists)*0.001,'_MAT'))
    thedistances <- c(rep(dists, each=2),max(dists))
    
    
    rand_conditioned_array <- array( dim = c(length(trainedmodels) ,length(secondchoise)), dimnames = list(trainedmodels,secondchoise))
    plist <- rep(list(NA),length(trainedmodels))
    names(plist) <- trainedmodels
    print('sarting loop')
    onlyseconds <- F
    for (t in seq(length(trainedmodels))){
      train <- trainedmodels[t]
      thedi <- thedistances[t]
      print(train);print(thedi)
      save.image(paste0(basedrive,'/sirius/temp/conditioning.Rdata'))
      
      ### doing it with a bash script in loop because the randomtf partializing function is crap and fills the memory of R with a lot of
      ### object (~5 GB per run) that cannot be directly cleaned from R, and are only ereased when R is closed
      
      system('bash /stacywork/sirius/src/variable_selection/randcom_memory.sh')
      load(paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_conds/",s,"_",firstvar,"_all_sig_var_cond_randomTF_MIS2-4.Rdata"))
    }
    
    save(rand_conditioned_array,plist, file= paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_conds/",s,"_",firstvar,"_all_sig_var_cond_definitive_randomTF_MIS2-4.Rdata"))
    
  }
  
  
  
  if (!is.na(plist[length(plist)])){
  plotorder <- c(c(1:length(dists)*2-1),c(1:length(dists))*2,length(trainedmodels))
  if (s %in% c('TUL','FAR','LIT')){plotorder <- plotorder[-length(plotorder)]}
  pdf(paste0(basedrive,'/sirius/plots/randomtf/',s,'_',firstvar,'_all_sig_vars_conditioned_randomTF_MIS2-4.pdf'),bg= "transparent", width = 6.66667*length(dists), height = 12, onefile = TRUE)
  do.call(grid.arrange, c(plist[plotorder],ncol=length(dists), top="Modern sample size",left="Transfer function"))
  dev.off()
  }
'%!in%' <- function(x,y)!('%in%'(x,y))
  
if (s %!in% c('TUL','FAR','LIT')){
  boolarr <- rbind(rand_conditioned_array, rand_conditioned_array[length(trainedmodels),])
  for (i in seq(length(dists)-2)){
    boolarr <- rbind(boolarr, rand_conditioned_array[length(trainedmodels),])
  }
} else { boolarr <- rand_conditioned_array}
tot.signif <- colSums(boolarr <0.05)


  if (s %in% c('TUL','FAR','LIT')){
    arr <- rand_conditioned_array[,which(tot.signif>= floor(dim(rand_conditioned_array)[1]/2))]
    if (is.null(dim(arr))){ sig.cond <- sum(arr); names(sig.cond) <-names(which(tot.signif>= floor(dim(rand_conditioned_array)[1]/2)))
    }else{
    sig.cond <-  colSums(rand_conditioned_array[,which(tot.signif>= floor(dim(rand_conditioned_array)[1]/2))])
    }
  } else{
  sig.cond <- colSums(rand_conditioned_array[,which(tot.signif>= floor(3*length(dists)/2))])
  }
  print(s)
  print(sig.cond)
  save(sig.cond, file = paste0(basedrive,'/sirius/data/Processed_data/Var_select/randtf/', s,"_conds/",s,'_',firstvar,'_sig_sig_variables_when_conditioned_randomTF_MIS2-4.Rdata'))
} #f

} #s




