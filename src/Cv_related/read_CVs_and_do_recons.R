### extract mean and error from the (MAT?) reconstructions...

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"

source(paste0(basedrive,'/sirius/src/functions/analogs_even_spac_rmin_rmax_funs.R'))
source(paste0(basedrive,'/sirius/src/functions/plot_fun_for_reconstructions_thesis.R'))
source(paste0(basedrive,'/sirius/src/functions/Cvs_models.R'))

#import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
miny = mis_transitions[2];maxy = mis_transitions[5]
xlims <- c(maxy,miny)

climate_variables <-  c("MI","Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")
Ts <-  c("Tann","Tdjf","Tjja","Tmam","Tson","MTWA","MTCO","MTWT","MTDR")
#Ps <-  c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")

defaultpar <- par()
options(warn=-1)

############# loop on the sites
for (s in sites[-5]){
print(s)
fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
ft <- as.numeric(rownames(fp))
fcoord <- foss.meta[[s]]$coord
mp <- modern.poll.db[[s]]
mc <- modern.clim.db[[s]]
dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=50)



# file with reconstructions
if (file.exists(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))){
  reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))
} else { 
  print('starting new recons list')
  reconstructions_with_errors <- list()} 

# extract MAT recons
if (is.null(reconstructions_with_errors[['MAT']])){
print('doing MAT')
  
mat_recons_and_errors <- list()
#v <- varstoreconstr_list[[s]][1]
for (v in varstoreconstr_list[[s]]){
print(v)
### read the MAT model, MAT models big, remove afterward!
MATmod <- readRDS(file = paste0(basedrive,"/sirius/datasets/Models_CV/",s,"/",v,"_",s,"_CV_MAT.rds"))
matpred <- predict(MATmod$lgo,fp , k=10, sse=FALSE, lean=F) # prediction indipendent from cv type
predictedvalues <- matpred$fit[,2]
medians <- analogues_median(matpred)
#quantiles <- analogues_quantiles(MATmod$lgo)[-3]
#anal_quality<- analogues_quality(medians,quantiles)
rmseph <- performance(MATmod$`h-block`)$crossval[20,1]
rmseplgo <- performance(MATmod$lgo)$crossval[20,1]
print(paste0('lgo error: ', round(rmseplgo,3),'; h-block error: ', round(rmseph,3)))
errs <- rmseph/(1-medians)
names(errs) <- names(predictedvalues)
# % error:
print('% error range: ')
print(range(100*errs/predictedvalues))
print(paste0('mean %err: ',round(mean(100*errs/predictedvalues),0)))
print(paste0('mean error: ', round(mean(errs),3)))
mat_recons_and_errors[[v]][['rec']] <- array(dim=c(3, length(predictedvalues)), dimnames = list(c('pred','lowval','highval'), names(predictedvalues)))
mat_recons_and_errors[[v]][['rec']]['pred',] <- predictedvalues
mat_recons_and_errors[[v]][['rec']]['lowval',] <- predictedvalues - errs
mat_recons_and_errors[[v]][['rec']]['highval',] <- predictedvalues + errs
mat_recons_and_errors[[v]][['cv']] <- list(l = performance(MATmod$lgo)$crossval[20,], h= performance(MATmod$`h-block`)$crossval[20,])
# test:
}
rm(MATmod)
reconstructions_with_errors[['MAT']] <- mat_recons_and_errors
}

#### WA

if (is.null(reconstructions_with_errors[['WA']])){
  print('doing WA')
  wa_recons_and_errors <- list()
  
  for (v in varstoreconstr_list[[s]]){
    print(v)
    WAmod <- list(loo = readRDS(file = paste0(basedrive,"/sirius/datasets/Models_CV/",s,"/",v,"_",s,"_CV_WA_loo.rds")),
                  `h-block` = readRDS(file = paste0(basedrive,"/sirius/datasets/Models_CV/",s,"/",v,"_",s,"_CV_WA_hblock.rds")))   
    print('cvs')
    besthbl <- return_wa_cv_evaluation('h-block',WAmod)
    bestloo <- return_wa_cv_evaluation('loo',WAmod)
    #plot_wa_cv_outputs(besthbl = besthbl,bestloo=bestloo)
    #mtext(paste0(s,', ',v), side = 3, outer = T, line =0.1, adj=0.5)
    print('recs')
    predictions <- array(dim= c(length(dists),length(ft)), dimnames = list(dists, ft))
    print(range(dists))
    for (d in as.character(dists)){
      predictions[d,] <- predict(WAmod[['h-block']][[d]], sqrt(fp))$fit[,'WA.m'] # same for loo
    }
    
    wa_recons_and_errors[[v]][['rec']] <- apply(predictions,2,quantile, probs = c(0.5,0.05,.95))
    rownames(wa_recons_and_errors[[v]][['rec']]) <- c('pred','lowval','highval')
    wa_recons_and_errors[[v]][['cv']] <- list(l = bestloo, h= besthbl)
    
    # par(defaultpar)
    # plot(ft,predictions[1,] , xlim=xlims, type='l', col= adjustcolor('darkolivegreen',0.6))
    # for (d in as.character(dists[-1])){
    #   lines(ft,predictions[d,],col= adjustcolor('darkolivegreen',0.6))
    # }
  } #loop on the variables
  rm(WAmod)
  reconstructions_with_errors[['WA']] <- wa_recons_and_errors
} #if wanull


####
#WAPLS
if (is.null(reconstructions_with_errors[['WAPLS']])){
  print('doing WAPLS')
  
wapls_recons_and_errors <- list()

for (v in varstoreconstr_list[[s]]){
    print(v)
    WAPLSmod <- readRDS(file = paste0(basedrive,"/sirius/datasets/Models_CV/",s,"/",v,"_",s,"_CV_WAPLS.rds"))
    print('cvs')
    besthbl <- return_wapls_comp_to_use_and_cv_evaluation('h-block',WAPLSmod)
    bestloo <- return_wapls_comp_to_use_and_cv_evaluation('loo',WAPLSmod)
    #plot_wapls_cv_outputs(besthbl = besthbl,bestloo=bestloo)
    #mtext(paste0(s,', ',v), side = 3, outer = T, line =0.1, adj=0.5)
    print('recs')
    predictions <- array(dim= c(length(dists),length(ft)), dimnames = list(dists, ft))
    print(range(dists))
    for (d in as.character(dists)){
      comp <- besthbl['comp',d]
      if (comp > 3){comp <- 3}
      print(paste0(d,', comp: ', comp))
      predictions[d,] <- predict(WAPLSmod[['h-block']][[d]], sqrt(fp))$fit[,comp] # same for loo
    }
    
    wapls_recons_and_errors[[v]][['rec']] <- apply(predictions,2,quantile, probs = c(0.5,0.05,.95))
    rownames(wapls_recons_and_errors[[v]][['rec']]) <- c('pred','lowval','highval')
    wapls_recons_and_errors[[v]][['cv']] <- list(l = bestloo, h= besthbl)
    
    # par(defaultpar)
    # plot(ft,predictions[1,] , xlim=xlims, type='l', col= adjustcolor('darkolivegreen',0.6))
    # for (d in as.character(dists[-1])){
    #   lines(ft,predictions[d,],col= adjustcolor('darkolivegreen',0.6))
    # }
} #loop on the variables
rm(WAPLSmod)
reconstructions_with_errors[['WAPLS']] <- wapls_recons_and_errors
} #if waplsnull

saveRDS(reconstructions_with_errors, file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))

}
