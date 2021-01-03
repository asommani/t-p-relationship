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
#Ts <-  c("Tann","Tdjf","Tjja","Tmam","Tson","MTWA","MTCO","MTWT","MTDR")
Ps <-  c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")



s <- 'SHL'

##### loop on s?
fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
fcoord <- foss.meta[[s]]$coord
mp <- modern.poll.db[[s]]
mc <- modern.clim.db[[s]]
dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=50)

#v <- varstoreconstr_list[[s]][1]
for (v in varstoreconstr_list[[s]]){}



## return list of mean value and errors for each model? and no analogues?


### read the MAT model, MAT models big, remove afterward!
MATmod <- readRDS(file = paste0(basedrive,"/sirius/datasets/Models_CV/",s,"/",v,"_",s,"_CV_MAT.rds"))

matpred <- predict(MATmod$lgo,fp , k=10, sse=FALSE, lean=F) # prediction indipendent from cv type
predictedvalues <- matpred$fit[,2]
medians <- analogues_median(matpred)
quantiles <- analogues_quantiles(MATmod$lgo)[-3]

anal_quality<- analogues_quality(medians,quantiles)

rmseph <- performance(MATmod$`h-block`)$crossval[20,1]
errs <- rmseph/(1-medians)
names(errs) <- names(predictedvalues)
# % error:
print('% error range: ')
print(range(100*errs/predictedvalues))
print(paste0('mean %err: ',mean(100*errs/predictedvalues)))

ft <- as.numeric(names(predictedvalues))

modernvalue_at_site <- foss.meta[[s]]$modern.clim.var.at.fossil.site[v,]

return_errorbars <- return_errorbars(predictedvalues = predictedvalues,
                                     errs = errs,
                                     modernvalue_at_site = modernvalue_at_site)
areacol <- "lightskyblue3"
meancol <- "lightskyblue4"
plot(ft, predictedvalues,'l', xlim=xlims, ylim=ylims,col=meancol)
polygon(c(ft, rev(ft)), c(return_errorbars$y.high, rev(return_errorbars$y.low)),
        col = adjustcolor(areacol,0.4), border=adjustcolor(areacol,0.6))






WAmod <- list(loo = readRDS(file = paste0(basedrive,"/sirius/datasets/Models_CV/",s,"/",v,"_",s,"_CV_WA_loo.rds")),
              `h-block` = readRDS(file = paste0(basedrive,"/sirius/datasets/Models_CV/",s,"/",v,"_",s,"_CV_WA_hblock.rds"))
                )

## modify for WA!!
besthbl <- return_wapls_comp_to_use_and_cv_evaluation('h-block',WAmod)
bestloo <- return_wapls_comp_to_use_and_cv_evaluation('loo',WAmod)
plot_wapls_cv_outputs(besthbl = besthbl,bestloo=bestloo)

WAPLSmod <- readRDS(file = paste0(basedrive,"/sirius/datasets/Models_CV/",s,"/",v,"_",s,"_CV_WAPLS.rds"))
besthbl <- return_wapls_comp_to_use_and_cv_evaluation('h-block',WAPLSmod)
bestloo <- return_wapls_comp_to_use_and_cv_evaluation('loo',WAPLSmod)
plot_wapls_cv_outputs(besthbl = besthbl,bestloo=bestloo)



