#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"
source(paste0(basedrive,'/sirius/src/functions/Cvs_models.R'))
library(geosphere)


###### load site info:
load(paste0(basedrive, "/sirius/datasets/SHL_Cao_reconstructions/SHL_moderndata.RData"))


### load variogram
load(paste0(basedrive,"/sirius/Markdown_projects/012_examples/SHL_h_per_trainisetsize.Rdata")) #xd vmranges
coord_SHL <- c(126.6,42.2833,797)
xdvariog <-xd
# Parameters to specify for each site
h_cv<- mean(vmranges[-which(vmranges>xdvariog)])
site <- 'SHL'
fcoord <- coord_SHL
vars <-c("Pann","Tann") # + P*** & T*** in the future




### asses number of sites per distance
d_to_shl <- distGeo(fcoord[-3],cbind(mod.clim$Longitude,mod.clim$Latitude))
range(d_to_shl)*0.001
dists <- seq(1000,4550,by=50)*1000
dists <- c(seq(1000,4250,50),4550)*1000
nsamples_per_dist <- rep(NA, length(dists))
for (d in seq(length(dists))){
  mask_dist <- (d_to_shl < dists[d] & mod.clim$Latitude > 25)
  nsamples_per_dist[d] <- sum(mask_dist)
}
nsamples_per_dist[-1] - nsamples_per_dist[-length(nsamples_per_dist)]
plot(nsamples_per_dist)
grid()



# Takes lots of time!!
### Idea: remove southern points? DONE! removing above the 25 lat!!
#xd in km!

Cvs_models(vars=vars,fcoord = coord_SHL,site='SHL',
           h_cv = h_cv, mod.clim = mod.clim, mod.poll = mod.poll, 
           xd = c(seq(1000,4250,50),4550))

###
Tann_SHL_CV_WAPLS <- readRDS("~/sirius/datasets/Models_CV/SHL/Tann_SHL_CV_WAPLS.rds")
Pann_SHL_CV_WAPLS <- readRDS("~/sirius/datasets/Models_CV/SHL/Pann_SHL_CV_WAPLS.rds")
vals <- Pann_SHL_CV_WAPLS
cvtype <- 'h-block'
besthbl <- return_wapls_comp_to_use_and_cv_evaluation('h-block',Tann_SHL_CV_WAPLS)
bestloo <- return_wapls_comp_to_use_and_cv_evaluation('loo',Tann_SHL_CV_WAPLS)
besthbl <- return_wapls_comp_to_use_and_cv_evaluation('h-block',Pann_SHL_CV_WAPLS)
bestloo <- return_wapls_comp_to_use_and_cv_evaluation('loo',Pann_SHL_CV_WAPLS)
plot_wapls_cv_outputs(besthbl = besthbl,bestloo=bestloo)

# better assessment of xd: 
#above 4516,407 km no site is there and the distribution is unven! 

# checking reconstruction, choosing the values between 2000-4000km

# d_to_shl <- distGeo(fcoord[-3],cbind(mod.clim$Longitude,mod.clim$Latitude))
# sorted <- sort(d_to_shl, index=T)
# even_sample_divitions <- seq(1,5192, by =5192/11)
# dists <- c(ceiling(sorted$x[even_sample_divitions])[-1], max(d_to_shl))



distances_for_pred <- as.character(seq(1000,3500,by=50))
vals <- Pann_SHL_CV_WAPLS
cvtype <- 'h-block'
besthbl <- return_wapls_comp_to_use_and_cv_evaluation('h-block',vals)

predictions <- array(dim= c(length(distances_for_pred),length(rownames(foss.poll))), dimnames = list(distances_for_pred, rownames(foss.poll)))
for (d in distances_for_pred){
  comp <- besthbl['comp',d]
  predictions[d,] <- predict(vals[[cvtype]][[d]], sqrt(foss.poll))$fit[,comp]
}
summary(predictions[,1]) -> s2

# distances_for_pred <- as.character(seq(2000,4000,by=50))
# componentsa <- besthbl['comp',]
# v <- 'Pann'
# predictions <- array(dim= c(length(distances_for_pred),length(rownames(foss.poll))), dimnames = list(distances_for_pred, rownames(foss.poll)))
# for (d in distances_for_pred){
#   mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, dist=as.numeric(d))
#   mod <- WAPLS(sqrt(mdata$mp), mdata$mc[,v])
#   predictions[d,] <- predict(mod, sqrt(foss.poll))$fit[,]
# }
# summary(predictions[,1])


