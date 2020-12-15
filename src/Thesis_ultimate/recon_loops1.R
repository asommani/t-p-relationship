#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"
source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))
source(paste0(basedrive,'/sirius/src/functions/Cvs_models.R'))


###### load site info:
load(paste0(basedrive, "/sirius/datasets/SHL_Cao_reconstructions/SHL_moderndata.RData"))
load(paste0(basedrive,"/sirius/Markdown_projects/012_examples/SHL_h_per_trainisetsize.Rdata"))
coord_SHL <- c(126.6,42.2833,797)
xdvariog <-xd
# Parameters to specify for each site
h_cv<- mean(vmranges[-which(vmranges>xdvariog)])
site <- 'SHL'
fcoord <- coord_SHL
vars <-c("Pann","Tann") # + P*** & T*** in the future

####

# Run cross validations
Cvs_models(vars=vars,fcoord = coord_SHL,site='SHL', h_cv = h_cv, mod.clim = mod.clim, mod.poll = mod.poll)








# too big (20GB)
# allmods <- list()
# for (i in seq(length(vars))){
#   v <- vars[i]
#   modwas<-list()
#   modwapls <-list()
#   modmats <- list()
#   for (d in seq(length(xd))){
#     print(paste0(d,' ',v))
#     mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = coord_SHL, dist=xd[d])
#     modwa <- crossval(WA(sqrt(mdata$mp), mdata$mc[,v], mono = TRUE))
#     modwas[[d]] <- modwa
#     modwapl <- crossval(WAPLS(sqrt(mdata$mp), mdata$mc[,v]))
#     modwapls[[d]] <- modwapl
#     modmat <- crossval(MAT(sqrt(mdata$mp), mdata$mc[,v],lean=F))
#     modmats[[d]] <- modmat
#   }
#   names(modmats) <- xd
#   names(modwas) <- xd
#   names(modwapls) <- xd
#   listofmods <- list(modmats,modwas,modwapls)
#   names(listofmods) <-  c('MAT','WA','WAPLS')
#   allmods[[i]] <- listofmods
# }
# names(allmods) <- vars
# #saveRDS(allmods, file = paste0(basedrive,"/sirius/datasets/Models_CV/SHL/SHL_CV_loo_lgo.rds"))
