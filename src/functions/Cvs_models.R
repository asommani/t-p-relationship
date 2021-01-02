# function for running cross validation, create an rds file for each crossval method (loo or lgo & hblock) and variable.


source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))

return_wapls_comp_to_use_and_cv_evaluation <- function(cvtype, vals){
  require(rioja)
  dists <- as.numeric(names(vals[[cvtype]]))
  nomirighe <-c("comp", "RMSEP"  ,   "R2"  ,     "Avg.Bias" ,"Max.Bias" )
  rmsepresult <- array(dim = c(length(nomirighe), length(dists)), dimnames = list(nomirighe,dists))
  for (d in seq(length(vals[[cvtype]]))){
    rmsepresult["comp",d] <- round(which.min(performance(vals[[cvtype]][[d]])$crossval[,"RMSE"]),0)
    c <- rmsepresult["comp",d]
    rmsepresult["RMSEP",d] <- min(performance(vals[[cvtype]][[d]])$crossval[c,"RMSE"])
    rmsepresult["R2",d] <- min(performance(vals[[cvtype]][[d]])$crossval[c,"R2"])
    rmsepresult["Avg.Bias",d] <- min(performance(vals[[cvtype]][[d]])$crossval[c,"Avg.Bias"])
    rmsepresult["Max.Bias",d] <- min(performance(vals[[cvtype]][[d]])$crossval[c,"Max.Bias"])
  }
  return(rmsepresult)
}


# https://stackoverflow.com/questions/45546085/how-to-create-a-multiple-plots-having-same-x-axis
# mgp space for axis label

plot_wapls_cv_outputs <- function(besthbl,bestloo){
  par(mfcol = c(5, 2), mar = numeric(4), oma = c(4, 4, 1.8, .5), 
      mgp = c(2, .6, 0), cex.axis = 1.2)
  ax.cex <- 1.5
  for (i in rownames(besthbl)){
    plot(colnames(besthbl),besthbl[i,], axes = FALSE, ylim = range(range(besthbl[i,]), range(bestloo[i,])))
    axis(2L)
    box()
    mtext(i, side = 2, outer = F, line = 2.2)
  }
  axis(1L)
  for (i in rownames(bestloo)){
    plot(colnames(bestloo),bestloo[i,], axes = FALSE, ylim = range(range(besthbl[i,]), range(bestloo[i,])))
    box()
  }
  axis(1L)
  mtext("km", side = 1, outer = TRUE, line = 2.2, adj=0.25)
  mtext("km", side = 1, outer = TRUE, line = 2.2, adj=0.75)
  mtext('h-block cv', side = 3, outer = T, line =0, adj=0.2)
  mtext('loo cv', side = 3, outer = T, line =0, adj=0.75)
}

# return_RMSEP_hblock <- function(cvtype, vals){
#   dists <- as.numeric(names(vals[[cvtype]]))
#   rmse <- rep(NA, length(dist))
#   for (d in seq(length(vals[[cvtype]]))){
#     rmse[d] <- which.min(performance(vals[[cvtype]][[d]])$crossval[,1])
#   }
#   names(rmse) <- dists
#   return(rmse)
# }



CVs_models <- function(vars, fcoord,site, mod.clim, mod.poll, xd, MATmod=T, WAmod = T, WAPLSmod=T, extraname='',abovelat = 25)
#determine h each time for each variable 





##### to be corrected per h specific for each time and for MAT h=50km, check that is km!!
Cvs_models_hblockfixed_same_for_mat <- function(vars, fcoord,site, h_cv, mod.clim, mod.poll, xd, MATmod=T, WAmod = T, WAPLSmod=T, extraname='',abovelat = 25){
  require(palaeoSig)
  require(rioja)
  require(sp)
  require(gstat)
  require(tidyverse)
  dir.create(file.path( paste0(basedrive,"/sirius/datasets/Models_CV/",site)), showWarnings = FALSE)
  
  #MAT
  # suppress warnings from MAT about duplicate samples (presumably 100% N. pachyderma)
  if (MATmod){ #doesn't make sense to do many different kms it with MAT!!!
    MAT <- function(...){
      suppressWarnings(rioja::MAT(...))
    }
    for (i in seq(length(vars))){
      v <- vars[i]
      print(paste0(v,' MAT'))
      mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, abovelat = abovelat) #with all of the points for MAT
      geodist <- fields::rdist.earth(select(mdata$mc, Longitude, Latitude), miles = FALSE)
      
      mod_l <- crossval(MAT(mdata$mp, mdata$mc[,v],lean=F,k=10))
      mod_h <- crossval(MAT(mdata$mp, mdata$mc[,v],lean=F,k=10), cv.method = "h-block", h.dist = geodist, h.cutoff = h_cv)
      mods <- list(mod_l,mod_h)
      names(mods) <-  c('lgo','h-block')
      rm(mod_h,mod_l, mdata,geodist)
      print(paste0("saving ",basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_MAT",extraname,".rds"))
      saveRDS(mods, file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_MAT",extraname,".rds"))
      rm(mods)
      gc()
    }
    }

  if (WAmod){
    for (i in seq(length(vars))){
      v <- vars[i]
      mods <- list()
      mod_hs <- list()
      mod_ls <- list()
      for (d in seq(length(xd))){
        print(paste0(d,' ',v,' WA'))
        
        mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, dist=xd[d], abovelat = abovelat)
        geodist <- fields::rdist.earth(select(mdata$mc, Longitude, Latitude), miles = FALSE)
        
        mod_l <- crossval(WA(sqrt(mdata$mp), mdata$mc[,v], mono = TRUE))
        mod_ls[[d]] <- mod_l
        mod_h <- crossval(WA(sqrt(mdata$mp), mdata$mc[,v], mono = TRUE), cv.method = "h-block", h.dist = geodist, h.cutoff = h_cv)
        mod_hs[[d]] <- mod_h
      }
      names(mod_hs) <- xd
      names(mod_ls) <- xd
      mods <- list(mod_ls,mod_hs)
      names(mods) <-  c('loo','h-block')
      rm(mod_ls,mod_h,mod_l,mod_hs, mdata,geodist)
      saveRDS(mods, file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WA",extraname,".rds"))
      rm(mods)
      gc()
    }
  }
  
  if (WAPLSmod){
    for (i in seq(length(vars))){
      v <- vars[i]
      mods <- list()
      mod_hs <- list()
      mod_ls <- list()
      for (d in seq(length(xd))){
        print(paste0(d,' ',v,' WAPLS'))
        
        mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, dist=xd[d],abovelat = abovelat)
        geodist <- fields::rdist.earth(select(mdata$mc, Longitude, Latitude), miles = FALSE)
        
        mod_l <- crossval(WAPLS(sqrt(mdata$mp), mdata$mc[,v]))
        mod_ls[[d]] <- mod_l
        mod_h <- crossval(WAPLS(sqrt(mdata$mp), mdata$mc[,v]), cv.method = "h-block", h.dist = geodist, h.cutoff = h_cv)
        mod_hs[[d]] <- mod_h
      }
      names(mod_hs) <- xd
      names(mod_ls) <- xd
      mods <- list(mod_ls,mod_hs)
      names(mods) <-  c('loo','h-block')
      rm(mod_ls,mod_h,mod_l,mod_hs, mdata,geodist)
      saveRDS(mods, file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WAPLS",extraname,".rds"))
      rm(mods)
      gc()
    }
  }
  
}





Cvs_models_con_h_specific <- function(vars, fcoord,site, mod.clim, mod.poll, xd, MATmod=T, WAmod = T, WAPLSmod=T, extraname='',abovelat = 25){
  require(palaeoSig)
  require(rioja)
  require(sp)
  require(gstat)
  require(tidyverse)
  dir.create(file.path( paste0(basedrive,"/sirius/datasets/Models_CV/",site)), showWarnings = FALSE)
  
  #MAT
  # suppress warnings from MAT about duplicate samples (presumably 100% N. pachyderma)
  if (MATmod){ #doesn't make sense to do many different kms it with MAT!!!
    MAT <- function(...){
      suppressWarnings(rioja::MAT(...))
    }
    for (i in seq(length(vars))){
      v <- vars[i]
      print(paste0(v,' MAT'))
      mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, abovelat = abovelat) #with all of the points for MAT
      geodist <- fields::rdist.earth(select(mdata$mc, Longitude, Latitude), miles = FALSE)
      
      mod_l <- crossval(MAT(mdata$mp, mdata$mc[,v],lean=F,k=10))
      mod_h <- crossval(MAT(mdata$mp, mdata$mc[,v],lean=F,k=10), cv.method = "h-block", h.dist = geodist, h.cutoff = h_cv)
      mods <- list(mod_l,mod_h)
      names(mods) <-  c('lgo','h-block')
      rm(mod_h,mod_l, mdata,geodist)
      print(paste0("saving ",basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_MAT",extraname,".rds"))
      saveRDS(mods, file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_MAT",extraname,".rds"))
      rm(mods)
      gc()
    }
  }
  
  if (WAmod){
    for (i in seq(length(vars))){
      v <- vars[i]
      mods <- list()
      mod_hs <- list()
      mod_ls <- list()
      for (d in seq(length(xd))){
        print(paste0(d,' ',v,' WA'))
        
        mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, dist=xd[d], abovelat = abovelat)
        geodist <- fields::rdist.earth(select(mdata$mc, Longitude, Latitude), miles = FALSE)
        
        mod_l <- crossval(WA(sqrt(mdata$mp), mdata$mc[,v], mono = TRUE))
        mod_ls[[d]] <- mod_l
        mod_h <- crossval(WA(sqrt(mdata$mp), mdata$mc[,v], mono = TRUE), cv.method = "h-block", h.dist = geodist, h.cutoff = h_cv)
        mod_hs[[d]] <- mod_h
      }
      names(mod_hs) <- xd
      names(mod_ls) <- xd
      mods <- list(mod_ls,mod_hs)
      names(mods) <-  c('loo','h-block')
      rm(mod_ls,mod_h,mod_l,mod_hs, mdata,geodist)
      saveRDS(mods, file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WA",extraname,".rds"))
      rm(mods)
      gc()
    }
  }
  
  if (WAPLSmod){
    for (i in seq(length(vars))){
      v <- vars[i]
      mods <- list()
      mod_hs <- list()
      mod_ls <- list()
      for (d in seq(length(xd))){
        print(paste0(d,' ',v,' WAPLS'))
        
        mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, dist=xd[d],abovelat = abovelat)
        geodist <- fields::rdist.earth(select(mdata$mc, Longitude, Latitude), miles = FALSE)
        
        mod_l <- crossval(WAPLS(sqrt(mdata$mp), mdata$mc[,v]))
        mod_ls[[d]] <- mod_l
        mod_h <- crossval(WAPLS(sqrt(mdata$mp), mdata$mc[,v]), cv.method = "h-block", h.dist = geodist, h.cutoff = h_cv)
        mod_hs[[d]] <- mod_h
      }
      names(mod_hs) <- xd
      names(mod_ls) <- xd
      mods <- list(mod_ls,mod_hs)
      names(mods) <-  c('loo','h-block')
      rm(mod_ls,mod_h,mod_l,mod_hs, mdata,geodist)
      saveRDS(mods, file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WAPLS",extraname,".rds"))
      rm(mods)
      gc()
    }
  }
  
}





########
# if (MATmod){ #doesn't make sense to do it with MAT!!!
#   MAT <- function(...){
#     suppressWarnings(rioja::MAT(...))
#   }
#   for (i in seq(length(vars))){
#     v <- vars[i]
#     mods <- list()
#     mod_hs <- list()
#     mod_ls <- list()
#     for (d in seq(length(xd))){
#       print(paste0(d,' ',v,' MAT'))
#       
#       mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, dist=xd[d])
#       geodist <- fields::rdist.earth(select(mdata$mc, Longitude, Latitude), miles = FALSE)
#       
#       mod_l <- crossval(MAT(sqrt(mdata$mp), mdata$mc[,v],lean=F))
#       mod_ls[[d]] <- mod_l
#       mod_h <- crossval(MAT(sqrt(mdata$mp), mdata$mc[,v],lean=F), cv.method = "h-block", h.dist = geodist, h.cutoff = h_cv)
#       mod_hs[[d]] <- mod_h
#     }
#     names(mod_hs) <- xd
#     names(mod_ls) <- xd
#     mods <- list(mod_ls,mod_hs)
#     names(mods) <-  c('lgo','h-block')
#     rm(mod_ls,mod_h,mod_l,mod_hs, mdata,geodist)
#     saveRDS(mods, file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_MAT.rds"))
#     rm(mods)
#     gc()
#   }
# }
####### 