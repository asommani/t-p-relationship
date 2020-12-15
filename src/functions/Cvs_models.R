# function for running cross validation, create an rds file for each crossval method (loo or lgo & hblock) and variable.
Cvs_models <- function(vars, fcoord,site, h_cv, mod.clim, mod.poll, xd= seq(1000,5000,50), MATmod=T, WAmod = T, WAPLSmod=T){
  require(palaeoSig)
  require(rioja)
  require(sp)
  require(gstat)
  require(tidyverse)
  dir.create(file.path( paste0(basedrive,"/sirius/datasets/Models_CV/",site)), showWarnings = FALSE)
  
  #MAT
  # suppress warnings from MAT about duplicate samples (presumably 100% N. pachyderma)
  
  if (MATmod){
    MAT <- function(...){
      suppressWarnings(rioja::MAT(...))
    }
    for (i in seq(length(vars))){
      v <- vars[i]
      mods <- list()
      mod_hs <- list()
      mod_ls <- list()
      for (d in seq(length(xd))){
        print(paste0(d,' ',v,' MAT'))
        
        mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, dist=xd[d])
        geodist <- fields::rdist.earth(select(mdata$mc, Longitude, Latitude), miles = FALSE)
        
        mod_l <- crossval(MAT(sqrt(mdata$mp), mdata$mc[,v],lean=F))
        mod_ls[[d]] <- mod_l
        mod_h <- crossval(MAT(sqrt(mdata$mp), mdata$mc[,v],lean=F), cv.method = "h-block", h.dist = geodist, h.cutoff = h_cv)
        mod_hs[[d]] <- mod_h
      }
      names(mod_hs) <- xd
      names(mod_ls) <- xd
      mods <- list(mod_ls,mod_hs)
      names(mods) <-  c('lgo','h-block')
      rm(mod_ls,mod_h,mod_l,mod_hs, mdata,geodist)
      saveRDS(mods, file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_MAT.rds"))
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
        
        mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, dist=xd[d])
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
      saveRDS(mods, file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WA.rds"))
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
        
        mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, dist=xd[d])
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
      saveRDS(mods, file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WAPLS.rds"))
      rm(mods)
      gc()
    }
  }
  
}
