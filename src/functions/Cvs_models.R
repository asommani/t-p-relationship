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


return_wa_cv_evaluation <- function(cvtype, vals){
  require(rioja)
  dists <- as.numeric(names(vals[[cvtype]]))
  nomirighe <-c("RMSEP"  ,   "R2"  ,     "Avg.Bias" ,"Max.Bias" )
  rmsepresult <- array(dim = c(length(nomirighe), length(dists)), dimnames = list(nomirighe,dists))
  for (d in seq(length(vals[[cvtype]]))){
    rmsepresult["RMSEP",d] <- min(performance(vals[[cvtype]][[d]])$crossval['WA.m',"RMSE"])
    rmsepresult["R2",d] <- min(performance(vals[[cvtype]][[d]])$crossval['WA.m',"R2"])
    rmsepresult["Avg.Bias",d] <- min(performance(vals[[cvtype]][[d]])$crossval['WA.m',"Avg.Bias"])
    rmsepresult["Max.Bias",d] <- min(performance(vals[[cvtype]][[d]])$crossval['WA.m',"Max.Bias"])
  }
  return(rmsepresult)
}

# par(mfcol = c(4, 2), mar = numeric(4), oma = c(4, 4, 1.8, .5), 
#     mgp = c(2, .6, 0), cex.axis = 1.2)
plot_wa_cv_outputs <- function(besthbl,bestloo,actualinterval=NULL, v,cexs=1.1, Ts = c("Tann","Tdjf","Tjja","Tmam","Tson","MTWA","MTCO","MTWT","MTDR")
,  ax.cex = 1.5
){
  if (v == 'MI'){  ylabel <- ''
  } else if (v %in% Ts) { ylabel <- paste0('[°C]')
  } else{ ylabel <- paste0('[mm]')
  }
  if (!is.null(actualinterval)){
   x <- as.character(seq(actualinterval[1],actualinterval[2],50) )
   besthbl <- besthbl[,x]
   bestloo <- bestloo[,x]
  } else { x <- colnames(besthbl)}
  
  for (i in rownames(besthbl)){
    plot(x,besthbl[i,], axes = FALSE, ylim = range(range(besthbl[i,]), range(bestloo[i,])))
    # if (j %%2==1){
    #   axis(2)
    # } else {
    #   axis(2,padj =1)
    #   }

    axis(2, tcl=0.5, labels = F)
    axis(4, tcl=0.5, labels = F)
    axis(1,tcl=0.5, labels = F)
    
    box()
    if (i %in% c('R2','comp')){
      mtext(paste0(i), side = 2, outer = F, line = 0.5,cex=cexs)
      }else{
    mtext(paste0(i,' ', ylabel), side = 2, outer = F, line = 0.5, cex=cexs)
    }
    grid()
  }
  axis(1L)
  j=1
  for (i in rownames(bestloo)){
    plot(x,bestloo[i,], axes = FALSE, ylim = range(range(besthbl[i,]), range(bestloo[i,])))
    box()
    axis(2, tcl=0.5, labels = F)
    axis(4, tcl=0.5, labels = F)
    axis(1,tcl=0.5, labels = F)
    if (j %%2==1){
      axis(4, padj = 0.2)
    } else {
      axis(4,padj =1.4,tcl = -1)
    }
    j=j+1
    grid()
    
  }
  axis(1L, padj = 1)
  mtext("km", side = 1, outer = TRUE, line = 2.8, adj=0.25,cexs)
  mtext("km", side = 1, outer = TRUE, line = 2.8, adj=0.75,cexs)
  mtext('h-block cv', side = 3, outer = T, line =0, adj=0.4, cex=cexs)
  mtext('loo cv', side = 3, outer = T, line =0, adj=1,cex=cexs)
}



# https://stackoverflow.com/questions/45546085/how-to-create-a-multiple-plots-having-same-x-axis
# mgp space for axis label

# par(mfcol = c(5, 2), mar = numeric(4), oma = c(4, 4, 1.8, .5), 
#     mgp = c(2, .6, 0), cex.axis = 1.2)
plot_wapls_cv_outputs <- function(besthbl,bestloo,cexs=1.1,v,actualinterval=NULL,  ax.cex = 0.9
,cex.up=1.3){
  if (v == 'MI'){  ylabel <- ''
  } else if (v %in% Ts) { ylabel <- paste0('[°C]')
  } else{ ylabel <- paste0('[mm]')
  }
  if (!is.null(actualinterval)){
    x <- as.character(seq(actualinterval[1],actualinterval[2],50) )
    besthbl <- besthbl[,x]
    bestloo <- bestloo[,x]
  } else { x <- colnames(besthbl)}
  
  for (i in rownames(besthbl)){
    if (i =='comp'){
      plot(x,besthbl[i,], axes = FALSE, ylim = c(1,5))
    } else {
    plot(x,besthbl[i,], axes = FALSE, ylim = range(range(besthbl[i,]), range(bestloo[i,])))
    }
    
    axis(2, tcl=0.5, labels = F)
    axis(4, tcl=0.5, labels = F)
    axis(1,tcl=0.5, labels = F)
    
    box()
    if (i %in% c('R2','comp')){
      mtext(paste0(i), side = 2, outer = F, line = 0.5,cex=cexs)
    }else{
      if (i =='Max.Bias'){
        mtext(paste0(i), side = 2, outer = F, line = 0.5,cex=cexs,adj=-0.3)
        mtext(ylabel, side = 4, outer = T, line = 2,cex=cexs,adj = 0.07)
      } else {
      mtext(paste0(i,' ', ylabel), side = 2, outer = F, line = 0.5,cex=cexs,adj=-0.2)
        }
    }
    grid()
    }
  axis(1L)
  j= 1
  for (i in rownames(bestloo)){
    if (i =='comp'){
      plot(x,bestloo[i,], axes = FALSE, ylim = c(1,5))
      axis(4, at=c(1:5),padj=0.2)
      
    } else{
    plot(x,bestloo[i,], axes = FALSE, ylim = range(range(besthbl[i,]), range(bestloo[i,])))
      if (j %%2==1){
        axis(4, padj = 0.2)
      } else {
        axis(4,padj =1.4,tcl = -1)
        
      }      
    }
    
    axis(2, tcl=0.5, labels = F)
    axis(4, tcl=0.5, labels = F)
    axis(1,tcl=0.5, labels = F)
    grid()
    
  box()
  j <- j+1
  }
  axis(1L, padj = 1)
  mtext("km", side = 1, outer = TRUE, line = 2.8, adj=0.25,cex=cexs)
  mtext("km", side = 1, outer = TRUE, line = 2.8, adj=0.75,cex=cexs)
  mtext('h-block cv', side = 3, outer = T, line =0, adj=0.4 ,cex=cex.up)
  mtext('loo cv', side = 3, outer = T, line =0, adj=1,cex=cex.up)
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


CVs_models <- function(vars, fcoord,site, mod.clim, mod.poll, xd, MATmod=T, WAmod = T, WAPLSmod=T, extraname='',abovelat = 25){
  
  require(palaeoSig)
  require(rioja)
  require(sp)
  require(gstat)
  require(tidyverse)
  #MAT
  # suppress warnings from MAT about duplicate samples (presumably 100% N. pachyderma)
  if (MATmod){ # only max(xd) used for MAT and h.cutoff=50km
    MAT <- function(...){
      suppressWarnings(rioja::MAT(...))
    }
    
    for (i in seq(length(vars))){
      v <- vars[i]
      if (!file.exists(paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_MAT",extraname,".rds"))){
        print(paste0(v,' MAT ,',max(xd)))
        # max range for mat:
        mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, abovelat = abovelat, dist =  max(xd)) 
        geodist <- fields::rdist.earth(select(mdata$mc, Longitude, Latitude), miles = FALSE) # returns km! --> h_cv in km!
        mod_l <- crossval(MAT(mdata$mp, mdata$mc[,v],lean=F,k=10))
        mod_h <- crossval(MAT(mdata$mp, mdata$mc[,v],lean=F,k=10), cv.method = "h-block", h.dist = geodist, h.cutoff = 50) #50km for MAT
        mods <- list(mod_l,mod_h)
        names(mods) <-  c('lgo','h-block')
        rm(mod_h,mod_l, mdata,geodist)
        print(paste0("saving ",basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_MAT",extraname,".rds"))
        saveRDS(mods, file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_MAT",extraname,".rds"))
        rm(mods)
        gc()
      } # do rec if no file exists
    } # i loop on vars
  } # MATmod
  
  
  
  if (WAmod || WAPLSmod){ # assess the hblock distances for each variable trhough the distances
    
    for (i in seq(length(vars))){
      v <- vars[i]
      
      ### extract the hs per distance if the file is missing:
      if (!file.exists(paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_h-estim_",site,extraname,".rds"))){
        ##### take Wa loo results
        if (file.exists(paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WA_loo",extraname,".rds"))){
          mod_ls <- readRDS(file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WA_loo",extraname,".rds"))
        } else {
          mod_ls <- list()
          for (d in seq(length(xd))){
            print(paste0(v,', ',xd[[d]],' km, WA loo'))
            mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, dist=xd[d], abovelat = abovelat)
            mod_ls[[d]] <- crossval(WA(sqrt(mdata$mp), mdata$mc[,v], mono = TRUE))
          }
          print(paste0('saving',basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WA_loo",extraname,".rds"))
          names(mod_ls) <- xd
          saveRDS(mod_ls, file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WA_loo",extraname,".rds"))
          rm(mdata)
        } #WA cv loo results
        
        ##### etimate h
        vmranges <- rep(NA, length(xd)) #h determined with variogram
        names(vmranges) <- xd
        
        for (d in seq(length(xd))){
          mod_l <- mod_ls[[d]]
          #residuals of the WA cv
          wa.resid <- residuals(mod_l, cv = TRUE)
          #detrend to remove edge effects (loess with span = 0.1) 
          mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, dist=xd[d], abovelat = abovelat)
          detrended_resid <- resid(loess(wa.resid[, 1] ~  mdata$mc[,v], span = 0.1))
          #copy meta data and add coordinate system
          mod.clim_c <- mdata$mc
          coordinates(mod.clim_c) <- ~ Longitude + Latitude
          proj4string(mod.clim_c) <- CRS("+proj=longlat +datum=WGS84")
          #variogram of the detrended residuals of the WA model 
          # variogram from the library `gstats
          variogr <- variogram(detrended_resid ~ 1, data = mod.clim_c)
          #Fitting a spherical variogram (partial sill, range and nugget are approximately estimated from the empirical variogram)
          vm <- fit.variogram(variogr, vgm(psill = NA, "Sph",nugget =  0.5))
          print(paste0(xd[d],'km ~ h: ',round(vm$range[2],0) ))
          # h too big take the half of the max dist
          if (vm$range[2] < xd[d]/2){
            vmranges[d] <- round(vm$range[2],0)
          } else { vmranges[d] <- round(xd[d]/2,0) } 
        } #loop on distances for h determination
        
        print(paste0("saving ",basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_h-estim_",site,extraname,".rds"))
        saveRDS(vmranges, file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_h-estim_",site,extraname,".rds"))
        rm(mod_ls, mdata,mod.clim_c,vm,wa.resid,detrended_resid, mod_l,variogr)
      } #if h-estim file don't exist
      
      if (WAmod){
        if (!file.exists(paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WA_hblock",extraname,".rds"))){
          vmranges <- readRDS(paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_h-estim_",site,extraname,".rds"))
          mod_hs <- list()
          for (d in seq(length(xd))){
            print(paste0(xd[d],'km, ',v,' WA, h: ',vmranges[d]))
            mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, dist=xd[d], abovelat = abovelat)
            geodist <- fields::rdist.earth(select(mdata$mc, Longitude, Latitude), miles = FALSE) # in km
            mod_hs[[d]] <- crossval(WA(sqrt(mdata$mp), mdata$mc[,v], mono = TRUE), cv.method = "h-block", h.dist = geodist, h.cutoff = vmranges[d])
          }
          names(mod_hs) <- xd
          print(paste0('saving',basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WA_hblock",extraname,".rds"))
          saveRDS(mod_hs, file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WA_hblock",extraname,".rds"))
          rm(mod_hs, mdata,geodist)
          gc()
        } # if cvs file is missing
      } # if WAmod
      
      if (WAPLSmod){
        if (!file.exists(paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WAPLS",extraname,".rds"))){
          vmranges <- readRDS(paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_h-estim_",site,extraname,".rds"))
          mods <- list()
          mod_hs <- list()
          mod_ls <- list()
          for (d in seq(length(xd))){
            print(paste0(xd[d],'km, ',v,' WAPLS, h: ',vmranges[d]))
            mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, dist=xd[d],abovelat = abovelat) #dist in km!!
            geodist <- fields::rdist.earth(select(mdata$mc, Longitude, Latitude), miles = FALSE)
            
            mod_ls[[d]] <- crossval(WAPLS(sqrt(mdata$mp), mdata$mc[,v]))
            mod_hs[[d]] <- crossval(WAPLS(sqrt(mdata$mp), mdata$mc[,v]), cv.method = "h-block", h.dist = geodist, h.cutoff = vmranges[d])
          }
          names(mod_hs) <- xd
          names(mod_ls) <- xd
          mods <- list(mod_ls,mod_hs)
          names(mods) <-  c('loo','h-block')
          rm(mod_ls,mod_h,mod_l,mod_hs, mdata,geodist)
          saveRDS(mods, file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WAPLS",extraname,".rds"))
          rm(mods)
          gc()
        } # if cvs file is missing
      } # if wapls
      
    } # loop on the variables
    
  } # if WA/WAPLS
  
} # end of function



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