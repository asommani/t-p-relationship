### useful functions for plotting reconstructions with errors

return_errorbars <- function(arrayofmeanlowandhighval, modernvalue_at_site, 
                             Ps=c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")
                             ){
  predictedvalues <- arrayofmeanlowandhighval['pred',]
  y.low <- arrayofmeanlowandhighval['lowval',]
  y.high <- arrayofmeanlowandhighval['highval',]
if (v %in% Ps){
  y.low[y.low < 0] <- 0
  m.low <- max(modernvalue_at_site[1]-modernvalue_at_site[2],0, na.rm = T)
  m.high <- modernvalue_at_site[1]+modernvalue_at_site[2]
} else {
  m.low <- modernvalue_at_site[1]-modernvalue_at_site[2]
  m.high <- modernvalue_at_site[1]+modernvalue_at_site[2]
}
return(list(y.low=y.low,y.high=y.high,m.low=m.low,m.high=m.high))
}

add_NA_per_ISR <- function(x,y, ISR_threshold=800){
  ISR <- x[-1] - x[-length(x)]
  no.indx.toNA <- sum(ISR > ISR_threshold, na.rm = T)
  if (no.indx.toNA>0){
    for (i in seq(no.indx.toNA)){
      ISR <- x[-1] - x[-length(x)]
      indextoapp <- which.max(ISR)
      print(ISR[indextoapp])
      x <- append(x, NA, after=indextoapp)
      y <- append(y, NA, after=indextoapp)
    }
  }
  return(list(x=x,y=y))
}


add_NA_per_ISR_for_matrix_y <- function(x,matry, ISR_threshold=800){
  require(tibble)
  ISR <- x[-1] - x[-length(x)]
  no.indx.toNA <- sum(ISR > ISR_threshold, na.rm = T)
  if (no.indx.toNA>0){
    for (i in seq(no.indx.toNA)){
      ISR <- x[-1] - x[-length(x)]
      indextoapp <- which.max(ISR)
      print(paste0('ISR:', ISR[indextoapp],', indx: ', indextoapp))
      x <- append(x, NA, after=indextoapp)
      matry <- cbind(matry[,1:indextoapp],rep(NA,dim(matry)[1]),matry[,(indextoapp+1):(dim(matry)[2])])
    }
  }
  return(list(x=x,matry=matry))
}

analogues_quality <- function(medians,quantiles){
  good_analogues <- medians < min(quantiles[1],0.2)
  print(paste0('% of good analogues:, ', round(sum(good_analogues)*100/length(medians),1)))
  
  poor_analogues <- medians > min(quantiles[1],0.2) & medians < min(quantiles[2],0.4)
  print(paste0('% of poor analogues:, ', round(sum(poor_analogues)*100/length(medians),1)))
  
  no_analogues <- medians > min(quantiles[2],0.4)
  print(paste0('% of no analogues:, ', round(sum(no_analogues)*100/length(medians),1)))
 
  return(list(good_analogues = good_analogues, poor_analogues = poor_analogues, no_analogues = no_analogues))
}


load_analogue_quality_for_the_fsites <-function(basedrive,training_ranges, sites){
  #######
  # load object anal_qualities_in_the_sites.Rdata with the qualities of the analogues for each time sample
  if (file.exists(file=paste0(basedrive,'/sirius/data/Processed_data/ranges/anal_qualities_in_the_sites.Rdata'))){
    load(file=paste0(basedrive,'/sirius/data/Processed_data/ranges/anal_qualities_in_the_sites.Rdata'))
  } else {
    source(paste0(basedrive,'/sirius/src/functions/analogs_even_spac_rmin_rmax_funs.R'))
    load(file=paste0(basedrive,'/sirius/data/Processed_data/ranges/quantiles_and_sq_distances.Rdata'))
    anal_qualities_in_the_sites <- list()
    for (s in sites){
      print(s)
      anal_dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=500)
      print('MAT')
      qandm <- allsites_quantandmedian_per_dist[[s]][[as.character(max(anal_dists))]]
      anal_quality_mat<- analogues_quality(qandm$medians,qandm$quantiles)
      print('WA, WAPLS')
      mediawa <- array(dim= c(length(anal_dists[-1]),length(qandm$medians)),dimnames= list(anal_dists[-1],names(qandm$medians)))
      quantwa <- array(dim= c(length(anal_dists[-1]),length(qandm$quantiles)),dimnames= list(anal_dists[-1],names(qandm$quantiles)))
      for (d in anal_dists[-1]){
        mediawa[as.character(d),] <- allsites_quantandmedian_per_dist[[s]][[as.character(d)]]$medians
        quantwa[as.character(d),] <- allsites_quantandmedian_per_dist[[s]][[as.character(d)]]$quantiles
      }
      anal_quality_wa <- analogues_quality(apply(mediawa, 2, mean),apply(quantwa, 2, mean))
      anal_qualities_in_the_sites[[s]] <- list(MAT=anal_quality_mat,WA=anal_quality_wa)
      save(anal_qualities_in_the_sites,file=paste0(basedrive,'/sirius/data/Processed_data/ranges/anal_qualities_in_the_sites.Rdata'))
    }
  }
  return(anal_qualities_in_the_sites)
}

summary_analogues_quality <- function(goodbool,poorbool,noanalbool){
  print(paste0('% of good analogues:, ', round(sum(goodbool)*100/length(goodbool),1)))
  print(paste0('% of poor analogues:, ', round(sum(poorbool)*100/length(poorbool),1)))
  print(paste0('% of no analogues:, ', round(sum(noanalbool)*100/length(noanalbool),1)))
}

get_real_h_dist <- function(site,v){
  mod_ls <- readRDS(file = paste0(basedrive,"/sirius/datasets/Models_CV/",site,"/",v,"_",site,"_CV_WA_loo.rds"))
  source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
  mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
  miny = mis_transitions[2];maxy = mis_transitions[5]
  xlims <- c(maxy,miny)
  fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
  fcoord <- foss.meta[[s]]$coord
  mod.poll <- mp <- modern.poll.db[[s]]
  mod.clim <- mc <- modern.clim.db[[s]]
  xd <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=50)
  vmranges <- rep(NA, length(xd)) #h determined with variogram
  names(vmranges) <- xd
  for (d in seq(length(xd))){
    mod_l <- mod_ls[[d]]
    #residuals of the WA cv
    wa.resid <- residuals(mod_l, cv = TRUE)
    #detrend to remove edge effects (loess with span = 0.1) 
    mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, dist=xd[d], abovelat = 25)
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
    vmranges[d] <- round(vm$range[2],0)
  } #loop on distances for h determination
  return(vmranges)
}

