### useful functions for plotting reconstructions with errors

return_errorbars <- function(predictedvalues,errs, modernvalue_at_site, 
                             Ps=c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")
                             ){
if (v %in% Ps){
  y.low <- predictedvalues - errs
  y.low[y.low < 0] <- 0
  y.high <- predictedvalues + errs
  
  m.low <- max(modernvalue_at_site[1]-modernvalue_at_site[2],0)
  m.high <- modernvalue_at_site[1]+modernvalue_at_site[2]
} else {
  y.low <- predictedvalues - errs
  y.high <- predictedvalues + errs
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
