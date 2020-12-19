
get.evenly.spaced.samples <- 
  function(mod.clim, fcoord, minkm =1200000, abovelat = 25, ngroups =62){
    d_to_s <- distGeo(fcoord[-3],cbind(mod.clim$Longitude,mod.clim$Latitude))
    initial_sites <- sum(d_to_shl < minkm & mod.clim$Latitude > abovelat)
    tot_sites <- sum(mod.clim$Latitude > abovelat)
    smplsteps <- floor((tot_sites-initial_sites)/ngroups)
    samples <- seq(initial_sites,tot_sites,by=smplsteps)
    d_sorted <- sort(d_to_s,index=T)
    dists_evensmpl <- rep(NA, length(samples))
    for (s in seq(length(samples))){
      dists_evensmpl[s] <- ceiling(d_sorted$x[samples[s]]*0.1)*10
    }
    return(dists_evensmpl) 
  }
get_no_of_smpl_per_distance <- function(mod.clim,fcoord, dists,abovelat = 25){
  d_to_s <- distGeo(fcoord[-3],cbind(mod.clim$Longitude,mod.clim$Latitude))
  for (d in seq(length(dists))){
    mask_dist <- (d_to_shl < dists[d] & mod.clim$Latitude > abovelat)
    nsamples_per_dist[d] <- sum(mask_dist)
  }
  ndiff <- nsamples_per_dist[-1] - nsamples_per_dist[-length(nsamples_per_dist)]
  l <- list(nsamples_per_dist,dists,ndiff)
  names(l) <- c('nsmpl','ndiff')
  return(list(nsamples_per_dist,ndiff))
}