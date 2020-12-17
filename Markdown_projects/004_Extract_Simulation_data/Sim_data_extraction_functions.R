
#fcoord <- fcordinate[[1]]
#simpoints <- set_of_simulation_points

extract4closest<- function(fcoord, simpoints){
sortdistances <- sort(distGeo(simpoints, fcoord[-3]),index=T)
indexclosesites <-  sortdistances$ix[sortdistances$x < 500000]
closest4grid <- simpoints[indexclosesites,]
closests <- cbind(closest4grid,distGeo(closest4grid, fcoord[-3]))
colnames(closests) <- c('lon','lat','distance')
return(closests)
}


#arrayofgridcoords <- coord_MODEL_ARRAY[['FAR']]
#array_modelouput <- modvars[['Tann']]


extract_wm_of_model_output<- function(arrayofgridcoords, array_modelouput, lonlattime=T){
  if (lonlattime){
    vs <- array(dim = c(dim(arrayofgridcoords)[1],dim(array_modelouput)[3])) 
    
    for (i in seq(dim(arrayofgridcoords)[1])){
    vs[i,] <- array_modelouput[as.character(arrayofgridcoords[i,1]),as.character(arrayofgridcoords[i,2]),] #lon lat time for Loveclim and famous
    }
    wt_vs <- apply(vs, 2, weighted.mean, w = 1/arrayofgridcoords[,3])
    
  } else{
    vs <- array(dim = c(dim(arrayofgridcoords)[1],dim(array_modelouput)[1])) 
    
    for (i in seq(dim(arrayofgridcoords)[1])){
      vs[i,] <- array_modelouput[,as.character(arrayofgridcoords[i,1]),as.character(arrayofgridcoords[i,2])] #time lon lat, for BBC extracted by Nils
    }
    wt_vs <- apply(vs, 2, weighted.mean, w = 1/arrayofgridcoords[,3])
  }
  return(wt_vs)
}





transform_longitudes <- function(lons){
  tlons <- rep(NA,length(lons))
  for (i in 1:length(lons)){
    if (lons[i] <= 180){
      tlons[i] = lons[i]
    } else {tlons[i] = lons[i]-360}
  }
  return(tlons)}

'%!in%' <- function(x,y)!('%in%'(x,y))

