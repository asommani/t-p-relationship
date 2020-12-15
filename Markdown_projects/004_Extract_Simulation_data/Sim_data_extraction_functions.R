

extract4closest<- function(fcoord, simpoints){
sortdistances <- sort(distGeo(simpoints, fcoord[-3]),index=T)
closest4grid <- simpoints[sortdistances$ix[1:4],]
closests <- cbind(closest4grid,distGeo(closest4grid, fcoord[-3]))
#colnames(closests) <- c('lon','lat','distance')
return(closests)
}


# arrayofgridcoords <- coord_MODEL_ARRAY
# array_modelouput <- modvars[['Tmonth']]
# s <- 'FAR'

extract_wm_of_model_output<- function(arrayofgridcoords, array_modelouput,s, lonlattime=T){
  if (lonlattime){
  vs <- array_modelouput[as.character(arrayofgridcoords[s,,1]),as.character(arrayofgridcoords[s,,2]),] #lon lat time for Loveclim and famous
  wt_vs <- apply(vs, 3, weighted.mean)
  
  } else{
    
    vs <- array_modelouput[,as.character(arrayofgridcoords[s,,1]),as.character(arrayofgridcoords[s,,2])] #time lon lat, for BBC 
  wt_vs <- apply(vs, 1, weighted.mean)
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

