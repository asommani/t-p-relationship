#Functions for CRU data 
es <- function(Temp){ 
  es = 6.1094*exp(17.625*Temp/(Temp +243.04))
  return(es)}

plot_CRU_slices <- function(CRUslice, title ="",colorbarlab = "",
                            colp=rev(terrain.colors(255)), 
                            moveticks = NA, colNAs='transparent'){
  r <- raster(t(CRUslice), xmn=min(lon), xmx=max(lon), ymn=min(lat), ymx=max(lat), crs=CRS("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs+ towgs84=0,0,0"))
  r <- flip(r, direction='y')
  #png(paste0(plotdrive_temp,"/PET.png"), width = 654, height =505)
  if (is.na(moveticks)){
    plot(r, main=title, col=colp, colNA=colNAs)
  } else {plot(r, main=title, col=colp, colNA=colNAs, breaks=moveticks)} #, xlab= 'Longitude', ylab = 'Latitude') #it's raster plot!
  #rotation = 0
  rotation = 0
  text(x = 210, y = 60, labels = colorbarlab, xpd = NA,srt = rotation, cex = 1)
}

correlation_array_nc_element_wise <- function(Ts,Ps){
  corr.matix <- array(dim = dim(Ts)[c(1,2)])
  for (i in seq(dim(Ts)[1])){
    for (j in seq(dim(Ts)[2])){
      corr.matix[i,j] <- cor(Ts[i,j,],Ps[i,j,])
    }
  }
  return(corr.matix)
}

correlation_vect_latitudinal_element_wise <- function(Tslat,Pslat){
  corr.vect <- array(dim = dim(Tslat)[1])
  for (i in seq(dim(Tslat)[1])){
    corr.vect[i] <- cor(Tslat[i,],Pslat[i,])
  }
  return(corr.vect)
}

annual_mean_values <- function(Ts){  #Ts 3d array of temperature values
  if (dim(Ts)[3]%%12 != 0){return(print("Error, years not complete!"))}
  else {
    i=1
    no.years <- dim(Ts)[3]/12
    Tsann <- array(dim = c(dim(Ts)[c(1,2)],no.years))
    for (z in c(1:no.years)){
      index <- 1 + 12*(z-1)
      Tsann[,,z] <- apply(Ts[,,index:(index+11)],c(1,2),mean, na.rm=TRUE)
    }
  }
  return(Tsann)
}

annual_sum_values <- function(Ps){
  if (dim(Ps)[3]%%12 !=0){return(print("Error, years not complete!"))}
  else {
    i=1
    no.years <- dim(Ps)[3]/12
    Psann <- array(dim = c(dim(Ps)[c(1,2)],no.years))
    for (z in c(1:no.years)){
      index <- 1 + 12*(z-1)
      Psann[,,z] <- apply(Ps[,,index:(index+11)],c(1,2),sum)
    }
  }
  return(Psann)
}



nyears_mean_values <- function(Tsannual, nyearmean){  #Ts 3d array of temperature values
  nmeans <- dim(Tsannual)[3]%/%nyearmean
  Tsnyr <- array(dim = c(dim(Tsannual)[c(1,2)],nmeans))
  maxindex <- seq(to=dim(Tsannual)[3], by=nyearmean, length.out = nmeans)
  for (i in c(1:nmeans)){

  Tsnyr[,,i] <- apply(Tsannual[,,(maxindex[i]-nyearmean+1):maxindex[i]],c(1,2),mean, na.rm=TRUE)
  }
  return(Tsnyr)
}
