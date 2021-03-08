arrayexmp <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/tmp_annual_1901-2019.rds"))
lon <- as.numeric(dimnames(arrayexmp)[[1]])
lat <- as.numeric(dimnames(arrayexmp)[[2]])
rm(arrayexmp)
library(raster)
#Functions for CRU data 
es <- function(Temp){ 
  es = 6.1094*exp(17.625*Temp/(Temp +243.04))
  return(es)}

# plot(c(-40:50),SSmicmen(-40:50, 17.625, 243.04),'l') the exponential value varies between -3 an 3!

#fit_cc <- function(a,b,c,x){return(a*exp(((b*x)/(x +c))))}


 es_simplified = function(Temp){
  A = 6.11 #hPa
  beta = 0.068 #Celsius^-1 #15 degree ~ global mean T
  return(A*exp(beta*Temp))
}

# des <- function(x){ #derivative of CC
#   a <- 6.1094
#   b <- 17.625
#   c <- 243.04
#   return(a*b*c*exp(b*x/(c+x))/((c+x)^2))
# }

weighted_global_mean <- function(lonlatmatrix, wi= rep(cos(lat*pi/180), each=length(lon))){return(weighted.mean(as.vector(lonlatmatrix),wi,na.rm=T))}
weighted_global_sd <- function(lonlatmatrix, wi= rep(cos(lat*pi/180), each=length(lon)),type='anal'){return( sqrt(var.wtd(as.vector(lonlatmatrix), wi,type=type) ))} # fun defined in stat_fun.R


plot_CRU_slices <- function(CRUslice, title ="",colorbarlab = "",
                            colp=rev(terrain.colors(255)), 
                            moveticks = NA, colNAs='transparent', legend= NULL){
  r <- raster(t(CRUslice), xmn=min(lon), xmx=max(lon), ymn=min(lat), ymx=max(lat), crs=CRS("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs+ towgs84=0,0,0"))
  r <- flip(r, direction='y')
  
  if (is.null(legend)){
    legge=T} else {legge=legend}
  #png(paste0(plotdrive_temp,"/PET.png"), width = 654, height =505)
  if (is.na(moveticks)){
    plot(r, main=title, col=colp, colNA=colNAs, legend=legge)
  } else {plot(r, main=title, col=colp, colNA=colNAs, breaks=moveticks,legend=legge)} #, xlab= 'Longitude', ylab = 'Latitude') #it's raster plot!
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

correlation_vect_latitudinal_element_wise <- function(Tslat,Pslat){ #it's same also for longitudes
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



nyears_mean_values <- function(Tsannual, nyearmean,broadcast=T){  #Ts 3d array of temperature values
  if (length(dim(Tsannual))==3){
  timelength <- dim(Tsannual)[3]
  nmeans <- timelength%/%nyearmean
  Tsnyr <- array(dim = c(dim(Tsannual)[c(1,2)],nmeans))
  
  if(!broadcast){
  maxindex <- seq(to=dim(Tsannual)[3], by=nyearmean, length.out = nmeans)
    for (i in c(1:nmeans)){
  
    Tsnyr[,,i] <- apply(Tsannual[,,(maxindex[i]-nyearmean+1):maxindex[i]],c(1,2),mean, na.rm=TRUE)
    }
  } else{
  indexing <- matrix(c(nyearmean:timelength),nrow = nmeans)
  broadTS <- array(Tsannual[,,indexing],dim = c(dim(Tsannual)[c(1,2)],nyearmean,nmeans))
  Tsnyr <-  apply(broadTS, c(1,2,4), mean, na.rm=T)
  }
  
  } else if (is.null(dim(ts_global))){
    timelength <- length(Tsannual)
    nmeans <- timelength%/%nyearmean
    Tsnyr <- rep(NA,nmeans)
    maxindex <- seq(to=length(Tsannual), by=nyearmean, length.out = nmeans)
    #lowindex <- (maxindex-nyearmean+1)
    
      for (i in c(1:nmeans)){
        Tsnyr[i] <- mean(Tsannual[(maxindex[i]-nyearmean+1):maxindex[i]], na.rm = T)
      }
   }
  
  return(Tsnyr)
  
  # test function
  # ptm <- proc.time()
  # m1 <- nyears_mean_values(tmp.annual,5)
  # proc.time() - ptm #60sec
  # gc()
  # ptm <- proc.time()
  # m2 <- nyears_mean_values(tmp.annual,5,broadcast = F)
  # proc.time() -ptm #66 sec 
  # # broadcasting i slightly faster.
  # all(round(m1,0)==round(m2,0),na.rm=T) #True
}



# lat_weighted_mean <- function(zonal_values, lats){
#   w <- cos(lats*pi/180)
#   weightedmean <- sum(w*zonal_values, na.rm = T)/sum(w[!is.na(zonal_values)])
#   return(weightedmean)
# }  #just use implemented function weighted.mean!
