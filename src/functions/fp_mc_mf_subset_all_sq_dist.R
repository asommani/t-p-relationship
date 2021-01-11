time_restriction <- function(fp, min.year=NA, max.year=NA){
  if(is.na(min.year)){min.year <- min(as.numeric(rownames(fp)))}
  if(is.na(max.year)){max.year <- max(as.numeric(rownames(fp)))}
  mask_mis <- as.numeric(rownames(fp)) >= min.year & as.numeric(rownames(fp)) <= max.year
  fp <- fp[mask_mis,]
  fp <- fp[,colSums(fp)!=0]
  return(fp)
  }

# dist in km!!!!!
space_restriction_on_mp_and_mc <- function(mp,mc, fcoord, dist=20000,abovelat = 25, belowlat = 90, abovelon= -180, belowlon = 180){ # dist in km!!!!!
  require(geosphere)# dist in km!!!!!

  mask_distance <- distGeo(fcoord[-3],cbind(mc$Longitude,mc$Latitude)) < (dist*1e+3)
  lats_restrictions <- mc$Latitude >=abovelat & mc$Latitude <= belowlat
  lons_restrictions <- mc$Longitude >=abovelon & mc$Longitude <= belowlon
  mask_sites<- mask_distance & lats_restrictions & lons_restrictions
  
  mp <- mp[mask_sites,]
  mc <- mc[mask_sites,]
  
  notemptytaxa <- colSums(mp)!=0
  notemptysites <- rowSums(mp)!=0
  
  mp_f <- mp[notemptysites,notemptytaxa]
  mc_f <- mc[notemptysites,]
  flist <- list(mp = mp_f,mc=mc_f)
  return(flist)
}


createfossilandmodern_pollen_dataset <-  function(mp,mc,fp,fcoord, dist=20000,abovelat =0, min.year=NA, max.year=NA, remove_artic_cicle = F)
{# second approach where I create a big matrix of pollen column names
  # wahy better
  source(paste0(basedrive,'/sirius/src/pollen_characterization/functions_pollen_charact.R'))
  
  if(is.na(min.year)){min.year <- min(as.numeric(rownames(fp)))}
  if(is.na(max.year)){max.year <- max(as.numeric(rownames(fp)))}
  
  mask_mis <- as.numeric(rownames(fp)) >= min.year & as.numeric(rownames(fp)) <= max.year
  fp <- fp[mask_mis,]
  mask_distance <- distGeo(fcoord[-3],cbind(mc$Longitude,mc$Latitude)) < (dist*1e+3)
  only_above <- mc$Latitude >abovelat
  if (remove_artic_cicle){   only_above <- mc$Latitude >abovelat & mc$Latitude < 70
  } else {  only_above <- mc$Latitude >abovelat}
  mask_sites <- mask_distance & only_above
  
  mp <- mp[mask_sites,]
  #dim(mp)-  dim(fp)
  #dim(fp)
  
  namestoadd <- colnames(mp)[!(colnames(mp) %in% colnames(fp))]
  extendfp <- matrix(0, ncol = length(namestoadd), nrow = dim(fp)[1])
  colnames(extendfp) <- namestoadd
  fp <- cbind(fp,extendfp)
  fp <- fp[, colnames(fp)[which(colnames(fp) %in% colnames(mp))]]
  
  all(colnames(mp) %in% colnames(fp))
  fp <- fp[,colnames(mp)]
  all(colnames(mp) == colnames(fp))
  
  lats <- latclass(mc$Latitude[mask_sites])
  
  allp <- rbind(mp,fp)
  allp <- allp[,which(colSums(allp)!=0)]
  
  details <- c(lats , assign_MIS(rownames(fp)))
  samples <- c(rep("Modern",dim(mp)[1]), rep("Fossil",dim(fp)[1])) #for FMclassif=T
  lreturn <- list(allp,details,samples)
  names(lreturn) <- c("pollen","details","samples")
  return(lreturn)
}



# 
# return_sq_distances <- function(mp,mc,fp,fcoord,min_year=0,max_year = 100000,site_code='', onlysitewhitinkm=20000){
#   moderndata <- space_restriction_on_mp_and_mc(mp=mp,mc=mc, fcoord = fcoord, dist=onlysitewhitinkm)
#   fp <- time_restriction(fp=fp, min.year=min_year, max.year =max_year)
#   allp <- createfossilandmodern_pollen_dataset(mp=moderndata$mp,mc=moderndata$mc, fp = fp, fcoord = fcoord)
#   nmod <- sum(allp[[3]] == "Modern")
#   nfos <- sum(allp[[3]] == "Fossil")
#   
#   
# }

sq_distances <- function(dist,mp,mc,fp,fcoord, min_year = 0,max_year = 100000,site_code='',cexi=1, return.out=F, do.plot=T){
  #By convention, dissimilarity coefficients are defined for proportional data. As the data used
  #in this example are percentages we need to convert them to proportions.
  moderndata <- space_restriction_on_mp_and_mc(mp=mp,mc=mc, fcoord = fcoord, dist=dist)
  fp <- time_restriction(fp=fp, min.year=min_year, max.year =max_year)
  allp <- createfossilandmodern_pollen_dataset(mp=moderndata$mp,mc=moderndata$mc, fp = fp, fcoord = fcoord)
  nmod <- sum(allp[[3]] == "Modern")
  nfos <- sum(allp[[3]] == "Fossil")
  length(allp[[3]])== (nfos+nmod) 
  #50% 90% 0.4354973 0.9133409
  # Squared chord distance values can range from 0.0 to 2.0,
  #with 0.0 indicating identical proportions of species within the samples being compared.
  #I have to divide for 100 to give proportions [0,1], 
  # and further divide by two in order to have q.chord distances in [0,1]
  modern.distances <- as.matrix(paldist(moderndata$mp/100,dist.method="sq.chord"))/2
  modern.distances <- modern.distances[upper.tri(modern.distances)]
  mpquantiles <- quantile(modern.distances, c(.05,.1,.2)) 
  mpquantiles 

  
  fpdistances <- as.matrix(paldist2(allp[[1]][1:nmod,]/100,allp[[1]][(nmod+1):(nmod+nfos),]/100,dist.method="sq.chord"))/2
  mediantop10 <- apply(fpdistances,2,first10)
  names(mediantop10) <- rownames(fp)
  

  if (do.plot){
  plot_sq(mediantop10 = mediantop10, mpquantiles = mpquantiles, cexi=cexi, site_code = site_code, dist=dist) 
}
  if(return.out){
    
    dataout <- list(mediantop10,mpquantiles)
    names(dataout) <- c('mediantop10','mpquantiles')
    
    return(dataout)
  }

  }

plot_sq <- function(mediantop10, mpquantiles, cexi,site_code,dist){
  t <- as.numeric(names(mediantop10))*0.001
  plot(t, mediantop10, xlim = rev(range(t)), ylim=c(0:1), ylab = '',xlab='',cex.axis = cexi*1.4)
  mtext('Sq.chord/2', side = 2, cex = cexi, 2.7)
  mtext('ka BP', side = 1, cex = cexi,2.6)
  
  
  abline(h=mpquantiles[1],lty=5,col='blue3')
  text(max(t)-2, y=mpquantiles[1]-0.03, labels = '5%', cex = cexi, col='blue3')
  abline(h=mpquantiles[2],lty=1,col='blue') #5
  text(max(t)-2, y=mpquantiles[2]+0.03, labels = '10%', cex = cexi,col='blue')
  
  #text(max(t)-2, y=mpquantiles[3]+0.02, labels = '20%', cex = cexi)
  #abline(h=mpquantiles[3],lty=1)
  
  abline(h=mean(mediantop10),lty=3, col='red')
  legend('topleft',legend = paste0(site_code,' ',dist,' km'),bty = 'n', cex=cexi*1.4)
}



first10<- function(x){
  first10closest <- sort(x)[1:10]
  return(median(first10closest))
}
