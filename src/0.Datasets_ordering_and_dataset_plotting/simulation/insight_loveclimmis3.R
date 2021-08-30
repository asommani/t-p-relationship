load("stacywork/sirius/temp/array_LOVECLIMMis3.Rdata")

library(zoo)
library(nest)

  low_filters <- c(100,500,1000,2000,3000,5000,7000,10000)*0.001
  high_filters <- c(rep(1000,2),rep(10000,5),100000)*0.001

insight.LOVECLIMMis3 <- array(dim= c(dim(array.LOVECLIMMis3)[1:3], length(low_filters)))


dimnames(insight.LOVECLIMMis3)[[1]] <- dimnames(array.LOVECLIMMis3)[[1]] # sites
dimnames(insight.LOVECLIMMis3)[[2]] <- dimnames(array.LOVECLIMMis3)[[2]] # clim variables
dimnames(insight.LOVECLIMMis3)[[3]] <- dimnames(array.LOVECLIMMis3)[[3]] # time
dimnames(insight.LOVECLIMMis3)[[4]] <- low_filters 


# filter: between maxfreq and min freq
# trend: above maxfreq
# smooth: above minfreq
# detrend: below minfreq

time_core <- as.numeric(dimnames(array.LOVECLIMMis3)[[3]])

# loop on clim variables
for (i in dimnames(array.LOVECLIMMis3)[[2]]){ 
  print(i)
  # loop on sites
  for (j in dimnames(array.LOVECLIMMis3)[[1]]){
    print(j)
    tszoo <- zoo(array.LOVECLIMMis3[j,i,,1],order.by = time_core)
    
    
    for (z in 1:length(low_filters)){
      print(low_filters[z])
      insight.LOVECLIMMis3[j,i,,as.character(low_filters[z])] <- gaussbandpass(tszoo,low_filters[z],high_filters[z])$filt
      
    }
    
  }
}
save(insight.LOVECLIMMis3,file="/stacywork/sirius/temp/insight_LoveclimMis3.Rdata")
