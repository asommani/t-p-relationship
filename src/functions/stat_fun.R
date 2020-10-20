# x samples
# wi weights

#https://juliastats.org/StatsBase.jl/stable/weights/

weighted.var <- function(x,wi,type = 'anal'){ #biased, frequency weights, analytical weights
  # type = c('anal','freq','bias')
  # anal default!
  
  V1 <- sum(wi[!is.na(x)])
  V2 <- sum(wi[!is.na(x)]**2)
  mu <-  weighted.mean(x,wi, na.rm=T)
  S <- sum(wi*(x-mu)**2,na.rm = T)
  
  if (type == 'anal'){return( S*(V1/(V2**2-V1)) ) #unbiased estimator for analytical weights (non-random, describe importance of a certain variable, the one I need for weighting the lat lon)
  } else if (type == 'freq'){return(S/(V1-1)) #unbiased estimator for frequency weights (random)
    } else if (type == 'bias') {return(S/V1) #biased weighted sample variance 
      }
}
  
weighted.scaling <- function(x,wi,type ='anal'){
  return((x - weighted.mean(x,wi,na.rm=T))/sqrt(weighted.var(x,wi,type)))
  }                                
                                       
                                       
                                       