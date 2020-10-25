# x samples
# wi wi,na.rm=T

#https://juliastats.org/StatsBase.jl/stable/weights/

var.wtd <- function(x,wi,type = 'anal'){ #biased, frequency weights, analytical weights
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
 
# Gamma dist.
wtd.gammashape <- function(x,wi,type ='bias'){return((weighted.mean(x,wi,na.rm=T)**2)/var.wtd(x,wi,type=type))} #k = alpha
wtd.gammarate <- function(x,wi,type ='bias'){return(weighted.mean(x,wi,na.rm=T)/var.wtd(x,wi,type=type))} #beta = 1/theta
wtd.dgamma <- function(x,wi,type='bias'){return(dgamma(gammaxx(x),shape = wtd.gammashape(x,wi,type=type),rate = wtd.gammarate(x,wi,type=type)))}
gammaxx <- function(x,l=1000){ return(seq(min(x,na.rm = T),max(x,na.rm = T),length=l))}
gammashape <- function(x){return((mean(x,na.rm = T)**2)/var(x,na.rm = T))} #k = alpha
gammarate <- function(x){return(mean(x,na.rm = T)/var(x,na.rm = T))} #beta = 1/theta

### wtd skew and kurt (biased)
wtd.skewness <- function(x,wi){ mu <- weighted.mean(x,wi,na.rm = T)
return(weighted.mean((x-mu)**3, wi,na.rm = T)/ ( weighted.mean((x-mu)**2, wi,na.rm = T)**(3/2) ))
}
wtd.kurtosis <- function(x,wi, type='ex'){ #'ex' #'kurt'
  mu <- weighted.mean(x,wi,na.rm = T)
  kurt <- weighted.mean((x-mu)**4, wi,na.rm = T)/ ( weighted.mean((x-mu)**2, wi,na.rm = T)**2 )
  if (type == 'ex'){return(kurt -3)} else if (type =='kurt'){return(kurt)}
}

sample_cru<- function(obs.array,size,na.rm=T){ #sample_cru_obs_correcting_for_lats
  trang <- dim(obs.array)[3]
  t_indexes <- sample.int(trang,size=size, replace = T)
  lon_indexes <- sample.int(dim(obs.array)[1],size=size, replace = T)
  lat_indexes <- asin((runif(size)*2 - 1)) #sample from unif and then invert
  lat_indexes <- (lat_indexes*180)/pi
  lat_indexes <- ceil((lat_indexes+90)*2)
  indexes<- cbind(lon_indexes,lat_indexes,t_indexes)
  sampled_obs <- obs.array[indexes]
  if (na.rm){sampled_obs<- sampled_obs[!is.na(sampled_obs)]}
  return(sampled_obs)
}



# Add test!
#### gofTest inspection
####
# library(EnvStats) #gofTest() goodness of fit for various distributions (gamma)
# ?gofTest
# 
# pann1_small <- sample(pann1[!is.na(pann1)],5000, prob = ppp[!is.na(pann1)])
# pann2_small <- sample(pann1[!is.na(pann2)],5000, prob = ppp[!is.na(pann2)])
# pann2_small[pann2_small==0] <-1
# pann1_small[pann1_small==0] <-1
# # Shapiro-Wilk generalized goodness-of-fit test
# # gof.list <- gofTest(pann1_small, distribution = "gamma")
# # gof.list$distribution.parameters
# # gof.list
# # same but but use the bias-corrected mle
# gof.list3 <- gofTest(pann1_small, distribution = "gamma", 
#         est.arg.list = list(method = "bcmle"))
# gof.list3
# # Chi-squared goodness-of-fit test (estimated parameters)
# gof.list4 <-  gofTest(pann1_small, test = "chisq", distribution = "gamma",est.arg.list = list(method = "bcmle"))
# gof.list4
# gof.list4$distribution.parameters
# gof.list3$distribution.parameters
# 
# # Komogorov-Smirnov goodness-of-fit test (pre-specified parameters)
# # ProUCL Version of Komogorov-Smirnov goodness-of-fit test 
# # *max 1000 samples!*
# # for a Gamma Distribution (estimated parameters)
# # pann1_small <- sample(pann1[!is.na(pann1)],1000, prob = ppp[!is.na(pann1)])
# # pann1_small[pann1_small==0] <-1
# # 
# # gof.list2 <-   gofTest(pann1_small, test = "proucl.ks.gamma", distribution = "gamma")
# # gof.list2
# 
                                       
                                       