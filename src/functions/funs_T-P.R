# T-P functions 
library(EnvStats)
gammapar <- function(obs.unbiased){suppressWarnings(egamma(obs.unbiased,method = 'mle')$parameters)}
# suppressWarnings(egamma(pann1_unbiased,method = 'bcmle')$parameters)
# suppressWarnings(egamma(pann1_unbiased,method = 'mme')$parameters)
# suppressWarnings(egamma(pann1_unbiased,method = 'mmue')$parameters)
#method=c('mle',"bcmle",'mme','mmue')

prc.ch.vet <- function(y_vec){return((y_vec[-1]/y_vec[-length(y_vec)]-1)*100)}
prc.anom <- function(y_vec,anomaly='mean'){
  if (anomaly=='mean'){ret<-((y_vec/mean(y_vec,na.rm=T))-1)*100}
  else {ret<-((y_vec/anomaly)-1)*100}
  return(ret)}

per_ch_per_degree_inc <- function(t_vec,y_vec){
  return(((y_vec[-1]/y_vec[-length(y_vec)]-1)*100)/(t_vec[-1]-t_vec[-length(t_vec)]))
}

prc.ch <- function(v2,v1){return(((v2/v1)-1)*100)}

ave_prec_arr <- function(pann2,pann1,wi,incl.par = F){
  tp <- 'bias'
  if (incl.par){ 
    averaged_changes_glob_prec <- array(dim = c(2,6), dimnames = list(c('Par','Real'),c('Mean %','SD %',"Skew %","Ex.Kurt %","Shape %","Rate %")))
    
    shape1 <- wtd.gammashape(pann1,wi); shape2 <- wtd.gammashape(pann2,wi); rate1 <- wtd.gammarate(pann1,wi); rate2 <- wtd.gammarate(pann2,wi);
    
    averaged_changes_glob_prec[1,1] <- prc.ch(shape2/rate2,shape1/rate1)
    averaged_changes_glob_prec[1,2]<- prc.ch(sqrt(shape2)/rate2,sqrt(shape1)/rate1)
    averaged_changes_glob_prec[1,3] <- prc.ch(2/sqrt(shape2),2/sqrt(shape1))
    averaged_changes_glob_prec[1,4]<-prc.ch(6/shape2,6/shape1)
    #averaged_changes_glob_prec[1,5] <-prc.ch(shape2,shape1) 
    #averaged_changes_glob_prec[1,6] <- prc.ch(rate2,rate1)
    averaged_changes_glob_prec[2,5] <- (wtd.gammashape(pann2,wi)/wtd.gammashape(pann1,wi)-1)*100 # 3.2% increase in the shape (skewness)
    averaged_changes_glob_prec[2,6] <- (wtd.gammarate(pann2,wi)/wtd.gammarate(pann1,wi)-1)*100 #1.18% increase in the rate
    averaged_changes_glob_prec[2,1] <- (weighted.mean(pann2,wi,na.rm = T)/weighted.mean(pann1,wi,na.rm = T) -1)*100
    averaged_changes_glob_prec[2,2]<-(-1+sqrt(var.wtd(pann2,wi,type=tp))/sqrt(var.wtd(pann1,wi,type=tp)))*100
    # maybe this kurtosis and skewness are biased!
    averaged_changes_glob_prec[2,3]<-(-1+wtd.skewness(pann2,wi)/wtd.skewness(pann1,wi))*100
    averaged_changes_glob_prec[2,4]<-((wtd.kurtosis(pann2,wi)/wtd.kurtosis(pann1,wi)) -1)*100
    
  } else {
  averaged_changes_glob_prec <- array(dim = 6, dimnames = list(c('Mean %','SD %',"Skew %","Ex.Kurt %","Shape %","Rate %")))
  averaged_changes_glob_prec[5] <- (wtd.gammashape(pann2,wi)/wtd.gammashape(pann1,wi)-1)*100 # 3.2% increase in the shape (skewness)
  averaged_changes_glob_prec[6] <- (wtd.gammarate(pann2,wi)/wtd.gammarate(pann1,wi)-1)*100 #1.18% increase in the rate
  averaged_changes_glob_prec[1] <- (weighted.mean(pann2,wi,na.rm = T)/weighted.mean(pann1,wi,na.rm = T) -1)*100
  averaged_changes_glob_prec[2]<-(-1+sqrt(var.wtd(pann2,wi,type=tp))/sqrt(var.wtd(pann1,wi,type=tp)))*100
  # maybe this kurtosis and skewness are biased!
  averaged_changes_glob_prec[3]<-(-1+wtd.skewness(pann2,wi)/wtd.skewness(pann1,wi))*100
  averaged_changes_glob_prec[4]<-((wtd.kurtosis(pann2,wi)/wtd.kurtosis(pann1,wi)) -1)*100
  }
  return(averaged_changes_glob_prec)
}

ave_prec_arr_from_unbias <- function(pann2_unbias,pann1_unbias,incl.fit = F,gamma2=NULL,gamma1=NULL){
  if (incl.fit){ 
    
    averaged_changes_glob_prec <- array(dim = c(2,6), dimnames = list(c('Fit','Sample'),c('Mean %','SD %',"Skew %","Ex.Kurt %","Shape %","Rate %")))
    shape1 <- gamma1[1];rate1 <- 1/gamma1[2];shape2 <- gamma2[1];rate2 <- 1/gamma2[2];
    
    averaged_changes_glob_prec[1,1] <- prc.ch(shape2/rate2,shape1/rate1)
    averaged_changes_glob_prec[1,2]<- prc.ch(sqrt(shape2)/rate2,sqrt(shape1)/rate1)
    averaged_changes_glob_prec[1,3] <- prc.ch(2/sqrt(shape2),2/sqrt(shape1))
    averaged_changes_glob_prec[1,4]<-prc.ch(6/shape2,6/shape1)
    averaged_changes_glob_prec[1,5] <-prc.ch(shape2,shape1) 
    averaged_changes_glob_prec[1,6] <- prc.ch(rate2,rate1)
    
    averaged_changes_glob_prec[2,1] <- prc.ch(mean(pann2_unbias),mean(pann1_unbias))
    averaged_changes_glob_prec[2,2]<- prc.ch(sd(pann2_unbias),sd(pann1_unbias))
    # skewness "asymmetry"
    averaged_changes_glob_prec[2,3]<- prc.ch(skewness(pann2_unbias),skewness(pann1_unbias))
    # Excess kurtosis ("tailedness")
    averaged_changes_glob_prec[2,4]<-prc.ch(kurtosis(pann2_unbias),kurtosis(pann1_unbias))
    
    averaged_changes_glob_prec[2,5] <- prc.ch(gammashape(pann2_unbias),gammashape(pann1_unbias))
    averaged_changes_glob_prec[2,6] <- prc.ch(gammarate(pann2_unbias),gammarate(pann1_unbias))
 
  } else {
    averaged_changes_glob_prec <- array(dim = 6, dimnames = list(c('Mean %','SD %',"Skew %","Ex.Kurt %","Shape %","Rate %")))
    averaged_changes_glob_prec[1] <- prc.ch(mean(pann2_unbias),mean(pann1_unbias))
    averaged_changes_glob_prec[2]<- prc.ch(sd(pann2_unbias),sd(pann1_unbias))
    # skewness "asymmetry"
    averaged_changes_glob_prec[3]<- prc.ch(skewness(pann2_unbias),skewness(pann1_unbias))
    # Excess kurtosis ("tailedness")
    averaged_changes_glob_prec[4]<-prc.ch(kurtosis(pann2_unbias),kurtosis(pann1_unbias))
    
    averaged_changes_glob_prec[5] <- prc.ch(gammashape(pann2_unbias),gammashape(pann1_unbias))
    averaged_changes_glob_prec[6] <- prc.ch(gammarate(pann2_unbias),gammarate(pann1_unbias))
  }
  
  return(averaged_changes_glob_prec)
}


