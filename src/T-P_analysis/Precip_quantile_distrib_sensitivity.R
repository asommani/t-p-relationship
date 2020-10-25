#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
plotdrive <- paste0(basedrive,'/sirius/plots/Precipitation_T-P_CC/hystorical')
source(paste0(basedrive,"/sirius/src/functions/stat_fun.R"))
source(paste0(basedrive,"/sirius/src/T-P_analysis/funs_T-P.R"))
source(paste0(basedrive,"/sirius/src/CRU/CRU_funs.R"))

library(Hmisc) # weighted cumulatives
library(zoo)
#library(pracma) #trapz() #area under curve
library(weights) #wtd.hist
library(gridExtra)
library(plotrix) 
library(EnvStats) #gofTest() goodness of fit for various distributions (gamma)
library(nest)

pre.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/pre_annual_1901-2019.rds"))
tmp.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/tmp_annual_1901-2019.rds"))

#wi= rep(rep(cos(lat*pi/180), each=dim(tmp.annual)[1]), dim(tmp.annual)[3])
lat <- as.numeric(dimnames(tmp.annual)[[2]])

ts_latitudes <-apply(tmp.annual,c(2,3),mean,na.rm=T)
ps_latitudes <-apply(pre.annual,c(2,3),mean,na.rm=T)
wilat = rep(cos(lat*pi/180), each=dim(tmp.annual)[1])


#### global average changes increase:
######
ranget <- 30
pann1 <- pre.annual[,,1:ranget]
pann2 <- pre.annual[,,(119-ranget+1):119]

wi= rep(rep(cos(lat*pi/180), each=dim(tmp.annual)[1]), ranget)
t1 <- weighted.mean(tmp.annual[,,1:ranget],wi,na.rm = T)
t2 <- weighted.mean(tmp.annual[,,(119-ranget+1):119],wi,na.rm = T)
p1 <- wtd.quantile(pann1, weights =  wi, probs=seq(.01,.99,by=0.01))
p2 <- wtd.quantile(pann2, weights =  wi, probs=seq(.01,.99,by=0.01))
p1m <- weighted.mean(pann1,wi,na.rm = T)
p2m <- weighted.mean(pann2,wi,na.rm = T)
increases <- (p2/p1 - 1)*100/(t2-t1)

# increases
# (p2m/p1m -1)*100/(t2-t1) #mean increase %/°C #2.1 %/C
# p2m # 64% q 
# p1m # 64% q 

pdf(paste0(plotdrive,"/",ranget,"-yrs_quantile_global_P_incease.pdf"),width = 5, height = 6)
par(mfrow=c(2,1))
par(mar=c(4, 4, 2, 1))
plot(seq(.01,.99,by=0.01),increases,type='l', ylab ='%/°C',xlab = 'Quantile',main = 'Quantile global precip. increase with temp.')
abline(h=0,lty=3,col='gray')
par(mar=c(4, 4, 2, 1))
plot(seq(.01,.99,by=0.01),increases,ylim = c(0,6),type='l', ylab ='%/°C',xlab = 'Quantile',main='')
abline(h=0,lty=3,col='gray')
dev.off()


legenwrite <- function(x,yrs,wi,type){return(paste0('\n shape= ',round(wtd.gammashape(x,wi,type),3),', rate= ', round(wtd.gammarate(x,wi,type),3)))}
tp <- 'bias'

ch.pre.table <- ave_prec_arr(pann2,pann1,wi,incl.par = T)
dimnames(ch.pre.table)[[2]]<-paste0(dimnames(ch.pre.table)[[2]],"/°C")
ch.pre.table <- as.data.frame(signif(ch.pre.table/(t2-t1),3))

pdf(paste0(plotdrive,"/",ranget,"-yrs_distribution_changes.pdf"),width = 7, height = 5)
par(mfrow=c(1,1))
par(mar =c(10.1, 4.1, 4.1, 2.1))
wtd.hist(pann1,weight=wi, freq=F,col=adjustcolor('red',0.5),breaks = 150,main='Pann hist. of first and last 30yr of 1901-2019',xlab='[mm/yr]')
wtd.hist(pann2,weight=wi, freq=F,col=adjustcolor('blue',0.5),breaks = 150,add=T)
lines(gammaxx(pann1),wtd.dgamma(pann1,wi,type=tp),'l',col='red')
lines(gammaxx(pann2),wtd.dgamma(pann2,wi,type=tp),'l',col='blue')
legend('topright', legend = c(paste0('1901-1930',legenwrite(pann1,ranget,wi,type = tp)),' ',paste0('1990-2019',legenwrite(pann2,ranget,wi,type=tp))),
       col=c('red',NA,'blue'),lty=1,bty = 'n')
addtable2plot(-1500,-8e-04,ch.pre.table,bty="n",display.rownames=TRUE,hlines=TRUE,
              vlines=TRUE,title="")
dev.off()
#### Estimating shape and rate parameters!
# sampling distribution such that it is not biased towards the poles
### great sampling:
#
# pann1_unbiased <- sample_cru(pann1,1e+08) #1e+08 appropriate lenght for a precision of 0.001
# pann2_unbiased <- sample_cru(pann2,1e+08)
# weighted.mean(pann2,wi,na.rm = T)/weighted.mean(pann1,wi,na.rm = T)
# mean(pann2_unbiased)/mean(pann1_unbiased)
# #1.019813
# var.wtd(pann2,wi)/var.wtd(pann1,wi)
# var(pann2_unbiased)/var(pann1_unbiased)
# wtd.hist(pann2,weight=wi, freq=F,col=adjustcolor('blue',0.5),breaks = 150,main='Pann hist. of first and last 30yr of 1901-2019',xlab='[mm/yr]')
# hist(pann2_unbiased, add=T, breaks=150,col='green',freq = F)
# wtd.hist(pann1,weight=wi, freq=F,col=adjustcolor('red',0.5),breaks = 150,add=T)
# hist(pann1_unbiased, add=T, breaks=150,col='green',freq = F)
# Woah! super nice!

unbiased_distrib <- F
if (unbiased_distrib){
legenwrite.fit <- function(gammaX){return(paste0('\n shape= ',round(gammaX[1],3),', rate= ', round(1/gammaX[2],3)))}
pann1_unbiased <- sample_cru(pann1,2e+08) #1e+08 appropriate lenght for a precision of 0.001
pann2_unbiased <- sample_cru(pann2,2e+08) #but 2e+08 gives also a better value for the kurtosis
gamma1 <- gammapar(pann1_unbiased)
gamma2 <- gammapar(pann2_unbiased)
fit.pre.table <- ave_prec_arr_from_unbias(pann2_unbiased,pann1_unbiased,incl.fit = T,gamma2 = gamma2,gamma1 = gamma1)
dimnames(fit.pre.table)[[2]]<-paste0(dimnames(fit.pre.table)[[2]],"/°C")
fit.pre.table <- as.data.frame(signif(fit.pre.table/(t2-t1),3))
fit.pre.table
pdf(paste0(plotdrive,"/",ranget,"-yrs_fitted_distribution_changes_extra_prec.pdf"),width = 7, height = 5)
par(mfrow=c(1,1))
par(mar =c(10.1, 4.1, 4.1, 2.1))
hist(pann1_unbiased, freq=F,col=adjustcolor('red',0.5),breaks = 150,main='Pann hist. of first and last 30yr of 1901-2019',xlab='[mm/yr]')
hist(pann2_unbiased, freq=F,col=adjustcolor('blue',0.5),breaks = 150,add=T)
lines(gammaxx(pann1),dgamma(gammaxx(pann1),shape =gamma1[1],rate=1/gamma1[2]),'l',col='red')
lines(gammaxx(pann2),dgamma(gammaxx(pann2),shape =gamma2[1],rate=1/gamma2[2]),'l',col='blue')
legend('topright', legend = c(paste0('1901-1930',legenwrite.fit(gamma1)),' ',paste0('1990-2019',legenwrite.fit(gamma2))),
       col=c('red',NA,'blue'),lty=1,bty = 'n')
addtable2plot(-1500,-8e-04,fit.pre.table,bty="n",display.rownames=TRUE,hlines=TRUE,
              vlines=TRUE,title="")
dev.off()
}
### Essentially the weighted skew and kurt found from the real distr are fine.
#Shapiro-Wilk generalized goodness-of-fit test with bias corrected mle:
#### very much gamma-distrib
#gofTest, max 5000 samples....
# wi= rep(rep(cos(lat*pi/180), each=dim(tmp.annual)[1]), ranget)
# ppp = wi/sum(wi)
# pann1_small <- sample(pann1[!is.na(pann1)],5000, prob = ppp[!is.na(pann1)])
# pann2_small <- sample(pann1[!is.na(pann2)],5000, prob = ppp[!is.na(pann2)])
# pann2_small[pann2_small==0] <-1
# pann1_small[pann1_small==0] <-1
# test1 <- gofTest(pann1_small, distribution = "gamma", 
#                  est.arg.list = list(method = "bcmle"))
# test2 <- gofTest(pann2_small, distribution = "gamma", 
#                  est.arg.list = list(method = "bcmle"))
#####

#### global smoothed average increase:
wi <- rep(cos(lat*pi/180), each=dim(tmp.annual)[1])
lt <- dim(tmp.annual)[3]

ts_global <- apply(tmp.annual, 3, weighted_global_mean, wi) 
ps_global <- apply(pre.annual, 3, weighted_global_mean, wi)
ps_global_sum <- apply(pre.annual, 3, sum)

estest <- es(ts_global)
lm <- lm(log(estest)~ ts_global) 
exp(lm$coefficients[1]+lm$coefficients[2])

lm <- lm(log(ps_global)~ ts_global) 
exp(lm$coefficients[1]+lm$coefficients[2])

 #Do wth anomaly 
Psensitivity <- prc.ch(ps_global[-1],ps_global[-lt])/(ts_global[-1]-ts_global[-lt])
plot(c(2:lt),Psensitivity)
median(Psensitivity[which(abs(Psensitivity)<30)])

lowpasses=seq(5,100,by=5)
meansens <- rep(NA,length(lowpasses))
mediansens <- rep(NA,length(lowpasses))
par(mfrow=c(4,5))
for (i in seq(length(lowpasses))){
lowpass = lowpasses[i]
print(lowpass)
zts <- as.numeric( gaussdetr(zoo(ts_global, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth )
zps <- as.numeric( gaussdetr(zoo(ps_global, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth )
Psensitivity <- prc.ch(zps[-1],zps[-119])/(zts[-1]-zts[-119])
#plot(c(2:lt),Psensitivity)
meansens[i] <- mean(Psensitivity[which(abs(Psensitivity)<30)])
#mediansens[i] <- median(Psensitivity[which(abs(Psensitivity)<30)])
plot(zts,zps,'l',main=lowpass)
}
par(mfrow=c(1,1))
plot(lowpasses,meansens,'l',col='blue')
abline(h=mean(meansens),lty=4,col='blue'); abline(h=0,lty=3,col='gray')

meanyear <- 10
ymTglob <- nyears_mean_values(ts_global,meanyear)
ymPglob <- nyears_mean_values(ps_global,meanyear)
lt <- length(ymTglob)
plot(ymTglob,ymPglob,'l')
Psensitivity <- prc.ch(ymPglob[-1],ymPglob[-lt])/(ymTglob[-1]-ymTglob[-lt])
plot(c(2:lt),Psensitivity)
mean(Psensitivity[which(abs(Psensitivity)<30)])
median(Psensitivity[which(abs(Psensitivity)<30)])


### Extreme percipitation events:
#!! it doesn't work beause I have [mm/yr] not [mm/day]!!
# Maybe I could do a comparison with the simultations I have! 
upseq <- c(seq(.50,.90,by=0.1),seq(.91,.99,by=0.01),seq(.991,.999,by=0.001),seq(.9991,.9999,by=0.0001))
p1upper <- wtd.quantile(pre.annual[,,1:ranget], weights =  wi, probs=upseq)
p2upper <- wtd.quantile(pre.annual[,,(119-ranget+1):119], weights =  wi, probs=upseq)
par(mar=c(4, 4, 1, 4))
par(new=FALSE)
plot(1-upseq,p1upper,type='l',log='xy',xlim=rev(range(1-upseq)), xaxt='n',ylab = '',xlab='')
axis(1, at=1-upseq, labels = NA)
axis(1, at=1-upseq[c(5,14,23,32)], labels = c(90,99,99.,99.99))
lines(1-upseq,p2upper,col='blue')
par(new=TRUE)
plot(1-upseq,(p2upper/p1upper-1)*100,col='green', log='x',xlim=rev(range(1-upseq)), type='l', xaxt='n',yaxt='n',xlab='',ylab='')
axis(4, at=seq(-4,5,by=0.5),labels=NA)
axis(4, at=seq(-4,5,by=2))
mtext("% change in precipitation", side = 4,padj=4)
mtext("Percentile of distribution", side = 2,padj=-4)
mtext("[mm/yr]", side = 1,padj=4)

