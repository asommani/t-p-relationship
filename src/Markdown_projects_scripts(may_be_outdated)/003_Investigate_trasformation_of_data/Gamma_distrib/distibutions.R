##############################
#investigate log transform

# Basedrvie 
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'

plotsdir <- paste0(basedrive,"/sirius/temp/densityprec")

if (!file.exists(plotsdir)){
  dir.create(file.path(plotsdir))
} 
library(scales)
library(rioja)

load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))


## functions
########### #from gamma to norm 
gammashape <- function(x){return((mean(x)**2)/var(x))} #k = alpha
gammarate <- function(x){return(mean(x)/var(x))} #beta = 1/theta
#gammaxx <- function(x){  return(round(seq(min(x),max(x),length=200),0))}
gammaxx <- function(x){ return(seq(min(x),max(x),length=200))}

##########


hist(EMPD_climate_meta$Pann, breaks = 50)
hist(log(EMPD_climate_meta$Pann)*200, breaks = 30,add=TRUE, col='blue')


hist(EMPD_climate_meta$Pann, breaks = 50)
lines(c(1:1000),c(1:1000))
plot(density(EMPD_climate_meta$Pann)) #density plot
plot(ecdf(EMPD_climate_meta$Pann)) #cumulative plot
x <- EMPD_climate_meta$Pann + 1
median(x)
sd(x)

hist(x, breaks = 50)
hist(log(x)*200, breaks = 30,add=TRUE, border ='blue')

mean(x)
exp(mean(log(x)))  #with log transformation the mean lowers!


summary(x)
exp(summary(log(x)))  #with log transformation the mean lowers!!

####################################################################
# I think the problem with the underestimation of the precipitation
# is the undelying distribution trasformation
# The fact the the mean P lowers!
##########################################################

cruprecip <- read.table(paste0(basedrive,'/sirius/datasets/Modern_climates/crudata_ten_mins/grid_10min_pre.dat'))
colnames(cruprecip) <- c('Latitude','Longitude','Pjan','Pfeb','Pmar','Papr','Pmay','Pjun','Pjul','Paug','Psep','Poct','Pnov','Pdec',paste0('CV ',c('Pjan','Pfeb','Pmar','Papr','Pmay','Pjun','Pjul','Paug','Psep','Poct','Pnov','Pdec')))
hist(rowMeans(cruprecip[,c(3:14)]),breaks = 69) # to me it look poissonian-like
hist(log(rowMeans(cruprecip[,c(3:14)]))*100,breaks = 90,add=TRUE, border = 'blue' )
hist(log(rowMeans(cruprecip[,c(3:14)])),breaks = 90, border = 'blue' )

#hist(sqrt(rowMeans(cruprecip[,c(3:14)])**2),breaks = 90,add=TRUE, border = 'red' )

###################################################################
# I think the problem with the underestimation of the precipitation
# is the undelying distribution trasformation!!!!
########################################################################

crupann <- rowSums(cruprecip[,c(3:14)]) #annual mean temperature of the CRU dataset

plot(density(crupann))
d <- density(crupann)

median(crupann)
sd(crupann)
##############################################

pdf(paste0(plotsdir,"/crupan_distibution_fit.pdf"),width = 9, height  = 7)
#
plot(d$x,d$y,'l', main='cru Pann density',xlab = '[mm]',ylab='density')
xx <-round(seq(min(crupann),max(crupann),length=200),0)
shape <- (mean(crupann)**2)/(sd(crupann)**2) #shape
rate <- mean(crupann)/(sd(crupann)**2) #rate == 1/scale
gamma <- dgamma(xx, shape= shape, rate = rate)
lines(xx,gamma,'l', col='green')
pois <- dpois(xx,lambda = var(crupann))
lines(xx,pois,'l',col='red')
norm <- dnorm(xx, mean=mean(crupann),sd=sd(crupann))
lines(xx,norm,'l',col='purple')
legend('topright',legend = c(paste0('Gamma fit \n shape=',round(shape,2),'\n rate=',round(rate,2),'\n'),paste0('Normal fit \n mean=',round(mean(crupann),2),'\n sd=',round(sd(crupann),2),'\n'),paste0('Poisson fit \n lambda=', round(var(crupann),2))), lty=1, col=c('green','purple','red'),bty='n')
#
dev.off()
#gamma distribution seems promising

dd <- density(EMPD_climate_meta$Pann)

pdf(paste0(plotsdir,"/empdpann_distibution_fit.pdf"),width = 9, height  = 7)
#
plot(dd$x,dd$y,'l',main='EMPD Pann density',xlab = '[mm]',ylab='density')
shape <- (mean(EMPD_climate_meta$Pann)**2)/(sd(EMPD_climate_meta$Pann)**2) #shape
rate <- mean(EMPD_climate_meta$Pann)/(sd(EMPD_climate_meta$Pann)**2) #scale == rate
xx <-round(seq(min(EMPD_climate_meta$Pann),max(EMPD_climate_meta$Pann),length=200),0)
gamma <- dgamma(xx, shape= shape, rate = rate)
lines(xx,gamma,'l', col='green')
pois <- dpois(xx,lambda = var(EMPD_climate_meta$Pann))
lines(xx,pois,'l',col='red')
norm <- dnorm(xx, mean=mean(EMPD_climate_meta$Pann),sd=sd(EMPD_climate_meta$Pann))
lines(xx,norm,'l',col='purple')
legend('topright',legend = c(paste0('Gamma fit \n shape=',round(shape,2),'\n rate=',round(rate,2),'\n'),paste0('Normal fit \n mean=',round(mean(EMPD_climate_meta$Pann),2),'\n sd=',round(sd(EMPD_climate_meta$Pann),2),'\n'),paste0('Poisson fit \n lambda=', round(var(EMPD_climate_meta$Pann),2))), lty=1, col=c('green','purple','red'),bty='n')

lognorm <- dlnorm(xx, mean(log(EMPD_climate_meta$Pann)), sd(log(EMPD_climate_meta$Pann)))
lines(xx, lognorm, 'l', col= 'blue' )
#
dev.off()
###########################################################
# Gamma fit seems the best!

###########################
## Back let's inspect the logarithmic transformation
d <- density(crupann)
xx <-round(seq(min(rowMeans(cruprecip[,c(3:14)])),max(rowMeans(cruprecip[,c(3:14)])),length=200),0)
plot(d$x,d$y,'l')
shape <- (mean(crupann)**2)/(sd(crupann)**2) #shape
rate <- mean(crupann)/(sd(crupann)**2) #rate == 1/scale
gamma <- dgamma(xx, shape= shape, rate = rate)
lines(xx,gamma,'l', col='green')


lcrupann <- log(crupann+1)
dlog <- density(lcrupann)
xxlog <-round(seq(min(log(rowMeans(cruprecip[,c(3:14)])+1)),max(log(rowMeans(cruprecip[,c(3:14)])+1)),length=200),0)
plot(dlog$x,dlog$y,'l')
shapel <- (mean(lcrupann)**2)/(sd(lcrupann)**2) #shape
ratel <- mean(lcrupann)/(sd(lcrupann)**2) #rate == 1/scale
gammal <- dgamma(xxlog, shape= shapel, rate = ratel)
lines(xxlog,gammal,'l', col='green')
norml <- dnorm(xxlog, mean=mean(lcrupann),sd=sd(lcrupann))
lines(xxlog,norml,'l',col='purple')

shapel #12.37762
shape #1.064204

ratel #3.395466
rate #0.01818151

rm(shapel,ratel,shape,rate)
##################

# When transforming EMPD: 
empdpann <- EMPD_climate_meta$Pann
dempd <- density(empdpann)
xxempd <-round(seq(min(EMPD_climate_meta$Pann),max(EMPD_climate_meta$Pann),length=200),0)
plot(dempd$x,dempd$y,'l')
shapeempd <- (mean(empdpann)**2)/(sd(empdpann)**2) #shape
rateempd <- mean(empdpann)/(sd(empdpann)**2) #rate == 1/scale
gammaempd <- dgamma(xxempd, shape= shapeempd, rate = rateempd)
lines(xxempd,gammaempd,'l', col='green')

empdpannlog <- log(EMPD_climate_meta$Pann)
dempdlog <- density(empdpannlog)
xxempdlog <-round(seq(log(min(EMPD_climate_meta$Pann+1)),log(max(EMPD_climate_meta$Pann+1)),length=200),0)
plot(dempdlog$x,dempdlog$y,'l')
shapeempdlog <- (mean(empdpannlog)**2)/(sd(empdpannlog)**2) #shape
rateempdlog <- mean(empdpannlog)/(sd(empdpannlog)**2) #rate == 1/scale
gammaempdlog <- dgamma(xxempdlog, shape= shapeempdlog, rate = rateempdlog)
lines(xxempdlog,gammaempdlog,'l', col='green')


shapeempd # 3.95484
shapeempdlog #190.1323
rateempd # 0.005021464
rateempdlog # 28.99

mean(empdpann) #787 mm
exp(mean(empdpannlog)) #704 mm 

###############

# Logarithimc transformation really changes the underling distribution. 

################

# Let's see what happends in the predictions

###############
load(paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/saved_WAPLS_models/MNT_all_sites.Rdata'))
name = 'MNT_all_sites'
empdname <- paste0('EMPD',substr(name,4,nchar(name)))


# first look at prediction distribution:
#####
hist(modelsWAPLS[['Pann']]$x, breaks = 26, ylim = c(0,1500))
hist(modelsWAPLS[['Pann']]$predicted[,1], border ='red', add=TRUE, breaks=30)


hist(modelsWAPLS[['logPann']]$x, breaks = 40, ylim = c(0,1500))
hist(modelsWAPLS[['logPann']]$predicted[,1], border ='red', add=TRUE,breaks = 40)

hist(exp(modelsWAPLS[['logPann']]$x), breaks = 40, ylim = c(0,1500))
hist(exp(modelsWAPLS[['logPann']]$predicted[,1]), border ='red', add=TRUE,breaks = 40)
######

# Plot of histogram of observed and predicted:
#####
#pdf(paste0(plotsdir,"/",empdname,"_histogram_obs_predicred.pdf"),width = 9, height  = 7)
#
hist(modelsWAPLS[['Pann']]$x, col  = alpha('black',1), breaks=80, freq = FALSE, ylim=c(0,0.0025), main = paste0(name,' Pann with gamma fit of obs. and pred.'),xlab = '[mm]')
hist(modelsWAPLS[['Pann']]$predicted[,1], col  =alpha('red',0.4), breaks=40, add=TRUE,freq = FALSE)
hist(exp(modelsWAPLS[['logPann']]$predicted[,1]), col  =alpha('blue',0.4), add=TRUE,breaks = 50, freq = FALSE)
xxempd <-round(seq(min(EMPD_climate_meta$Pann),max(EMPD_climate_meta$Pann),length=200),0)
shapeempd <- (mean(empdpann)**2)/(sd(empdpann)**2) #shape
rateempd <- mean(empdpann)/(sd(empdpann)**2) #rate == 1/scale
gammaempd <- dgamma(xxempd, shape= shapeempd, rate = rateempd)
lines(xxempd,gammaempd,'l', col='green')
ypann <- modelsWAPLS[['Pann']]$predicted[,1]
xxpann <-round(seq(min(ypann),max(ypann),length=200),0)
shapepann <- (mean(ypann)**2)/(sd(ypann)**2) #shape
ratepann <- mean(ypann)/(sd(ypann)**2) #scale == rate
gamma <- dgamma(xxpann, shape= shapepann, rate = ratepann)
lines(xxpann,gamma,'l', col='orange')
y <- exp(modelsWAPLS[['logPann']]$predicted[,1])
xxlog <-round(seq(min(y),max(y),length=200),0)
shapelog <- (mean(y)**2)/(sd(y)**2) #shape
ratelog <- mean(y)/(sd(y)**2) #scale == rate
gamma <- dgamma(xxlog, shape= shapelog, rate = ratelog)
lines(xxlog,gamma,'l', col='cyan')
legend('topright',legend = c( paste0('Black, obseved \nGamma fit:\nshape=',round(shapeempd,2),'\nrate=',round(rateempd,2),'\n'),paste0('Red, linear predicted \nGamma fit:\nshape=',round(shapepann,2),'\nrate=',round(ratepann,2),'\n'),paste0('Blue, log predicted \nGamma fit:\nshape=',round(shapelog,2),'\nrate=',round(ratelog,2),'\n')) , lty=1, col=c('green','orange','cyan'),bty='n')
#
#dev.off()
  
#########################
#Using the transformation Nils suggested me:  
# y <- qnorm(pgamma(x,shape,rate),0,1)
# x <- qgamma(pnorm(y,0,1),shape,rate)
name = 'MNT_all_sites'
var = 'Pann'

empdvar <- EMPD_climate_meta[,'Pann']
shapeempd <- (mean(empdvar)**2)/var(empdvar) #shape
rateempd <- mean(empdvar)/var(empdvar) #rate == 1/scale
#pgamma = cdf
trempdvar <- qnorm(pgamma(empdvar,shapeempd,rateempd),0,1) #transformation!

modelgammatranseasy <- WAPLS(sqrt(EMPD_prc), trempdvar, nboot = 100)
predtest <- predict(modelgammatranseasy, EMPD_prc, npls = 5)
testbackanna <- qgamma(pnorm(predtest$fit[,2],mean(predtest$fit[,2]),sd(predtest$fit[,2])),shapeempd,rateempd)
testbackpeter <- qgamma(pnorm(predtest$fit[,2],0,1),shapeempd,rateempd)



modelgammatrans <- rioja::crossval(WAPLS(sqrt(EMPD_prc), trempdvar, nboot = 100))
modelgammatranspjja <- rioja::crossval(WAPLS(sqrt(EMPD_prc), qnorm(pgamma(EMPD_climate_meta[,'Pjja']+1,gammashape(EMPD_climate_meta[,'Pjja']),gammarate(EMPD_climate_meta[,'Pjja'])),0,1), nboot = 100))

ylimdensity = c(0,0.010)
xlimdensity = c(0,600)
hist(EMPD_climate_meta[,'Pjja']+1, breaks=40, freq = FALSE, ylim = ylimdensity,xlim = xlimdensity)
par(new = TRUE)
plot(density((EMPD_climate_meta[,'Pjja']+1)),ylim = ylimdensity,xlim = xlimdensity)
lines(gammaxx(EMPD_climate_meta[,'Pjja']+1), dgamma(gammaxx(EMPD_climate_meta[,'Pjja']+1), shape = gammashape(EMPD_climate_meta[,'Pjja']+1), rate = gammarate(EMPD_climate_meta[,'Pjja']+1)),
      col= 'red',ylim = ylimdensity,xlim = xlimdensity)
lines(gammaxx(EMPD_climate_meta[,'Pjja']+1), dnorm(gammaxx(EMPD_climate_meta[,'Pjja']+1), mean = mean(EMPD_climate_meta[,'Pjja']+1), sd = sd(EMPD_climate_meta[,'Pjja']+1)),
      col= 'blue',ylim = ylimdensity,xlim = xlimdensity)

hist(modelgammatrans$x, breaks = 80, freq = FALSE, ylim= c(0,1))
hist(modelgammatrans$predicted[,1], add=TRUE, col= 'red', breaks = 60,freq = FALSE)  #predicted by cross validation!
hist(modelgammatrans$predicted[,2], add=TRUE, col= 'blue', breaks = 80,freq = FALSE)  #predicted by cross validation!

sd(modelgammatrans$x)
sd(modelgammatrans$predicted[,1])
sd(modelgammatrans$predicted[,2])
sd(modelgammatrans$predicted[,3])
mean(modelgammatrans$x)
mean(modelgammatrans$predicted[,1])
mean(modelgammatrans$predicted[,2])
mean(modelgammatrans$predicted[,3])
## backtransform!
xback <- qgamma(pnorm(modelgammatrans$predicted[,1],mean(modelgammatrans$predicted[,1]),sd(modelgammatrans$predicted[,1])),shapeempd,rateempd)
xbackpeter <- qgamma(pnorm(modelgammatrans$predicted[,1],0,1),shapeempd,rateempd)

fitback <- qgamma(pnorm(modelgammatrans$fitted.values[,1],mean(modelgammatrans$fitted.values[,1]),sd(modelgammatrans$fitted.values[,1])),shapeempd,rateempd)
fitbackpeter <- qgamma(pnorm(modelgammatrans$fitted.values[,1],0,1),shapeempd,rateempd)





hist(empdvar, freq = 0, breaks= 30, col=alpha('black',0.5))
hist(testbackpeter, freq = 0, breaks= 30, add=TRUE, col=alpha('blue',0.5))
hist(testbackanna, freq = 0, breaks= 50, add=TRUE, col=alpha('red',0.5))


hist(empdvar, freq = 0, breaks= 30, col=alpha('black',0.5))
hist(xbackpeter, freq = 0, breaks= 30, add=TRUE, col=alpha('blue',0.5))
hist(xback, freq = 0, breaks= 50, add=TRUE, col=alpha('red',0.5))

hist(empdvar, freq = 0, breaks= 30, col=alpha('black',0.5))
hist(fitbackpeter, freq = 0, breaks= 30, add=TRUE, col=alpha('blue',0.5))
hist(fitback, freq = 0, breaks= 50, add=TRUE, col=alpha('red',0.5))




#pdf(paste0(plotsdir,"/",empdname,"_histogram_obs_predicred_with_gamma_trans.pdf"),width = 9, height  = 7)
#
for (comp in c(1:5)){
#comp = 5

  #predback = transforming back into gamma distribution the result of the xvalidation
predback <- qgamma(pnorm(modelgammatrans$predicted[,comp],mean(modelgammatrans$predicted[,comp]),sd(modelgammatrans$predicted[,comp])),shapeempd,rateempd)

hist(xback, breaks = 80, freq = FALSE, ylim = c(0,0.0025), col= alpha('black',0.9), main = paste0('EMPD all sites Pann comp.',comp))
hist(predback, add=TRUE, col= alpha('green',0.4), breaks = 80,freq = FALSE)
hist(modelsWAPLS[['Pann']]$predicted[,comp], col  =alpha('red',0.4), breaks=80, add=TRUE,freq = FALSE)
hist(exp(modelsWAPLS[['logPann']]$predicted[,comp]), col  =alpha('blue',0.4), add=TRUE,breaks = 80, freq = FALSE)

values <- xback  #original values
xx <-seq(min(values),max(values),length=200)
shapex <- (mean(values)**2)/var(values) #shape
ratex <- mean(values)/var(values) #rate == 1/scale
gamma <- dgamma(xx, shape= shapex, rate = ratex)
lines(xx,gamma,'l',col='gray')

values <- predback  #gamma transformed values
xx <-seq(min(values),max(values),length=200)
shapep <- (mean(values)**2)/var(values) #shape
ratep <- mean(values)/var(values) #rate == 1/scale
gamma <- dgamma(xx, shape= shapep, rate = ratep)
lines(xx,gamma,'l',col='green')


ypann <- modelsWAPLS[['Pann']]$predicted[,comp]
xxpann <-round(seq(min(ypann),max(ypann),length=200),0)
shapepann <- (mean(ypann)**2)/(sd(ypann)**2) #shape
ratepann <- mean(ypann)/(sd(ypann)**2) #scale == rate
gamma <- dgamma(xxpann, shape= shapepann, rate = ratepann)
lines(xxpann,gamma,'l', col='orange')
y <- exp(modelsWAPLS[['logPann']]$predicted[,comp])
xxlog <-round(seq(min(y),max(y),length=200),0)
shapelog <- (mean(y)**2)/(sd(y)**2) #shape
ratelog <- mean(y)/(sd(y)**2) #scale == rate
gamma <- dgamma(xxlog, shape= shapelog, rate = ratelog)
lines(xxlog,gamma,'l', col='cyan')
legend('topright',legend = c( paste0('Black, obseved \nGamma fit:\nshape=',format(round(shapex,2),nsmall = 2),'\nrate=',format(round(ratex,2),nsmall = 2),'\n'),
                              paste0('Green, trans predicted \nGamma fit:\nshape=',format(round(shapep,2),nsmall = 2),'\nrate=',format(round(ratep,2),nsmall = 2),'\n'),
                              paste0('Red, linear predicted \nGamma fit:\nshape=',format(round(shapepann,2),nsmall = 2),'\nrate=',format(round(ratepann,2),nsmall = 2),'\n'),
                              paste0('Blue, log predicted \nGamma fit:\nshape=',format(round(shapelog,2),nsmall = 2),'\nrate=',format(round(ratelog,2),nsmall = 2),'\n')), 
                              lty=1, col=c('gray','green','orange','cyan'),bty='n')

}
#
#dev.off()




fp <- MNT_prc
ft <- as.numeric(rownames(MNT_prc))
xlim <- c(100000,10000)
reltax <- colSums(MNT_prc) > length(rownames(MNT_prc))*0.08
source(file=paste0(basedrive,'/sirius/scr/functions/prediction_of_models_and_anlysis.R'))
predictions <- predict_Rioja_models_as_list_and_array(modelsWAPLS,fp[,reltax])
#array_components <- predictions$array_components
reconstructions <- predictions$reconstructions
recongammaPann <- predict(modelgammatrans,fp[,reltax])

#backtransformed
hist(recongammaPann$fit[,1],breaks = 40)
plot(density(recongammaPann$fit[,1]), xlim = c(-2,2))
par(new = TRUE)
plot(density(recongammaPann$fit[,2]), col='red',xlim = c(-2,2))
par(new = TRUE)
plot(density(recongammaPann$fit[,3]), col='green',xlim = c(-2,2))
par(new = TRUE)
plot(density(recongammaPann$fit[,4]), col='blue',xlim = c(-2,2))


plot(density(modelgammatrans$predicted[,1]), xlim = c(-2,2))
par(new = TRUE)
plot(density(modelgammatrans$predicted[,2]), col='red',xlim = c(-2,2))
par(new = TRUE)
plot(density(modelgammatrans$predicted[,3]), col='green',xlim = c(-2,2))
par(new = TRUE)
plot(density(modelgammatrans$predicted[,4]), col='blue',xlim = c(-2,2))
par(new = TRUE)
plot(density(modelgammatrans$x), xlim = c(-2,2), col = 'cyan')


plot(ft, recongammaPann$fit[,2], type = "l",xlim=xlim)
plot(ft, reconstructions[["Pann"]]$fit[,2], type = "l",xlim=xlim) 
plot(ft, reconstructions[["logPann"]]$fit[,2], type = "l",xlim=xlim) 


predback <- qgamma(pnorm(modelgammatrans$predicted[,comp],mean(modelgammatrans$predicted[,comp]),sd(modelgammatrans$predicted[,comp])),shapeempd,rateempd)


recongammaPann$fitbt <- recongammaPann$fit
for(comp in c(1:5)){ # no this is not right!
recongammaPann$fitbt[,comp] <- qgamma(pnorm(recongammaPann$fit[,comp],mean(recongammaPann$fit[,comp]),sd(recongammaPann$fit[,comp])),shapeempd,rateempd)
}

#here: I should corred for the biases of the model!
# correcting for bayases intrinsic to the training model
recongammaPann$fitbt2 <- recongammaPann$fit
for(comp in c(1:5)){
  recongammaPann$fitbt2[,comp] <- qgamma(pnorm(recongammaPann$fit[,comp],mean(modelgammatrans$predicted[,comp]),sd(modelgammatrans$predicted[,comp])),shapeempd,rateempd)
}


maxprecip = 3000
plot(density(recongammaPann$fitbt[,1]),xlim = c(0,maxprecip), ylim =c(0,0.0018))
par(new = TRUE)
plot(density(recongammaPann$fitbt[,2]), col='red',xlim = c(0,maxprecip),ylim =c(0,0.0018))
par(new = TRUE)
plot(density(recongammaPann$fitbt[,3]), col='green',xlim = c(0,maxprecip),ylim =c(0,0.0018))
par(new = TRUE)
plot(density(recongammaPann$fitbt[,4]), col='blue',xlim = c(0,maxprecip),ylim =c(0,0.0018))



plot(ft, recongammaPann$fit[,2], type = "l",xlim=xlim)


plot(ft, recongammaPann$fitbt[,2], type = "l",xlim=xlim, col = 'blue')
lines(ft, reconstructions[["Pann"]]$fit[,2], type = "l",xlim=xlim) 
lines(ft, reconstructions[["logPann"]]$fit[,2], type = "l",xlim=xlim,col = 'red') 

plot(ft, recongammaPann$fitbt[,1], type = "l",xlim=xlim, col = 'blue')
lines(ft, reconstructions[["Pann"]]$fit[,1], type = "l",xlim=xlim) 
lines(ft, reconstructions[["logPann"]]$fit[,1], type = "l",xlim=xlim,col = 'red') 

plot(ft, recongammaPann$fitbt[,2], type = "l",xlim=xlim, col = 'blue', ylim = c(0,3100))
plot(ft, recongammaPann$fitbt2[,2], type = "l",xlim=xlim, col = 'blue', ylim = c(0,3100))
lines(ft, reconstructions[["Pann"]]$fit[,2], type = "l",xlim=xlim, ylim = c(0,3100)) 
lines(ft, reconstructions[["logPann"]]$fit[,2], type = "l",xlim=xlim,col = 'red', ylim = c(0,3100)) 


plot(density(recongammaPann$fitbt[,1]),xlim = c(0,maxprecip), ylim =c(0,0.0018))
par(new = TRUE)
plot(density(recongammaPann$fitbt[,2]), col='red',xlim = c(0,maxprecip),ylim =c(0,0.0018))
par(new = TRUE)
plot(density(recongammaPann$fitbt[,3]), col='green',xlim = c(0,maxprecip),ylim =c(0,0.0018))
par(new = TRUE)
plot(density(recongammaPann$fitbt[,4]), col='blue',xlim = c(0,maxprecip),ylim =c(0,0.0018))




mean(recongammaPann$fitbt[,2])
mean(reconstructions[["Pann"]]$fit[,2])
mean(reconstructions[["logPann"]]$fit[,2])
# Let's see how the prediction for the Precipitation would look like
############################













# Do summary global histogram of the histogram distribution in EMPD:

#########
plotsummaryofWAPLS_models_distibutions<- function(models){
# check Temperature
#####
par(mfrow=c(2,4))
for (var in names(modelsWAPLS)[c(1:7)]){
  hist(modelsWAPLS[[var]]$x, main = var, breaks = 40, xlab = '°C', col='darkgray', freq = FALSE)
  hist(modelsWAPLS[[var]]$predicted[,1], breaks = 40, add= TRUE, col= alpha('red',0.5), freq = FALSE)
  lines(gammaxx(modelsWAPLS[[var]]$x),
        dnorm(gammaxx(modelsWAPLS[[var]]$x),
               mean = mean(modelsWAPLS[[var]]$x),
               sd = sd(modelsWAPLS[[var]]$x)),'l', col='black')
  lines(gammaxx(modelsWAPLS[[var]]$predicted[,1]),
        dnorm(gammaxx(modelsWAPLS[[var]]$predicted[,1]),
               mean = mean(modelsWAPLS[[var]]$predicted[,1]),
               sd = sd(modelsWAPLS[[var]]$predicted[,1])),'l', col='cyan')
}
plot.new()
legend('center', legend = c('EMPD','WA predicted','EMPD normal fit', 'WA pred. normal fit'), col=c('darkgray','red','black','cyan'),lty=1,lwd=c(4,4,1,1))
##########

## Prec hist plot
########
par(mfrow=c(2,3))
for (var in names(modelsWAPLS)[8]){
  hist(modelsWAPLS[[var]]$x, main = var, breaks = 40, xlab = 'mm', col='darkgray', freq= FALSE,ylim = c(0,0.0022))
  hist(modelsWAPLS[[var]]$predicted[,1], breaks = 20, add= TRUE, col= alpha('red',0.5),freq= FALSE)
  lines(gammaxx(modelsWAPLS[[var]]$x),
        dgamma(gammaxx(modelsWAPLS[[var]]$x),
               shape= gammashape(modelsWAPLS[[var]]$x),
               rate = gammarate(modelsWAPLS[[var]]$x)),'l', col='black')
  lines(gammaxx(modelsWAPLS[[var]]$predicted[,1]),
        dgamma(gammaxx(modelsWAPLS[[var]]$predicted[,1]),
               shape= gammashape(modelsWAPLS[[var]]$predicted[,1]),
               rate = gammarate(modelsWAPLS[[var]]$predicted[,1])),'l', col='cyan')
}
for (var in names(modelsWAPLS)[c(9:12)]){
  hist(modelsWAPLS[[var]]$x, main = var, breaks = 40, xlab = 'mm', col='darkgray', freq= FALSE, ylim = c(0,0.008))
  if (var == 'Pmam'){  hist(modelsWAPLS[[var]]$predicted[,1], breaks = 40, add= TRUE, col= alpha('red',0.5),freq= FALSE)
  } else { hist(modelsWAPLS[[var]]$predicted[,1], breaks = 20, add= TRUE, col= alpha('red',0.5),freq= FALSE)}
  lines(gammaxx(modelsWAPLS[[var]]$x),
        dgamma(gammaxx(modelsWAPLS[[var]]$x),
               shape= gammashape(modelsWAPLS[[var]]$x),
               rate = gammarate(modelsWAPLS[[var]]$x)),'l', col='black')
  lines(gammaxx(modelsWAPLS[[var]]$predicted[,1]),
        dgamma(gammaxx(modelsWAPLS[[var]]$predicted[,1]),
               shape= gammashape(modelsWAPLS[[var]]$predicted[,1]),
               rate = gammarate(modelsWAPLS[[var]]$predicted[,1])),'l', col='cyan')
}
plot.new()
legend('center', legend = c('EMPD','WA predicted','EMPD gamma fit', 'WA pred. gamma fit'), col=c('darkgray','red','black','cyan'),lty=1,lwd=c(4,4,1,1))
#########

# log hist plot, still log
#########
par(mfrow=c(2,3))
for (var in names(modelsWAPLS)[13]){
  hist(modelsWAPLS[[var]]$x, main = var, breaks = 40, xlab = 'mm', col='darkgray', freq= FALSE, ylim=c(0,2))
  hist(modelsWAPLS[[var]]$predicted[,1], breaks = 40, add= TRUE, col= alpha('red',0.5),freq= FALSE)
  # lines(gammaxx(modelsWAPLS[[var]]$x),
  #       dnorm(gammaxx(modelsWAPLS[[var]]$x),
  #             mean = mean(modelsWAPLS[[var]]$x),
  #             sd = sd(modelsWAPLS[[var]]$x)),'l', col='black')
  # lines(gammaxx(modelsWAPLS[[var]]$predicted[,1]),
  #       dnorm(gammaxx(modelsWAPLS[[var]]$predicted[,1]),
  #             mean = mean(modelsWAPLS[[var]]$predicted[,1]),
  #             sd = sd(modelsWAPLS[[var]]$predicted[,1])),'l', col='cyan')
  lines(gammaxx(modelsWAPLS[[var]]$x),
        dgamma(gammaxx(modelsWAPLS[[var]]$x),
               shape= gammashape(modelsWAPLS[[var]]$x),
               rate = gammarate(modelsWAPLS[[var]]$x)),'l', col='black')
  lines(gammaxx(modelsWAPLS[[var]]$predicted[,1]),
        dgamma(gammaxx(modelsWAPLS[[var]]$predicted[,1]),
               shape= gammashape(modelsWAPLS[[var]]$predicted[,1]),
               rate = gammarate(modelsWAPLS[[var]]$predicted[,1])),'l', col='cyan')
}
for (var in names(modelsWAPLS)[c(14:17)]){
  hist(modelsWAPLS[[var]]$x, main = var, breaks = 40, xlab = 'mm', col='darkgray', freq= FALSE, ylim= c(0,1.5))
  if (var == 'logPjja'){  hist(modelsWAPLS[[var]]$predicted[,1], breaks = 20, add= TRUE, col= alpha('red',0.5),freq= FALSE)
  } else { hist(modelsWAPLS[[var]]$predicted[,1], breaks = 40, add= TRUE, col= alpha('red',0.5),freq= FALSE)}
  # lines(gammaxx(modelsWAPLS[[var]]$x),
  #       dnorm(gammaxx(modelsWAPLS[[var]]$x),
  #             mean = mean(modelsWAPLS[[var]]$x),
  #             sd = sd(modelsWAPLS[[var]]$x)),'l', col='black')
  # lines(gammaxx(modelsWAPLS[[var]]$predicted[,1]),
  #       dnorm(gammaxx(modelsWAPLS[[var]]$predicted[,1]),
  #             mean = mean(modelsWAPLS[[var]]$predicted[,1]),
  #             sd = sd(modelsWAPLS[[var]]$predicted[,1])),'l', col='cyan')
  lines(gammaxx(modelsWAPLS[[var]]$x),
        dgamma(gammaxx(modelsWAPLS[[var]]$x),
               shape= gammashape(modelsWAPLS[[var]]$x),
               rate = gammarate(modelsWAPLS[[var]]$x)),'l', col='black')
  lines(gammaxx(modelsWAPLS[[var]]$predicted[,1]),
        dgamma(gammaxx(modelsWAPLS[[var]]$predicted[,1]),
               shape= gammashape(modelsWAPLS[[var]]$predicted[,1]),
               rate = gammarate(modelsWAPLS[[var]]$predicted[,1])),'l', col='cyan')

}
plot.new()
legend('center', legend = c('EMPD','WA predicted','EMPD gamma fit', 'WA pred. gamma fit'), col=c('darkgray','red','black','cyan'),lty=1,lwd=c(4,4,1,1))
###########

# log Pred, tranformed back histogram
##########
par(mfrow=c(2,3))
for (var in names(modelsWAPLS)[13]){
  hist(exp(modelsWAPLS[[var]]$x), main = paste0('transformed back',var), breaks = 40, xlab = 'mm', col='darkgray', freq= FALSE, ylim=c(0,0.0022))
  hist(exp(modelsWAPLS[[var]]$predicted[,1]), breaks = 40, add= TRUE, col= alpha('red',0.5),freq= FALSE)
  lines(gammaxx(exp(modelsWAPLS[[var]]$x)),
        dgamma(gammaxx(exp(modelsWAPLS[[var]]$x)),
               shape= gammashape(exp(modelsWAPLS[[var]]$x)),
               rate = gammarate(exp(modelsWAPLS[[var]]$x))),'l', col='black')
  lines(gammaxx(exp(modelsWAPLS[[var]]$predicted[,1])),
        dgamma(gammaxx(exp(modelsWAPLS[[var]]$predicted[,1])),
               shape= gammashape(exp(modelsWAPLS[[var]]$predicted[,1])),
               rate = gammarate(exp(modelsWAPLS[[var]]$predicted[,1]))),'l', col='cyan')
}
for (var in names(modelsWAPLS)[c(14:17)]){
  hist(exp(modelsWAPLS[[var]]$x), main = paste0('transformed back',var), breaks = 40, xlab = 'mm', col='darkgray', freq= FALSE, ylim= c(0,0.008))
  if (var == 'logPjja'){  hist(exp(modelsWAPLS[[var]]$predicted[,1]), breaks = 40, add= TRUE, col= alpha('red',0.5),freq= FALSE)
  } else { hist(exp(modelsWAPLS[[var]]$predicted[,1]), breaks = 40, add= TRUE, col= alpha('red',0.5),freq= FALSE)}
  lines(gammaxx(exp(modelsWAPLS[[var]]$x)),
        dgamma(gammaxx(exp(modelsWAPLS[[var]]$x)),
               shape= gammashape(exp(modelsWAPLS[[var]]$x)),
               rate = gammarate(exp(modelsWAPLS[[var]]$x))),'l', col='black')
  lines(gammaxx(exp(modelsWAPLS[[var]]$predicted[,1])),
        dgamma(gammaxx(exp(modelsWAPLS[[var]]$predicted[,1])),
               shape= gammashape(exp(modelsWAPLS[[var]]$predicted[,1])),
               rate = gammarate(exp(modelsWAPLS[[var]]$predicted[,1]))),'l', col='cyan')
}
plot.new()
legend('center', legend = c('EMPD','WA predicted','EMPD gamma fit', 'WA pred. gamma fit'), col=c('darkgray','red','black','cyan'),lty=1,lwd=c(4,4,1,1))
###########
}
#########

load(paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/saved_WAPLS_models/MNT_all_sites.Rdata'))
name = 'MNT_all_sites'
empdname <- paste0('EMPD',substr(name,4,nchar(name)))

# name = 'MNT_Within2500km_restricted'
# name = 'MNT_Bettermask_restricted'
# name = 'MNT_Within3000km_restricted'
# name = 'MNT_Mediterranean_restricted'
# name = 'MNT_above_45lat'

load(paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/saved_WAPLS_models/',name,'.Rdata'))
empdname <- paste0('EMPD',substr(name,4,nchar(name)))

#pdf(paste0(plotsdir,"/",empdname,"_modelsWAPLS_histograms.pdf"),width = 9, height  = 7)
plotsummaryofWAPLS_models_distibutions(modelsWAPLS)
#dev.off()
###############



ylimdensity = c(0,0.010)
xlimdensity = c(0,600)
hist(EMPD_climate_meta[,'Pjja']+1, breaks=40, freq = FALSE, ylim = ylimdensity,xlim = xlimdensity)
par(new = TRUE)
plot(density((EMPD_climate_meta[,'Pjja']+1)),ylim = ylimdensity,xlim = xlimdensity)
lines(gammaxx(EMPD_climate_meta[,'Pjja']+1), dgamma(gammaxx(EMPD_climate_meta[,'Pjja']+1), shape = gammashape(EMPD_climate_meta[,'Pjja']+1), rate = gammarate(EMPD_climate_meta[,'Pjja']+1)),
      col= 'red',ylim = ylimdensity,xlim = xlimdensity)
lines(gammaxx(EMPD_climate_meta[,'Pjja']+1), dnorm(gammaxx(EMPD_climate_meta[,'Pjja']+1), mean = mean(EMPD_climate_meta[,'Pjja']+1), sd = sd(EMPD_climate_meta[,'Pjja']+1)),
      col= 'blue',ylim = ylimdensity,xlim = xlimdensity)


library(bestNormalize)
test <- orderNorm(EMPD_climate_meta[,'Pjja']+1)
inv.trafo <- predict(test,newdata=,inverse=TRUE)

original.distrib <- modelsWAPLS[['Pjja']]$x
hist(original.distrib+1, breaks = 40)
normalized.original.distrib <- orderNorm(original.distrib)
hist(normalized.original.distrib$x.t, breaks = 40)
wapls <- rioja::crossval(WAPLS(sqrt(EMPD_prc), normalized.original.distrib$x.t, nboot = 100))

cols <- c('black','red','green','blue','yellow')
library(e1071)
hist(wapls$x, breaks = 40, ylim = c(0,1000))
print(paste(mean(wapls$x),
sd(wapls$x),
skewness(wapls$x)))
for (i in c(2:4)){
hist(wapls$predicted[,i], breaks = 40, add=TRUE, col =alpha(i,0.5))
  print(paste(mean(wapls$predicted[,i]),
  sd(wapls$predicted[,i]),
  skewness(wapls$predicted[,i])))
}

