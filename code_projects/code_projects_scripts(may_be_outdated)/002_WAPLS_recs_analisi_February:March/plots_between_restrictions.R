## Do mat of correlations 
# Basedrvie 
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
options(scipen = 999)

plotsdir <- paste0(basedrive,"/sirius/temp/example_plots")
if (!file.exists(plotsdir)){
  dir.create(file.path(plotsdir))
}

library(scales)
library(rioja)
library(latex2exp)
library(nest)
library(corrplot)
################

load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))
load(paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_modernclimate.Rdata'))
load(paste0(basedrive, "/sirius/datasets/Events/EVENTS.RData"))

source(file=paste0(basedrive,'/sirius/scr/functions/plot_mont_rec_components.R'))
source(file=paste0(basedrive,'/sirius/scr/functions/prediction_of_models_and_anlysis.R'))


### Choise of subset:
namevet <- rep('',8)
clim_metalist <- list()

namevet[1] = 'MNT_all_sites'
clim_metalist[[1]] <- EMPD_climate_meta

namevet[2] <- 'MNT_Within3000km_restricted'
clim_metalist[[2]] <- EMPD_climate_meta[EMPD_selected_subsets$distances_to_MNT <=3000000,]
by
namevet[3] = 'MNT_Within2500km_restricted'
clim_metalist[[3]] <- EMPD_climate_meta[EMPD_selected_subsets$distances_to_MNT <=2500000,]

namevet[4] = 'MNT_Within2000km_restricted'
clim_metalist[[4]] <- EMPD_climate_meta[EMPD_selected_subsets$distances_to_MNT <=2000000,]

namevet[5] = 'MNT_Within1500km_restricted'
clim_metalist[[5]] <- EMPD_climate_meta[EMPD_selected_subsets$distances_to_MNT <=1500000,]

namevet[6] = 'MNT_Mediterranean_restricted'
clim_metalist[[6]] <- EMPD_climate_meta[EMPD_selected_subsets$maskmediterraneo,]

namevet[7] = 'MNT_above_45lat'
clim_metalist[[7]] <- EMPD_climate_meta[EMPD_climate_meta$Latitude>45,]

namevet[8] = 'MNT_Bettermask_restricted'
clim_metalist[[8]] <- EMPD_climate_meta[EMPD_selected_subsets$bettermask,]



reltax <- colSums(MNT_prc) > length(rownames(MNT_prc))*0.08
fp <- MNT_prc

list_of_WAPLS <- list()
list_of_arrpredictions <- list()

minfreq <- 2*10**3
maxfreq <- 10**4

for (i in c(1:8)){
  load(paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/saved_WAPLS_models/',namevet[i],'.Rdata'))
  list_of_WAPLS[[i]] <- modelsWAPLS
  predictions <- predict_Rioja_models_as_list_and_array(modelsWAPLS,fp[,reltax])
  array_components <- predictions$array_components
  
  array_filters <- array(dim = c(dim(array_components),5))
  dimnames(array_filters) <- dimnames(array_components)
  dimnames(array_filters)[[4]]<- c('unfiltered','filtered','trend','smoothed','detrended') 
  # filter: between maxfreq and min freq
  # trend: above maxfreq
  # smooth: above minfreq
  # detrend: below minfreq
  array_filters[,,,1] <- array_components
  
  for (var in dimnames(array_components)[[2]]) {
    for (comp in c(1:5)){
      tszoo <- zoo(array_components[,var,comp],order.by = as.numeric(rownames(MNT_prc)))
      array_filters[,var,comp,'filtered'] <-  gaussbandpass(tszoo,minfreq,maxfreq)$filt #filtered signal, between maxfreq and min freq
      array_filters[,var,comp,'trend'] <-  gaussbandpass(tszoo,minfreq,maxfreq)$trend #trend: above maxfreq
      array_filters[,var,comp,'smoothed'] <-  gaussbandpass(tszoo,minfreq,maxfreq)$smoothed #smoothed: above minfeq
      array_filters[,var,comp,'detrended'] <- gaussdetr(tszoo,minfreq)$detr #detrended: below minfreq
    }
  }
  list_of_arrpredictions[[i]] <- array_filters
  
}
names(list_of_arrpredictions) <- namevet
names(list_of_WAPLS) <- namevet


View(list_of_WAPLS)
comp = 1
corPT <- array(dim = c(2,3,8,5,5))
dimnames(corPT)[[1]] <- c('reconstruction','calibration')
dimnames(corPT)[[2]] <- c('Tann-Pann','Tdjf-Pdfj','Tjja-Pjja')
dimnames(corPT)[[3]] <- namevet
dimnames(corPT)[[4]] <- dimnames(list_of_arrpredictions[[1]])[[3]]
dimnames(corPT)[[5]] <- c('unfiltered','filtered','trend','smoothed','detrended') 

for (k in c(1:5)){ #filters
for (j in c(1:5)){ #components
for (i in c(1:8)){ #reconstructions
  corPT[1,1,i,j,k] <-  cor(list_of_arrpredictions[[i]][,'Tann',j,k],list_of_arrpredictions[[i]][,'Pann',j,k])
  corPT[2,1,i,1,1] <-  cor(list_of_WAPLS[[i]][['Tann']]$x,list_of_WAPLS[[i]][['Pann']]$x)
  
  corPT[1,2,i,j,k] <-  cor(list_of_arrpredictions[[i]][,'Tdjf',j,k],list_of_arrpredictions[[i]][,'Pdjf',j,k])
  corPT[2,2,i,1,1] <-  cor(list_of_WAPLS[[i]][['Tdjf']]$x,list_of_WAPLS[[i]][['Pdjf']]$x)
  
  corPT[1,3,i,j,k] <-  cor(list_of_arrpredictions[[i]][,'Tjja',j,k],list_of_arrpredictions[[i]][,'Pjja',j,k])
  corPT[2,3,i,1,1] <-  cor(list_of_WAPLS[[i]][['Tjja']]$x,list_of_WAPLS[[i]][['Pjja']]$x)
}
}
}

par(mfrow=c(1,1))
#########
pdf(paste0(plotsdir, "/MNT_various_restriction_correlations.pdf"),width = 10, height  = 6)


#pdf(paste0(basedrive,"/sirius/temp/MNT_various_restriction_correlations-PTann.pdf"),width = 10, height  = 6)
comp = 1
comp2 = 2
plot(corPT[2,1,,1,1], main = 'Tann-Pann correlation', ylim= c(-1,1),xaxt="n", ylab = 'correlation Tann-Pann ', xlab='')
points(corPT[1,1,,comp,1], col= 'red')
points(corPT[1,1,,comp2,1], col= 'blue')    # correlation with
 
axis(1,at=1:8,labels=c('All','<3000km','<2500km','<2000km','<1500km','Mediterranean','>45lat','CentralEurope'))
legend('topleft', legend=c('Calibration dataset','WA reconstructed','WAPLS reconstructed'),
       col=c('black','red','blue'),pch=1, cex=1)
#dev.off()


plot(corPT[2,2,,1,1], main = 'Tdjf-Pdjf correlation', ylim= c(-1,1),xaxt="n", ylab = 'correlation Tdjf-Pdjf ', xlab='')
points(corPT[1,2,,comp,1], col= 'red')
points(corPT[1,2,,comp2,1], col= 'blue')    # correlation with

axis(1,at=1:8,labels=c('All','<3000km','<2500km','<2000km','<1500km','Mediterranean','>45lat','CentralEurope'))
legend('bottomleft', legend=c('Calibration dataset','WA reconstructed','WAPLS reconstructed'),
       col=c('black','red','blue'),pch=1, cex=1)


plot(corPT[2,3,,1,1], main = 'Tjja-Pjja correlation', ylim= c(-1,1),xaxt="n", ylab = 'correlation Tjja-Pjja ', xlab='')
points(corPT[1,3,,comp,1], col= 'red')
points(corPT[1,3,,comp2,1], col= 'blue')    # correlation with

axis(1,at=1:8,labels=c('All','<3000km','<2500km','<2000km','<1500km','Mediterranean','>45lat','CentralEurope'))
legend('topleft', legend=c('Calibration dataset','WA reconstructed','WAPLS reconstructed'),
       col=c('black','red','blue'),pch=1, cex=1)
dev.off()

#########

pdf(paste0(plotsdir,"/P-T_MNT.pdf"),width = 10, height  = 6)
ft <- as.numeric(rownames(MNT_prc))
ft <- append(ft,NA, 188)
yT <- list_of_arrpredictions[[1]][,'Tann',2,1]
yT <- append(yT,NA,188)
yP <- list_of_arrpredictions[[1]][,'Pann',2,1]
yP <- append(yP,NA,188)
yTsmooth <- list_of_arrpredictions[[1]][,'Tann',2,4]
yTsmooth <- append(yTsmooth,NA,188)
yPsmooth <- list_of_arrpredictions[[1]][,'Pann',2,4]
yPsmooth <- append(yPsmooth,NA,188)


colT = 'black'
colP= 'dodgerblue3'

par(mar = c(4, 4, 2, 4))
plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=c(100000,0),col=adjustcolor(colT,1),xlab='a BP', main ='MNT all EMPD sites')
arrows(0,Monticchio$Temp_ClimExpl['T','Tann']+Monticchio$Temp_ClimExpl['sd','Tann'],
       0,Monticchio$Temp_ClimExpl['T','Tann']-Monticchio$Temp_ClimExpl['sd','Tann'],
       col=colT,lwd=2,code = 3,angle=90)
mtext("Tann", side = 2, col = colT, line = 2)
par(new = TRUE)
plot(ft, yP, col = adjustcolor(colP,1), type = "l", axes = FALSE, xlab = "", ylab = "",xlim=c(100000,0))
arrows(0,Monticchio$Prec_ClimExpl['P','Pann']+Monticchio$Prec_ClimExpl['sd','Pann'],
       0,Monticchio$Prec_ClimExpl['P','Pann']-Monticchio$Prec_ClimExpl['sd','Pann'],
       col=colP,lwd=2,code = 3,angle=90)
axis(4, col.axis = colP, col = colP)
axis(1);box()
grid()
mtext("Pann", side = 4, col = colP, line = 2)

####
colT = 'black'
colP= 'dodgerblue3'
alpha = 0.3
plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=c(100000,0),col=alpha(colT,alpha),xlab='a BP',main ='MNT all EMPD sites')
lines(ft,yTsmooth,col=colT)

arrows(0,Monticchio$Temp_ClimExpl['T','Tann']+Monticchio$Temp_ClimExpl['sd','Tann'],
       0,Monticchio$Temp_ClimExpl['T','Tann']-Monticchio$Temp_ClimExpl['sd','Tann'],
       col=colT,lwd=2,code = 3,angle=90)
mtext("Tann", side = 2, col = colT, line = 2)
par(new = TRUE)
plot(ft, yP, col = alpha(colP,alpha), type = "l", axes = FALSE, xlab = "", ylab = "",xlim=c(100000,0))
lines(ft,yPsmooth,col=colP)
arrows(0,Monticchio$Prec_ClimExpl['P','Pann']+Monticchio$Prec_ClimExpl['sd','Pann'],
       0,Monticchio$Prec_ClimExpl['P','Pann']-Monticchio$Prec_ClimExpl['sd','Pann'],
       col=colP,lwd=2,code = 3,angle=90)
axis(4, col.axis = colP, col = colP)
axis(1);box()
grid()
mtext("Pann", side = 4, col = colP, line = 2)
dev.off()


pdf(paste0(plotsdir,"/P-T_MNT3.pdf"),width = 10, height  = 6)

yT <- list_of_arrpredictions[[2]][,'Tann',2,1]
yT <- append(yT,NA,188)
yP <- list_of_arrpredictions[[2]][,'Pann',2,1]
yP <- append(yP,NA,188)
yTsmooth <- list_of_arrpredictions[[2]][,'Tann',2,4]
yTsmooth <- append(yTsmooth,NA,188)
yPsmooth <- list_of_arrpredictions[[2]][,'Pann',2,4]
yPsmooth <- append(yPsmooth,NA,188)

plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=c(100000,0),col=alpha(colT,alpha),xlab='a BP',main ='MNT whitin 3000km')
lines(ft,yTsmooth,col=colT)

arrows(0,Monticchio$Temp_ClimExpl['T','Tann']+Monticchio$Temp_ClimExpl['sd','Tann'],
       0,Monticchio$Temp_ClimExpl['T','Tann']-Monticchio$Temp_ClimExpl['sd','Tann'],
       col=colT,lwd=2,code = 3,angle=90)
mtext("Tann", side = 2, col = colT, line = 2)
par(new = TRUE)
plot(ft, yP, col = alpha(colP,alpha), type = "l", axes = FALSE, xlab = "", ylab = "",xlim=c(100000,0))
lines(ft,yPsmooth,col=colP)
arrows(0,Monticchio$Prec_ClimExpl['P','Pann']+Monticchio$Prec_ClimExpl['sd','Pann'],
       0,Monticchio$Prec_ClimExpl['P','Pann']-Monticchio$Prec_ClimExpl['sd','Pann'],
       col=colP,lwd=2,code = 3,angle=90)
axis(4, col.axis = colP, col = colP)
axis(1);box()
grid()
mtext("Pann", side = 4, col = colP, line = 2)
dev.off()


rectoconsider <- 1
comp=1
name <- names(list_of_arrpredictions)[rectoconsider]
type_expl<- c('','between 2-10ka','> 10ka','>2ka','<2ka')

pdf(paste0(plotsdir,"/corrs_Pres.pdf"),width = 10, height  = 5, bg='transparent')
par(mfrow = c(2,3))
corrplot(cor(clim_metalist[[rectoconsider]][,c("Tann","Tdjf","Tjja",'Pann','Pdjf','Pjja')],clim_metalist[[rectoconsider]][,c("Tann","Tdjf","Tjja",'Pann','Pdjf','Pjja')]),mar=c(1,0,2,0),
         title=paste0('Traing set ',substr(name,5,nchar(name))),col= corrcol)

for (type in c(1:5)){
corrplot(cor(list_of_arrpredictions[[rectoconsider]][,c(1,2,4,8,9,11),comp,type],list_of_arrpredictions[[rectoconsider]][,c(1,2,4,8,9,11),comp,type]),mar=c(1,0,2,0),
         title=paste0(dimnames(list_of_arrpredictions[[rectoconsider]])[[4]][type],' ',type_expl[type]),col= corrcol)
}
dev.off()

par(mfrow=c(1,1))
minfreq
maxfreq
intvars <- dimnames(list_of_arrpredictions[[1]])[[2]][c(1,2,4,8,9,11)]



type = "trend"
type = "unfiltered"
type = "filtered"

comp = 1
comp2 = 2
plot(corPT[2,1,,1,1], main = paste0('Tann-Pann correlation ',type,' signal'), ylim= c(-1,1),xaxt="n",
     ylab = 'correlation Tann-Pann ', xlab='')
lines(corPT[2,1,,1,1], col = alpha('black',0.4))
points(corPT[1,1,,comp,type], col= 'red')
lines(corPT[1,1,,comp,type], col=alpha('red',0.4))
points(corPT[1,1,,comp2,type], col= 'blue')
lines(corPT[1,1,,comp2,type], col=alpha('blue',0.4))
# correlation with
axis(1,at=1:8,labels=c('All','<3000km','<2500km','<2000km','<1500km','Mediterranean','>45lat','CentralEurope'))
legend('topleft', legend=c('Calibration dataset','WA reconstructed','WAPLS reconstructed'),
       col=c('black','red','blue'),pch=1, cex=1)
