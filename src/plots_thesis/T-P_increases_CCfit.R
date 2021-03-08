### T-P increasins ? 
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

source(paste0(basedrive,'/sirius/src/functions/plot_fun_for_reconstructions_thesis.R'))

#import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))


source(paste0(basedrive,"/sirius/src/functions/CC_funs.R"))
source(paste0(basedrive,"/sirius/src/functions/funs_T-P.R"))
source(paste0(basedrive,"/sirius/src/functions/stat_fun.R"))
source(paste0(basedrive,"/sirius/src/functions/plot_color_schemes.R"))
source(paste0(basedrive,"/sirius/src/functions/CRU_funs.R"))
library(ncdf4)
library(raster) # package for raster manipulation
library(rgdal) # package for geospatial analysis
library(ggplot2) # package for plotting
library(RColorBrewer)
library(plot.matrix)
library(viridis)
library(zoo)
library(nest)

### Annual means arrays Load stuff
#####
tmp.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/tmp_annual_1901-2019.rds"))
pre.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/pre_annual_1901-2019.rds"))
vap.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/vap_annual_1901-2019.rds"))
lon <- as.numeric(dimnames(tmp.annual)[[1]])
lat <- as.numeric(dimnames(tmp.annual)[[2]])
years <-as.numeric(dimnames(tmp.annual)[[3]])
wi <- rep(cos(lat*pi/180), each=length(lon))
ts_global <- apply(tmp.annual, 3, weighted_global_mean, wi) 
ps_global_sum <- apply(pre.annual, 3, sum, na.rm = T) 
ps_global <- apply(pre.annual, 3, weighted_global_mean, wi) 
vap_global <- apply(vap.annual, 3, weighted_global_mean, wi) 


### CRU plots
colfit <- 'blue'
colCC <- 'firebrick2'
coleqev <- 'forestgreen'
cexi<-1.2
cex.tx <-1.1
### CRU DATABASE
widthp <- 8.5
ratio <- 2
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/sensitivityfits/CRU_global.pdf"), width = widthp, height = widthp/ratio)
par(mfrow=c(1,2))
par(mar=c(4.1,4.5,3,1))
# Vap
yp <- prc.anom(vap_global)
xt <- ts_global-mean(ts_global)
plot(xt,yp, main = 'Global Vap~Tann 1901-2019 (CRU)',xlab='Temperature change [°C]',ylab='Vapor pressure change [%]',
     cex.axis=cexi,cex.lab=cexi)
lm <- lm(yp~ xt)
fitcoef <- summary(lm)$coefficients
lines(xt,predict(lm),col=colfit)
steep <- round(fitcoef[2,1],2)
errofit <- round(fitcoef[2,2],2)
text(0.8,-1.5,paste0(steep," ± ",errofit," %/C"),col=colfit,cex=cex.tx)
lmes <- lm(prc.anom(es(ts_global)) ~ xt) 
lines(xt,predict(lmes),col=colCC)
text(0.8,-2.2,paste0("CC: ",round(lmes$coefficients[2],2)," %/C"),col=colCC,cex=cex.tx)
lmeq <- lm(prc.anom(eq_evap(ts_global)) ~ xt) 
lines(xt,predict(lmeq),col=coleqev)
text(0.7,-2.9,paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/C"),col=coleqev,cex=cex.tx)

# Prec
yp <- prc.anom(ps_global)
xt <- ts_global-mean(ts_global)
plot(xt,yp, main = 'Global Pann~Tann 1901-2019 (CRU)',xlab='Temperature change [°C]',ylab='Precipitation change [%]',
     cex.axis=cexi,cex.lab=cexi)
lm <- lm(yp~ xt)
fitcoef <- summary(lm)$coefficients
lines(xt,predict(lm),col=colfit)
steep <- round(fitcoef[2,1],2)
errofit <- round(fitcoef[2,2],2)
text(0.8,-2.2,paste0(steep," ± ",errofit," %/C"),col=colfit,cex=cex.tx)
lmes <- lm(prc.anom(es(ts_global)) ~ xt) 
lines(xt,predict(lmes),col=colCC)
text(0.8,-2.9,paste0("CC: ",round(lmes$coefficients[2],2)," %/C"),col=colCC,cex=cex.tx)
lmeq <- lm(prc.anom(eq_evap(ts_global)) ~ xt) 
lines(xt,predict(lmeq),col=coleqev)
text(0.7,-3.6,paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/C"),col=coleqev,cex=cex.tx)
dev.off()


## World wide mean trends
#######
#### Prec world wide 1 year
# percents_per_one_year <- array(dim=c(720,360))
# pre.annual[pre.annual==0]<-1
# ptm <- proc.time() # ci mette 1 minuto
# for (i in seq(720)){
#   for (j in seq(360)){
#     if (!all(is.na(pre.annual[i,j,]))){
#       yp <- prc.anom(pre.annual[i,j,])
#       xt <- tmp.annual[i,j,]-mean(tmp.annual[i,j,])
#       lm <- lm(yp~ xt)
#       percents_per_one_year[i,j] <- lm$coefficients[2]
#     }
#   }
# }
# proc.time() - ptm
# dimnames(percents_per_one_year)[[1]] <- lon
# dimnames(percents_per_one_year)[[2]] <- lat
# saveRDS(percents_per_one_year, file= paste0(basedrive, '/sirius/data/CRU/Hsensitivity_global.rds'))

percents_per_one_year<- readRDS(file= paste0(basedrive, '/sirius/data/CRU/Hsensitivity_global.rds'))

wtmeanp1 <- weighted_global_mean(percents_per_one_year)
percents_per_one_year_per_map <- percents_per_one_year
largevals <- percents_per_one_year
smallvals <- percents_per_one_year

percents_per_one_year_per_map[abs(percents_per_one_year_per_map)>2e+01] <- NA

largevals[largevals<2e+01] <- NA
smallvals[smallvals>-2e+01] <- NA

closcre <- terrain.colors(255)

par(new=TRUE)
plot_CRU_slices(largevals,title = '' # paste0("Hydrological sensitivity 1901-2019 CRU")
                ,colNAs='gray95',colorbarlab='',colp = closcre[255],legend = F)

plot_CRU_slices(smallvals,title = '' # paste0("Hydrological sensitivity 1901-2019 CRU")
                ,colNAs='gray95',colorbarlab='', colp = closcre[1], legend = F)
par(new=TRUE)
plot_CRU_slices(percents_per_one_year_per_map,title = '' # paste0("Hydrological sensitivity 1901-2019 CRU")
                ,colorbarlab='')


newtry <-  percents_per_one_year
newtry[which(!is.na(largevals), arr.ind = T)] <- 21
newtry[which(!is.na(smallvals), arr.ind = T)] <- -21
plot_CRU_slices(newtry,title = '',colorbarlab='') ### yeees :D 



# maskbig <- (newtry>2e+01 & !is.na(newtry))
# masksmall <- (newtry<-2e+01 & !is.na(newtry))
# newtry[maskbig] <- 20
# newtry[masksmall] <- -20
# plot_CRU_slices(newtry,title = '' # paste0("Hydrological sensitivity 1901-2019 CRU")
#                 ,colNAs='gray95',colorbarlab='')
# # percents_per_one_year_per_map[percents_per_one_year>20 & !is.na(percents_per_one_year)] <- 2e+01
# percents_per_one_year_per_map[percents_per_one_year<-2e+01 & !is.na(percents_per_one_year)] <- -2e+01

widthp <- 7
ratio <- 2
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/sensitivityfits/CRU_world_map_hydro_sens.pdf"), width = widthp, height = widthp/ratio)
par(mfrow=c(1,1),mar=c(2.2,2.7,0.3,1.2))
#plot_CRU_slices(percents_per_one_year_per_map,title = '' # paste0("Hydrological sensitivity 1901-2019 CRU")
 #               ,colNAs='gray95',colorbarlab='')
plot_CRU_slices(newtry,title = '',colorbarlab='') ### yeees :D 
text(x = 235, y = 0, labels =expression(frac('%','°C')), xpd = NA,srt = 0, cex = 1)
dev.off()
  
  # 
  # title ="";colorbarlab = "";
  # colp=rev(terrain.colors(255)); 
  # moveticks = NA; colNAs='transparent'
  # 
  # plot_CRU_slices(percents_per_one_year_per_map,title = '' # paste0("Hydrological sensitivity 1901-2019 CRU")
  #                 ,colNAs='gray95',colorbarlab='')
  # 
  # bks <- c(-200,  seq(-20,20,by=0.5),510)
  # r <- raster(t(percents_per_one_year), xmn=min(lon), xmx=max(lon), ymn=min(lat), ymx=max(lat), crs=CRS("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs+ towgs84=0,0,0"))
  # r <- flip(r, direction='y')
  # par(new=T)
  # bks <- c(-200,  seq(-20,20,by=0.5),510)
  # percents_per_one_year<-readRDS(file= paste0(basedrive, '/sirius/data/CRU/Hsensitivity_global.rds'))
  # r <- raster(t(percents_per_one_year), xmn=min(lon), xmx=max(lon), ymn=min(lat), ymx=max(lat), crs=CRS("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs+ towgs84=0,0,0"))
  # r <- flip(r, direction='y')
  # plot(r, main=title, col=rev(terrain.colors(length(bks))), colNA='gray95', breaks=bks,legend=F)
  # #rotation = 0
  # rotation = 0
  # 
  # #png(paste0(plotdrive_temp,"/PET.png"), width = 654, height =505)
  # 
  # 
  # 




################











####### Hydrosens in rec and simulations



### Plot of my data 
colclimods <- c("#CC79A7", "#009E73",'blue2',"#D55E00" )
colrecs <- c('#648FFF','#DC267F','#FFB000') #
colmodels <- c(colrecs,colclimods)
models <- c('WA','WAPLS','MAT',names(lclimatem_wfilt))
allfilters <- names(lfiltar[[1]][1,'Pann',1,])

hsensitivities <- array(dim = c(length(sites), length(models),length(allfilters), 3,2),
        dimnames = list(sites,models,allfilters, c('fit','CC','Eq.ev'),c('steep','error')))




colfit <- 'blue'
colCC <- 'red'
coleqev <- 'forestgreen'
coltext <-'darkorchid'
alp=0.5
xshift <-0.5
yshifts <- c(0.05,0.1,0.15,0.2)
flts <- c('allts','<2000','>100','>1000','1000-10000','10000-500000')
flts <- names(lfiltar[[1]][1,'Pann',1,])
widthp <- 7
height <- (widthp/3)*length(flts)
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/sensitivityfits/Hsensitivities_Reconstructions_allfiltersnonsense.pdf"), width = widthp, height = height)
par(mfrow=c(length(flts),3), mar= c(0,0,0,0))

for (s in sites){
for( f in flts){

for (m in c('WA','WAPLS','MAT')){
  Ps <- lfiltar[[s]][m,'Pann',,f]
  Ts <- lfiltar[[s]][m,'Tann',,f]

yp <- prc.anom(Ps)
xt <- Ts-mean(Ts)
plot(xt,yp,xlab='',ylab='',xaxt='n',yaxt='n')
lm <- lm(yp~ xt)
fitcoef <- summary(lm)$coefficients
fitcoef
lines(xt,predict(lm),col=adjustcolor(colfit,1))

hsensitivities[s,m,f,'fit','steep']<- steep <- round(fitcoef[2,1],2)
hsensitivities[s,m,f,'fit','error'] <- errofit <- round(fitcoef[2,2],2)

text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[1]
,paste0(steep," ± ",errofit," %/C"),col=adjustcolor(colfit,1))

lmes <- lm(prc.anom(es(Ts)) ~ xt) #fit CC
lines(xt,predict(lmes),col=adjustcolor(colCC,alp))

hsensitivities[s,m,f,'CC','steep']<-round(summary(lmes)$coefficients[2,1],2)
hsensitivities[s,m,f,'CC','error']<-round(summary(lmes)$coefficients[2,2],2)

text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]- (range(yp)[2]- range(yp)[1])*yshifts[2]
,paste0("CC: ",round(lmes$coefficients[2],2)," %/C"),col=adjustcolor(colCC,alp))

lmeq <- lm(prc.anom(eq_evap(Ts)) ~ xt) 

hsensitivities[s,m,f,'Eq.ev','steep']<-round(summary(lmeq)$coefficients[2,1],2)
hsensitivities[s,m,f,'Eq.ev','error']<-round(summary(lmeq)$coefficients[2,2],2)

lines(xt,predict(lmeq),col=adjustcolor(coleqev,alp))
text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[3]
,paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/C"),col=adjustcolor(coleqev,alp))

text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[4],
     paste0(s,', ',m,', ',f,', hydrological sensitivity'),col=coltext)
}
}
}
dev.off() 



colfit <- 'blue'
colCC <- 'red'
coleqev <- 'forestgreen'
coltext <-'darkorchid'
alp=0.5
xshift <-0.5
yshifts <- c(0.05,0.1,0.15,0.2)
#flts <- c('allts','<2000','>100','>1000','1000-10000','10000-500000')
flts <- names(lfiltar[[1]][1,'Pann',1,])
widthp <- 7
height <- (widthp/4)*length(flts)
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/sensitivityfits/Hsensitivities_Simulations_allfiltersnonsense.pdf"), width = widthp, height = height)
par(mfrow=c(length(flts),4), mar= c(0,0,0,0))

for (s in sites){
  for( f in flts){
    
    for (m in names(lclimatem_wfilt)){
      
      
      t <- as.numeric(dimnames(lclimatem_wfilt[[m]])[[3]])
      mask <- t > mis_transitions[2] & t < mis_transitions[4]
      print(range(t[mask]))
      Ps <- lclimatem_wfilt[[m]][s,'Pann',mask,f]
      Ts <- lclimatem_wfilt[[m]][s,'Tann',mask,f]

      
      yp <- prc.anom(Ps)
      xt <- Ts-mean(Ts)
      plot(xt,yp,xlab='',ylab='',xaxt='n',yaxt='n')
      lm <- lm(yp~ xt)
      fitcoef <- summary(lm)$coefficients
      fitcoef
      lines(xt,predict(lm),col=adjustcolor(colfit,1))
      
      hsensitivities[s,m,f,'fit','steep']<- steep <- round(fitcoef[2,1],2)
      hsensitivities[s,m,f,'fit','error'] <- errofit <- round(fitcoef[2,2],2)
      
      text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[1]
           ,paste0(steep," ± ",errofit," %/C"),col=adjustcolor(colfit,1))
      
      lmes <- lm(prc.anom(es(Ts)) ~ xt) #fit CC
      lines(xt,predict(lmes),col=adjustcolor(colCC,alp))
      
      hsensitivities[s,m,f,'CC','steep']<-round(summary(lmes)$coefficients[2,1],2)
      hsensitivities[s,m,f,'CC','error']<-round(summary(lmes)$coefficients[2,2],2)
      
      text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]- (range(yp)[2]- range(yp)[1])*yshifts[2]
           ,paste0("CC: ",round(lmes$coefficients[2],2)," %/C"),col=adjustcolor(colCC,alp))
      
      lmeq <- lm(prc.anom(eq_evap(Ts)) ~ xt) 
      
      hsensitivities[s,m,f,'Eq.ev','steep']<-round(summary(lmeq)$coefficients[2,1],2)
      hsensitivities[s,m,f,'Eq.ev','error']<-round(summary(lmeq)$coefficients[2,2],2)
      
      lines(xt,predict(lmeq),col=adjustcolor(coleqev,alp))
      text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[3]
           ,paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/C"),col=adjustcolor(coleqev,alp))
      
      text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[4],
           paste0(s,', ',m,', ',f,', hydrological sensitivity'),col=coltext)
    }
  }
}
dev.off() 


saveRDS(hsensitivities, file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/hsensitivities.rds'))

hsensitivities <- readRDS(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/hsensitivities.rds'))

colfit <- 'blue'
colCC <- 'firebrick2'
coleqev <- 'forestgreen'
coltext <-'darkorchid'
alp=0.9
xshift <-0
yshifts <- c(0.05,0.1,0.15,0.2)
cex.legend<-1.3
alp.leg<-0.9
flts <- c('allts','>100','>500','>1000','>2000','>5000','>10000')
widthp <- 9
prop <-1.414
#pdf(paste0(basedrive,"/sirius/plots/plot_thesis/sensitivityfits/Hsensitivities_Reconstructions.pdf"), width = widthp, height = widthp*prop)
rany<-NA;ranx<-NA
for (s in sites){
  png(paste0(basedrive,"/sirius/plots/plot_thesis/sensitivityfits/Hsensitivities_reconstructions",s,".png"), width = 648/1.2, height =916/1.2)
  par(mfrow=c(length(flts),3), mar= c(0,0,0,0),oma=c(1.8,3.5,0.1,0.1))
  
  for( f in flts){
    
    for (m in c('WA','WAPLS','MAT')){
      Ps <- lfiltar[[s]][m,'Pann',,f]
      yp <- prc.anom(Ps)
      rany <- range(yp,rany,na.rm = T)

      for (fs in flts){
        Ts <- lfiltar[[s]][m,'Tann',,fs]
        xt <- Ts-mean(Ts)
        ranx<-range(xt,ranx,na.rm=T)
      }
    }
    
    for (m in c('WA','WAPLS','MAT')){
      Ps <- lfiltar[[s]][m,'Pann',,f]
      Ts <- lfiltar[[s]][m,'Tann',,f]
      yp <- prc.anom(Ps)
      xt <- Ts-mean(Ts)
      
      lm <- lm(yp~ xt)
      fitcoef <- summary(lm)$coefficients
      steep <- round(fitcoef[2,1],2)
      errofit <- round(fitcoef[2,2],2)
      
      lmes <- lm(prc.anom(es(Ts)) ~ xt) #fit CC
      lmeq <- lm(prc.anom(eq_evap(Ts)) ~ xt) 
      
      
      plot(xt,yp,xlab='',ylab='',xaxt='n',yaxt='n', ylim=rany) #, xlim=ranx,ylim=rany)
      if(m=='WA'){
      axis(2, padj = 0.7) #- which(flts==f)%%2)
      mtext('P. change %',side=2, line=2)
      }
      if(f==flts[length(flts)]){
        mtext('T. change °C',side=1,line=0.5)
      }
      axis(1, tck=0.01, padj=-4)

      legend(par("usr")[1],par("usr")[4], legend=c(paste0(s,', ',m,', ',f),
                                                 paste0(steep," ± ",errofit," %/°C"),
                                                 paste0("CC: ",round(lmes$coefficients[2],2)," %/°C"),
                                                 paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/°C"))
             ,box.col = NA, bg = adjustcolor("white",alp.leg),
             text.col= c(coltext,colfit,colCC,coleqev), cex=cex.legend)
      box()
      lines(xt,predict(lm),col=adjustcolor(colfit,1))
      lines(xt,predict(lmes),col=adjustcolor(colCC,alp))
      lines(xt,predict(lmeq),col=adjustcolor(coleqev,alp))
 #adj=0.2
      
      # text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[3]
      #      ,paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/C"),col=adjustcolor(coleqev,alp))
      # 
      # text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[4],
      #      paste0(s,', ',m,', ',f,', hydrological sensitivity'),col=coltext)
      # 
      # text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]- (range(yp)[2]- range(yp)[1])*yshifts[2]
      #      ,paste0("CC: ",round(lmes$coefficients[2],2)," %/C"),col=adjustcolor(colCC,alp))
      # 
      # 
      # text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[1]
      #      ,paste0(steep," ± ",errofit," %/C"),col=adjustcolor(colfit,1))
    }
  }
  dev.off() 
}
#dev.off() 




colfit <- 'blue'
colCC <- 'firebrick2'
coleqev <- 'forestgreen'
coltext <-'darkorchid'
alp=0.9
xshift <-0
yshifts <- c(0.05,0.1,0.15,0.2)
cex.legend<-1.3
alp.leg<-0.9
flts <- c('allts','>100','>500','>1000','>2000','>5000','>10000')
widthp <- 9
prop <-1.414
#pdf(paste0(basedrive,"/sirius/plots/plot_thesis/sensitivityfits/Hsensitivities_simulations.png"), width = widthp, height = widthp*prop)
rany<-NA;ranx<-NA
for (s in sites){
  png(paste0(basedrive,"/sirius/plots/plot_thesis/sensitivityfits/Hsensitivities_simulations",s,".png"), width = 648/1.2, height =916/1.2)
  par(mfrow=c(length(flts),4), mar= c(0,0,0,0),oma=c(1.8,3.5,0.1,0.1))
  
  for( f in flts){
    
    for (m in names(lclimatem_wfilt)){
      t <- as.numeric(dimnames(lclimatem_wfilt[[m]])[[3]])
      mask <- t > mis_transitions[2] & t < mis_transitions[4]
      Ps <- lclimatem_wfilt[[m]][s,'Pann',mask,f]
      yp <- prc.anom(Ps)
      rany <- range(yp,rany,na.rm = T)
      
      for (fs in flts){
        t <- as.numeric(dimnames(lclimatem_wfilt[[m]])[[3]])
        mask <- t > mis_transitions[2] & t < mis_transitions[4]
        Ts <- lclimatem_wfilt[[m]][s,'Tann',mask,f]
        xt <- Ts-mean(Ts)
        ranx<-range(xt,ranx,na.rm=T)
      }
    }
    
    for (m in names(lclimatem_wfilt)){
      
      t <- as.numeric(dimnames(lclimatem_wfilt[[m]])[[3]])
      mask <- t > mis_transitions[2] & t < mis_transitions[4]
      Ps <- lclimatem_wfilt[[m]][s,'Pann',mask,f]
      Ts <- lclimatem_wfilt[[m]][s,'Tann',mask,f]

      yp <- prc.anom(Ps)
      xt <- Ts-mean(Ts)
      
      lm <- lm(yp~ xt)
      fitcoef <- summary(lm)$coefficients
      steep <- round(fitcoef[2,1],2)
      errofit <- round(fitcoef[2,2],2)
      
      lmes <- lm(prc.anom(es(Ts)) ~ xt) #fit CC
      lmeq <- lm(prc.anom(eq_evap(Ts)) ~ xt) 
      
      # if (m %in% c('FAM','MIS')){
      #  xred <- sample(xt,500)
      #  yred <- sample(yp,500)
      #  plot(xred,yred,xlab='',ylab='',xaxt='n',yaxt='n', ylim=rany, xlim=range(xt)) #, xlim=ranx,ylim=rany)
      #  
      # } else {
      plot(xt,yp,xlab='',ylab='',xaxt='n',yaxt='n', ylim=rany) #, xlim=ranx,ylim=rany)
      
      if(m==names(lclimatem_wfilt)[1]){
        axis(2, padj = 0.7) #- which(flts==f)%%2)
        mtext('P. change %',side=2, line=2)
      }
      if(f==flts[length(flts)]){
        mtext('T. change °C',side=1,line=0.5)
      }
      axis(1, tck=0.01, padj=-4)
      
      legend(par("usr")[1],par("usr")[4], legend=c(paste0(s,', ',m,', ',f),
                                                   paste0(steep," ± ",errofit," %/°C"),
                                                   paste0("CC: ",round(lmes$coefficients[2],2)," %/°C"),
                                                   paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/°C"))
             ,box.col = NA, bg = adjustcolor("white",alp.leg),
             text.col= c(coltext,colfit,colCC,coleqev), cex=cex.legend)
      box()
      lines(xt,predict(lm),col=adjustcolor(colfit,1))
      lines(xt,predict(lmes),col=adjustcolor(colCC,alp))
      lines(xt,predict(lmeq),col=adjustcolor(coleqev,alp))
      #adj=0.2
      
      # text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[3]
      #      ,paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/C"),col=adjustcolor(coleqev,alp))
      # 
      # text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[4],
      #      paste0(s,', ',m,', ',f,', hydrological sensitivity'),col=coltext)
      # 
      # text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]- (range(yp)[2]- range(yp)[1])*yshifts[2]
      #      ,paste0("CC: ",round(lmes$coefficients[2],2)," %/C"),col=adjustcolor(colCC,alp))
      # 
      # 
      # text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[1]
      #      ,paste0(steep," ± ",errofit," %/C"),col=adjustcolor(colfit,1))
    }
  }
  dev.off() 
  
}
#dev.off() 


### do nice plots for the text:



colfit <- 'blue'
colCC <- 'firebrick2'
coleqev <- 'forestgreen'
coltext <-'black'
alp=0.9
xshift <-0
yshifts <- c(0.05,0.1,0.15,0.2)
cex.legend<-1.3
alp.leg<-0.9
flts <- c('allts','>100','>500','>1000','>2000','>5000','>10000')
widthp <- 9
prop <-1.414


f<-'allts'
ranbbc <- NA
m<-'BBC'
for (s in sites){
  t <- as.numeric(dimnames(lclimatem_wfilt[[m]])[[3]])
  mask <- t > mis_transitions[2] & t < mis_transitions[4]
  Ps <- lclimatem_wfilt[[m]][s,'Pann',mask,f]
  Ts <- lclimatem_wfilt[[m]][s,'Tann',mask,f]
  xt <- Ts-mean(Ts)
  print(range(xt))
  yp <- prc.anom(Ps)
  ranbbc <- range(yp,ranbbc,na.rm = T)
}

f<-'allts'
ranwapls <- NA
m<-'WAPLS'
for (s in sites){
  Ps <- lfiltar[[s]][m,'Pann',,f]
  Ts <- lfiltar[[s]][m,'Tann',,f]
  xt <- Ts-mean(Ts)
  print(range(xt))
  yp <- prc.anom(Ps)
  ranwapls <- range(yp,ranwapls,na.rm = T)
}


widthp = 8.5
ratio = 1.8
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/sensitivityfits/Hsensitivities_WAPLS_BBC_allts.pdf"), width = widthp, height = widthp/ratio)
f<-'allts'
par(mfrow=c(2,5), mar= c(0,0,0,0),oma=c(1.8,3.5,0.1,0.1))
for (m in c('WAPLS','BBC')){
for (s in sites){

    
      if (m=='BBC'){
      t <- as.numeric(dimnames(lclimatem_wfilt[[m]])[[3]])
      mask <- t > mis_transitions[2] & t < mis_transitions[4]
      Ps <- lclimatem_wfilt[[m]][s,'Pann',mask,f]
      Ts <- lclimatem_wfilt[[m]][s,'Tann',mask,f]
      rany <- ranbbc
      } else {
        Ps <- lfiltar[[s]][m,'Pann',,f]
        Ts <- lfiltar[[s]][m,'Tann',,f]
        rany <- ranwapls
      }
      yp <- prc.anom(Ps)
      xt <- Ts-mean(Ts)
      #ranx<-range(xt,ranx,na.rm=T)
      
      lm <- lm(yp~ xt)
      fitcoef <- summary(lm)$coefficients
      steep <- round(fitcoef[2,1],2)
      errofit <- round(fitcoef[2,2],2)
      
      lmes <- lm(prc.anom(es(Ts)) ~ xt) #fit CC
      lmeq <- lm(prc.anom(eq_evap(Ts)) ~ xt) 
      
      # if (m %in% c('FAM','MIS')){
      #  xred <- sample(xt,500)
      #  yred <- sample(yp,500)
      #  plot(xred,yred,xlab='',ylab='',xaxt='n',yaxt='n', ylim=rany, xlim=range(xt)) #, xlim=ranx,ylim=rany)
      #  
      # } else {
      plot(xt,yp,xlab='',ylab='',xaxt='n',yaxt='n', ylim=rany) #, xlim=ranx,ylim=rany)
      
      if(s=='SHL'){
        axis(2, padj = 0.7) #- which(flts==f)%%2)
        mtext('P. change [%]',side=2, line=2, cex=1.3)
      }
      if(m=='BBC'){
        mtext('T. change [°C]',side=1,line=0.5)
      }
      axis(1, tck=0.01, padj=-4)
      
      legend(par("usr")[1],par("usr")[4], legend=c(paste0(s,', ',m),
                                                   paste0(steep," ± ",errofit," %/°C"),
                                                   paste0("CC: ",round(lmes$coefficients[2],2)," %/°C"),
                                                   paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/°C"))
             ,box.col = NA, bg = adjustcolor("white",alp.leg),
             text.col= c(coltext,colfit,colCC,coleqev), cex=cex.legend)
      box()
      lines(xt,predict(lm),col=adjustcolor(colfit,1))
      lines(xt,predict(lmes),col=adjustcolor(colCC,alp))
      lines(xt,predict(lmeq),col=adjustcolor(coleqev,alp))
      #adj=0.2
      
      # text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[3]
      #      ,paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/C"),col=adjustcolor(coleqev,alp))
      # 
      # text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[4],
      #      paste0(s,', ',m,', ',f,', hydrological sensitivity'),col=coltext)
      # 
      # text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]- (range(yp)[2]- range(yp)[1])*yshifts[2]
      #      ,paste0("CC: ",round(lmes$coefficients[2],2)," %/C"),col=adjustcolor(colCC,alp))
      # 
      # 
      # text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[1]
      #      ,paste0(steep," ± ",errofit," %/C"),col=adjustcolor(colfit,1))
    }
  
}





dev.off() 












##################################################
#Pjja- Pann











### Plot of my data 
colclimods <- c("#CC79A7", "#009E73",'blue2',"#D55E00" )
colrecs <- c('#648FFF','#DC267F','#FFB000') #
colmodels <- c(colrecs,colclimods)
models <- c('WA','WAPLS','MAT',names(lclimatem_wfilt))
flts <- c('allts','>100','>500','>1000','>2000','>5000','>10000')

hsensitivities_MNT_Pjja_Tmam <- array(dim=c(length(models),length(flts), 3,2),
                        dimnames = list(models,flts, c('fit','CC','Eq.ev'),c('steep','error')))




colfit <- 'blue'
colCC <- 'red'
coleqev <- 'forestgreen'
coltext <-'darkorchid'
alp=0.5
xshift <-0.5
yshifts <- c(0.05,0.1,0.15,0.2)
flts <- c('allts','>100','>500','>1000','>2000','>5000','>10000')
widthp <- 7
height <- (widthp/3)*length(flts)
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/sensitivityfits/Hsensitivities_Recons_Motnicchio_Tmam_Tjja.pdf"), width = widthp, height = height)
par(mfrow=c(length(flts),3), mar= c(0,0,0,0))

for (s in 'MNT'){
  for( f in flts){
    
    for (m in c('WA','WAPLS','MAT')){
      Ps <- lfiltar[[s]][m,'Pjja',,f]
      Ts <- lfiltar[[s]][m,'Tmam',,f]
      
      yp <- prc.anom(Ps)
      xt <- Ts-mean(Ts)
      plot(xt,yp,xlab='',ylab='',xaxt='n',yaxt='n')
      lm <- lm(yp~ xt)
      fitcoef <- summary(lm)$coefficients
      fitcoef
      lines(xt,predict(lm),col=adjustcolor(colfit,1))
      
      hsensitivities_MNT_Pjja_Tmam[m,f,'fit','steep']<- steep <- round(fitcoef[2,1],2)
      hsensitivities_MNT_Pjja_Tmam[m,f,'fit','error'] <- errofit <- round(fitcoef[2,2],2)
      
      text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[1]
           ,paste0(steep," ± ",errofit," %/C"),col=adjustcolor(colfit,1))
      
      lmes <- lm(prc.anom(es(Ts)) ~ xt) #fit CC
      lines(xt,predict(lmes),col=adjustcolor(colCC,alp))
      
      hsensitivities_MNT_Pjja_Tmam[m,f,'CC','steep']<-round(summary(lmes)$coefficients[2,1],2)
      hsensitivities_MNT_Pjja_Tmam[m,f,'CC','error']<-round(summary(lmes)$coefficients[2,2],2)
      
      text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]- (range(yp)[2]- range(yp)[1])*yshifts[2]
           ,paste0("CC: ",round(lmes$coefficients[2],2)," %/C"),col=adjustcolor(colCC,alp))
      
      lmeq <- lm(prc.anom(eq_evap(Ts)) ~ xt) 
      
      hsensitivities_MNT_Pjja_Tmam[m,f,'Eq.ev','steep']<-round(summary(lmeq)$coefficients[2,1],2)
      hsensitivities_MNT_Pjja_Tmam[m,f,'Eq.ev','error']<-round(summary(lmeq)$coefficients[2,2],2)
      
      lines(xt,predict(lmeq),col=adjustcolor(coleqev,alp))
      text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[3]
           ,paste0("Eq. evap.: ",round(lmeq$coefficients[2],2)," %/C"),col=adjustcolor(coleqev,alp))
      
      text(par("usr")[1]+(range(xt)[2]- range(xt)[1])*xshift,par("usr")[4]-  (range(yp)[2]- range(yp)[1])*yshifts[4],
           paste0(s,', ',m,', ',f,', hydrological sensitivity'),col=coltext)
    }
  }
}
dev.off() 


saveRDS(hsensitivities_MNT_Pjja_Tmam, file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/hsensitivities_MNT_Pjja_Tmam.rds'))

