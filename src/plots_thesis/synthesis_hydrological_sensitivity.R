### synthesis plot of hydrological sensitivities 

##
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

source(paste0(basedrive,'/sirius/src/functions/plot_fun_for_reconstructions_thesis.R'))
source(paste0(basedrive,"/sirius/src/functions/CC_funs.R"))
source(paste0(basedrive,"/sirius/src/functions/funs_T-P.R"))

source(paste0(basedrive,"/sirius/src/functions/CRU_funs.R"))

#import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))

library(geosphere)

filters_toplot<-flts <- c('allts','>100','>500','>1000','>2000','>5000','>10000')
models <- c('WA','WAPLS','MAT',names(lclimatem_wfilt))

hsensitivities <- readRDS(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/hsensitivities.rds'))
percents_per_one_year<-readRDS(file= paste0(basedrive, '/sirius/data/CRU/Hsensitivity_global.rds'))
hsensitivities_MNT_Pjja_Tmam<- readRDS(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/hsensitivities_MNT_Pjja_Tmam.rds'))
tmp.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/tmp_annual_1901-2019.rds"))
pre.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/pre_annual_1901-2019.rds"))

## getting %/C at sites:
lon <- as.numeric(rownames(percents_per_one_year))
lat <- as.numeric(colnames(percents_per_one_year))
lons <- rep(lon, length(lat))
lats <- rep (lat, each=length(lon))
CRUpoints <- cbind(lons,lats)

Cru_sites_sensitivities <- rep(NA,5)
names(Cru_sites_sensitivities) <- sites
closest_p <- list()
for (s in sites){
d <- distGeo(CRUpoints, foss.meta[[s]]$coord[-3])
mean(d)*0.001
closest_p[[s]]<- p<-CRUpoints[which.min(d),]
Cru_sites_sensitivities[s]<- percents_per_one_year[as.character(p[1]),as.character(p[2])]
}


Cru_sites_sensitivities <- array(dim=c(length(sites),3,2),dimnames = list(sites,c('fit','CC','Eq.ev'),c('steep','error')))
for(s in sites){
i <- as.character(closest_p[[s]][1])
j <- as.character(closest_p[[s]][2])
yp <- prc.anom(pre.annual[i,j,])
xt <- tmp.annual[i,j,]-mean(tmp.annual[i,j,])
lm <- lm(yp~ xt)
Cru_sites_sensitivities[s,'fit','steep'] <- round(summary(lm)$coefficients[2,1],2)
Cru_sites_sensitivities[s,'fit','error'] <- round(summary(lm)$coefficients[2,2],2)

lmes <- lm(prc.anom(es(tmp.annual[i,j,])) ~ xt) 
lmeq <- lm(prc.anom(eq_evap(tmp.annual[i,j,])) ~ xt) 

Cru_sites_sensitivities[s,'CC','steep'] <- round(summary(lmes)$coefficients[2,1],2)
Cru_sites_sensitivities[s,'CC','error'] <- round(summary(lmes)$coefficients[2,2],2)
Cru_sites_sensitivities[s,'Eq.ev','steep'] <- round(summary(lmeq)$coefficients[2,1],2)
Cru_sites_sensitivities[s,'Eq.ev','error'] <- round(summary(lmeq)$coefficients[2,2],2)
}


#### test with inclined lines

colclimods <- c("#CC79A7", "#009E73",'blue2',"#D55E00" )
colrecs <- c('#648FFF','#DC267F','#FFB000') #
colmodels <- c(colrecs,colclimods)
hsensitivities

x<- seq(-3,3,length.out=100)
s<- 'SHL'
f <- flts[1]
plot(NULL, xlim=range(x),ylim=c(-20,20))

for (i in c(1:length(models))){
m <-  models[i]
coef <- hsensitivities[s,m,f,'fit','steep']
lines(x,x*coef,col=colmodels[i])
#coef <- hsensitivities[s,m,f,'CC','steep']
#lines(x,x*coef,col='red')
#coef <- hsensitivities[s,m,f,'CC','steep']
#lines(x,x*coef,col='green')

}



#### Do big synthesis plot



index <- paste0(rep(models, length(filters_toplot)),'_',rep(filters_toplot,each=length(models)))

modelssensitiv <- array(dim=c(length(sites),length(index),3,2),dimnames = list(sites,index,dimnames(hsensitivities)[[4]],dimnames(hsensitivities)[[5]]))
mnt_pjja_tmam_sens <- array(dim=c(length(index),3,2),dimnames = list(index,dimnames(hsensitivities)[[4]],dimnames(hsensitivities)[[5]]))
for (s in sites){
  for (m in models){
    for (f in filters_toplot){
        modelssensitiv[s,paste0(m,'_',f),,] <- hsensitivities[s,m,f,,]
        mnt_pjja_tmam_sens[paste0(m,'_',f),,] <- hsensitivities_MNT_Pjja_Tmam[m,f,,]
    }
  }
}





test <- c(1,1.5,2,3.5,4,4.5,5) #position of points first concept 



a<-1
# points
xndata <- length(filters_toplot) # number of x different object in x axis
rec_sim_div <- rep(2.75,xndata)+ c(0:(xndata-1))*(test[length(test)]+1)


posvect <- a*(rep((test[length(test)]+1)*(c(1:xndata)-1),each= length(test))+ rep(test,xndata))
# divisions

length(posvect)
# 
# masksim <- seq(2,14,by=2)
# maskrec <- seq(1,13,by=2)

moddata <- a*(test[length(test)]+1)*(c(1:xndata))

# extramodern data point 
extramodern <- moddata[length(moddata)]+1.25


xlims<- a*c(0,extramodern + 1)

posbottomtxt <- c(seq(1.5,19.5,by=3),extramodern)


cexleg<-1.4
cexi <- 1.4 #balls
cexitx <- 1.2 #lateral text
cex.bottom.tx <- 1.5 #bottom text
len.bar.arrows <- 0.06
pch.rec <- 20
pch.sim <-4
lwdi <- 1
pchs <- rep(c(15,19,17,3,4,7,9), length(filters_toplot))
cols <- rep(colmodels,length(filters_toplot))
col_CRU <- 'black'
colCC <- 'red'
coleqev <- 'forestgreen'
widthp <- 7
prop <- 1.3

# modelssensitiv['TUL','WA_>10000',,] <-NA
# modelssensitiv['LIT','WA_>10000',,] <-NA
# 
# modelssensitiv['FAR','WA_>10000',,] <-NA
# modelssensitiv['FAR','WA_>5000',,] <-NA
# modelssensitiv['FAR','WA_>2000',,] <-NA
# 
# modelssensitiv[,'MIS_>10000',,] <-NA
# modelssensitiv[,'MIS_>5000',,] <-NA
# modelssensitiv[,'MIS_>2000',,] <-NA

widthp <- 7
 #prop <- 1.3
 #pdf(paste0(basedrive,"/sirius/plots/plot_thesis/synthesis_hydrological_sens.pdf"), width = widthp, height = (widthp*prop))
 prop <- 1
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/synthesis_hydrological_sens2.pdf"), width = widthp, height = (widthp*prop))

par(mfrow=c(6,1),mar = c(0,0,0,0),cex.axis=cexi,cex.lab=cexi, oma = c(3.5,7,0,2))


  
ylims <- apply(rbind(apply(modelssensitiv[,,,1]-modelssensitiv[,,,2],1,range, na.rm=T),apply(modelssensitiv[,,,1]+modelssensitiv[,,,2],1,range, na.rm=T)),
      2,range, na.rm=T)

ylims[2,3] = 19.8

ylims[1,4] = -19.8
ylims[2,4] = 19.8
ylims[2,5] = 19.8



xlims<- a*c(1,extramodern)

plot(NULL,axes = FALSE,ylim=ylims[,s],xlim=xlims) #xaxs = 'i',yaxs = 'i')
# -0.69,
pos <- legend(x=1,y=17.0627, legend = c(models[1:3],'Tmam-Pjja MNT',models[4:7]),
              col= c(colmodels[1:3],colmodels[3],colmodels[4:7]),
              pch = c(15,16,17,1,3,4,7,9),
              pt.cex=1.7,bty='n', ncol=2,cex=cexleg)
legend(x=19,y= pos$rect$top, legend= c('CRU observations (1901-2019) at loc.','Causius-Clapeyron range','Equilibrium evapotranspiration range')
       , col=c(col_CRU,colCC,coleqev), pch=c(1,NA,NA), lty=c(NA,1,1),bty='n', pt.cex=1.7,cex=cexleg)

toadd <- c(pos$text$x[4],pos$text$y[4])
points(c(toadd[1]-3.1,toadd[1]-2.1),c(toadd[2],toadd[2]),cex=1.7,col=colmodels[1:2])
for (s in sites){
#toadd <- c(pos$text$x[length(pos$text$x)],pos$text$y[length(pos$text$x)])
#points(c(toadd[1]-1.5,toadd[1]-2.3),c(toadd[2],toadd[2]),cex=1.8,col=colmodels[1:2])
plot(NULL,xaxt='n',ylim=ylims[,s],xlim=xlims,xlab = '',yaxt='n') #xaxs = 'i',yaxs = 'i')
  abline(v = moddata,lty=1,col='grey')
  abline(v = rec_sim_div,lty=2,col='grey85')
  abline(h = seq(-100,100,by=5), col='grey90',lty=2)
  abline(h = 0, col='grey80',lty=2)
  
  abline(h = c(6,6.50,7,7.50,8), col= adjustcolor(colCC,0.3))
  abline(h = c(1.5,2,2.5,3,3.5,4,4.5,5), col= adjustcolor(coleqev,0.3))
  #points(posvect,modelssensitiv[s,,2,1], col= adjustcolor(colCC,0.5),cex=cexi)
  #points(posvect,modelssensitiv[s,,3,1], col= adjustcolor(coleqev,0.5),cex=cexi)

  # for (i in seq(0,1,by=0.25)){
  #   abline(h = i,lty=2,col=adjustcolor('coral3', (i)))
  # }
  # for (i in seq(-1,0,by=0.25)){
  #   abline(h = i,lty=2,col=adjustcolor('cornflowerblue', abs(i)))
  # }
  
  # abline(h = seq(-1,1,by=0.25),lty=2,col='grey80') # horiz lines
  # abline(h = c(-0.5,0.5),lty=2,col='grey60') # horiz lines
  # abline(h = c(0),lty=2,col='grey50') # horiz lines
  
  mtext(s,side = 2, line = 3.5, cex=cexitx,las=1,padj=-1.8)
  mtext(expression(frac('%','°C')),side = 2, line = 3.5, cex=cexitx*0.8,las=1)
  
  axis(2, labels=F) #ticks
  #axis(2, at=0, labels=F, tck=-0.1) #biggerone at 0
  axis(2,las=1) #numbers
  
  
  points(posvect, modelssensitiv[s,,1,1], col =colmodels,
         pch=pchs, cex=cexi, lwd=lwdi)
  arrows(x0=posvect, x1=posvect, y0=modelssensitiv[s,,1,1]+modelssensitiv[s,,1,2],y1=modelssensitiv[s,,1,1]-modelssensitiv[s,,1,2],
         col=adjustcolor(colmodels,0.5), length = 0.05,angle=90,code=3)
  
  if (s=='MNT'){
    
     
    
    points(posvect, mnt_pjja_tmam_sens[,1,1], col =colmodels,
           pch=1, cex=cexi, lwd=lwdi)
    arrows(x0=posvect, x1=posvect, y0=mnt_pjja_tmam_sens[,1,1]+mnt_pjja_tmam_sens[,1,2],y1=mnt_pjja_tmam_sens[,1,1]-mnt_pjja_tmam_sens[,1,2],
           col=colmodels, length = 0.05,angle=90,code=3)
    
    
    
  }
  
  
  # if (s =='FAR'){
  #   points(posvect[c(29,36,43)], rep(par('usr')[3],3), col =colmodels[1],
  #          pch=pchs[1], cex=cexi, lwd=lwdi)
  # }
  
  points(extramodern,Cru_sites_sensitivities[s,1,1], col= col_CRU,cex=cexi)
  arrows(x0=extramodern, x1=extramodern, y0=Cru_sites_sensitivities[s,1,1]+Cru_sites_sensitivities[s,1,2],y1=Cru_sites_sensitivities[s,1,1]-Cru_sites_sensitivities[s,1,2],
         col=col_CRU, length = 0.05,angle=90,code=3)
  #points(extramodern,Cru_sites_sensitivities[s,2,1], col= colCC,cex=cexi)
  #points(extramodern,Cru_sites_sensitivities[s,3,1], col= coleqev,cex=cexi)
  
}
  
  
  
  
 

lab <- c('unfilt.','>0.1ka','>0.5ka','>1ka','>2ka','>5ka','>10ka')
text(x = moddata-3,
     y = par("usr")[3] - 2,
     labels = lab,
     xpd = NA,
     ## Rotate the labels by 35 degrees.
     srt = 0,
     cex = cex.bottom.tx)

text(x = extramodern,
     y = par("usr")[3] - 4.2,
     labels = 'CRU \n 1901-2019',
     xpd = NA,
     ## Rotate the labels by 35 degrees.
     srt = 0,
     cex = cex.bottom.tx)

dev.off()




s <- 'SHL'

micorr <- lfiltar[[s]]['WAPLS','MI',,'allts']
miunc <- lfiltar[[s]]['WAPLS','MI_unc',,'allts']
micorper <-prc.anom(micorr)
miuncper <-prc.anom(miunc)

