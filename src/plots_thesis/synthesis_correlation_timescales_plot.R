### synthesis plot of correlation timescales
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

source(paste0(basedrive,'/sirius/src/functions/plot_fun_for_reconstructions_thesis.R'))

#import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
mod_cors_per_site_and_model<- readRDS(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/mod_cors_per_site_and_model.rds'))
mod_cors_per_site_for_MAT<- readRDS(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/mod_cors_per_site_for_MAT.rds'))
filters_toplot <- dimnames(lfiltar[[s]])[[4]][10:17]


TP_modern <- array(dim=c(5,2),dimnames = list(sites,c('W','MAT')))
for (s in sites){
  TP_modern[s,'W'] <- mod_cors_per_site_and_model[[s]][['WA']]['Tann','Pann']
  TP_modern[s,'MAT'] <- mod_cors_per_site_for_MAT[[s]]['Tann','Pann']
}
PjjaMNT_Modern <- c(1:2)
PjjaMNT_Modern[1] <- mod_cors_per_site_and_model[['MNT']][['WA']]['Pjja','Tmam']
PjjaMNT_Modern[2] <- mod_cors_per_site_for_MAT[['MNT']]['Pjja','Tmam']



colclimods <- c("#CC79A7", "#009E73",'blue2',"#D55E00" )
colrecs <- c('#648FFF','#DC267F','#FFB000') #
colmodels <- c(colrecs,colclimods)
models <- c('WA','WAPLS','MAT',names(lclimatem_wfilt))

index <- paste0(rep(models, length(filters_toplot)),'_',rep(filters_toplot,each=length(models)))

modelscorrelations <- array(dim=c(length(sites),length(index)),dimnames = list(sites,index))
extraTmamPjjaMNT <- array(dim=c(length(index)),dimnames = list(index))
for (s in sites){
  for (m in models){
    for (f in filters_toplot){
      if (m %in% c('WA','WAPLS','MAT')){
      modelscorrelations[s,paste0(m,'_',f)] <- cor(lfiltar[[s]][m,'Tann',,f],lfiltar[[s]][m,'Pann',,f])
        if (s == 'MNT'){
        extraTmamPjjaMNT[paste0(m,'_',f)] <- cor(lfiltar[[s]][m,'Tmam',,f],lfiltar[[s]][m,'Pjja',,f])
        }
      } else {
        t <- as.numeric(dimnames(lclimatem_wfilt[[m]])[[3]])
        mask <- t > mis_transitions[2] & t < mis_transitions[4]
        modelscorrelations[s,paste0(m,'_',f)] <- cor(lclimatem_wfilt[[m]][s,'Tann',mask,f],lclimatem_wfilt[[m]][s,'Pann',mask,f])
      }
    }

    }
}


## remove centennial to BBC and LOV
## remove millennial > 2 to MIS
modelscorrelations[,paste0('BBC','_',filters_toplot[1:2])] <- NA
modelscorrelations[,paste0('LOV','_',filters_toplot[1:2])] <- NA
modelscorrelations[,paste0('MIS','_',filters_toplot[-c(1,2,3)])] <- NA

modelscorrelations[c('TUL','FAR','LIT'),paste0('WA','_',filters_toplot[8])] <- NA
modelscorrelations[c('TUL','FAR','LIT'),paste0('WAPLS','_',filters_toplot[8])] <- NA
modelscorrelations[c('TUL','FAR','LIT'),paste0('MAT','_',filters_toplot[8])] <- NA


test <- c(1,1.5,2,3.5,4,4.5,5) #position of points first concept 
a<-1
# points
xndata <- length(filters_toplot) # number of x different object in x axis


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

rec_sim_div <- rep(2.75,xndata)+ c(0:(xndata-1))*(test[length(test)]+1)


cexi <- 1.5 #balls
cexitx <- 1.3 #lateral text
cex.bottom.tx <- 1.5 #bottom text
len.bar.arrows <- 0.06
pch.rec <- 20
pch.sim <-4
lwdi <- 1.2
pchs <- rep(c(15,19,17,3,4,7,9), length(filters_toplot))
cols <- rep(colmodels,length(filters_toplot))
widthp <- 9
razi <- 0.7
  ystep <- 0.24
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/TP_filtered_correlations_expanded.pdf"), width = widthp, height = (widthp/razi))
   #razi <- 1.414
  #ystep<- 0.36
  #pdf(paste0(basedrive,"/sirius/plots/plot_thesis/TP_filtered_correlations.pdf"), width = widthp, height = (widthp/razi))
  # razi <- 1.1
  #ystep<- 0.36
  # pdf(paste0(basedrive,"/sirius/plots/plot_thesis/TP_filtered_correlations2.pdf"), width = widthp, height = (widthp/razi))
   #razi <- 0.9
  #ystep<- 0.36
   #pdf(paste0(basedrive,"/sirius/plots/plot_thesis/TP_filtered_correlations3.pdf"), width = widthp, height = (widthp/razi))
  par(mfrow=c(6,1),mar = c(0,0,0,0),cex.axis=cexi,cex.lab=cexi, oma = c(3.8,8.2,0,3))
  
  ylims <- c(-1,1)
  xlims<- a*c(1,extramodern)
  
  plot(NULL,axes = FALSE,ylim=ylims,xlim=xlims) #xaxs = 'i',yaxs = 'i')
  pos <- legend('bottomleft', legend = c(models[1:3],NA,models[4:7],'Modern training set WA-WAPLS','Modern training set MAT','Tmam-Pjja MNT'),
         col= c(colmodels[1:3],NA,colmodels[4:7],'black','black',colmodels[3]),
         pch = c(c(15,16,17,NA,3,4,7,9),0,2,1),
         pt.cex=1.8,bty='n', ncol=3,cex=cexitx)
  toadd <- c(pos$text$x[length(pos$text$x)],pos$text$y[length(pos$text$x)])
  points(c(toadd[1]-1.5,toadd[1]-2.3),c(toadd[2],toadd[2]),cex=1.8,col=colmodels[1:2])
  for (s in sites){
  plot(NULL,xaxt='n',ylim=ylims,xlim=xlims,xlab = '',yaxt='n') #xaxs = 'i',yaxs = 'i')
  abline(v = moddata,lty=1,col='grey')
  abline(v = rec_sim_div,lty=2,col='grey85')
  
  #abline(h = c(0),lty=2,col='grey80') # horiz lines
  for (i in seq(0,1,by=0.25)){
  abline(h = i,lty=2,col=adjustcolor('coral3', (i)))
  }
  for (i in seq(-1,0,by=0.25)){
    abline(h = i,lty=2,col=adjustcolor('cornflowerblue', abs(i)))
  }
  # abline(h = seq(-1,1,by=0.25),lty=2,col='grey80') # horiz lines
  # abline(h = c(-0.5,0.5),lty=2,col='grey60') # horiz lines
  # abline(h = c(0),lty=2,col='grey50') # horiz lines
  
  mtext(s,side = 2, line = 4.5, cex=cexitx,las=1,padj=-1)
  mtext(expression(rho[T-P]),side = 2, line = 4.5, cex=cexitx,las=1)
  
  axis(2, at=seq(-1,1,by=0.5), labels=F) #ticks
  #axis(2, at=0, labels=F, tck=-0.1) #biggerone at 0
  axis(2, at=seq(-0.75,0.75,by=0.5),las=1) #numbers
  
  points(posvect, modelscorrelations[s,], col =cols,
         pch=pchs, cex=(abs(modelscorrelations[s,])+1.2), lwd=lwdi)
  
  points(extramodern,TP_modern[s,'W'], pch=0,cex=(abs(TP_modern[s,'W'])+1.2),lwd=lwdi)
  points(extramodern,TP_modern[s,'MAT'], pch=2,cex=(abs(TP_modern[s,'MAT'])+1.2),lwd=lwdi)
  
    if (s =='MNT'){
      points(posvect,extraTmamPjjaMNT,pch=1, col=cols,lwd=lwdi,cex=(abs(extraTmamPjjaMNT)+1.2))
      # points(extramodern,PjjaMNT_Modern[1], pch=0,cex=(abs(PjjaMNT_Modern[2])+1.2),lwd=lwdi)
      # points(extramodern,PjjaMNT_Modern[1], pch=1,cex=(abs(PjjaMNT_Modern[2])+1.2),lwd=lwdi)
      # points(extramodern,PjjaMNT_Modern[2], pch=2,cex=(abs(PjjaMNT_Modern[2])+1.2),lwd=lwdi)
      # points(extramodern,PjjaMNT_Modern[2], pch=1,cex=(abs(PjjaMNT_Modern[2])+1.2),lwd=lwdi)
      
      
    }
  
  }
  
  
  lab <- c('0.1-1 ka','0.5-1 ka','1-10 ka','2-10 ka','3-10 ka','5-10 ka','7-10 ka','10-500 ka')
  text(x = moddata-3,
       y = par("usr")[3] - 0.2,
       labels = lab,
       xpd = NA,
       ## Rotate the labels by 35 degrees.
       srt = 0,
       cex = 1.8)
  
  text(x = extramodern+1.5,
       y = par("usr")[3] - ystep, # - 0.4
       labels = 'Modern\ntraning set',
       xpd = NA,
       ## Rotate the labels by 35 degrees.
       srt = 0,
       cex = 1.5)
  dev.off()
  
