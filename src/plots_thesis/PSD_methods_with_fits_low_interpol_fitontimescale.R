
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
library(factoextra)
library(zoo)
library(PaleoSpec)
library(RColorBrewer)
library(ggfortify)
library(PaleoSpec)
defaultpar <- par()
options(warn=-1)
cexunit=1.1

#load(file= paste0(basedrive, "/sirius/datasets/Events/EVENTS.Rdata"))
#import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
# import functions
source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))
source(paste0(basedrive,'/sirius/src/functions/plot_fun_for_reconstructions_thesis.R'))


steep_err_arr <- array(dim=c(5,2,2,7),dimnames = list(sites, c('Tann','Pann'),c('steep','err'),c('WA','WAPLS','MAT',names(lclimatem_wfilt))))
steep_err_arr_millennial <- array(dim=c(5,2,2,7),dimnames = list(sites, c('Tann','Pann'),c('steep','err'),c('WA','WAPLS','MAT',names(lclimatem_wfilt))))



nw=2
#load(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/Equidistant_and_Spectrum_nw=',nw,'_at_res_95quant.Rdata'))

load(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/Equidistant_and_Spectrum_nw=',nw,'_at_res_meanISR.Rdata'))
load(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/Simulations_Equidistant_and_Spectrum.Rdata'))

xlimsx <- c(6e+4,1e+2)

widthp = 10
cex.text <- 1.5
cex.names  <- 2
cexbeta <-1.2
alphafit <- 0.7
for (m in c('WA','WAPLS','MAT')){
  razi = 2.5
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/fitonsamescale/ALLPS_T_P_and_ratio_with_beta_fit_",m,".pdf"), width = widthp, height = (widthp/razi),encoding="MacRoman")
  
  #razi = 2
  #pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/fitonsamescale/ALLPS_T_P_and_ratio_with_beta_fit2_",m,".pdf"), width = widthp, height = (widthp/razi),encoding="MacRoman")
  layout(matrix(c(1,2,3,4,5,1,2,3,4,5,6,7,8,9,10), nrow = 3, ncol = 5, byrow = TRUE))
  #par(mfrow=c(2,5),cex.axis=1.5, mar=c(0.1,0.1,0,0),oma=c(2.5,2,0.2,0.2))
  par(cex.axis=1.5, mar=c(0.1,0.1,0,0),oma=c(2.5,3.7,0.2,0.2))
  
  for (s in sites){
    
    y.exp.lim <- c(-1,9)
    
    plot(NULL,log="xy",xlim=xlimsx, ylim = 10^c(y.exp.lim),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
    abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
    #abline(v= quantile(foss.meta[[s]]$ISR,probs = 0.95), col=adjustcolor('black',0.8),lty=4)
    
    if (s=='SHL'){
      axis(2, outer = F, padj = 0.8, at =c(1e+1,1e+4,1e+7))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
      
      mtext(expression('[mm'^2* 'a]'),side = 2, line = 1.7, cex=cexunit, adj = 0.8, col="#526d7d")
      mtext(expression('PSD'),side = 2, line = 1.7, cex=cexunit, adj = 0.5)
      mtext(expression('[°C'^2* 'a]'),side = 2, line = 1.7, cex=cexunit, adj = 0.2, col= "goldenrod4")
      
      legend('bottomleft',legend = c('Tann','Pann'),lty=1,lwd=2,
             col=c('goldenrod4','#526d7d'), cex=cex.text*0.8,bty='n')
    }
    # #if (m =='FAM'){
    # axis(1, outer = F, padj = -0.3,at =c(10000,1000,100))
    # axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
    # mtext(side=1,'T [a]', line=1.2, cex=0.8, adj=0.53)
    # #}
    text(x=800,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)
    
    # #### Fit high freqs
    # v <- 'Tann'
    # x <- log(1/spectrumlist[[s]][[m]][[v]]$freq)
    # maskfit <- x < log(quantile(foss.meta[[s]]$ISR,probs = 0.95))
    # x<- x[maskfit]
    # y <- log(spectrumlist[[s]][[m]][[v]]$spec)
    # y <- y[maskfit]
    # #plot(exp(x),exp(yt),log='xy')
    # #fit temp
    # lm <-lm(y ~x)
    # colfit <- 'orangered3'
    # fitcoef <- summary(lm)$coefficients
    # steep <- fitcoef[2,1]
    # intercept <- fitcoef[1,1]
    # errofit <- fitcoef[2,2]
    # lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    # if (s !='SHL'){
    #   text(500,exp(steep*(log(120))+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    # } else {
    #   text(300,exp(steep*(log(70))+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #   
    # }
    # 
    # 
    # 
    # v <- 'Pann'
    # x <- log(1/spectrumlist[[s]][[m]][[v]]$freq)
    # maskfit <- x < log(quantile(foss.meta[[s]]$ISR,probs = 0.95))
    # x<- x[maskfit]
    # y <- log(spectrumlist[[s]][[m]][[v]]$spec)
    # y <- y[maskfit]
    # #plot(exp(x),exp(yt),log='xy')
    # #fit temp
    # lm <-lm(y ~x)
    # colfit <- 'purple3'
    # fitcoef <- summary(lm)$coefficients
    # steep <- fitcoef[2,1]
    # intercept <- fitcoef[1,1]
    # errofit <- fitcoef[2,2]
    # lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    # text(50,exp(steep*(log(200))+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    # 
    
    
    #### Fit low freqs
    v <- 'Tann'
    x <- log(1/spectrumlist[[s]][[m]][[v]]$freq)
    maskfit <- x > log(quantile(foss.meta[[s]]$ISR,probs = 0.95))
    x<- x[maskfit]
    y <- log(spectrumlist[[s]][[m]][[v]]$spec)
    y <- y[maskfit]
    #plot(exp(x),exp(yt),log='xy')
    #fit temp
    lm <-lm(y ~x)
    colfit <- 'orangered3'
    fitcoef <- summary(lm)$coefficients
    steep <- fitcoef[2,1]
    intercept <- fitcoef[1,1]
    errofit <- fitcoef[2,2]
    
    steep_err_arr[s,'Tann','steep',m] <- steep
    steep_err_arr[s,'Tann','err',m] <- errofit
    
    lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    if (s !='SHL'){
      text(5000,exp(steep*(log(200))+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    } else {
      text(5000,exp(steep*(log(200))+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
      
    }
    
    makePowerSpec(s,m,v,spectrumlist =  spectrumlist,integrate = F,colorspec = get_color(v))
    
    
    v <- 'Pann'
    x <- log(1/spectrumlist[[s]][[m]][[v]]$freq)
    maskfit <- x > log(quantile(foss.meta[[s]]$ISR,probs = 0.95))
    x<- x[maskfit]
    y <- log(spectrumlist[[s]][[m]][[v]]$spec)
    y <- y[maskfit]
    #plot(exp(x),exp(yt),log='xy')
    #fit temp
    lm <-lm(y ~x)
    colfit <- 'purple3'
    fitcoef <- summary(lm)$coefficients
    steep <- fitcoef[2,1]
    intercept <- fitcoef[1,1]
    errofit <- fitcoef[2,2]
    steep_err_arr[s,'Pann','steep',m] <- steep
    steep_err_arr[s,'Pann','err',m] <- errofit
    lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    if (s=='SHL'){
      text(2000,exp(steep*(log(19000))+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    } else {
      text(6000,exp(steep*(log(600))+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    }
    
    makePowerSpec(s,m,v,spectrumlist =  spectrumlist,integrate = F,colorspec = get_color(v))
    
    
  }
  #ratio
  for (s in sites){
    # ratioplot
    plot(NULL,log="xy",xlim=xlimsx, ylim = 10^c(-2,2),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
    abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
    #abline(v= quantile(foss.meta[[s]]$ISR,probs = 0.95), col=adjustcolor('black',0.8),lty=4)
    
    
    if (s=='SHL'){
      axis(2, outer = F, padj = 0.8,at =c(1e-1,1,1e+1))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
      mtext(expression('PSD'[Pann]~'/PSD'[Tann]),side = 2, line = 1.7, cex=1, adj = 0.5)
      
    }
    if (s=='LIT'){
      legend('bottomleft',legend = c('PSD(Pann)/PSD(Tann)'),lty=1,lwd=2,
             col=c('darkolivegreen'), cex=cex.text*0.8,bty='n')
      
    }
    axis(1, outer = F, padj = -0.3, at =c(10000,1000,100))
    axis(1, outer = F, labels = F,tck=-0.018)
    mtext(side=1,'T [a]', line=1.2, cex=0.8, adj=0.53)
    
    
    
    
    
    specT <- spectrumlist[[s]][[m]][['Tann']]
    specP <- spectrumlist[[s]][[m]][['Pann']]
    integrT <- GetVarFromSpectra(specT,range(specT$freq)) 
    integrP <- GetVarFromSpectra(specP,range(specP$freq)) 
    
    sp <- (specP$spec/(integrP$var))/(specT$spec/(integrT$var))
    
    alphahigh=0.5;alphalow=0.7
    colorspec <- 'darkolivegreen'
    spectloess <- loess(sp~specT$freq, span=0.04)
    maskloes <- 1/spectloess$x < 3e+02
    lines(1/specT$freq[maskloes], (sp)[maskloes], col = adjustcolor(colorspec, alphahigh))
    lines(1/spectloess$x[maskloes], spectloess$fitted[maskloes],col= colorspec, lty = 1)
    lines(1/specT$freq[!maskloes], (sp)[!maskloes], col = adjustcolor(colorspec, alphalow))
    text(x=12000,y= 60,labels = paste0(s,', ',m),cex=cex.text*1)
    
    
  }
  
  
  dev.off()
  
}

########## 




##### MI with fit  
cexbeta <-1.2
widthp = 10
cex.text <- 1.5
for (m in c('WA','WAPLS','MAT')){
  razi = 2.5
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/fitonsamescale/MI_and_ratio_with_fit",m,".pdf"), width = widthp, height = (widthp/razi))
  
  #razi = 2
  #pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/fitonsamescale/MI_and_ratio2_with_fit",m,".pdf"), width = widthp, height = (widthp/razi))
  colisr <- adjustcolor('purple',0.5)
  layout(matrix(c(1,2,3,4,5,1,2,3,4,5,6,7,8,9,10), nrow = 3, ncol = 5, byrow = TRUE))
  par(cex.axis=1.5, mar=c(0.1,0.1,0,0),oma=c(2.5,3.7,0.2,0.4))
  for (s in sites){
    
    y.exp.lim <- c(-4,3.5)
    
    plot(NULL,log="xy",xlim=xlimsx, ylim = 10^c(y.exp.lim),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
    abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
    #abline(v= quantile(foss.meta[[s]]$ISR,probs = 0.95), col=colisr,lty=4)
    
    if (s=='SHL'){
      axis(2, outer = F, padj = 0.8, at =c(1e-3,1e+0,1e+03))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
      mtext(expression('PSD [a]'),side = 2, line = 1.7, cex=cexunit, adj = 0.5)
      
      legend('bottomleft',legend = c('MI','MI correction'),lty=1,lwd=2,
             col=c('deepskyblue4','#d46311'), cex=cex.text*0.8,bty='n')
    }
    # #if (m =='FAM'){
    # axis(1, outer = F, padj = -0.3,at =c(10000,1000,100))
    # axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
    # mtext(side=1,'T [a]', line=1.2, cex=0.8, adj=0.53)
    # #}
    text(x=800,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)
    
    
    #############33 fits
    
    # #### Fit high freqs
    # v <- 'MI'
    # c <- 'cor'
    # x <- log(1/spectrumlist[[s]][[m]][[v]][[c]]$freq)
    # maskfit <- x < log(quantile(foss.meta[[s]]$ISR,probs = 0.95))
    # x<- x[maskfit]
    # y <- log(spectrumlist[[s]][[m]][[v]][[c]]$spec)
    # y <- y[maskfit]
    # #plot(exp(x),exp(yt),log='xy')
    # #fit temp
    # lm <-lm(y ~x)
    # colfit <- '#d46311'
    # fitcoef <- summary(lm)$coefficients
    # steep <- fitcoef[2,1]
    # intercept <- fitcoef[1,1]
    # errofit <- fitcoef[2,2]
    # lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    # text(30,exp(steep*(log(200))+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    # 
    # 
    # 
    # 
    # c<- 'unc'
    # x <- log(1/spectrumlist[[s]][[m]][[v]][[c]]$freq)
    # maskfit <- x < log(quantile(foss.meta[[s]]$ISR,probs = 0.95))
    # x<- x[maskfit]
    # y <- log(spectrumlist[[s]][[m]][[v]][[c]]$spec)
    # y <- y[maskfit]
    # #plot(exp(x),exp(yt),log='xy')
    # #fit temp
    # lm <-lm(y ~x)
    # colfit <- 'deepskyblue4'
    # fitcoef <- summary(lm)$coefficients
    # steep <- fitcoef[2,1]
    # intercept <- fitcoef[1,1]
    # errofit <- fitcoef[2,2]
    # lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    # if (s !='SHL'){
    #   text(500,exp(steep*(log(100))+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    # } else {
    #   text(500,exp(steep*(log(50))+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #   
    # }
    
    
    
    #### Fit low freqs
    v <- 'MI'
    c<-'cor'
    x <- log(1/spectrumlist[[s]][[m]][[v]][[c]]$freq)
    maskfit <- x > log(quantile(foss.meta[[s]]$ISR,probs = 0.95))
    x<- x[maskfit]
    y <- log(spectrumlist[[s]][[m]][[v]][[c]]$spec)
    y <- y[maskfit]
    #plot(exp(x),exp(yt),log='xy')
    #fit temp
    lm <-lm(y ~x)
    colfit <- '#d46311'
    fitcoef <- summary(lm)$coefficients
    steep <- fitcoef[2,1]
    intercept <- fitcoef[1,1]
    errofit <- fitcoef[2,2]
    lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    if (s=='FAR'){
      text(1500,exp(steep*(log(8000))+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    } else {
      text(2000,exp(steep*(log(19000))+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    }
    
    
    
    
    
    
    c <- 'unc'
    x <- log(1/spectrumlist[[s]][[m]][[v]][[c]]$freq)
    maskfit <- x > log(quantile(foss.meta[[s]]$ISR,probs = 0.95))
    x<- x[maskfit]
    y <- log(spectrumlist[[s]][[m]][[v]][[c]]$spec)
    y <- y[maskfit]
    #plot(exp(x),exp(yt),log='xy')
    #fit temp
    lm <-lm(y ~x)
    colfit <- 'deepskyblue4'
    fitcoef <- summary(lm)$coefficients
    steep <- fitcoef[2,1]
    intercept <- fitcoef[1,1]
    errofit <- fitcoef[2,2]
    lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    
    if (s !='SHL'){
      text(5000,exp(steep*(log(200))+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    } else {
      text(5000,exp(steep*(log(200))+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
      
    }
    
    for(v in c('MI')){
      
      makePowerSpec(s,m,v,spectrumlist,integrate = F,colorspec = get_color(v),colorspec_cor  = get_color2(v, is.correction = T))
      
    }
    
    
  }
  
  for (s in sites){
    # ratioplot
    
    specT <- spectrumlist[[s]][[m]][['MI']][['cor']]
    specP <- spectrumlist[[s]][[m]][['MI']][['unc']]
    epsi <- min(specT$spec)
    sp <- (specT$spec)/(specP$spec)
    
    #specT$spec/specP$spec
    #(specT$spec+1)/(1+specP$spec)
    print(range(sp))
    
    plot(NULL,log="xy",xlim=xlimsx, ylim = 10^c(-2,2.8),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
    abline(h= 1, col='gray85',lty=1)
    
    abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
    #abline(v= quantile(foss.meta[[s]]$ISR,probs = 0.95), col=colisr,lty=4)
    
    if (s=='SHL'){
      axis(2, outer = F, padj = 0.8,at =c(1e+0,1e+2), adj=0.5)
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
      mtext(expression('PSD'[MI[corr]]~'/PSD'[MI]),side = 2, line = 1.7, cex=1, adj = 0.5)
      
      
      
    }
    if (s == 'LIT'){
      
      legend('bottomleft',legend = c('PSD(MI corr)/PSD(MI)'),lty=1,lwd=2,
             col=c('darkolivegreen'), cex=cex.text*0.8,bty='n') 
    }
    axis(1, outer = F, padj = -0.3, at =c(10000,1000,100))
    axis(1, outer = F, labels = F,tck=-0.018)
    mtext(side=1,'T [a]', line=1.2, cex=0.8, adj=0.53)
    
    alphahigh=0.5;alphalow=0.7
    colorspec <- 'darkolivegreen'
    
    
    spectloess <- loess(sp~specT$freq, span=0.04)
    maskloes <- 1/spectloess$x < 3e+02
    lines(1/specT$freq[maskloes], sp[maskloes], col = adjustcolor(colorspec, alphahigh))
    lines(1/spectloess$x[maskloes], spectloess$fitted[maskloes],col= colorspec, lty = 1)
    lines(1/specT$freq[!maskloes],sp[!maskloes], col = adjustcolor(colorspec, alphalow))
    text(x=12000,y= 300,labels = paste0(s,', ',m),cex=cex.text*1)
    
  }
  
  
  dev.off()
  
}
####################











## MIS and FAM

xlimsx <- c(6e+4,1e+2)
cexbeta <-1.2

cex.text <- 1.5

widthp = 10
for (m in names(lclimatem_wfilt)[c(1,4)]){
  #razi = 2
  #pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/fitonsamescale/ALLPS_Simulations_ratio_and_model_with_fits2",m,".pdf"), width = widthp, height = (widthp/razi))
  
  razi = 2.5
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/fitonsamescale/ALLPS_Simulations_ratio_and_model_with_fits",m,".pdf"), width = widthp, height = (widthp/razi))
  layout(matrix(c(1,2,3,4,5,1,2,3,4,5,6,7,8,9,10), nrow = 3, ncol = 5, byrow = TRUE))
  par(cex.axis=1.5, mar=c(0.1,0.1,0,0),oma=c(2.5,3.7,0.2,0.2))
  
  for (s in sites){
    
    y.exp.lim <- c(-2,8)
    
    plot(NULL,log="xy",xlim=xlimsx, ylim = 10^c(y.exp.lim),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
    abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
    if (s=='SHL'){
      axis(2, outer = F, padj = 0.8, at =c(1e+01,1e+04,1e+07))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
      
      mtext(expression('[mm'^2* 'a]'),side = 2, line = 1.7, cex=cexunit, adj = 0.8, col="#526d7d")
      mtext(expression('PSD'),side = 2, line = 1.7, cex=cexunit, adj = 0.5)
      mtext(expression('[°C'^2* 'a]'),side = 2, line = 1.7, cex=cexunit, adj = 0.2, col= "goldenrod4")
      
      legend('bottomleft',legend = c('Tann','Pann'),lty=1,lwd=2,
             col=c('goldenrod4','#526d7d'), cex=cex.text*0.8,bty='n')
    }
    # if (m =='FAM'){
    #   axis(1, outer = F, padj = -0.3,at =c(10000,1000,100))
    #   axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
    #   mtext(side=1,'T [a]', line=1.2)
    # }
    text(x=800,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)
    
    #limfit<- quantile(foss.meta[[s]]$ISR,probs = 0.95)
    
    # high freqs:
    # #limfit <- 1000
    # v <- 'Tann'
    # x <- log(1/sim_spesctrumlist[[s]][[m]][[v]]$freq)
    # maskfit <- x < log(limfit) & x>log(100)
    # x<- x[maskfit]
    # y <- log(sim_spesctrumlist[[s]][[m]][[v]]$spec)
    # y <- y[maskfit]
    # #plot(exp(x),exp(yt),log='xy')
    # #fit temp
    # lm <-lm(y ~x)
    # colfit <- 'orangered3'
    # fitcoef <- summary(lm)$coefficients
    # steep <- fitcoef[2,1]
    # intercept <- fitcoef[1,1]
    # errofit <- fitcoef[2,2]
    # lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    # if (m == 'MIS'){
    #   if (s %in% c('FAR','LIT')){
    #     text(500,exp(steep*2+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #   }else if (s == 'TUL'){
    #     text(1000,2e-02, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #     
    #   } else {
    #     text(500,1e-01, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #   }
    #   
    # } else {
    #   if (s %in% c('FAR','LIT')){
    #     text(500,7, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #     
    #   } else {
    #     text(500,8e-01, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #   }
    # }
    # 
    # v <- 'Pann'
    # x <- log(1/sim_spesctrumlist[[s]][[m]][[v]]$freq)
    # maskfit <- x < log(limfit) & x>log(100)
    # x<- x[maskfit]
    # y <- log(sim_spesctrumlist[[s]][[m]][[v]]$spec)
    # y <- y[maskfit]
    # #plot(exp(x),exp(yt),log='xy')
    # #fit temp
    # lm <-lm(y ~x)
    # colfit <- 'purple3'
    # fitcoef <- summary(lm)$coefficients
    # steep <- fitcoef[2,1]
    # intercept <- fitcoef[1,1]
    # errofit <- fitcoef[2,2]
    # lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    # if (m =='MIS'){
    #   text(500,1000, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    # } else {
    #   if (s %in% c('FAR','LIT')){
    #     text(500,50000, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #     
    #   } else{
    #     text(500,10000, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #   }
    # }
    # 
    
    ##### ISR freq
    v <- 'Tann'
    #limfit<- 1000
    limfit<- quantile(foss.meta[[s]]$ISR,probs = 0.95)
    
    x <- log(1/sim_spesctrumlist[[s]][[m]][[v]]$freq)
    maskfit <- x > log(limfit)
    x<- x[maskfit]
    y <- log(sim_spesctrumlist[[s]][[m]][[v]]$spec)
    y <- y[maskfit]
    #plot(exp(x),exp(yt),log='xy')
    #fit temp
    lm <-lm(y ~x)
    colfit <- 'orangered3'
    fitcoef <- summary(lm)$coefficients
    steep <- fitcoef[2,1]
    intercept <- fitcoef[1,1]
    errofit <- fitcoef[2,2]
    
    steep_err_arr[s,'Tann','steep',m] <- steep
    steep_err_arr[s,'Tann','err',m] <- errofit
    
    lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    if (m =='MIS'){
      if (s =='TUL'){
        text(10000,1, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
        
      } else{
        text(10000,10, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
      }
    } else {
      if (s %in% c('FAR','LIT')){
        
        text(10000,11, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
      } else {
        
        text(10000,3, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
        
      }
    }
    makePowerSpec(s,m,v,spectrumlist =  sim_spesctrumlist,integrate = F,colorspec = get_color(v), span = 0.01, loesuntil = 3e+02)
    
    
    v <- 'Pann'
    x <- log(1/sim_spesctrumlist[[s]][[m]][[v]]$freq)
    maskfit <- x > log(limfit)
    x<- x[maskfit]
    y <- log(sim_spesctrumlist[[s]][[m]][[v]]$spec)
    y <- y[maskfit]
    #plot(exp(x),exp(yt),log='xy')
    #fit temp
    lm <-lm(y ~x)
    colfit <- 'purple3'
    fitcoef <- summary(lm)$coefficients
    steep <- fitcoef[2,1]
    intercept <- fitcoef[1,1]
    errofit <- fitcoef[2,2]
    
    steep_err_arr[s,'Pann','steep',m] <- steep
    steep_err_arr[s,'Pann','err',m] <- errofit
    lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    if (m =='MIS'){
      text(10000,1e+05, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    } else {
      if (s %in% c('FAR','LIT')){
        text(10000,3e+05, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
      } else if (s == 'TUL'){
        text(10000,2e+04, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
        
      } else {
        text(10000,7e+04, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
        
      }
    }
    makePowerSpec(s,m,v,spectrumlist =  sim_spesctrumlist,integrate = F,colorspec = get_color(v), span = 0.01, loesuntil = 3e+02)
    
    
  }
  
  for (s in sites){
    # ratioplot
    plot(NULL,log="xy",xlim=xlimsx, ylim = 10^c(-2,2),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
    abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
    if (s=='SHL'){
      axis(2, outer = F, padj = 0.8,at =c(1e-1,1,1e+1))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
      mtext(expression('PSD'[Pann]~'/PSD'[Tann]),side = 2, line = 1.7, cex=1, adj = 0.5)
      
    }
    if (s=='LIT'){
      legend('bottomleft',legend = c('PSD(Pann)/PSD(Tann)'),lty=1,lwd=2,
             col=c('darkolivegreen'), cex=cex.text*0.8,bty='n')
      
    }
    axis(1, outer = F, padj = -0.3, at =c(10000,1000,100))
    axis(1, outer = F, labels = F,tck=-0.018)
    mtext(side=1,'T [a]', line=1.2, cex=0.8, adj=0.53)
    specT <- sim_spesctrumlist[[s]][[m]][['Tann']]
    specP <- sim_spesctrumlist[[s]][[m]][['Pann']]
    integrT <- GetVarFromSpectra(specT,range(specT$freq)) 
    integrP <- GetVarFromSpectra(specP,range(specP$freq)) 
    
    sp <- (specP$spec/(integrP$var))/(specT$spec/(integrT$var))
    
    
    alphahigh=0.5;alphalow=0.7
    colorspec <- 'darkolivegreen'
    spectloess <- loess(sp~specT$freq, span=0.01)
    maskloes <- 1/spectloess$x < 3e+02
    lines(1/specT$freq[maskloes], (sp)[maskloes], col = adjustcolor(colorspec, alphahigh))
    lines(1/spectloess$x[maskloes], spectloess$fitted[maskloes],col= colorspec, lty = 1)
    lines(1/specT$freq[!maskloes], (sp)[!maskloes], col = adjustcolor(colorspec, alphalow))
    text(x=12000,y= 30,labels = paste0(s,', ',m),cex=cex.text*1)
    
  }
  
  dev.off()
}











### same for BBC and LOV


xlimsx <- c(6e+4,1e+2)
cexbeta <-1.2

cex.text <- 1.5

widthp = 10
for (m in names(lclimatem_wfilt)[c(2,3)]){
  #razi = 2
  #pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/fitonsamescale/ALLPS_Simulations_ratio_and_model_with_fits2",m,".pdf"), width = widthp, height = (widthp/razi))
  
  razi = 2.5
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/fitonsamescale/ALLPS_Simulations_ratio_and_model_with_fits",m,".pdf"), width = widthp, height = (widthp/razi))
  layout(matrix(c(1,2,3,4,5,1,2,3,4,5,6,7,8,9,10), nrow = 3, ncol = 5, byrow = TRUE))
  par(cex.axis=1.5, mar=c(0.1,0.1,0,0),oma=c(2.5,3.7,0.2,0.2))
  
  for (s in sites){
    
    y.exp.lim <- c(-2,8)
    
    plot(NULL,log="xy",xlim=xlimsx, ylim = 10^c(y.exp.lim),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
    abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
    if (s=='SHL'){
      axis(2, outer = F, padj = 0.8, at =c(1e+01,1e+04,1e+07))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
      
      mtext(expression('[mm'^2* 'a]'),side = 2, line = 1.7, cex=cexunit, adj = 0.8, col="#526d7d")
      mtext(expression('PSD'),side = 2, line = 1.7, cex=cexunit, adj = 0.5)
      mtext(expression('[°C'^2* 'a]'),side = 2, line = 1.7, cex=cexunit, adj = 0.2, col= "goldenrod4")
      
      legend('bottomleft',legend = c('Tann','Pann'),lty=1,lwd=2,
             col=c('goldenrod4','#526d7d'), cex=cex.text*0.8,bty='n')
    }
    # if (m =='FAM'){
    #   axis(1, outer = F, padj = -0.3,at =c(10000,1000,100))
    #   axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
    #   mtext(side=1,'T [a]', line=1.2)
    # }
    text(x=800,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)
    
    #limfit<- log(quantile(foss.meta[[s]]$ISR,probs = 0.95))
    # limfit <- 1000
    # v <- 'Tann'
    # x <- log(1/sim_spesctrumlist[[s]][[m]][[v]]$freq)
    # maskfit <- x < log(limfit) & x>log(100)
    # x<- x[maskfit]
    # y <- log(sim_spesctrumlist[[s]][[m]][[v]]$spec)
    # y <- y[maskfit]
    # #plot(exp(x),exp(yt),log='xy')
    # #fit temp
    # lm <-lm(y ~x)
    # colfit <- 'orangered3'
    # fitcoef <- summary(lm)$coefficients
    # steep <- fitcoef[2,1]
    # intercept <- fitcoef[1,1]
    # errofit <- fitcoef[2,2]
    # lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    # if (m == 'MIS'){
    #   if (s %in% c('FAR','LIT')){
    #     text(500,exp(steep*2+intercept), labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #   }else if (s == 'TUL'){
    #     text(1000,2e-02, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #     
    #   } else {
    #     text(500,1e-01, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #   }
    #   
    # } else {
    #   if (s %in% c('FAR','LIT')){
    #     text(500,7, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #     
    #   } else {
    #     text(500,8e-01, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #   }
    # }
    # 
    # v <- 'Pann'
    # x <- log(1/sim_spesctrumlist[[s]][[m]][[v]]$freq)
    # maskfit <- x < log(limfit) & x>log(100)
    # x<- x[maskfit]
    # y <- log(sim_spesctrumlist[[s]][[m]][[v]]$spec)
    # y <- y[maskfit]
    # #plot(exp(x),exp(yt),log='xy')
    # #fit temp
    # lm <-lm(y ~x)
    # colfit <- 'purple3'
    # fitcoef <- summary(lm)$coefficients
    # steep <- fitcoef[2,1]
    # intercept <- fitcoef[1,1]
    # errofit <- fitcoef[2,2]
    # lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    # if (m =='MIS'){
    #   text(500,1000, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    # } else {
    #   if (s %in% c('FAR','LIT')){
    #     text(500,50000, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #     
    #   } else{
    #     text(500,10000, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    #   }
    # }
    # 
    # 
    ##### LOW freq
    v <- 'Tann'
    limfit<- 1000
    
    #limfit<- log(quantile(foss.meta[[s]]$ISR,probs = 0.95))
    x <- log(1/sim_spesctrumlist[[s]][[m]][[v]]$freq)
    maskfit <- x > log(limfit)
    x<- x[maskfit]
    y <- log(sim_spesctrumlist[[s]][[m]][[v]]$spec)
    y <- y[maskfit]
    #plot(exp(x),exp(yt),log='xy')
    #fit temp
    lm <-lm(y ~x)
    colfit <- 'orangered3'
    fitcoef <- summary(lm)$coefficients
    steep <- fitcoef[2,1]
    intercept <- fitcoef[1,1]
    errofit <- fitcoef[2,2]
    
    steep_err_arr[s,'Tann','steep',m] <- steep
    steep_err_arr[s,'Tann','err',m] <- errofit
    
    lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    
    text(20000,5, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    
    makePowerSpec(s,m,v,spectrumlist =  sim_spesctrumlist,integrate = F,colorspec = get_color(v), span = 0.5, loesuntil = 3e+02)
    
    
    v <- 'Pann'
    x <- log(1/sim_spesctrumlist[[s]][[m]][[v]]$freq)
    maskfit <- x > log(limfit)
    x<- x[maskfit]
    y <- log(sim_spesctrumlist[[s]][[m]][[v]]$spec)
    y <- y[maskfit]
    #plot(exp(x),exp(yt),log='xy')
    #fit temp
    lm <-lm(y ~x)
    colfit <- 'purple3'
    fitcoef <- summary(lm)$coefficients
    steep <- fitcoef[2,1]
    intercept <- fitcoef[1,1]
    errofit <- fitcoef[2,2]
    steep_err_arr[s,'Pann','steep',m] <- steep
    steep_err_arr[s,'Pann','err',m] <- errofit
    lines(exp(x),exp(steep*x+intercept),col=adjustcolor(colfit,alphafit),lty=2)
    text(3000,7e+06, labels=bquote( ~ beta ~'~' ~.(format(steep,nsmall = 1, digits=1))),cex=cexbeta,col=colfit)
    
    makePowerSpec(s,m,v,spectrumlist =  sim_spesctrumlist,integrate = F,colorspec = get_color(v), span = 0.5, loesuntil = 3e+02)
    
    
  }
  
  for (s in sites){
    # ratioplot
    plot(NULL,log="xy",xlim=xlimsx, ylim = 10^c(-2,2),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
    abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
    abline(v= 1, col='gray85',lty=1)
    
    if (s=='SHL'){
      axis(2, outer = F, padj = 0.8,at =c(1e-1,1,1e+1))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
      mtext(expression('PSD'[Pann]~'/PSD'[Tann]),side = 2, line = 1.7, cex=1, adj = 0.5)
      
    }
    if (s=='LIT'){
      legend('bottomleft',legend = c('PSD(Pann)/PSD(Tann)'),lty=1,lwd=2,
             col=c('darkolivegreen'), cex=cex.text*0.8,bty='n')
      
    }
    axis(1, outer = F, padj = -0.3, at =c(10000,1000,100))
    axis(1, outer = F, labels = F,tck=-0.018)
    mtext(side=1,'T [a]', line=1.2, cex=0.8, adj=0.53)
    specT <- sim_spesctrumlist[[s]][[m]][['Tann']]
    specP <- sim_spesctrumlist[[s]][[m]][['Pann']]
    integrT <- GetVarFromSpectra(specT,range(specT$freq)) 
    integrP <- GetVarFromSpectra(specP,range(specP$freq)) 
    
    sp <- (specP$spec/(integrP$var))/(specT$spec/(integrT$var))
    
    
    alphahigh=0.5;alphalow=0.7
    colorspec <- 'darkolivegreen'
    spectloess <- loess(sp~specT$freq, span=0.5)
    maskloes <- 1/spectloess$x < 3e+02
    lines(1/specT$freq[maskloes], (sp)[maskloes], col = adjustcolor(colorspec, alphahigh))
    lines(1/spectloess$x[maskloes], spectloess$fitted[maskloes],col= colorspec, lty = 1)
    lines(1/specT$freq[!maskloes], (sp)[!maskloes], col = adjustcolor(colorspec, alphalow))
    text(x=12000,y= 30,labels = paste0(s,', ',m),cex=cex.text*1)
    
  }
  
  dev.off()
}










#### extract only millennial from recs
# 
# for (m in c('WA','WAPLS','MAT')){
#   
#   for (s in sites){
#     
#     
#     #### Fit low freqs
#     v <- 'Tann'
#     x <- log(1/spectrumlist[[s]][[m]][[v]]$freq)
#     maskfit <- x > log(1000)
#     x<- x[maskfit]
#     y <- log(spectrumlist[[s]][[m]][[v]]$spec)
#     y <- y[maskfit]
#     #plot(exp(x),exp(yt),log='xy')
#     #fit temp
#     lm <-lm(y ~x)
#     colfit <- 'orangered3'
#     fitcoef <- summary(lm)$coefficients
#     steep <- fitcoef[2,1]
#     intercept <- fitcoef[1,1]
#     errofit <- fitcoef[2,2]
#     
#     steep_err_arr_millennial[s,'Tann','steep',m] <- steep
#     steep_err_arr_millennial[s,'Tann','err',m] <- errofit
#     
#     
#     v <- 'Pann'
#     x <- log(1/spectrumlist[[s]][[m]][[v]]$freq)
#     maskfit <- x > log(1000)
#     x<- x[maskfit]
#     y <- log(spectrumlist[[s]][[m]][[v]]$spec)
#     y <- y[maskfit]
#     #plot(exp(x),exp(yt),log='xy')
#     #fit temp
#     lm <-lm(y ~x)
#     colfit <- 'purple3'
#     fitcoef <- summary(lm)$coefficients
#     steep <- fitcoef[2,1]
#     intercept <- fitcoef[1,1]
#     errofit <- fitcoef[2,2]
#     steep_err_arr_millennial[s,'Pann','steep',m] <- steep
#     steep_err_arr_millennial[s,'Pann','err',m] <- errofit
#     
#     
#     
#   }
# }
# 
# for (m in c('WA','WAPLS','MAT')){
#   print(
#     steep_err_arr_millennial[,,'steep',m])
#   print(steep_err_arr[,,'steep',m])
# }


#steep_err_arr_all_ts_recs <- steep_err_arr[,,,c('WA','WAPLS','MAT')]
#saveRDS(steep_err_arr_all_ts_recs, file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/PSD_scalings_all_ts_recs.rds'))




#steep_err_arr[,,,c('WA','WAPLS','MAT')] <- steep_err_arr_millennial[,,,c('WA','WAPLS','MAT')]


saveRDS(steep_err_arr, file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/PSD_scalings_all_ts_recs_fit_fromISR95q.rds'))

for(s in sites){
 print(quantile(foss.meta[[s]]$ISR,probs = 0.95)) 
  
}
