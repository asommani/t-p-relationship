### Power Spectra of simulations


#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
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

#load(file= paste0(basedrive, "/sirius/datasets/Events/EVENTS.Rdata"))
#import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
# import functions
source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))

source(paste0(basedrive,'/sirius/src/functions/funs_T-P.R'))

source(paste0(basedrive,'/sirius/src/functions/plot_fun_for_reconstructions_thesis.R'))



nw = 2 #time-bandwidth parameter for multitaper
k = nw*2-1 # number of taper
res <- c(1,1000,2000,10)
names(res) <-  names(lclimatem_wfilt)
if (file.exists(
  file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/Simulations_Equidistant_and_Spectrum.Rdata'))){
  load(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/Simulations_Equidistant_and_Spectrum.Rdata'))
}else{
  
  sim_equilist <- list()
  sim_spesctrumlist <- list()
for (m in names(lclimatem_wfilt)){
  t <- as.numeric(dimnames(lclimatem_wfilt[[m]])[[3]])
  mask <- t > xlims[2] & t<xlims[1]
  for (s in sites){
      for (v in c('Tann','Pann')){
        
        var <- lclimatem_wfilt[[m]][s,v,mask,'allts']
        var <- zoo(var, order.by = t[mask])
        # remove the mean for comparison
        sim_equilist[[s]][[m]][[v]] <- MakeEquidistant(index(var), coredata(var)-mean(coredata(var)),dt = res[m]) #(coredata(var)-mean(coredata(var)))
        sim_spesctrumlist[[s]][[m]][[v]] <- SpecMTM(sim_equilist[[s]][[m]][[v]], plot=FALSE, main= paste0(v," corr., ",s,", Multitaper Spectal Estimate"), nw=nw, k=k)
      }
      #plot(  sim_spesctrumlist[[s]][[m]][['Tann']])
      #plot(  sim_spesctrumlist[[s]][[m]][['Pann']])
      #pp.changes.p.t <- scale(prc.anom(pp))/scale(tt)
      #pp.changes <- prc.anom(pp)
      #sim_spesctrumlist[[s]][[m]][['pp.changes.p.t']] <- SpecMTM(pp.changes.p.t, plot=FALSE, nw=nw, k=k)
      #sim_spesctrumlist[[s]][[m]][['pp.changes']] <- SpecMTM(pp.changes, plot=FALSE, nw=nw, k=k)
      #plot(  sim_spesctrumlist[[s]][[m]][['pp.changes.p.t']]) # same as TP_ratio
      #plot(  sim_spesctrumlist[[s]][[m]][['TP_ratio']])
      #plot(  sim_spesctrumlist[[s]][[m]][['pp.changes']]) # same as Pann
      #plot(  sim_spesctrumlist[[s]][[m]][['Pann']])
    } 
  }
  save(sim_equilist,sim_spesctrumlist, file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/Simulations_Equidistant_and_Spectrum.Rdata'))
}






cex.text <- 1.5
widthp = 9
razi = 0.6
shift <- list()
shift[['Tann']] <- 100
shift[['Pann']] <- 100000
spans <- c(0.01,0.3,0.3,0.01)
names(spans) <- names(lclimatem_wfilt)


widthp = 10
razi = 0.7
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/ALLPS_Simulations_nw=",nw,".pdf"), width = widthp, height = (widthp/razi))
par(mfrow=c(5,4),cex.axis=1.5, mar=c(2.5,2,0.1,0.1))
for (s in sites){
  for (m in names(lclimatem_wfilt)[c(1,4)]){
      y.exp.lim <- c(-2,7)
      
      plot(NULL,log="xy",xlim=c(1e+04,1e+1), ylim = 10^c(y.exp.lim),
           ylab='',xlab='', xaxt='n',yaxt='n')
      abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
      abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
      axis(2, outer = F, padj = 0.8, at =c(1e+02,1e+06))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
      axis(1, outer = F, padj = -0.3)
      axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
      mtext(side=1,'T [a]', line=1.2)
    
    text(x=40,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)
    for(v in c('Tann','Pann')){
        
        makePowerSpec(s,m,v,spectrumlist =  sim_spesctrumlist,integrate = F,colorspec = get_color(v), span = 0.01, loesuntil = 3e+02)
    }
    legend('bottomleft',legend = c('Tann','Pann'),lty=1,lwd=2,
           col=c('goldenrod4','#526d7d'), cex=cex.text*0.8,bty='n')
    # ratioplot
    plot(NULL,log="xy",xlim=c(1e+04,1e+1), ylim = 10^c(-7,-2),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
    abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
    axis(2, outer = F, padj = 0.8,at =c(1e-05,1e-03))
    axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
    axis(1, outer = F, padj = -0.3)
    axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
    mtext(side=1,'T [a]', line=1.3,cex=0.9)
    specT <- sim_spesctrumlist[[s]][[m]][['Tann']]
    specP <- sim_spesctrumlist[[s]][[m]][['Pann']]
    
    alphahigh=0.5;alphalow=0.7
    colorspec <- 'darkolivegreen'
    spectloess <- loess(specT$spec/specP$spec~specT$freq, span=0.01)
    maskloes <- 1/spectloess$x < 3e+02
    lines(1/specT$freq[maskloes], (specT$spec/specP$spec)[maskloes], col = adjustcolor(colorspec, alphahigh))
    lines(1/spectloess$x[maskloes], spectloess$fitted[maskloes],col= colorspec, lty = 1)
    lines(1/specT$freq[!maskloes], (specT$spec/specP$spec)[!maskloes], col = adjustcolor(colorspec, alphalow))
    text(x=40,y= 15^-2,labels = paste0(s,', ',m),cex=cex.text*1)
    legend('bottomleft',legend = c('PSD(Tann)/PSD(Pann)'),lty=1,lwd=2,
           col=c('darkolivegreen'), cex=cex.text*0.8,bty='n')
    
  }
}

dev.off()




cex.text <- 1.5
widthp = 9
razi = 0.6
shift <- list()
shift[['Tann']] <- 100
shift[['Pann']] <- 100000
spans <- c(0.01,0.3,0.3,0.01)
names(spans) <- names(lclimatem_wfilt)


widthp = 10
razi = 2
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/ALLPS_Simulations_without_Ratio_nw=",nw,".pdf"), width = widthp, height = (widthp/razi))
par(mfrow=c(2,5),cex.axis=1.5, mar=c(0.1,0.1,0,0),oma=c(2.5,2,0.2,0.2))
for (m in names(lclimatem_wfilt)[c(1,4)]){
    for (s in sites){
      
    y.exp.lim <- c(-3,8)
    
    plot(NULL,log="xy",xlim=c(1e+04,1e+1), ylim = 10^c(y.exp.lim),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
    abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
    if (s=='SHL'){
    axis(2, outer = F, padj = 0.8, at =c(1e+02,1e+06))
    axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
    }
    if (m =='FAM'){
    axis(1, outer = F, padj = -0.3,at =c(10000,1000,100))
    axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
    mtext(side=1,'T [a]', line=1.2)
    }
    text(x=40,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)
    for(v in c('Tann','Pann')){
      
      makePowerSpec(s,m,v,spectrumlist =  sim_spesctrumlist,integrate = F,colorspec = get_color(v), span = 0.01, loesuntil = 3e+02)
    }
    legend('bottomleft',legend = c('Tann','Pann'),lty=1,lwd=2,
           col=c('goldenrod4','#526d7d'), cex=cex.text*0.8,bty='n')
    
  }
}

dev.off()








widthp = 10
razi = 4

for (m in names(lclimatem_wfilt)[c(1,4)]){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/ALLPS_Simulations_without_Ratio_",m,".pdf"), width = widthp, height = (widthp/razi))
  par(mfrow=c(1,5),cex.axis=1.5, mar=c(0.1,0.1,0,0),oma=c(2.5,2,0.2,0.2))
  for (s in sites){
    
    y.exp.lim <- c(-5,8)
    
    plot(NULL,log="xy",xlim=c(1e+04,1e+1), ylim = 10^c(y.exp.lim),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
    abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
    if (s=='SHL'){
      axis(2, outer = F, padj = 0.8, at =c(1e-3,1e+02,1e+07))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
    }
    #if (m =='FAM'){
      axis(1, outer = F, padj = -0.3,at =c(10000,1000,100))
      axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
      mtext(side=1,'T [a]', line=1.2, cex=0.8, adj=0.53)
      #}
    text(x=40,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)
    for(v in c('Tann','Pann')){
      
      makePowerSpec(s,m,v,spectrumlist =  sim_spesctrumlist,integrate = F,colorspec = get_color(v), span = 0.01, loesuntil = 3e+02)
    }
    legend('bottomleft',legend = c('Tann','Pann'),lty=1,lwd=2,
           col=c('goldenrod4','#526d7d'), cex=cex.text*0.8,bty='n')
    
  }
  
  
  
  
  dev.off()
  
  }





cex.text <- 1.5

widthp = 10
razi = 2.5
for (m in names(lclimatem_wfilt)[c(1,4)]){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/ALLPS_Simulations_ratio_and_model",m,".pdf"), width = widthp, height = (widthp/razi))
  par(mfrow=c(2,5),cex.axis=1.5, mar=c(0.1,0.1,0,0),oma=c(2.5,2,0.2,0.2))
  
  for (s in sites){
    
    y.exp.lim <- c(-3,8)
    
    plot(NULL,log="xy",xlim=c(1e+04,1e+1), ylim = 10^c(y.exp.lim),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
    abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
    if (s=='SHL'){
      axis(2, outer = F, padj = 0.8, at =c(1e-03,1e+02,1e+07))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
      legend('bottomleft',legend = c('Tann','Pann'),lty=1,lwd=2,
             col=c('goldenrod4','#526d7d'), cex=cex.text*0.8,bty='n')
    }
    # if (m =='FAM'){
    #   axis(1, outer = F, padj = -0.3,at =c(10000,1000,100))
    #   axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
    #   mtext(side=1,'T [a]', line=1.2)
    # }
    text(x=40,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)
    for(v in c('Tann','Pann')){
      
      makePowerSpec(s,m,v,spectrumlist =  sim_spesctrumlist,integrate = F,colorspec = get_color(v), span = 0.01, loesuntil = 3e+02)
    }

    
  }
  
  for (s in sites){
  # ratioplot
  plot(NULL,log="xy",xlim=c(1e+04,1e+1), ylim = 10^c(-2,2),
       ylab='',xlab='', xaxt='n',yaxt='n')
  abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
  abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
  if (s=='SHL'){
  axis(2, outer = F, padj = 0.8,at =c(1e-1,1,1e+1))
  axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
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
  text(x=1500,y= 80,labels = paste0(s,', ',m),cex=cex.text*1)

}

dev.off()
}







