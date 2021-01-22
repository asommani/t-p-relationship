### Do Power spectra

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
options(warn=-1)

#load(file= paste0(basedrive, "/sirius/datasets/Events/EVENTS.Rdata"))
#import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
# import functions
source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))
source(paste0(basedrive,'/sirius/src/functions/plot_fun_for_reconstructions_thesis.R'))
# sites
# fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
# fcoord <- foss.meta[[s]]$coord
# mp <- modern.poll.db[[s]]
# mc <- modern.clim.db[[s]]
# dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=50)


#res = 30 # time resolution for making equidistant  # using mean ISR
nw = 2 #time-bandwidth parameter for multitaper
k = nw*2-1 # number of taper


if (file.exists(
  file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/Equidistant_and_Spectrum_nw=',nw,'.Rdata'))){
  load(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/Equidistant_and_Spectrum_nw=',nw,'.Rdata'))
}else{
equilist <- list()
spectrumlist <- list()
for (s in sites){
  res <- round(mean(foss.meta[[s]][['ISR']]))
  
  #res <- round(mean(foss.meta[[s]][['ISR']])/8)
  #res <- round(quantile(foss.meta[[s]]$ISR,probs = 0.95))
  print(res)
  for (m in names(all_recons[[s]])){
    for (v in names(all_recons[[s]][[m]])){
      
  if (v == 'MI'){
  MI_uncor <- all_recons[[s]][[m]][[v]][['rec']]['pred',]
  MI_corr <- MI_corrections[[s]][[m]][[v]][['rec']]['pred',]
  MI_uncor <- zoo(MI_uncor, order.by = as.numeric(names(MI_uncor)))
  MI_corr <- zoo(MI_corr, order.by = as.numeric(names(MI_corr)))
  equilist[[s]][[m]][[v]][['cor']] <- MakeEquidistant(index(MI_corr), coredata(MI_corr)-mean(coredata(MI_corr)),dt = res)
  equilist[[s]][[m]][[v]][['unc']] <- MakeEquidistant(index(MI_uncor), coredata(MI_uncor)-mean(coredata(MI_uncor)),dt = res)
  spectrumlist[[s]][[m]][[v]][['cor']] <- SpecMTM(equilist[[s]][[m]][[v]][['cor']], plot=FALSE, main= paste0("MI corr., ",s,", Multitaper Spectal Estimate"), nw=nw, k=k)
  spectrumlist[[s]][[m]][[v]][['unc']] <- SpecMTM(equilist[[s]][[m]][[v]][['unc']], plot=FALSE, main= paste0("MI corr., ",s,", Multitaper Spectal Estimate"), nw=nw, k=k)
    } else {
      var <- all_recons[[s]][[m]][[v]][['rec']]['pred',]
      var <- zoo(var, order.by = as.numeric(names(var)))
      # remove the mean for comparison
      equilist[[s]][[m]][[v]] <- MakeEquidistant(index(var), coredata(var)-mean(coredata(var)),dt = res) #(coredata(var)-mean(coredata(var)))
      spectrumlist[[s]][[m]][[v]] <- SpecMTM(equilist[[s]][[m]][[v]], plot=FALSE, main= paste0(v," corr., ",s,", Multitaper Spectal Estimate"), nw=nw, k=k)
    }
  }
  } 
}
rm(MI_uncor,MI_corr,var)
save(equilist,spectrumlist, file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/Equidistant_and_Spectrum_nw=',nw,'_at_res_meanISR.Rdata'))

#save(equilist,spectrumlist, file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/Equidistant_and_Spectrum_nw=',nw,'_at_res_95quant.Rdata'))
#save(equilist,spectrumlist, file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/Equidistant_and_Spectrum_nw=',nw,'.Rdata'))
}


#### Prepare PC1 and 2
list_pc1 <- list()
list_pc2 <- list()
list_pca <- list()
list_explvar<-list()
for (s in sites){
  fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
  ft <- as.numeric(rownames(fp))
  pca <- prcomp(x = Anscombe(fp), scale = F) # base 
  #pca <- prcomp(x =fp, scale = F) # base 
  #no need for scaling: same units
  # square rooting has no effect in the pollen spectrum, 
  # while it has a lot of effect for the explained variance
  # with squared rooted pollen 
  # plot the percentage of explained variance
  # that is: apply(pca[["x"]], 2, var)*100/sum(apply(pca[["x"]], 2, var))
  PC1 <- pca[["x"]][,1]
  PC2 <- pca[["x"]][,2]
  list_pc2[[s]] <- zoo(PC2, order.by = as.numeric(names(PC2)))
  list_pc1[[s]] <- zoo(PC1, order.by = as.numeric(names(PC1)))
  eigs <- pca$sdev^2
  list_explvar[[s]] <- eigs*100/sum(eigs)
  names(list_explvar[[s]]) <- paste0('PC',c(1:length(eigs)))
  list_pca[[s]] <- pca
}
rm(PC1,PC2,eigs,pca)
#https://stats.stackexchange.com/questions/254592/calculating-pca-variance-explained/254598 
# do not standardize it!!!
spectrumlistPC1 <- list()
spectrumlistPC2 <- list()
for (s in sites){
  PC1<- list_pc1[[s]]
  eqPC1 <- MakeEquidistant(index(PC1),coredata(PC1)-mean(coredata(PC1)),dt = res) #coredata(PC1)-mean(coredata(PC1))
  spectrum1 <- SpecMTM(eqPC1, plot=FALSE, main= paste0("PC1, ",s,", Multitaper Spectal Estimate"), nw=nw, k=k)
  spectrumlistPC1[[s]] <- spectrum1
  
  PC2<- list_pc2[[s]]
  eqPC2 <- MakeEquidistant(index(PC2), coredata(PC2)-mean(coredata(PC2)),dt = res)
  spectrum2 <- SpecMTM(eqPC2, plot=FALSE, main= paste0("PC2, ",s,", Multitaper Spectal Estimate"), nw=nw, k=k)
  spectrumlistPC2[[s]] <- spectrum2
}
rm(eqPC1,eqPC2,PC1,PC2)

############

### plot  all power spectra

cex.text <- 1.5
widthp = 9
razi = 1.414
shift <- list()
shift[['Tann']] <- 100
shift[['Pann']] <- 100000

pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/ALLPS_nw=",nw,".pdf"), width = widthp, height = (widthp*razi))
par(mfrow=c(5,3),cex.axis=1.5, mar=c(0.1,0.1,0,0),oma=c(2.5,2,0.2,0.2))
for (s in sites){
for (m in c('WA','WAPLS','MAT')){
if(1){

y.exp.lim <- c(-9,8)

plot(NULL,log="xy",xlim=c(1e+04,10), ylim = 10^c(y.exp.lim),
     ylab='',xlab='', xaxt='n',yaxt='n')
abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
abline(v= lgrid(exp.from = 1, exp.to = +4), col='gray92',lty=1)
if (m =='WA'){
axis(2, outer = F, padj = 0.8, at = c(1e-07,1e-01,1e+06))
axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
}
if (s =='LIT'){
axis(1, outer = F, padj = -0.3, at = c(10000,1000,100))
axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
mtext(side=1,'T [a]', line=1.2)
}
}
text(x=40,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)
for(v in c('MI','Tann','Pann')){
if (v=='MI'){
  makePowerSpec(s,m,v,spectrumlist,integrate = F,colorspec = get_color(v),colorspec_cor  = get_color(v, is.correction = T))
} else {

  makePowerSpec(s,m,v,spectrumlist,integrate = T,shift = shift[[v]],colorspec = get_color(v))
}
}
legend('bottomleft',legend = c('MI','MI corr','Tann','Pann'),lty=1,lwd=2,
       col=c('deepskyblue4','#f77c23','goldenrod4','#526d7d'), cex=cex.text*0.8,bty='n')
}
}
dev.off()



### plot  all power spectra with all vars

cex.text <- 1.5
widthp = 9
razi = 1.414
shift <- list()
shift[['Tann']] <- 2000; shift[['Tmam']] <-20; shift[['Tdjf']]<-20
shift[['Pann']] <- 2000*1000*1000; shift[['Pjja']] <-2000*1000; shift[['Pdjf']]<-2000*1000; shift[['Pson']]<-2000*1000

pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/ALLPS_all_vars_nw=",nw,".pdf"), width = widthp, height = (widthp*razi))
par(mfrow=c(5,3),cex.axis=1.5, mar=c(0.1,0.1,0,0),oma=c(2.5,2,0.2,0.2))
for (s in sites){
  for (m in c('WA','WAPLS','MAT')){
    y.exp.lim <- c(-7,12)
    
    plot(NULL,log="xy",xlim=c(1e+04,10), ylim = 10^c(y.exp.lim),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +14), col='gray96',lty=1)
    abline(v= lgrid(exp.from = 1, exp.to = +4), col='gray92',lty=1)
    
    
    
    if (m =='WA'){
      axis(2, outer = F, padj = 0.8, at = c(1e+01,1e+09))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
    }
    if (s =='LIT'){
      axis(1, outer = F, padj = -0.3, at = c(10000,1000,100))
      axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
      mtext(side=1,'T [a]', line=1.2)
    }
    
    
    
    
    
    text(x=40,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)
    for(v in varstoreconstr_list[[s]]){
      if (v=='MI'){
        makePowerSpec(s,m,v,spectrumlist,integrate = F,colorspec = get_color(v),colorspec_cor  = get_color2(v, is.correction = T))
      } else {
        
        makePowerSpec(s,m,v,spectrumlist,integrate = T,shift = shift[[v]],colorspec = get_color2(v))
      }
    }
    clt <- rep(NA, length(varstoreconstr_list[[s]][-1]))
    for (t in c(1:length(varstoreconstr_list[[s]][-1]))){
      clt[t] <- get_color2(varstoreconstr_list[[s]][-1][t])
    }
    legend('bottomleft',legend = c('MI','MI corr',varstoreconstr_list[[s]][-1]),lty=1,lwd=2,
           col=c('deepskyblue4','#f77c23',clt), cex=cex.text*0.8,bty='n')
  }
}
dev.off()




widthp = 10
razi = 4

for (m in c('WA','WAPLS','MAT')){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/ALLPS_T_P_lines_",m,".pdf"), width = widthp, height = (widthp/razi))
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
    text(x=80,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)
    for(v in c('Tann','Pann')){
      
      makePowerSpec(s,m,v,spectrumlist =  spectrumlist,integrate = F,colorspec = get_color(v))
    }
    legend('bottomleft',legend = c('Tann','Pann'),lty=1,lwd=2,
           col=c('goldenrod4','#526d7d'), cex=cex.text*0.8,bty='n')
    
  }
  dev.off()
  
}




widthp = 10
razi = 2.5

for (m in c('WA','WAPLS','MAT')){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/ALLPS_T_P_and_ratio_",m,".pdf"), width = widthp, height = (widthp/razi))
  par(mfrow=c(2,5),cex.axis=1.5, mar=c(0.1,0.1,0,0),oma=c(2.5,2,0.2,0.2))
  for (s in sites){
    
    y.exp.lim <- c(-5,8)
    
    plot(NULL,log="xy",xlim=c(1e+04,1e+1), ylim = 10^c(y.exp.lim),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
    abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
    if (s=='SHL'){
      axis(2, outer = F, padj = 0.8, at =c(1e-3,1e+02,1e+07))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
      legend('bottomleft',legend = c('Tann','Pann'),lty=1,lwd=2,
             col=c('goldenrod4','#526d7d'), cex=cex.text*0.8,bty='n')
    }
    # #if (m =='FAM'){
    # axis(1, outer = F, padj = -0.3,at =c(10000,1000,100))
    # axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
    # mtext(side=1,'T [a]', line=1.2, cex=0.8, adj=0.53)
    # #}
    text(x=80,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)
    for(v in c('Tann','Pann')){
      
      makePowerSpec(s,m,v,spectrumlist =  spectrumlist,integrate = F,colorspec = get_color(v))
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
    text(x=1500,y= 80,labels = paste0(s,', ',m),cex=cex.text*1)

    
  }
  
  
  dev.off()
  
}













#################### MI ratio 
widthp = 10
cex.text <- 1.5
for (m in c('WA','WAPLS','MAT')){
   razi = 2.5
   pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/MI_and_ratio_",m,".pdf"), width = widthp, height = (widthp/razi))

 # razi = 2
#  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/MI_and_ratio2_",m,".pdf"), width = widthp, height = (widthp/razi))
  colisr <- adjustcolor('purple',0.5)
   par(mfrow=c(2,5),cex.axis=1.5, mar=c(0.1,0.1,0,0),oma=c(2.5,2,0.2,0.2))
  for (s in sites){
    
    y.exp.lim <- c(-7,3)
    
    plot(NULL,log="xy",xlim=c(1e+04,1e+1), ylim = 10^c(y.exp.lim),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
    abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
    abline(v= quantile(foss.meta[[s]]$ISR,probs = 0.95), col=colisr,lty=4)
    
    if (s=='SHL'){
      axis(2, outer = F, padj = 0.8, at =c(1e-3,1e+02,1e+07))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
      legend('bottomleft',legend = c('MI','MI correction'),lty=1,lwd=2,
             col=c('deepskyblue4','#d46311'), cex=cex.text*0.8,bty='n')
    }
    # #if (m =='FAM'){
    # axis(1, outer = F, padj = -0.3,at =c(10000,1000,100))
    # axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
    # mtext(side=1,'T [a]', line=1.2, cex=0.8, adj=0.53)
    # #}
    text(x=80,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)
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
    
    plot(NULL,log="xy",xlim=c(1e+04,1e+1), ylim = 10^c(-2,2.8),
         ylab='',xlab='', xaxt='n',yaxt='n')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray96',lty=1)
    abline(h= 1, col='gray85',lty=1)
    
    abline(v= lgrid(exp.from = 0, exp.to = +4), col='gray92',lty=1)
    abline(v= quantile(foss.meta[[s]]$ISR,probs = 0.95), col=colisr,lty=4)
    
    if (s=='SHL'){
      axis(2, outer = F, padj = 0.8,at =c(1e+0,1e+2), adj=0.5)
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
      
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
    text(x=1500,y= 500,labels = paste0(s,', ',m),cex=cex.text*1)
    
  }
  
  
  dev.off()
  
}









#### Power spectra divided by methods... 
# alphalow = 0.7
# cex.text <- 1.5
# widthp = 9
# razi = 0.6
# 
# widthp = 9
# razi = 1.5
# for (m in c('WA','WAPLS','MAT')){
# pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSec_",m,".pdf"), width = widthp, height = (widthp/razi))
# integrate <- F
# par(mfrow=c(2,3),cex.axis=1.5, mar=c(0,0,0.1,0.1),oma=c(3,2,0.1,0))
# for (s in sites){
#   
#   if (integrate==F){
#     y.exp.lim <- c(-9,8)
#   } else {y.exp.lim <- c(-7,4)}
#   plot(NULL,log="xy",xlim=c(1e+04,10), ylim = 10^c(y.exp.lim),
#        ylab='',xlab='', xaxt='n',yaxt='n')
#   abline(h= lgrid(exp.from = -9, exp.to = +08), col='gray95',lty=1)
#   abline(v= lgrid(exp.from = 1, exp.to = +4), col='gray95',lty=1)
#   if (s=='SHL'){
#     axis(2, outer = T, padj = 0.8, at=c(1e-5,1,1e5))
#     axis(2, outer = T, labels = F, at=lgrid(exp.from = -9, exp.to = +05),tck=-0.01)
#   }
#   if (s=='FAR'){
#     axis(2, outer = T, padj = 0.8, at=c(1e-5,1,1e5))
#     axis(2, outer = T, labels = F, at=lgrid(exp.from = -9, exp.to = +05),tck=-0.01)
#   }
#   if (s=='TUL'){
#     mtext(side=1,'T [a]', line=1.8,outer = F, adj = 0.5)
#     axis(1, outer = F, padj = -0.3, at =c(1000,100,10))
#     axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
#     
#   }
#   if (s %in% sites[4]){
#     axis(1, outer = T, padj = -0.3)
#     axis(1, outer = T, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
#     
#   }
#   if (s %in% sites[5]){
#     axis(1, outer = T, padj = -0.3, at=c(1000,100,10))
#     axis(1, outer = T, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
#     
#   }
#   
#   
#   text(x=40,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)
#   for(v in c('MI','Tann','Pann')){
#     if (v=='MI'){
#       makePowerSpec(s,m,v,spectrumlist,integrate = integrate,colorspec = get_color(v),colorspec_cor  = get_color(v, is.correction = T))
#     } else {makePowerSpec(s,m,v,spectrumlist,integrate = integrate,colorspec = get_color(v))
#     }
#   }
#   legend('bottomleft',legend = c('MI','MI corr','Tann','Pann'),lty=1,lwd=2,
#          col=c('deepskyblue4','#f77c23','goldenrod4','#526d7d'), cex=cex.text*0.8,bty='n')
# }
# mtext(side=1,'T [a]', line=1.2,outer = T, adj = 0.15)
# mtext(side=1,'T [a]', line=1.2,outer = T, adj = 0.5)
# dev.off()
# }



### Power plot integrating and shifting per models
span = 0.01
alphalow = 0.7
cex.text <- 1.5
cex.names  <- 2

widthp = 8
razi = 1.5
alphahigh<-0.5

shift[['Tann']] <- 100
shift[['Pann']] <- 100000

for (m in c('WA','WAPLS','MAT')){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/PSec_integrated_and_shifted",m,".pdf"), width = widthp, height = (widthp/razi))
  par(mfrow=c(2,3),cex.axis=1.5, mar=c(0,0,0,0),oma=c(3,2,0.2,0.2))
  for (s in sites){
    y.exp.lim =c(-7,8)
    plot(NULL,log="xy",xlim=c(1e+04,10), ylim = 10^c(y.exp.lim),
         ylab='',xlab='', xaxt='n',yaxt='n',main='')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray95',lty=1)
    abline(v= lgrid(exp.from = 1, exp.to = +4), col='gray95',lty=1)


    
    for(v in c('MI','Tann','Pann')){
      if (v=='MI'){
        makePowerSpec(s,m,v,spectrumlist,integrate = F,colorspec = get_color(v),colorspec_cor  = get_color(v, is.correction = T))
      } else {
        
        makePowerSpec(s,m,v,spectrumlist,integrate = T,shift = shift[[v]],colorspec = get_color(v))
      }
    }
    if (s=='SHL'){
      axis(2, outer = F, padj = 0.8, at=c(1e+01,1e+07))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
    }
    if (s=='FAR'){
      axis(2, outer = F, padj = 0.8, at=c(1e+01,1e+07))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
    }
    if (s=='TUL'){
      mtext(side=1,'T [a]', line=1.8,outer = F, adj = 0.5)
      axis(1, outer = F, padj = -0.3, at =c(1000,100,10))
      axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
      
    }
    if (s %in% sites[4]){
      axis(1, outer = T, padj = -0.3)
      axis(1, outer = T, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
      
    }
    if (s %in% sites[5]){
      axis(1, outer = T, padj = -0.3, at=c(1000,100,10))
      axis(1, outer = T, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
      
    }
    
    text(x=40,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)

    legend('bottomleft',legend = c('MI','MI corr','Tann','Pann'),lty=1,lwd=2,
           col=c('deepskyblue4','#f77c23','goldenrod4','#526d7d'), cex=cex.text*0.8,bty='n')
  }
  mtext(side=1,'T [a]', line=1.2,outer = T, adj = 0.15)
  mtext(side=1,'T [a]', line=1.2,outer = T, adj = 0.5)
  dev.off()
}







### Power plot integrating and shifting per models by row
span = 0.01
alphalow = 0.7
cex.text <- 1.5
cex.names  <- 2

widthp = 10
razi = 3.5
alphahigh<-0.5

shift[['Tann']] <- 100
shift[['Pann']] <- 100000

for (m in c('WA','WAPLS','MAT')){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSD/PSec_integrated_and_shifted_by_row",m,".pdf"), width = widthp, height = (widthp/razi))
  par(mfrow=c(1,5),cex.axis=1.5, mar=c(0,0,0,0),oma=c(3,2,0.2,0.2))
  for (s in sites){
    y.exp.lim =c(-7,8)
    plot(NULL,log="xy",xlim=c(1e+04,10), ylim = 10^c(y.exp.lim),
         ylab='',xlab='', xaxt='n',yaxt='n',main='')
    abline(h= lgrid(exp.from = -9, exp.to = +12), col='gray95',lty=1)
    abline(v= lgrid(exp.from = 1, exp.to = +4), col='gray95',lty=1)
    
    
    
    for(v in c('MI','Tann','Pann')){
      if (v=='MI'){
        makePowerSpec(s,m,v,spectrumlist,integrate = F,colorspec = get_color(v),colorspec_cor  = get_color(v, is.correction = T))
      } else {
        
        makePowerSpec(s,m,v,spectrumlist,integrate = T,shift = shift[[v]],colorspec = get_color(v))
      }
    }
    if (s=='SHL'){
      axis(2, outer = F, padj = 0.8, at=c(1e+01,1e+07))
      axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
    }
    # if (s=='FAR'){
    #   axis(2, outer = F, padj = 0.8, at=c(1e+01,1e+07))
    #   axis(2, outer = F, labels = F, at=lgrid(exp.from = -9, exp.to = +9),tck=-0.01)
    # }
    # if (s=='TUL'){
    #   mtext(side=1,'T [a]', line=1.8,outer = F, adj = 0.5)
    #   axis(1, outer = F, padj = -0.3, at =c(1000,100,10))
    #   axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
    #   
    # }
    # if (s %in% sites[4]){
    #   axis(1, outer = T, padj = -0.3)
    #   axis(1, outer = T, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
    #   
    # }
    # if (s %in% sites[5]){
      axis(1, outer = T, padj = -0.3, at=c(1000,100,10))
      axis(1, outer = T, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
      mtext(side=1,'T [a]', line=1.2)
      
    # }
    
    text(x=40,y= 9^(y.exp.lim[2]),labels = paste0(s,', ',m),cex=cex.text*1)
    if (s=='SHL'){
    legend('bottomleft',legend = c('MI','MI corr','Tann','Pann'),lty=1,lwd=2,
           col=c('deepskyblue4','#f77c23','goldenrod4','#526d7d'), cex=cex.text*0.8,bty='n')
    }
  }
    dev.off()
}


































# 
# 
# plot(NULL,log="xy",xlim=c(1e+04,10), ylim = 10^c(y.exp.lim),
#      ylab='',xlab='', xaxt='n',yaxt='n')
# #abline(h= lgrid(exp.from = -9, exp.to = +08), col='gray95',lty=1)
# abline(v= lgrid(exp.from = 1, exp.to = +4), col='gray95',lty=1)
# 
# for(v in c('MI','Tann','Pann')){
#   if (v=='MI'){
#     
#     makePowerSpec(s,m,v,spectrumlist,integrate = F,colorspec = get_color(v),
#                   colorspec_cor  = get_color(v, is.correction = T)
#                   , alphahigh = alphahigh, loesuntil = 1e+03)
#   } else if (v=='Tann'){
#     makePowerSpec(s,m,v,spectrumlist,integrate = T,colorspec = get_color(v),
#                   shift  =  100000, alphahigh = alphahigh, loesuntil = 1e+03)
#   } else if (v=='Pann'){
#     makePowerSpec(s,m,v,spectrumlist,integrate = T,colorspec = get_color(v),
#                   shift  =  100000000, alphahigh = alphahigh, loesuntil = 1e+03)
#   }
# }
# 


####################################
#all together
span = 0.01
alphalow = 0.7
cex.legend<-2
cex.text <- 1.5
cex.names  <- 2
widthp = 10
razi = 1.414
alphahigh<-0.5
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/PSec_integrated_and_shifted_alltogether.pdf"), width = widthp, height = (widthp*razi))
par(mfcol=c(5,3),cex.axis=2, mar=c(0,0,0.1,0.1),oma=c(3.9,2,1.8,0))
for (m in c('WA','WAPLS','MAT')){
  for (s in sites){
    y.exp.lim <- c(-9,15)
    plot(NULL,log="xy",xlim=c(1e+04,10), ylim = 10^c(y.exp.lim),
         ylab='',xlab='', xaxt='n',yaxt='n')
    #abline(h= lgrid(exp.from = -9, exp.to = +08), col='gray95',lty=1)
    abline(v= lgrid(exp.from = 1, exp.to = +4), col='gray95',lty=1)
    
    for(v in c('MI','Tann','Pann')){
      if (v=='MI'){
        
        makePowerSpec(s,m,v,spectrumlist,integrate = F,colorspec = get_color(v),
                      colorspec_cor  = get_color(v, is.correction = T)
                      , increment_cor = 10000, alphahigh = alphahigh, loesuntil = 1e+02)
      } else if (v=='Tann'){
        makePowerSpec(s,m,v,spectrumlist,integrate = F,colorspec = get_color(v),
                      increment = 10000000, alphahigh = alphahigh, loesuntil = 1e+02)
      } else if (v=='Pann'){
        makePowerSpec(s,m,v,spectrumlist,integrate = F,colorspec = get_color(v),
                      increment = 100000000, alphahigh = alphahigh, loesuntil = 1e+02)
      }
    }
    if (m=='WA'){
      mtext(s,side=2, cex = cex.text)
    }
    if (s=='SHL'){
      mtext(m,side=3, cex = cex.text)
    }
    if (s=='LIT'){
      mtext(side=1,'T [a]', line=2.5,outer = F, adj = 0.5,cex = cex.text)
      axis(1, outer = F, padj = 0, at =c(1000,100,10))
      axis(1, outer = F, labels = F, at=lgrid(exp.from = 1, exp.to = +4),tck=-0.018)
    }
    #text(x=40,y= 9^(y.exp.lim[2]),labels = s,cex=cex.names)
    legend('bottomleft',legend = rev(c('MI','MI cor.','Tann','Pann')),lty=1,lwd=2,
           col=rev(c('deepskyblue4','#f77c23','goldenrod4','#526d7d')),bty='n',cex=1.2)
   } # s in sites
} # m in models

dev.off()

########














############ AP PC plots  
widthp <- 8
#razi <- 1.7
#pdf(paste0(basedrive,"/sirius/plots/plot_thesis/AP_and_PC1.pdf"), width = widthp, height = (widthp/razi))
razi <- 2
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/AP_and_PC1_longer.pdf"), width = widthp, height = (widthp/razi))
cexi=1.8
par(mfcol=c(3,5), cex.axis=1.5,oma = c(0,3.5,2,0.5))
for (s in sites){
  zooPC1 <- list_pc1[[s]]
  zooPC2 <- list_pc2[[s]]
  
  AP <- AP_list[[s]]
  AP<-  AP[as.numeric(names(AP_list[[s]])) %in% index(zooPC1)]
  explvar <- list_explvar[[s]]
  pcaplot <- add_NA_per_ISR(x=as.numeric(names(zooPC1)),y=as.vector(zooPC1))
  applot <- add_NA_per_ISR(x=as.numeric(names(AP)) ,y=AP)
  pcaplot2 <- add_NA_per_ISR(x=as.numeric(names(zooPC2)),y=as.vector(zooPC2))
  
  #main = paste0(s," PC1")
par(mar=c(0,0,0,0))
plot(applot$x*0.001,applot$y,"l", xlim=xlims*0.001,ylim = range(AP_list), xaxt='n', yaxt='n', xlab = "", ylab = "", col='darkolivegreen4')
abline(h=mean(applot$y,na.rm = T),col=adjustcolor('darkolivegreen4',1),lty=2)
add_arrows(xlims, applot)
grid()
#axis(1, outer = F, padj = 0)
if (s ==sites[[1]]){
axis(2, outer = F, padj = 0.4)
}
par(mar=c(3,0,0,0))
#ylimpc <- range(range(list_pc1),range(list_pc2))
plot(pcaplot$x*0.001,pcaplot$y,"l", xlim=xlims*0.001,ylim = range(list_pc1), xaxt='n', yaxt='n', xlab = "", ylab = "",col='dodgerblue4')
#lines(pcaplot2$x*0.001,pcaplot2$y,col=adjustcolor('darkred',0.7))
abline(h=mean(pcaplot$y,na.rm = T),col=adjustcolor('dodgerblue4',0.5),lty=2) #is zero
grid()
add_arrows(xlims, pcaplot) #same
axis(1, outer = F, padj = 0)
mtext('ka BP',side=1, outer=F,padj=2.4)
if (s ==sites[[1]]){
  axis(2, outer = F, padj = 0.4)
}
par(mar=c(2,0,0,0)) 
bar <- barplot(list_explvar[[s]][1:10], ylim = c(0,range(list_explvar)[2]),yaxt='n',col='darksalmon', ylab = '')
grid()
if (s ==sites[[1]]){
axis(2, outer = F, padj = 0.5)
}
}
for (i in 1:5){
  mtext(sites[[i]], side = 3, outer = TRUE, line = 0.5, adj=c(0.1,0.3,0.5,0.7,0.9)[i], cex=1.2)
}
mtext('AP %', side = 2, outer = T, line = 2, adj = 0.9,cx=cexi)
mtext('PC1', side = 2, outer = T, line = 2, adj = 0.55,cx=cexi)
mtext('Expl. var.', side = 2, outer = T, line = 2, adj = 0.15,cx=cexi)
dev.off()




#### Only AP
widthp <- 8
razi <- 3.5
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/AP_only.pdf"), width = widthp, height = (widthp/razi))
cexi=1.8
par(mfcol=c(1,5), cex.axis=1.5,oma = c(0,3.5,2,0.5))
for (s in sites){
  AP <- AP_list[[s]]
  ft <- as.numeric(row.names(time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)))
  AP<-  AP[as.numeric(names(AP_list[[s]])) %in% ft]
  applot <- add_NA_per_ISR(x=as.numeric(names(AP)) ,y=AP)

  #main = paste0(s," PC1")
  par(mar=c(3,0,0,0))
  plot(applot$x*0.001,applot$y,"l", xlim=xlims*0.001,ylim = range(AP_list), xaxt='n', yaxt='n', xlab = "", ylab = "", col='darkolivegreen4')
  abline(h=mean(applot$y,na.rm = T),col=adjustcolor('darkolivegreen4',1),lty=2)
  add_arrows(xlims, applot)
  grid()
  #axis(1, outer = F, padj = 0)
  if (s ==sites[[1]]){
    axis(2, outer = F, padj = 0.4)
  }
  axis(1, outer = F, padj = 0)
  mtext('ka BP',side=1, outer=F,padj=2.4)
  }
for (i in 1:5){
  mtext(sites[[i]], side = 3, outer = TRUE, line = 0.5, adj=c(0.1,0.3,0.5,0.7,0.9)[i], cex=1.2)
}
mtext('AP %', side = 2, outer = T, line = 2, adj = 0.8,cx=cexi)


dev.off()



for (s in sites){
 print(foss.meta[[s]]$coord) 
  
}


for (s in sites){
  print(Hill.N2.core(foss.poll[[s]])[3])
  #print(sum(colSums(foss.poll[[s]])>1) )
}


for (s in sites){
  #AP <- AP_list[[s]]
  ft <- as.numeric(row.names(time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)))
  print(s)
  relev_cond <- 0.1*length(ft)
  print(length(ft))
  fp <- foss.poll[[s]]
  print(dim(fp)[2])
  print(sum(colSums(fp)>relev_cond))
  # AP<-  AP[as.numeric(names(AP_list[[s]])) %in% ft]
  # print(mean(AP))
  #print(sum(colSums(foss.poll[[s]])>1) )
}

for(s in sites){
  print(s)
  print(range(as.numeric(row.names(time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy))))*0.001)
   # mask <- as.numeric(row.names(foss.poll[[s]])) %in% as.numeric(row.names(time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)))
   # print(mean(foss.meta[[s]]$ISR[mask],na.rm=T))
   # 
   # print(mean(foss.meta[[s]]$ISR))
}

for (s in sites){
print(dim(modern.poll.db[[s]]))
}


for (s in sites){
# print(summary(modern.clim.db[[s]]$Pann)[c(2,3,5)]) 
  hn2 <- Hill.N2(t(modern.poll.db[[s]]))
  print(summary(hn2)[c(2,3,5)]) 
  
}



