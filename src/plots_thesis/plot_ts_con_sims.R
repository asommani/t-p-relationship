## Plot timeseries of simulations (with reconstructions)
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.

basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
source(paste0(basedrive,'/sirius/src/functions/plot_fun_for_reconstructions_thesis.R'))
load(file=paste0(basedrive,'/sirius/data/Processed_data/ranges/anal_qualities_in_the_sites.Rdata'))

lclimate_models<-readRDS( file= paste0(basedrive,'/sirius/data/Processed_data/Clim_models/lclimate_models.rds'))

vartoplot <- c('Tann','Pann')
gbfilters =  c('allts','<1000','<2000','>100','>500','>1000','>2000','>5000','>10000','100-1000',
               '500-1000','1000-10000','2000-10000','3000-10000','5000-10000',
               '7000-10000','10000-500000')
################
## limits plots
ylims_cl_mos <- function(s,v,flt='>100',lclimatem_wfilt){
  ylims_cl_mos <- array(dim=c(4,2),dimnames = list(names(lclimatem_wfilt),c('ymin','ymax')))

    for (c in names(lclimatem_wfilt)){
        ylims_cl_mos[c,] <- range(lclimatem_wfilt[[c]][s,v,,flt])
      }
    
  
  return(range(ylims_cl_mos))
}
ylims_cl_mos(s,v,flt='>100',lclimatem_wfilt=lclimatem_wfilt)
######
# Do filters of the models ts!

low_filters <- c(100,500,1000,2000,3000,5000,7000,10000)
high_filters <- c(rep(1000,2),rep(10000,5),500000)

if (file.exists(file= paste0(basedrive,'/sirius/data/Processed_data/Clim_models/lclimatem_wfilt.rds'))){
  lclimatem_wfilt<- readRDS(file= paste0(basedrive,'/sirius/data/Processed_data/Clim_models/lclimatem_wfilt.rds'))
} else {
lclimatem_wfilt <-list()
for(m in names(lclimate_models)){
    lclimatem_wfilt[[m]] <- array(dim = c(dim(lclimate_models[[m]][['mod']]),length(gbfilters)),
                                  dimnames = list(dimnames(lclimate_models[[m]][['mod']])[[1]],
                                                  dimnames(lclimate_models[[m]][['mod']])[[2]],
                                                  dimnames(lclimate_models[[m]][['mod']])[[3]],
                                                  gbfilters))
    
    print(m)
    for(v in vartoplot){
    print(v)
    for (s in sites){
    print(s)
    lclimatem_wfilt[[m]][s,v,,]<- filter_ts(lclimate_models[[m]][['mod']][s,v,],
                                            lclimate_models[[m]][['t']])
    }
    }
}
for (c in names(lclimatem_wfilt)){
  dimnames(lclimatem_wfilt[[c]])[[3]] <- lclimate_models[[c]][['t']]
}
saveRDS(lclimatem_wfilt, file= paste0(basedrive,'/sirius/data/Processed_data/Clim_models/lclimatem_wfilt.rds'))
}




# 
# colclimods <- c("#E69F00", "#009E73", "#D55E00", "#CC79A7")
# 
# colclimods <- c("#CC3333", "#FF33FF", "#66FFFF", "#66FF33")
# #(T are ~ #CC9966, P ~ #6699CC









### Tann Pann Plots
do_event_onsets <-do_event_onsets[1:20]
widthp <- 7
razi <- 1.414
cexi <- 1.5
saveplot <- T
m  <- 'WAPLS'
s<-'SHL'
v<-'Tann'
cex.anal<-0.7
cmods <- names(lclimatem_wfilt)
colclimods <- c("#CC79A7", "#009E73",'blue2',"#D55E00" )
for (m in c('WA','WAPLS','MAT')){
  if(saveplot){
    pdf(paste0(basedrive,"/sirius/plots/plot_thesis/Tann_Pann_with_Sims_",m,".pdf"), width = widthp, height = (widthp*razi))
  }
  leftmar <- 4
  bottomar <- 0
  par(mfrow=c(length(sites),length(vartoplot)),mar = c(bottomar,leftmar,0,0),cex.axis=cexi, oma = c(3,0,0.3,2))
  for (s in sites){
    #### do plots
    for (v in vartoplot){
      reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))
      
      ylims <- range(simpleylim(s,m,v,foss.meta,reconstructions_with_errors),ylims_cl_mos(s,v,flt='>100',lclimatem_wfilt=lclimatem_wfilt))
      if (s == 'LIT'& v=='Tann'){
      ylims[1]<- -20 #space for legend
      }
      ft<- as.numeric(dimnames(lfiltar[[s]])[[3]])*0.001
      plot_recons_with_error(s=s,v=v,m=m, do_events = do_event_onsets, text=paste0(s,', ',v), 
                             reconstructions_with_errors = reconstructions_with_errors, foss.meta = foss.meta,
                             shifttext=4,cexi=cexi,ylims=ylims, xlims = xlims, colsdbar=T, thiscol = adjustcolor('black',0.5), addsd = F,add=F)
      if (v== 'Tann')
      { 
        abline(h=seq(-30,30,by=2.5),col='gray90',lty=2)
      } else {
        abline(h=seq(0,3000,by=250),col='gray90',lty=2)
        
      }
      rmisr <- add_NA_per_ISR(x=ft, y = lfiltar[[s]][m,v,,'>1000'], ISR_threshold = 0.8)
      lines(rmisr$x,rmisr$y, col=adjustcolor('black',1))
      add_arrows_gen(xlims,mean(lfiltar[[s]][m,v,,'>1000']),sd(lfiltar[[s]][m,v,,'>1000']),
                     col='black')
      addQanalogue(anal_qualities_in_the_sites, s, m, ypos = ylims[1],cex = cex.anal)
      ## add simulations
      for (c in rev(names(lclimatem_wfilt))){
        i <- which(names(lclimatem_wfilt)==c)
        t <- as.numeric(dimnames(lclimatem_wfilt[[c]])[[3]])*0.001
        maskct <- (t < xlims[1]*0.001 & t> xlims[2]*0.001)
        t <- t[maskct]
        if (c %in% c('MIS','FAM')){
          lines( t,rev(lclimatem_wfilt[[c]][s,v,,'>100'])[maskct],col=adjustcolor(col=colclimods[i],0.3))
          lines( t,lclimatem_wfilt[[c]][s,v,,'allts'][maskct],col=adjustcolor(col=colclimods[i],0.05))
        } 
        ts <- rev(lclimatem_wfilt[[c]][s,v,,'>1000'])[maskct]
        lines( t,ts,col=adjustcolor(col=colclimods[i],1))
        add_arrows_gen(xlims,mean(ts),sd(ts),
                       col=colclimods[i], xshift=i)
        abline(h=mean(ts),col=colclimods[i],lty=5)


  }
    
      
      
      if (v == 'MI'){  ylabel <- ''
      } else if (v %in% Ts) { ylabel <- paste0('[°C]')
      } else{ ylabel <- paste0('[mm]')
      }

      if (s %in% c('SHL','TUL','LIT')){   
        axis(2,outer = F, padj =0.5)
          mtext(ylabel, side = 2, outer = F, padj=-2.2)
      } else {
        axis(4,outer = F, padj =-0.2)
          mtext(ylabel, side = 2, outer = F, padj=-0.7)
      }
      
      
      if (s == 'LIT'){
        axis(1, outer = T, padj = -0.3, line = -bottomar)
      if (v=='Tann'){
        legend('bottomleft', legend = c('rec.',names(lclimatem_wfilt)), lty = 1,col=c('black',colclimods),lwd =1.2, border = 'gray')
        }
      }
    }
    
  }#end of loop of sites
  mtext("ka BP", side = 1, outer = TRUE, line = 2, adj=0.27)
  mtext("ka BP", side = 1, outer = TRUE, line = 2, adj=0.8)
  if(saveplot){
    dev.off()
  }
}


#################### orbital sig
do_event_onsets <-do_event_onsets[1:20]
widthp <- 7
razi <- 1.414
cexi <- 1.5
saveplot <- T
cex.anal<-0.7
cmods <- names(lclimatem_wfilt)
colclimods <- c("#CC79A7", "#009E73",'blue2',"#D55E00" )
for (m in c('WA','WAPLS','MAT')){
  if(saveplot){
    pdf(paste0(basedrive,"/sirius/plots/plot_thesis/Tann_Pann_ORBITAL_with_Sims_",m,".pdf"), width = widthp, height = (widthp*razi))
  }
  leftmar <- 4
  bottomar <- 0
  par(mfrow=c(length(sites),length(vartoplot)),mar = c(bottomar,leftmar,0,0),cex.axis=cexi, oma = c(3,0,0.3,2))
  for (s in sites){
    #### do plots
    for (v in vartoplot){
      #reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))
      
      ylims <- range(range(lfiltar[[s]][m,v,,'>10000']),ylims_cl_mos(s,v,flt='>10000',lclimatem_wfilt=lclimatem_wfilt))
      if (s == 'LIT'& v=='Tann'){
        ylims[1]<- -20 #space for legend
      }
      ft<- as.numeric(dimnames(lfiltar[[s]])[[3]])*0.001
      rmisr <- add_NA_per_ISR(x=ft, y = lfiltar[[s]][m,v,,'>10000'], ISR_threshold = 10)
      plot(rmisr$x,rmisr$y, col=adjustcolor('black',1),ylim=ylims, xlim = xlims*0.001, type='l',
           xaxt='n',yaxt='n',ylab='',xlab='')
      abline(v=seq(10,80,by=10),col='gray90',lty=2)
      add_arrows_gen(xlims,mean(lfiltar[[s]][m,v,,'>10000']),sd(lfiltar[[s]][m,v,,'>10000']),
                     col='black')
      abline(h=mean(lfiltar[[s]][m,v,,'>10000']),col='black',lty=5)
      
      #plot_recons_with_error(s=s,v=v,m=m, do_events = do_event_onsets, text=paste0(s,', ',v), 
       #                      reconstructions_with_errors = reconstructions_with_errors, foss.meta = foss.meta,
        #                     shifttext=4,cexi=cexi,ylims=ylims, xlims = xlims, colsdbar=T, thiscol = adjustcolor('black',0.5), addsd = F,add=F)
      if (v== 'Tann')
      { 
        abline(h=seq(-30,30,by=2.5),col='gray90',lty=2)
      } else {
        abline(h=seq(0,3000,by=250),col='gray90',lty=2)
        
      }

      #addQanalogue(anal_qualities_in_the_sites, s, m, ypos = ylims[1],cex = cex.anal)
      ## add simulations
      for (c in rev(names(lclimatem_wfilt))){
        i <- which(names(lclimatem_wfilt)==c)
        t <- as.numeric(dimnames(lclimatem_wfilt[[c]])[[3]])*0.001
        maskct <- (t < xlims[1]*0.001 & t> xlims[2]*0.001)
        t <- t[maskct]
        #if (c %in% c('MIS','FAM')){
         # lines( t,rev(lclimatem_wfilt[[c]][s,v,,'>100'])[maskct],col=adjustcolor(col=colclimods[i],0.3))
          #lines( t,lclimatem_wfilt[[c]][s,v,,'allts'][maskct],col=adjustcolor(col=colclimods[i],0.05))
        #} 
        #ts <- rev(lclimatem_wfilt[[c]][s,v,,'>10000'])[maskct]
        ts <- lclimatem_wfilt[[c]][s,v,,'>10000'][maskct]
        
        lines( rev(t),ts,col=adjustcolor(col=colclimods[i],1))
        add_arrows_gen(xlims,mean(ts),sd(ts),
                       col=colclimods[i], xshift=i)
        abline(h=mean(ts),col=colclimods[i],lty=5)
        
        
      }
      
      text(xlims[1]*0.001 -8,ylims[2] - (ylims[2]-ylims[1])*0.07,paste0(s,', ',v), cex= 1.5)
      
      
      if (v == 'MI'){  ylabel <- ''
      } else if (v %in% Ts) { ylabel <- paste0('[°C]')
      } else{ ylabel <- paste0('[mm]')
      }
      
      if (s %in% c('SHL','TUL','LIT')){   
        axis(2,outer = F, padj =0.5)
        mtext(ylabel, side = 2, outer = F, padj=-2.2)
      } else {
        axis(4,outer = F, padj =-0.2)
        mtext(ylabel, side = 2, outer = F, padj=-0.7)
      }
      
      
      if (s == 'LIT'){
        axis(1, outer = T, padj = -0.3, line = -bottomar)
        if (v=='Tann'){
          legend('bottomleft', legend = c('rec.',names(lclimatem_wfilt)), lty = 1,col=c('black',colclimods),lwd =1.2, border = 'gray')
        }
      }
    }
    
  }#end of loop of sites
  mtext("ka BP", side = 1, outer = TRUE, line = 2, adj=0.27)
  mtext("ka BP", side = 1, outer = TRUE, line = 2, adj=0.8)
  if(saveplot){
    dev.off()
  }
}




#only SHL
### Tann Pann Plots
do_event_onsets <-do_event_onsets[1:20]
razi <- 1.414
cexi <- 1.1
saveplot <- T
s<-'SHL'
v<-'Tann'
m <- 'WAPLS'
cex.anal<-1
colclimods <- c("#CC79A7", "#009E73",'blue2',"#D55E00" )
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/SHL_Tann_Pann_with_Sims_",m,".pdf"), width = 7, height =4, bg='transparent' )
    leftmar <- 4
  bottomar <- 0
  par(cex.axis=1,  
    mfrow=c(2,2),mar = c(bottomar,leftmar,0,0),cex.axis=cexi, oma = c(3,0,0.3,2))
    #### do plots
    for (v in vartoplot){
      reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))
      
    ylims <- range(simpleylim(s,m,v,foss.meta,reconstructions_with_errors),ylims_cl_mos(s,v,flt='>100',lclimatem_wfilt=lclimatem_wfilt))
      ft<- as.numeric(dimnames(lfiltar[[s]])[[3]])*0.001
      plot_recons_with_error(s=s,v=v,m=m, do_events = do_event_onsets, text=paste0(s,', ',v), 
                             reconstructions_with_errors = reconstructions_with_errors, foss.meta = foss.meta,
                             shifttext=4,cexi=cexi,ylims=ylims, xlims = xlims, colsdbar=T, thiscol = adjustcolor('black',0.5), addsd = F,add=F)
      if (v== 'Tann')
      { 
        abline(h=seq(-30,30,by=2.5),col='gray90',lty=2)
      } else {
        abline(h=seq(0,3000,by=250),col='gray90',lty=2)
        
      }
      rmisr <- add_NA_per_ISR(x=ft, y = lfiltar[[s]][m,v,,'>1000'], ISR_threshold = 0.8)
      lines(rmisr$x,rmisr$y, col=adjustcolor('black',1))
      add_arrows_gen(xlims,mean(lfiltar[[s]][m,v,,'>1000']),sd(lfiltar[[s]][m,v,,'>1000']),
                     col='black')
      #addQanalogue(anal_qualities_in_the_sites, s, m, ypos = ylims[1],cex = cex.anal)
      ## add simulations
      for (c in rev(names(lclimatem_wfilt))){
        i <- which(names(lclimatem_wfilt)==c)
        t <- as.numeric(dimnames(lclimatem_wfilt[[c]])[[3]])*0.001
        maskct <- (t < xlims[1]*0.001 & t> xlims[2]*0.001)
        t <- t[maskct]
        if (c %in% c('MIS','FAM')){
          lines( t,rev(lclimatem_wfilt[[c]][s,v,,'>100'])[maskct],col=adjustcolor(col=colclimods[i],0.3))
          lines( t,lclimatem_wfilt[[c]][s,v,,'allts'][maskct],col=adjustcolor(col=colclimods[i],0.05))
        } 
        ts <- rev(lclimatem_wfilt[[c]][s,v,,'>1000'])[maskct]
        lines( t,ts,col=adjustcolor(col=colclimods[i],1))
        add_arrows_gen(xlims,mean(ts),sd(ts),
                       col=colclimods[i], xshift=i)
        abline(h=mean(ts),col=colclimods[i],lty=5)
        
        
      }
      
      
      
      if (v == 'MI'){  ylabel <- ''
      } else if (v %in% Ts) { ylabel <- paste0('[°C]')
      } else{ ylabel <- paste0('[mm]')
      }
      

        axis(2,outer = F, padj =0.5)
        mtext(ylabel, side = 2, outer = F, padj=-2.2)
        axis(1,outer = F, padj =-0.7)
        mtext('ka BP', side = 1, outer = F, padj=2.2)
   
    }
    plot.new()
    legend(x=-0.04,y=0.80, legend = c('WAPLS reconstruction','LOVECLIM-MIS3','LOVECLIM-800ka','BBC HadCM3@Bristol','FAMOUS'), lty = 1,col=c('black',colclimods),lwd =1.2,bty = 'n')
    
  dev.off()
  



