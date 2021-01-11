### Do Pann and Tann WAPLS plots and MI corrections plot

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
miny = mis_transitions[2];maxy = mis_transitions[5]
xlims <- c(maxy,miny)

load(file= paste0(basedrive, "/sirius/datasets/Events/EVENTS.Rdata"))
source(paste0(basedrive,'/sirius/src/functions/plot_fun_for_reconstructions_thesis.R'))
mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
miny = mis_transitions[2];maxy = mis_transitions[5]
xlims <- c(maxy,miny)

climate_variables <-  c("MI","Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")
Ts <-  c("Tann","Tdjf","Tjja","Tmam","Tson","MTWA","MTCO","MTWT","MTDR")
Ps <-  c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")
defaultpar <- par()
options(warn=-1)
## databases:
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
# firstlist, foss.meta, foss.poll, foss.times, modern.clim.db, modern.poll.db, sites, training_ranges, vartoreconstr
# fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
# fcoord <- foss.meta[[s]]$coord
# mp <- modern.poll.db[[s]]
# mc <- modern.clim.db[[s]]
# dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=50)

MI_corrections <- readRDS(file=paste0(basedrive,'/sirius/data/Processed_data/recons/MI_corrections.rds'))
load(file=paste0(basedrive,'/sirius/data/Processed_data/ranges/anal_qualities_in_the_sites.Rdata'))



### Tann Pann Plots
do_event_onsets <-do_event_onsets[1:20]
widthp <- 7
razi <- 1.414
cexi <- 1.5
saveplot <- T
m  <- 'WAPLS'
for (m in c('WA','WAPLS','MAT')){
if(saveplot){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/Tann_Pann_",m,".pdf"), width = widthp, height = (widthp*razi))
}
leftmar <- 3.3
bottomar <- 0
par(mfrow=c(length(sites),length(vartoplot)),mar = c(bottomar,leftmar,0,0),cex.axis=cexi, oma = c(3,0,0.1,3.3))
for (s in sites){
  reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))
  
  ### do plot of reconstructions
  vartoplot <- c('Tann','Pann')
  modelorder <- names(reconstructions_with_errors)[c(2,3,1)]
  #### do plots
  for (v in vartoplot){
    if (s== 'SHL' & v == 'Tann'){
      textbelow=T} else{textbelow=F}
      plot_recons_with_error(s=s,v=v,m=m, do_events = do_event_onsets, text=paste0(s,', ',v), 
                             reconstructions_with_errors = reconstructions_with_errors, foss.meta = foss.meta,
                             shifttext=4,cexi=cexi, xlims = c(73500,14700),textbelow=textbelow)
        ylims <- simpleylim(s,m,v,foss.meta,reconstructions_with_errors)
        addQanalogue(anal_qualities_in_the_sites, s, m, ypos = ylims[1])
        
        if (v == 'MI'){  ylabel <- ''
        } else if (v %in% Ts) { ylabel <- paste0('[°C]')
        } else{ ylabel <- paste0('[mm]')
        }
        if (s %in% c('SHL','TUL','LIT')){   
          axis(2,outer = F, padj =0.5)
          if (v=='Tann'){
            mtext(ylabel, side = 2, outer = F, padj=-2.2)
          } else { 
            mtext(ylabel, side = 4, outer = F, padj=+0.7)
          }
        } else {
          axis(4,outer = F, padj =-0.2)
          if (v=='Tann'){
          mtext(ylabel, side = 2, outer = F, padj=-0.7)
          } else { 
            mtext(ylabel, side = 4, outer = F, padj=+2.3)
            
          }
        }

           
      if (s == 'LIT'){
        axis(1, outer = T, padj = -0.3, line = -bottomar)}
    }
  
}#end of loop of sites
mtext("ka BP", side = 1, outer = TRUE, line = 2, adj=0.27)
mtext("ka BP", side = 1, outer = TRUE, line = 2, adj=0.8)
if(saveplot){
  dev.off()
}
}

#### MI plots
par(mfrow=c(3,2),mar = c(bottomar,leftmar,0,0),cex.axis=cexi, oma = c(3,0,0.1,3.3))
v<-'MI'
m <- 'WAPLS'
widthp <- 7
razi <- 1.414
cexi <- 1.5
leftmar <- 3.3
bottomar <- 0
do_event_onsets <-do_event_onsets[1:20]

par(mfrow=c(3,2),mar = c(bottomar,leftmar,0,0),cex.axis=cexi, oma = c(3,0,0.1,3.3))
for(s in sites){
  reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))
  
ylims <- find_shared_ylim_MI_corr(s,v,m,foss.meta,reconstructions_with_errors,MI_corrections)

plot_recons_with_error(s=s,v=v,m=m, text=v, #Qanalogue = anal_qualities_in_the_sites,
                       reconstructions_with_errors = reconstructions_with_errors, foss.meta = foss.meta,
                       shifttext=1, xlims = c(73500,14700),ylims = ylims)
plot_recons_with_error(s=s,v=v,m=m, text=v, #Qanalogue = anal_qualities_in_the_sites,
                       reconstructions_with_errors = MI_corrections[[s]], foss.meta = foss.meta,
                       shifttext=1, xlims = c(73500,14700), ylims = ylims, is.correction = T,add = T)
}