### plot of fossil reconstructions
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

source(paste0(basedrive,'/sirius/src/functions/plot_fun_for_reconstructions_thesis.R'))
source(paste0(basedrive,'/sirius/src/functions/Cvs_models.R'))
load(file= paste0(basedrive, "/sirius/datasets/Events/EVENTS.Rdata"))

#import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
MI_corrections <- readRDS(file=paste0(basedrive,'/sirius/data/Processed_data/recons/MI_corrections.rds'))


# sites
# fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
# fcoord <- foss.meta[[s]]$coord
# mp <- modern.poll.db[[s]]
# mc <- modern.clim.db[[s]]
# dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=50)

mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
miny = mis_transitions[2];maxy = mis_transitions[5]
xlims <- c(maxy,miny)

climate_variables <-  c("MI","Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")
Ts <-  c("Tann","Tdjf","Tjja","Tmam","Tson","MTWA","MTCO","MTWT","MTDR")
Ps <-  c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")
defaultpar <- par()
options(warn=-1)

### consider indicating the no analogues! 
anal_qualities_in_the_sites <- load_analogue_quality_for_the_fsites(basedrive,training_ranges, sites)
# read:
for (s in sites){ print(s) 
  for (m in c('MAT','WA')){ print(m); aq <- anal_qualities_in_the_sites[[s]][[m]]
    summary_analogues_quality(aq$good_analogues,aq$poor_analogues,aq$no_analogues)}} #analogue summary

### h distances...
#######
# do in loop fo all of the sites (when they would be ready!!!)
#### evaluate distances
if (file.exists(paste0(basedrive,'/sirius/data/Processed_data/recons/realhs.Rdata'))){
load(file=paste0(basedrive,'/sirius/data/Processed_data/recons/realhs.Rdata'))
} else {realhs <- list()}
dorealh <- F
if (dorealh){
for (s in sites){
if (is.null(realhs[[s]])){
realhs_for_site <- list()
for (v in varstoreconstr_list[[s]]){
print(s)
print(v)

realhs_for_site[[v]] <- get_real_h_dist(s=s,v=v,foss.poll = foss.poll,foss.meta = foss.meta,modern.clim.db = modern.clim.db,modern.poll.db = ,modern.poll.db,basedrive = basedrive)
} # loop on vars
realhs[[s]] <- realhs_for_site
} # if null
} #loop on site
save(realhs, file=paste0(basedrive,'/sirius/data/Processed_data/recons/realhs.Rdata'))
}
#########

#### plot of dists:
load(file=paste0(basedrive,'/sirius/data/Processed_data/recons/realhs.Rdata'))
sitestoplot <- sites
cexi <- 1.5
widthp <- 9

razi <- 1.5
nvars <- 3
actualinterval <- T
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/h-distances-actual_MI_Tann_Pann.pdf"),bg= "transparent", width = widthp, height = (widthp/razi))
source(paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/hdistances_plot.R'))
dev.off()

razi <- 1.5 #A4
nvars <- 3
actualinterval <- F
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/h-distances-extended_MI_Tann_Pann.pdf"),bg= "transparent", width = widthp, height = (widthp/razi))
source(paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/hdistances_plot.R'))
dev.off()

razi <- 1.414
nvars <- 5
actualinterval <- F
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/h-distances-extended_allvars.pdf"),
    bg= "transparent", width = widthp, height = (widthp/razi))
source(paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/hdistances_plot.R'))
dev.off()

razi <- 1.414
nvars <- 5
actualinterval <- T
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/h-distances-actual_allvars.pdf"),
    bg= "transparent", width = widthp, height = (widthp/razi))
source(paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/hdistances_plot.R'))
dev.off()
##########

###### Plots of recons
anal_qualities_in_the_sites <- load_analogue_quality_for_the_fsites(basedrive,training_ranges, sites)
do_event_onsets <-do_event_onsets[1:20]
widthp <- 10
razi <- 1.414
leftmar <- 0
bottomar <- 0.5
cexi <- 1.5
savesignle <- F
if(!savesignle){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/reconstructions_all_together.pdf"), width = widthp, height = (widthp/razi))
}
for (s in sites){
# if(savesignle){
# pdf(paste0(basedrive,"/sirius/plots/plot_thesis/",s,"_reconstructions.pdf"), width = widthp, height = (widthp/razi))
# }
reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))

### do plot of reconstructions
vartoplot <- varstoreconstr_list[[s]]
modelorder <- names(reconstructions_with_errors)[c(2,3,1)]
par(mfrow=c(length(vartoplot),3),mar = c(bottomar,leftmar,0,0),cex.axis=cexi, oma = c(3,3.2,2,1.8))
#### do plots
for (v in vartoplot){
ylims <-find_shared_ylim(s=s,v=v, foss.meta=foss.meta,reconstructions_with_errors=reconstructions_with_errors)
if (s== 'SHL' & v == 'Tann'){
  textbelow=T} else{textbelow=F}
for (m in modelorder){
plot_recons_with_error(s=s,v=v,m=m, do_events = do_event_onsets, text=v, #Qanalogue = anal_qualities_in_the_sites,
                       reconstructions_with_errors = reconstructions_with_errors, foss.meta = foss.meta,
                       shifttext=1,cexi=cexi, xlims = c(73500,14700),
                       ylims = ylims,textbelow=textbelow)
  if (v == vartoplot[1]){
    addQanalogue(anal_qualities_in_the_sites, s, m, ypos = ylims[1])
    }
  
if (v == vartoplot[length(vartoplot)]){
    axis(1, outer = T, padj = -0.3, line = -bottomar)}
  if (m == modelorder[1]){
    axis(2,outer = TRUE, padj =0.5,line = -leftmar) #add axis
    # 
  }
  if (m == modelorder[3]){
    axis(4,outer = TRUE, padj =-0.3,line = -leftmar) #add axis
    # 
  }
}
}



### add ylabels
poslis <- list(c(0.5),c(0.75,0.25),c(0.83,0.5,0.16),c(0.875,0.650,0.375,0.125),rev(c(0.1,0.3,0.5,0.7,0.9)))
pos <- poslis[[length(vartoplot)]]
for (i in seq(length(vartoplot))){
  v <- vartoplot[i]
  #position of label
  # label
  if (v == 'MI'){  ylabel <- ''
  } else if (v %in% Ts) { ylabel <- paste0('[°C]')
  } else{ ylabel <- paste0('[mm]')
  }
  mtext(ylabel, side = 2, outer = T, line = 2, adj = pos[i])
  }
####
# add info text
mtext("ka BP", side = 1, outer = TRUE, line = 1.6, adj=0.5)
mtext("ka BP", side = 1, outer = TRUE, line = 1.6, adj=0.15)
mtext("ka BP", side = 1, outer = TRUE, line = 1.6, adj=0.85)
mtext(modelorder[2], side = 3, outer = TRUE, line = 0.1, adj=0.5)
mtext(modelorder[1], side = 3, outer = TRUE, line = 0.1, adj=0.15)
mtext(modelorder[3], side = 3, outer = TRUE, line = 0.1, adj=0.85)
mtext(s, side = 3, outer = TRUE, line = 0.5, adj=0.02, cex=1.2)
# if(savesignle){
# dev.off()
# }
}#end of loop of variables
if(!savesignle){
dev.off()
  }

#### Same but only MI Tann and Pann
widthp <- 10
razi <- 1.414
leftmar <- 0
bottomar <- 0.5
cexi <- 1.5
savesignle <- T
if(!savesignle){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/reconstructions_MI-Tann-Pann_all_together.pdf"), width = widthp, height = (widthp/razi))
}
for (s in sites){
  if(savesignle){
    pdf(paste0(basedrive,"/sirius/plots/plot_thesis/",s,"_MI-Tann-Pann-reconstructions.pdf"), width = widthp, height = (widthp/razi))
  }
  reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))
  
  ### do plot of reconstructions
  vartoplot <- varstoreconstr_list[[s]][c(1:3)]
  modelorder <- names(reconstructions_with_errors)[c(2,3,1)]
  par(mfrow=c(length(vartoplot),3),mar = c(bottomar,leftmar,0,0),cex.axis=cexi, oma = c(3,3.2,2,1.8))
  #### do plots
  for (v in vartoplot){
    ylims <-find_shared_ylim(s=s,v=v, foss.meta=foss.meta,reconstructions_with_errors=reconstructions_with_errors)
    if (s== 'SHL' & v == 'Tann'){
      textbelow=T} else{textbelow=F}
    for (m in modelorder){
      plot_recons_with_error(s=s,v=v,m=m, do_events = do_event_onsets, text=v, #Qanalogue = anal_qualities_in_the_sites,
                             reconstructions_with_errors = reconstructions_with_errors, foss.meta = foss.meta,
                             shifttext=1,cexi=cexi, xlims = c(73500,14700),
                             ylims = ylims,textbelow=textbelow)
      if (v == vartoplot[1]){
        addQanalogue(anal_qualities_in_the_sites, s, m, ypos = ylims[1])
      }
      
      if (v == vartoplot[length(vartoplot)]){
        axis(1, outer = T, padj = -0.3, line = -bottomar)}
      if (m == modelorder[1]){
        axis(2,outer = TRUE, padj =0.5,line = -leftmar) #add axis
        # 
      }
      if (m == modelorder[3]){
        axis(4,outer = TRUE, padj =-0.3,line = -leftmar) #add axis
        # 
      }
    }
  }
  
  ### add ylabels
  poslis <- list(c(0.5),c(0.75,0.25),c(0.83,0.5,0.16),c(0.875,0.650,0.375,0.125),rev(c(0.1,0.3,0.5,0.7,0.9)))
  pos <- poslis[[length(vartoplot)]]
  for (i in seq(length(vartoplot))){
    v <- vartoplot[i]
    #position of label
    # label
    if (v == 'MI'){  ylabel <- ''
    } else if (v %in% Ts) { ylabel <- paste0('[°C]')
    } else{ ylabel <- paste0('[mm]')
    }
    mtext(ylabel, side = 2, outer = T, line = 2, adj = pos[i])
  }
  ####
  # add info text
  mtext("ka BP", side = 1, outer = TRUE, line = 1.6, adj=0.5)
  mtext("ka BP", side = 1, outer = TRUE, line = 1.6, adj=0.15)
  mtext("ka BP", side = 1, outer = TRUE, line = 1.6, adj=0.85)
  mtext(modelorder[2], side = 3, outer = TRUE, line = 0.1, adj=0.5)
  mtext(modelorder[1], side = 3, outer = TRUE, line = 0.1, adj=0.15)
  mtext(modelorder[3], side = 3, outer = TRUE, line = 0.1, adj=0.85)
  mtext(s, side = 3, outer = TRUE, line = 0.5, adj=0.02, cex=1.2)
  if(savesignle){
    dev.off()
  }
}#end of loop of variables
if(!savesignle){
  dev.off()
}
####

##### Add MI

### ratio MNT= 1.2
### ratio TUL=1.7

anal_qualities_in_the_sites <- load_analogue_quality_for_the_fsites(basedrive,training_ranges, sites)
do_event_onsets <-do_event_onsets[1:20]
widthp <- 10
razi <- 1.414
leftmar <- 0
bottomar <- 0.5
cexi <- 1.5
cexanal <- 0.8
shiftpercnt <- 0.2
savesignle <- F
if(!savesignle){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/reconstructions_all_together_MI_corr.pdf"), width = widthp, height = (widthp/razi))
}
for (s in sites){
  if(savesignle){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/MI_corr_",s,"_reconstructions.pdf"), width = widthp, height = (widthp/razi))
  }
  reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))
  
  ### do plot of reconstructions
  vartoplot <- varstoreconstr_list[[s]]
  modelorder <- names(reconstructions_with_errors)[c(2,3,1)]
  par(mfrow=c(length(vartoplot),3),mar = c(bottomar,leftmar,0,0),cex.axis=cexi, oma = c(3,3.2,2,1.8))
  #### do plots
  for (v in vartoplot){
    ylims <-find_shared_ylim(s=s,v=v, foss.meta=foss.meta,reconstructions_with_errors=reconstructions_with_errors)
    if (s== 'SHL' & v == 'Tann'){
      textbelow=T} else{textbelow=F}
    for (m in modelorder){
      plot_recons_with_error(s=s,v=v,m=m, do_events = do_event_onsets, text=v, #Qanalogue = anal_qualities_in_the_sites,
                             reconstructions_with_errors = reconstructions_with_errors, foss.meta = foss.meta,
                             shifttext=1,cexi=cexi, xlims = c(73500,14700),
                             ylims = ylims,textbelow=textbelow)
      if (v=='MI'){
        ylimsmionly <- find_shared_ylim_MI_corr(s,v,m,foss.meta,reconstructions_with_errors,MI_corrections[[s]])
        ylims <- range(ylims,ylimsmionly)
      plot_recons_with_error(s=s,v=v,m=m, #Qanalogue = anal_qualities_in_the_sites,
                             reconstructions_with_errors = MI_corrections[[s]], foss.meta = foss.meta,
                             shifttext=1, xlims = c(73500,14700), ylims = ylims, is.correction = T,add = T,
                             addsd=F)
      cor <- MI_corrections[[s]][[m]][[v]][['rec']]['pred',]
      rc <- reconstructions_with_errors[[m]][[v]][['rec']]['pred',]
      arrows(x0=xlims[1]*0.001-2, y0=mean(rc,na.rm = T)-sd(rc,na.rm = T),
             x1=xlims[1]*0.001-2, y1=mean(rc,na.rm = T)+sd(rc,na.rm = T),
             code=3, #above and below arrows heads
             angle=90, #angle of the arrows heads (default 30)
             length = 0.1 #length of arrows heads
             , col = 'navy')
      points(xlims[1]*0.001-2, mean(rc,na.rm = T),cex=0.7,col = 'navy')
      arrows(x0=xlims[1]*0.001-2, y0=mean(cor,na.rm = T)-sd(cor,na.rm = T),
             x1=xlims[1]*0.001-2, y1=mean(cor,na.rm = T)+sd(cor,na.rm = T),
             code=3, #above and below arrows heads
             angle=90, #angle of the arrows heads (default 30)
             length = 0.1 #length of arrows heads
             , col = 'maroon')
      points(xlims[1]*0.001-2, mean(cor,na.rm = T),cex=0.7,col = 'maroon2')
    if (m == 'MAT'){
     legend(45, ylims[2]+0.1, legend= c('MI_corr','MI'), col = c('#d46311',
       'deepskyblue4') , bty='n', lty=1, cex=1.3)
    }
      
      }
      if (v == vartoplot[length(vartoplot)]){
        axis(1, outer = T, padj = -0.3, line = -bottomar)
        addQanalogue(anal_qualities_in_the_sites, s, m, ypos = ylims[1],cex=cexanal,shiftpercnt=shiftpercnt)
      }
      if (m == modelorder[1]){
        axis(2,outer = TRUE, padj =0.5,line = -leftmar) #add axis
        # 
      }
      if (m == modelorder[3]){
        axis(4,outer = TRUE, padj =-0.3,line = -leftmar) #add axis
        # 
      }
    }
  }
  
  ### add ylabels
  poslis <- list(c(0.5),c(0.75,0.25),c(0.83,0.5,0.16),c(0.875,0.650,0.375,0.125),rev(c(0.1,0.3,0.5,0.7,0.9)))
  pos <- poslis[[length(vartoplot)]]
  for (i in seq(length(vartoplot))){
    v <- vartoplot[i]
    #position of label
    # label
    if (v == 'MI'){  ylabel <- ''
    } else if (v %in% Ts) { ylabel <- paste0('[°C]')
    } else{ ylabel <- paste0('[mm]')
    }
    mtext(ylabel, side = 2, outer = T, line = 2, adj = pos[i])
  }
  ####
  # add info text
  mtext("ka BP", side = 1, outer = TRUE, line = 1.6, adj=0.5)
  mtext("ka BP", side = 1, outer = TRUE, line = 1.6, adj=0.15)
  mtext("ka BP", side = 1, outer = TRUE, line = 1.6, adj=0.85)
  mtext(modelorder[2], side = 3, outer = TRUE, line = 0.1, adj=0.5)
  mtext(modelorder[1], side = 3, outer = TRUE, line = 0.1, adj=0.15)
  mtext(modelorder[3], side = 3, outer = TRUE, line = 0.1, adj=0.85)
  mtext(s, side = 3, outer = TRUE, line = 0.5, adj=0.02, cex=1.2)
  if(savesignle){
  dev.off()
  }
}#end of loop of variables
if(!savesignle){
  dev.off()
}










## plots of WA results
savesignle<-F
widthp <- 6
razi <- 1
if(!savesignle){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/Cvs_performances/Alltogheter_WA_performance.pdf"),
      width = widthp, height = (widthp/razi))
}
for (s in sites){
reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))
for (v in varstoreconstr_list[[s]]){
if(savesignle){
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/Cvs_performances/",s,'_',v,'_','WA_performance.pdf'),
    width = widthp, height = (widthp/razi))
}
par(mfcol = c(4, 2), mar = c(0,0,0,0), oma = c(4, 2, 1.7, 3.5), mgp = c(2, .6, 0), cex.axis = 1.5)
plot_wa_cv_outputs(v=v, besthbl = reconstructions_with_errors[['WA']][[v]][['cv']][['h']],
                   bestloo =  reconstructions_with_errors[['WA']][[v]][['cv']][['l']],
                   actualinterval = training_ranges[[s]])
mtext(paste0(s,', ',v), side = 3, outer = T, line =0.1, adj=0,col='red3', cex = 1.5)
if(savesignle){
dev.off()
}
}
}
if(!savesignle){
  dev.off()
}


##### WAPLS
savesignle<-T
widthp <- 6
razi <- 0.9
if(!savesignle){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/Cvs_performances/Alltogheter_WAPLS_performance.pdf"),
      width = widthp, height = (widthp/razi))
}
for (s in sites){
reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))
  for (v in varstoreconstr_list[[s]]){
    if(savesignle){
      pdf(paste0(basedrive,"/sirius/plots/plot_thesis/Cvs_performances/",s,'_',v,'_','WAPLS_performance.pdf'),
          width = widthp, height = (widthp/razi))
    }
par(mfcol = c(5, 2), mar = c(0,0,0,0), oma = c(4, 2, 2.2, 3.5), mgp = c(2, .6, 0), cex.axis = 1.5)
plot_wapls_cv_outputs(v=v, besthbl = reconstructions_with_errors[['WAPLS']][[v]][['cv']][['h']],
                   bestloo =  reconstructions_with_errors[['WAPLS']][[v]][['cv']][['l']],
                   actualinterval = training_ranges[[s]],cexs = 1.2, cex.up = 1.5)
mtext(paste0(s,', ',v), side = 3, outer = T, line =0.2, adj=-0.05,col='red3', cex = 1.8)
if(savesignle){
dev.off()  
}
  }
}
if(!savesignle){
  dev.off()
}



### check that variability is low even in single WAPLS rec
# s<-'MNT'
# fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
# ft <- as.numeric(rownames(fp))
# fcoord <- foss.meta[[s]]$coord
# mp <- modern.poll.db[[s]]
# mc <- modern.clim.db[[s]]
# dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=50)
# reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))
# 
# 
# library(rioja)
# mdata <- space_restriction_on_mp_and_mc(mp,mc, fcoord, dist=3000)
# mod <- WAPLS(sqrt(mdata$mp),mdata$mc[,'Tann'])
# pred <- predict(mod,sqrt(fp))
# 
# par(mfrow=c(2,1))
# plot(ft,pred$fit[,2],'l', xlim = rev(range(ft)),ylim=c(3,20))
# plot_recons_with_error(s='MNT',v='Tann',m='MAT', do_events = do_event_onsets, 
#                        reconstructions_with_errors = reconstructions_with_errors, foss.meta = foss.meta,
#                        shifttext=1,cexi=1.5, xlims = c(73500,14700))
# axis(2,outer = TRUE, padj =0.5,line = -4.1) #add axis
