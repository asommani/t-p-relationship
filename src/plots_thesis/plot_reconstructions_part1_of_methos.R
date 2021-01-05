### plot of fossil reconstructions
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"

source(paste0(basedrive,'/sirius/src/functions/plot_fun_for_reconstructions_thesis.R'))
source(paste0(basedrive,'/sirius/src/functions/Cvs_models.R'))
load(file= paste0(basedrive, "/sirius/datasets/Events/EVENTS.Rdata"))

#import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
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
for (s in c('SHL','MNT','TUL','FAR')){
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
#########

#### plot of dists:
load(file=paste0(basedrive,'/sirius/data/Processed_data/recons/realhs.Rdata'))

leftmar <- 2
bottomar <- 1
cexi <- 1.5

nvars <- 3
par(mfcol=c(nvars,length(sites)),mar = c(bottomar,leftmar,0,0.2),cex.axis=cexi, oma = c(3,1.2,2,2))
actualinterval <- F
for (s in sites[-5]){
for (i in c(1:nvars)){
  if (is.na(varstoreconstr_list[[s]][i]))
  {plot.new()} else {
      v <- varstoreconstr_list[[s]][i]
      h_dists <- readRDS(paste0(basedrive,"/sirius/datasets/Models_CV/",s,"/",v,"_h-estim_",s,".rds"))
      reh <- realhs[[s]][[v]]
      if (actualinterval){
      dactuallyused <- as.character(seq(training_ranges[[s]][1],training_ranges[[s]][2],50))
      reh <- reh[dactuallyused]
      h_dists <- h_dists[dactuallyused]
      }
      ylims <- c(0,max(1000,max(reh)))
      plot(names(h_dists),h_dists, ylim=ylims, xaxt='n',yaxt='n') #plot of var/h
      points(names(reh[reh!= h_dists]), reh[reh!= h_dists], col='red') #add real values if different
      text(as.numeric(range(names(h_dists))[1])+100,ylims[2]-(ylims[2]-ylims[1])*0.07, labels=paste0(v),cex=cexi)
      grid()
      axis(1,tcl=0.5, padj =1.2, labels = F)
      axis(2, padj =0.5, labels = T)
      if (!actualinterval){
       abline(v = training_ranges[[s]], col=adjustcolor('maroon',0.8),lty=5)
      }

} # if there is variable
} # loop on vars
axis(1, padj =-0.2, labels = T)
  
} #loop on sites

p5 <- c(0.08,0.3,0.52,0.75,0.93)

for(p in p5){
mtext("range [km]", side = 1, outer = TRUE, line = 1, adj=p)
}
for (p in c(0.125,0.5,0.9)){
  mtext("h [km]", side = 2, outer = TRUE, line = 0, adj=p)
}
for (i in c(1:5)){
  mtext(sites[i], side = 3, outer = TRUE, line = 0.2, adj=p5[i])
}

##########
# loop on vars

###### Plots of recons
#########
for (s in sites[-5]){
  
fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
fcoord <- foss.meta[[s]]$coord
mp <- modern.poll.db[[s]]
mc <- modern.clim.db[[s]]
dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=50)
reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))

### do plot of reconstructions
vartoplot <- varstoreconstr_list[[s]]
modelorder <- names(reconstructions_with_errors)[c(2,3,1)]
leftmar <- 0
bottomar <- 0.3
cexi <- 1.5
par(mfrow=c(length(vartoplot),3),mar = c(bottomar,leftmar,0,0),cex.axis=cexi, oma = c(3,3.2,2,1.8))
#### do plots
for (v in vartoplot){
ylims <-find_shared_ylim(s=s,v=v, foss.meta=foss.meta,reconstructions_with_errors=reconstructions_with_errors)
if (s== 'SHL' & v == 'Tann'){
  textbelow=T} else{textbelow=F}
for (m in modelorder){
plot_recons_with_error(s=s,v=v,m=m, do_events = do_event_onsets, text=v,
                       reconstructions_with_errors = reconstructions_with_errors, foss.meta = foss.meta,
                       shifttext=4,cexi=cexi, xlims = c(73500,14700),
                       ylims = ylims,textbelow=textbelow)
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
}


########

## plots of cv results
for (s in sites[-5]){
reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))
for (v in varstoreconstr_list[[s]]){
par(mfcol = c(4, 2), mar = c(0,0,0,0), oma = c(4, 2, 1.5, 3.5), mgp = c(2, .6, 0), cex.axis = 1.5)
plot_wa_cv_outputs(v=v, besthbl = reconstructions_with_errors[['WA']][[v]][['cv']][['h']],
                   bestloo =  reconstructions_with_errors[['WA']][[v]][['cv']][['l']],
                   actualinterval = training_ranges[[s]])
mtext(paste0(s,', ',v), side = 3, outer = T, line =0, adj=0)
}
}

for (s in sites[-5]){
reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))
  for (v in varstoreconstr_list[[s]]){
par(mfcol = c(5, 2), mar = c(0,0,0,0), oma = c(4, 2, 1.5, 3.5), mgp = c(2, .6, 0), cex.axis = 1.5)
plot_wapls_cv_outputs(v=v, besthbl = reconstructions_with_errors[['WAPLS']][[v]][['cv']][['h']],
                   bestloo =  reconstructions_with_errors[['WAPLS']][[v]][['cv']][['l']],
                   actualinterval = training_ranges[[s]])
mtext(paste0(s,', ',v), side = 3, outer = T, line =0, adj=0)
  }
}