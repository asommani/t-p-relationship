### plot of fossil reconstructions
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"

source(paste0(basedrive,'/sirius/src/functions/plot_fun_for_reconstructions_thesis.R'))
source(paste0(basedrive,'/sirius/src/functions/Cvs_models.R'))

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
load(file=paste0(basedrive,'/sirius/data/Processed_data/recons/realhs.Rdata'))
realhs <- list()
s <- 'SHL'
realhs_for_site <- list()
for (v in varstoreconstr_list[[s]]){
realhs_for_site[[v]] <- get_real_h_dist(site=s,v=v)
}
realhs[[s]] <- realhs_for_site
save(realhs, file=paste0(basedrive,'/sirius/data/Processed_data/recons/realhs.Rdata'))

par(mfrow=c(2,2))
for (v in varstoreconstr_list[[s]]){
h_dists <- readRDS(paste0(basedrive,"/sirius/datasets/Models_CV/",s,"/",v,"_h-estim_",s,".rds"))
reh <- realhs[[s]][[v]]
ylims <- c(0,max(1500,max(reh)))
plot(names(h_dists),h_dists, ylim=ylims) #plot of var/h
points(names(reh[reh!= h_dists]), reh[reh!= h_dists], col='red') #add real values if different
text(training_ranges[[s]][1]+250, max(ylims)-100, labels=paste0(s,', ',v))
}
########

s <- 'SHL'
fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
fcoord <- foss.meta[[s]]$coord
mp <- modern.poll.db[[s]]
mc <- modern.clim.db[[s]]
dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=50)


leftmar <- 0.2
bottomar <- 0.3
cexi <- 1.5
ncol = 1
nrow = length(varstoreconstr_list[[s]])
par(mfcol=c(nrow,ncol), mar = c(bottomar,leftmar,0.4,0.2),cex.axis=cexi, oma = c(3,3.1,0.8,0))
reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))


### MAT Plot:
######
m <- 'MAT'
recons_and_errors <- reconstructions_with_errors[[m]]
indx <- 3
for (v in varstoreconstr_list[[s]]){
  # var used:  recons_and_errors, s,v, xlims, foss.meta
  if (v == 'MI'){ areacol <- 'darkolivegreen4'; meancol <- 'darkolivegreen'; ylabel <- ''
  } else if (v %in% Ts) {   areacol <- 'goldenrod3'; meancol <- 'goldenrod4'; ylabel <- paste0( '[°C]')
  } else { areacol <- 'lightskyblue3'; meancol <- 'lightskyblue4';ylabel <- paste0('[mm]')}
  ft <- as.numeric(colnames(recons_and_errors[[v]][['rec']]))
  modernvalue_at_site <- foss.meta[[s]]$modern.clim.var.at.fossil.site[v,]
  
  toplot <- recons_and_errors[[v]][['rec']]
  m.low <- modernvalue_at_site[1]-modernvalue_at_site[2]
  m.high <- modernvalue_at_site[1]+modernvalue_at_site[2]
  if (v %in% Ps){ toplot[toplot < 0] <- 0; m.low[m.low<0]<-0}
  ylims <- c(min(min(toplot),m.low),max(max(toplot),m.high))
  
  plotdata <- add_NA_per_ISR(x=ft, y = recons_and_errors[[v]][['rec']]['pred',], ISR_threshold = 800)
  
  plot(plotdata$x*0.001,plotdata$y ,'l', xlim=xlims*0.001, ylim=ylims,col=meancol, xlab ='',ylab='', xaxt='n', yaxt = 'n')
  axis(1,tcl=0.5, padj =-1.2, labels = F)
  axis(2,outer = TRUE, padj =0.5,line = -leftmar)
  grid(col='gray90')
  
  
  polygon(c(ft*0.001, rev(ft*0.001)), c(toplot['highval',], rev(toplot['lowval',])),
          col = adjustcolor(areacol,0.3), border=NA)
  arrows(x0=xlims[2]*0.001, y0=m.low, x1=xlims[2]*0.001, y1=m.high,
         code=3, #above and below arrows heads
         angle=90, #angle of the arrows heads (default 30)
         length = 0.1 #length of arrows heads
  )
  points(xlims[2]*0.001, modernvalue_at_site[1],cex=0.7)
  text(xlims[1]*0.001 -4 - ncol ,ylims[2] - (ylims[2]-ylims[1])*0.05,paste0(s,', ',v,', ',m), cex= cexi*0.95)
  mtext(ylabel, side = 2, outer = T, line = 1.8, adj = ((0.5/nrow) + (indx/nrow)) )
  indx <- indx - 1
} # loop on vars
axis(1, outer = T, padj = -0.3, line = -bottomar)

mtext("ka BP", side = 1, outer = TRUE, line = 1.6, adj=0.5)
#####





#### WA plot
nrow=3
par(mfcol=c(nrow,ncol), mar = c(bottomar,leftmar,0.4,0.2),cex.axis=cexi, oma = c(3,3.1,0.8,0))
m <- 'WA'
recons_and_errors <- reconstructions_with_errors[[m]]

### do a function out of this 
for (v in varstoreconstr_list[[s]][-4]){
  # var used:  recons_and_errors, s,v, xlims, foss.meta
  if (v == 'MI'){ areacol <- 'darkolivegreen4'; meancol <- 'darkolivegreen'; ylabel <- ''
  } else if (v %in% Ts) {   areacol <- 'goldenrod3'; meancol <- 'goldenrod4'; ylabel <- paste0( '[°C]')
  } else { areacol <- 'lightskyblue3'; meancol <- 'lightskyblue4';ylabel <- paste0('[mm]')}
  ft <- as.numeric(colnames(recons_and_errors[[v]][['rec']]))
  modernvalue_at_site <- foss.meta[[s]]$modern.clim.var.at.fossil.site[v,]
  
  toplot <- recons_and_errors[[v]][['rec']]
  m.low <- modernvalue_at_site[1]-modernvalue_at_site[2]
  m.high <- modernvalue_at_site[1]+modernvalue_at_site[2]
  if (v %in% Ps){ toplot[toplot < 0] <- 0; m.low[m.low<0]<-0}
  ylims <- c(min(min(toplot),m.low),max(max(toplot),m.high))
  
  plotdata <- add_NA_per_ISR(x=ft, y = recons_and_errors[[v]][['rec']]['pred',], ISR_threshold = 800)
  
  plot(plotdata$x*0.001,plotdata$y ,'l', xlim=xlims*0.001, ylim=ylims,col=meancol, xlab ='',ylab='', xaxt='n', yaxt = 'n')
  axis(1,tcl=0.5, padj =-1.2, labels = F)
  axis(2,outer = TRUE, padj =0.5,line = -leftmar)
  grid(col='gray90')
  
  
  polygon(c(ft*0.001, rev(ft*0.001)), c(toplot['highval',], rev(toplot['lowval',])),
          col = adjustcolor(areacol,0.3), border=NA)
  arrows(x0=xlims[2]*0.001, y0=m.low, x1=xlims[2]*0.001, y1=m.high,
         code=3, #above and below arrows heads
         angle=90, #angle of the arrows heads (default 30)
         length = 0.1 #length of arrows heads
  )
  points(xlims[2]*0.001, modernvalue_at_site[1],cex=0.7)
  text(xlims[1]*0.001 -4 - ncol ,ylims[2] - (ylims[2]-ylims[1])*0.05,paste0(s,', ',v,', ',m), cex= cexi*0.95)
} # loop on vars
axis(1, outer = T, padj = -0.3, line = -bottomar)

indx <- nrow -1
for (v in varstoreconstr_list[[s]]){
  if (v == 'MI'){  ylabel <- ''
  } else if (v %in% Ts) { ylabel <- paste0( '[°C]')
  } else{ ylabel <- paste0('[mm]')}
mtext(ylabel, side = 2, outer = T, line = 1.8, adj = ((0.5/nrow) + (indx/nrow)) )
indx <- indx - 1
}
mtext("ka BP", side = 1, outer = TRUE, line = 1.6, adj=0.5)
