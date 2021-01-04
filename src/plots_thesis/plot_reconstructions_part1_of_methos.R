### plot of fossil reconstructions
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"

source(paste0(basedrive,'/sirius/src/functions/plot_fun_for_reconstructions_thesis.R'))

#import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
miny = mis_transitions[2];maxy = mis_transitions[5]
xlims <- c(maxy,miny)

#climate_variables <-  c("MI","Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")
#Ts <-  c("Tann","Tdjf","Tjja","Tmam","Tson","MTWA","MTCO","MTWT","MTDR")
#Ps <-  c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")


# s <- 'SHL'
# fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
# fcoord <- foss.meta[[s]]$coord
# mp <- modern.poll.db[[s]]
# mc <- modern.clim.db[[s]]
# dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=50)

### consider indicating the no analogues! 
anal_qualities_in_the_sites <- load_analogue_quality_for_the_fsites(basedrive,training_ranges, sites)
# read:
for (s in sites){ print(s) 
  for (m in c('MAT','WA')){ print(m); aq <- anal_qualities_in_the_sites[[s]][[m]]
    summary_analogues_quality(aq$good_analogues,aq$poor_analogues,aq$no_analogues)}} #analogue summary

### read the distances do plot of the various h distances...
# do in loop fo all of the sites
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



### MAT Plot:
reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))
recons_and_errors <- reconstructions_with_errors[['MAT']]
for (v in varstoreconstr_list[[s]]){
  # var used:  recons_and_errors, s,v, xlims, foss.meta
  if (v == 'MI'){ areacol <- 'darkolivegreen4'; meancol <- 'darkolivegreen'
  } else if (v %in% Ts) {   areacol <- 'goldenrod3'; meancol <- 'goldenrod4'
  } else { areacol <- 'lightskyblue3'; meancol <- 'lightskyblue4'}
  ft <- as.numeric(colnames(recons_and_errors[[v]][['rec']]))
  modernvalue_at_site <- foss.meta[[s]]$modern.clim.var.at.fossil.site[v,]
  
  #plotdata <-  add_NA_per_ISR_for_matrix_y(x=ft, matry = recons_and_errors[[v]][['rec']], ISR_threshold = 100)
  # the poligon doesn work... I would have to do a plot
  errorbars <- return_errorbars(arrayofmeanlowandhighval = recons_and_errors[[v]][['rec']],
                                modernvalue_at_site = modernvalue_at_site)
  ylims <- c(min(errorbars$y.low,errorbars$m.low , na.rm = T),max(errorbars$y.high,errorbars$m.high, na.rm = T))
  
  plotdata <- add_NA_per_ISR(x=ft, y = recons_and_errors[[v]][['rec']]['pred',], ISR_threshold = 100)
  plot(plotdata$x,plotdata$y ,'l', xlim=xlims, ylim=ylims,col=meancol)
  polygon(c(ft, rev(ft)), c(errorbars$y.high, rev(errorbars$y.low)),
          col = adjustcolor(areacol,0.3), border=NA)
  arrows(x0=xlims[2], y0=errorbars$m.low, x1=xlims[2], y1=errorbars$m.high,
         code=3, #above and below arrows heads
         angle=90, #angle of the arrows heads (default 30)
         length = 0.1 #length of arrows heads
  )
  points(xlims[2], modernvalue_at_site[1],cex=0.5)
  text(xlims[1]-3000 ,ylims[2] - ylims[2]*0.05,paste0(s,', ',v))
} # loop on vars




