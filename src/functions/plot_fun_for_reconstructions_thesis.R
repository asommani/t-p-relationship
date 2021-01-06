### useful functions for plotting reconstructions with errors
source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))

plot_recons_with_error <- 
  function(s,v,m,reconstructions_with_errors, foss.meta, do_events=NULL, do_number=F, do_duration=NULL, hs_events=NULL, shifttext=4,cexi=1.5, xlims = c(73500,14700), ylims=NULL,
           Ps = c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR"), 
           textbelow=F, text = NULL, addmean=T, addsd=T
           
           ## add analogue quality
           ## numbered DO? done also hs events, but in the all together plot they are too small
  )
  {
    #reconstructions_with_errors, m, v, foss.meta, do_events=NULL
    if (v == 'MI'){ areacol <- 'darkolivegreen4'; meancol <- 'darkolivegreen'; ylabel <- ''
    } else if (v %in% Ts) {   areacol <- 'goldenrod3'; meancol <- 'goldenrod4'; ylabel <- paste0( '[°C]')
    } else { areacol <- 'lightskyblue3'; meancol <- 'lightskyblue4';ylabel <- paste0('[mm]')}
    ft <- as.numeric(colnames(reconstructions_with_errors[[m]][[v]][['rec']]))
    
    modernvalue_at_site <- foss.meta[[s]]$modern.clim.var.at.fossil.site[v,]
    m.low <- modernvalue_at_site[1] - modernvalue_at_site[2]
    m.high <- modernvalue_at_site[1] + modernvalue_at_site[2]
    
    toplot <- reconstructions_with_errors[[m]][[v]][['rec']]
    if (m %in% c('WA','WAPLS')){
      # usin loo as is least pessimistic
      rmsehigh <-  toplot['pred',] + mean(reconstructions_with_errors[[m]][[v]][['cv']][['l']]['RMSEP',])
      rmselow <-  toplot['pred',] - mean(reconstructions_with_errors[[m]][[v]][['cv']][['l']]['RMSEP',])
      
      if (v %in% Ps){ toplot[toplot < 0] <- 0; m.low[m.low<0]<-0; rmselow[rmselow<0]<-0;
      m.high[m.high<0] <- 0; rmsehigh[rmsehigh<0] <- 0} 
      
      if (is.null(ylims)){
        ylims <- c(min(min(toplot),m.low, rmselow),max(max(toplot),m.high,rmsehigh))
      }
    } else {
      if (v %in% Ps){ toplot[toplot < 0] <- 0; m.low[m.low<0]<-0; m.high[m.high<0] <- 0}
      if (is.null(ylims)){
        ylims <- c(min(min(toplot),m.low),max(max(toplot),m.high))
      }
    }
    
    plotdata <- add_NA_per_ISR(x=ft, y = reconstructions_with_errors[[m]][[v]][['rec']]['pred',], ISR_threshold = 800)
    
    
    plot(0,type='l', xlim=xlims*0.001, ylim=ylims,col=meancol, xlab ='',ylab='', xaxt='n', yaxt = 'n')

    if (m %in% c('WA','WAPLS')){
      polygon(c(ft*0.001, rev(ft*0.001)), c(rmsehigh, rev(rmselow)),
              col = adjustcolor( areacol,0.3), border=NA)
      polygon(c(ft*0.001, rev(ft*0.001)), c(toplot['highval',], rev(toplot['lowval',])),
              col = adjustcolor(areacol,0.6), border=NA) 
    } else {
      polygon(c(ft*0.001, rev(ft*0.001)), c(toplot['highval',], rev(toplot['lowval',])),
              col = adjustcolor(areacol,0.3), border=NA) 
    }
    if(addmean){
      abline(h=mean(plotdata$y,na.rm = T), col =adjustcolor(meancol,0.8), lty=2)
    }
    if(addsd){
      arrows(x0=xlims[1]*0.001-2, y0=mean(plotdata$y,na.rm = T)-sd(plotdata$y,na.rm = T),
              x1=xlims[1]*0.001-2, y1=mean(plotdata$y,na.rm = T)+sd(plotdata$y,na.rm = T),
             code=3, #above and below arrows heads
             angle=90, #angle of the arrows heads (default 30)
             length = 0.1 #length of arrows heads
             , col = 'maroon')
      points(xlims[1]*0.001-2, mean(plotdata$y,na.rm = T),cex=0.7,col = 'maroon')
      
      }
    
    lines(plotdata$x*0.001,plotdata$y ,'l', xlim=xlims*0.001, ylim=ylims,col=meancol, xlab ='',ylab='', xaxt='n', yaxt = 'n')
    
   
    axis(1,tcl=0.5, padj =-1.2, labels = F)
    #grid(col='gray80')
    
    
    arrows(x0=xlims[2]*0.001+1, y0=m.low, x1=xlims[2]*0.001+1, y1=m.high,
           code=3, #above and below arrows heads
           angle=90, #angle of the arrows heads (default 30)
           length = 0.1 #length of arrows heads
        )
    points(xlims[2]*0.001+1, modernvalue_at_site[1],cex=0.7)
    
    if (!is.null(text)){
    if (textbelow){
    text(xlims[1]*0.001 -4 - shifttext ,ylims[1] + (ylims[2]-ylims[1])*0.11,text, cex= cexi)
      
    } else {
    text(xlims[1]*0.001 -4 - shifttext ,ylims[2] - (ylims[2]-ylims[1])*0.07,text, cex= cexi)
    }
    }
    if (!is.null(do_events)){
      abline(v = do_events*0.001, lty=4, col=adjustcolor('gray78',1))
      if (do_number){
      #text(do_events[((1:length(do_events))-1)%%2==1]*0.001,ylims[1],labels = as.character(((1:length(do_events))-1)[((1:length(do_events))-1)%%2==1]))
        text(do_events*0.001,ylims[1],labels = as.character(((1:length(do_events))-1)))
      }
      
      axis(2,tcl=0.5, padj =-1.2, labels = F)
      axis(4,tcl=0.5, padj =-1.2, labels = F)
       if(!is.null(do_duration)){
         arrows(x0=do_events*0.001-do_duration*0.001, y0=ylims[1]+ (ylims[2]-ylims[1])*0.03, x1=do_events*0.001, y1=ylims[1]+ (ylims[2]-ylims[1])*0.03,
                code=3, #above and below arrows heads
                angle=30, #angle of the arrows heads (default 30)
                length = 0.02 #length of arrows heads
         )
       }
    } else {grid(col='gray80')
      axis(2,tcl=0.5, padj =-1.2, labels = F)
    }
    
    if (!is.null(hs_events)){
      # for (i in 1:dim(hs_events)[1]){
      #   colhs <- adjustcolor('salmon1',0.2)
      #   rect(hs_events[i,2],ylims[1], hs_events[i,1], ylims[2], col=colhs, border = NA)
      # }
      
      arrows(x0=hs_events[,2], y0=ylims[2], x1=hs_events[,1], y1=ylims[2],
             code=3, #above and below arrows heads
             angle=30, #angle of the arrows heads (default 30)
             length = 0.05 #length of arrows heads
      )
      text(rowMeans(hs_events),y= ylims[2]- (ylims[2]-ylims[1])*0.05 ,labels = paste0('H',as.character(1:dim(hs_events)[1])))
    } #hs_events
    
    
  } # end of function
#plot(0,type='l', xlim=xlims*0.001, ylim=ylims,col=meancol, xlab ='',ylab='', xaxt='n', yaxt = 'n')


addQanalogue <- function(Qanalogue, s, m, cex=0.5,pch=20, cols=c('tan1','red3')){
    if (m %in% c('WA','WAPLS')){
      anallistq <- Qanalogue[[s]][['WA']]
    } else { anallistq <- Qanalogue[[s]][['MAT']]}
    xq <- as.numeric(names(anallistq$poor_analogues)[anallistq$poor_analogues])*0.001
    points(xq,rep(ylims[1],length(xq)), col=cols[1],pch=20, cex=cex)
    xq <- as.numeric(names(anallistq$no_analogues)[anallistq$no_analogues])*0.001
    points(xq,rep(ylims[1],length(xq)), col=cols[2],pch=pch,cex=cex)
    #'yellow3'

}


find_shared_ylim <- function(s,v, foss.meta,reconstructions_with_errors,
                             models = c('MAT','WA','WAPLS'),
                             Ps = c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")
){
modernvalue_at_site <- foss.meta[[s]]$modern.clim.var.at.fossil.site[v,]
m.low <- modernvalue_at_site[1] - modernvalue_at_site[2]
m.high <- modernvalue_at_site[1] + modernvalue_at_site[2]

ylimitsranges <- array(dim=c(length(models),2), dimnames = list(models,c('ymin','ymax')))
for (m in models){
  #print(m)
  toplot <- reconstructions_with_errors[[m]][[v]][['rec']]
  
  if (m %in% c('WA','WAPLS')){
    # usin loo as is least pessimistic
    rmsehigh <-  toplot['pred',] + mean(reconstructions_with_errors[[m]][[v]][['cv']][['l']]['RMSEP',])
    rmselow <-  toplot['pred',] - mean(reconstructions_with_errors[[m]][[v]][['cv']][['l']]['RMSEP',])
    
    if (v %in% Ps){ toplot[toplot < 0] <- 0; m.low[m.low<0]<-0; rmselow[rmselow<0]<-0;
    m.high[m.high<0] <- 0; rmsehigh[rmsehigh<0] <- 0} 

    ylimitsranges[m,] <- c(min(min(toplot),m.low, rmselow),max(max(toplot),m.high,rmsehigh))
    #print(    ylimitsranges[m,])
  } else {
    if (v %in% Ps){ toplot[toplot < 0] <- 0; m.low[m.low<0]<-0; m.high[m.high<0] <- 0}
    ylimitsranges[m,] <- c(min(min(toplot),m.low),max(max(toplot),m.high))
    #print(    ylimitsranges[m,])
    
  }
}
return(range(ylimitsranges))
}


# return_errorbars <- function(arrayofmeanlowandhighval, modernvalue_at_site, 
#                              Ps=c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")
#                              ){
#   predictedvalues <- arrayofmeanlowandhighval['pred',]
#   y.low <- arrayofmeanlowandhighval['lowval',]
#   y.high <- arrayofmeanlowandhighval['highval',]
# if (v %in% Ps){
#   y.low[y.low < 0] <- 0
#   m.low <- max(modernvalue_at_site[1]-modernvalue_at_site[2],0, na.rm = T)
#   m.high <- modernvalue_at_site[1]+modernvalue_at_site[2]
# } else {
#   m.low <- modernvalue_at_site[1]-modernvalue_at_site[2]
#   m.high <- modernvalue_at_site[1]+modernvalue_at_site[2]
# }
# return(list(y.low=y.low,y.high=y.high,m.low=m.low,m.high=m.high))
# }

add_NA_per_ISR <- function(x,y, ISR_threshold=800){
  ISR <- x[-1] - x[-length(x)]
  no.indx.toNA <- sum(ISR > ISR_threshold, na.rm = T)
  if (no.indx.toNA>0){
    for (i in seq(no.indx.toNA)){
      ISR <- x[-1] - x[-length(x)]
      indextoapp <- which.max(ISR)
      print(ISR[indextoapp])
      x <- append(x, NA, after=indextoapp)
      y <- append(y, NA, after=indextoapp)
    }
  }
  return(list(x=x,y=y))
}


add_NA_per_ISR_for_matrix_y <- function(x,matry, ISR_threshold=800){
  require(tibble)
  ISR <- x[-1] - x[-length(x)]
  no.indx.toNA <- sum(ISR > ISR_threshold, na.rm = T)
  if (no.indx.toNA>0){
    for (i in seq(no.indx.toNA)){
      ISR <- x[-1] - x[-length(x)]
      indextoapp <- which.max(ISR)
      print(paste0('ISR:', ISR[indextoapp],', indx: ', indextoapp))
      x <- append(x, NA, after=indextoapp)
      matry <- cbind(matry[,1:indextoapp],rep(NA,dim(matry)[1]),matry[,(indextoapp+1):(dim(matry)[2])])
    }
  }
  return(list(x=x,matry=matry))
}

analogues_quality <- function(medians,quantiles){
  good_analogues <- medians < min(quantiles[1],0.2)
  print(paste0('% of good analogues:, ', round(sum(good_analogues)*100/length(medians),1)))
  
  poor_analogues <- medians > min(quantiles[1],0.2) & medians < min(quantiles[2],0.4)
  print(paste0('% of poor analogues:, ', round(sum(poor_analogues)*100/length(medians),1)))
  
  no_analogues <- medians > min(quantiles[2],0.4)
  print(paste0('% of no analogues:, ', round(sum(no_analogues)*100/length(medians),1)))
 
  return(list(good_analogues = good_analogues, poor_analogues = poor_analogues, no_analogues = no_analogues))
}


load_analogue_quality_for_the_fsites <-function(basedrive,training_ranges, sites){
  #######
  # load object anal_qualities_in_the_sites.Rdata with the qualities of the analogues for each time sample
  if (file.exists(file=paste0(basedrive,'/sirius/data/Processed_data/ranges/anal_qualities_in_the_sites.Rdata'))){
    load(file=paste0(basedrive,'/sirius/data/Processed_data/ranges/anal_qualities_in_the_sites.Rdata'))
  } else {
    source(paste0(basedrive,'/sirius/src/functions/analogs_even_spac_rmin_rmax_funs.R'))
    load(file=paste0(basedrive,'/sirius/data/Processed_data/ranges/quantiles_and_sq_distances.Rdata'))
    anal_qualities_in_the_sites <- list()
    for (s in sites){
      print(s)
      anal_dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=500)
      print('MAT')
      qandm <- allsites_quantandmedian_per_dist[[s]][[as.character(max(anal_dists))]]
      anal_quality_mat<- analogues_quality(qandm$medians,qandm$quantiles)
      print('WA, WAPLS')
      mediawa <- array(dim= c(length(anal_dists[-1]),length(qandm$medians)),dimnames= list(anal_dists[-1],names(qandm$medians)))
      quantwa <- array(dim= c(length(anal_dists[-1]),length(qandm$quantiles)),dimnames= list(anal_dists[-1],names(qandm$quantiles)))
      for (d in anal_dists[-1]){
        mediawa[as.character(d),] <- allsites_quantandmedian_per_dist[[s]][[as.character(d)]]$medians
        quantwa[as.character(d),] <- allsites_quantandmedian_per_dist[[s]][[as.character(d)]]$quantiles
      }
      anal_quality_wa <- analogues_quality(apply(mediawa, 2, mean),apply(quantwa, 2, mean))
      anal_qualities_in_the_sites[[s]] <- list(MAT=anal_quality_mat,WA=anal_quality_wa)
      save(anal_qualities_in_the_sites,file=paste0(basedrive,'/sirius/data/Processed_data/ranges/anal_qualities_in_the_sites.Rdata'))
    }
  }
  return(anal_qualities_in_the_sites)
}

summary_analogues_quality <- function(goodbool,poorbool,noanalbool){
  print(paste0('% of good analogues:, ', round(sum(goodbool)*100/length(goodbool),1)))
  print(paste0('% of poor analogues:, ', round(sum(poorbool)*100/length(poorbool),1)))
  print(paste0('% of no analogues:, ', round(sum(noanalbool)*100/length(noanalbool),1)))
}

get_real_h_dist <- function(s,v, foss.poll,foss.meta,modern.clim.db,modern.poll.db,basedrive, mis_transitions=  c(0  ,14700 , 27800,  59400,  73500, 130000)
){
  mod_ls <- readRDS(file = paste0(basedrive,"/sirius/datasets/Models_CV/",s,"/",v,"_",s,"_CV_WA_loo.rds"))
  training_ranges_first_guess <- readRDS(file=paste0(basedrive,'/sirius/data/Processed_data/ranges/training_ranges_first_guess.rds'))
  
  miny = mis_transitions[2];maxy = mis_transitions[5]
  xlims <- c(maxy,miny)
  
  fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
  fcoord <- foss.meta[[s]]$coord
  mod.poll <- mp <- modern.poll.db[[s]]
  mod.clim <- mc <- modern.clim.db[[s]]
  xd <- seq(training_ranges_first_guess[[s]][1],training_ranges_first_guess[[s]][2], by=50)
  vmranges <- rep(NA, length(xd)) #h determined with variogram
  names(vmranges) <- xd
  for (d in seq(length(xd))){
    mod_l <- mod_ls[[d]]
    #residuals of the WA cv
    wa.resid <- residuals(mod_l, cv = TRUE)
    #detrend to remove edge effects (loess with span = 0.1) 
    mdata <- space_restriction_on_mp_and_mc(mp= mod.poll,mc=mod.clim, fcoord  = fcoord, dist=xd[d], abovelat = 25)
    detrended_resid <- resid(loess(wa.resid[, 1] ~  mdata$mc[,v], span = 0.1))
    #copy meta data and add coordinate system
    mod.clim_c <- mdata$mc
    coordinates(mod.clim_c) <- ~ Longitude + Latitude
    proj4string(mod.clim_c) <- CRS("+proj=longlat +datum=WGS84")
    #variogram of the detrended residuals of the WA model 
    # variogram from the library `gstats
    variogr <- variogram(detrended_resid ~ 1, data = mod.clim_c)
    #Fitting a spherical variogram (partial sill, range and nugget are approximately estimated from the empirical variogram)
    vm <- fit.variogram(variogr, vgm(psill = NA, "Sph",nugget =  0.5))
    print(paste0(xd[d],'km ~ variogram h: ',round(vm$range[2],0) ))
    # h too big take the half of the max dist
    vmranges[d] <- round(vm$range[2],0)
  } #loop on distances for h determination
  return(vmranges)
}

