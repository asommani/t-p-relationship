#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
# basedrive = '/Users/annarella/Dropbox'
# load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))
# load(paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/saved_WAPLS_models/MNTrecons_Tann_Tjja_Pann_all_taxa_all_sites_and_selected.Rdata'))
#load(paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_modernclimate.Rdata'))
################################################



plot_components <- function(Prediction, type, title="",
                            x=as.numeric(rownames(MNT_prc))*0.001,
                            components.to.plot = c(1,2,3), 
                            colscomp = c("black","blue",'red','yellow','chocolate4'),
                            add_mod_clim = TRUE, which_mod_clim=c("ClimExpl","CRU"),mod.clim.site = NULL,
                            positive_time = TRUE, legend.pos = 'top',
                            NA_for_time_in_ka = 2, 
                            comp.ranges = FALSE, mean.line = FALSE,
                            alphav = c(0.7,0.7,0.7,0.5,0.5), 
                            xlimi= c(10,100), ylimi=NULL,
                            line.type = "l" , pch.type = 20, cex.pch = 0.3,
                            legendbool = TRUE, yaxis = TRUE){
  require(scales)
  require(tibble)
  
  ISR <- x[-1] - x[-length(x)]
  index_to_which_append <- which( ISR > NA_for_time_in_ka)
  #print(index_to_which_append)
  
  if (length(index_to_which_append) == 1){
    x <- append(x, NA, index_to_which_append)
    Prediction$fit <- as.matrix(add_row(as.data.frame(Prediction$fit), .after = index_to_which_append))
  } else if (length(index_to_which_append) > 1){
    for (i in c(1:length(index_to_which_append))){
      #print(paste0(index_to_which_append[i],'; i=',i))
      x <- append(x, NA, index_to_which_append[i])
      Prediction$fit <- as.matrix(add_row(as.data.frame(Prediction$fit), .after = index_to_which_append[i]))
      index_to_which_append <- index_to_which_append + 1
    }
  }
  
  
  if (positive_time){
    xlimi = rev(xlimi)
  } else {
    xlimi = xlimi
  }
  
  if (add_mod_clim){
  if (is.null(mod.clim.site)){
    mod.clim.site = Monticchio
  }
  }
  if(is.null(ylimi)){
    ylimi = c(min(apply(Prediction$fit,2,range,na.rm = TRUE))-1,max(apply(Prediction$fit,2,range,na.rm = TRUE))+1)
  } else {ylimi = ylimi}
  
  # type = "Tann" "Tdjf" "Tmam" "Tjja" "Tson" "Tjan" "Tfeb" "Tmar" "Tapr" "Tmay" "Tjun" "Tjul" "Taug" "Tsep" "Toct" "Tnov" "Tdic"
  # "Pann" "Pdjf" "Pmam" "Pjja" "Pson" "Pjan" "Pfeb" "Pmar" "Papr" "Pmay" "Pjun" "Pjul" "Paug" "Psep" "Poct" "Pnov" "Pdic"
  if (substr(type,1,1)=="P"){ylab ='Precipitation [mm]'} else if (substr(type,1,1) =='T'){ylab='Temperature [C]'
  } else if (substr(type,1,2)=='MT'){ylab='Temperature [C]'} else if (substr(type,1,2)=='MP'){ylab ='Precipitation [mm]'}
  else if (substr(type,1,4)=='logP'){ylab='Precipitation [mm]'} 
  if (is.null(title)){title = ""} else if (title == ""){title = type}
  require(scales)
  
  #base plot
  plot(0,type = line.type, col='black',
       ylim =ylimi,
       xlim= xlimi,
       main = title,
       xaxt='n', yaxt='n', xlab = 'ka',ylab=ylab)
  xtick<-seq(0,100, by=5)
  axis(1, at=xtick, labels = FALSE)
  xlab <- seq(0,100, by=10)
  axis(1, at=xlab, labels = TRUE)
  
  if (yaxis){axis(2)
  if (substr(type,1,1) =='T' | substr(type,1,2)=="MT"){ #temperature case
    ytick<-seq(round(ylimi[1],0),round(ylimi[2],0), by=1)
    axis(2, at=ytick, labels = FALSE)
  }
  }
  
  for (i in components.to.plot){
  lines(x,Prediction$fit[,i],type = line.type, col=alpha(colscomp[i],alphav[i]), pch = pch.type, cex = cex.pch)
    if (comp.ranges){abline(h = range(Prediction$fit[,i],na.rm = TRUE), col = alpha(colscomp[i],alphav[i]))}
    if (mean.line){abline(h = mean(Prediction$fit[,i],na.rm = TRUE), col = alpha(colscomp[i],0.4),lty = 3)}
    
  }
  
  if (add_mod_clim){
    add_Modern_climate(mod.clim.site,type,which_mod_clim)
  }
  
  if (legendbool){
  legendlab=c("1st comp",'2nd comp','3rd comp','4th comp','5th comp')
  
  legend('top', legend=legendlab[components.to.plot],
         col=colscomp[components.to.plot], lty=1, cex=0.7,bg ='white',box.col = alpha('black',0.2))
  }
}


add_Modern_climate <- function(Monticchio, type, which_mod_clim, cols = c('darkolivegreen2','darkolivegreen3')){
  if (substr(type,1,1)=="P" | substr(type,1,2)=="MP" | substr(type,1,4)=="logP" | substr(type,1,5)=="logMP"){
    offset_text = 20
    if (substr(type,1,4)=="logP" | substr(type,1,5)=="logMP"){type <- substr(type,4,7)}
    if ("ClimExpl" %in% which_mod_clim){
      abline(h=Monticchio$Prec_ClimExpl[1,type],col=cols[1])
      text(x = 100,y= Monticchio$Prec_ClimExpl[1,type]-offset_text,labels='ClimExpl',offset =0, col=cols[1],cex=0.5)
      min_clim_expl = max(Monticchio$Prec_ClimExpl[1,type]-Monticchio$Prec_ClimExpl[2,type],0)
      rect(0,min_clim_expl ,110,Monticchio$Prec_ClimExpl[1,type]+Monticchio$Prec_ClimExpl[2,type], col = alpha(cols[1],0.2), border = NA)
      
    }
    if ("CRU" %in% which_mod_clim){
      abline(h=Monticchio$Prec_CRU[1,type],col=cols[2])
      text(x = 100,y= Monticchio$Prec_CRU[1,type]+offset_text,labels='CRU',offset =0, col=cols[2],cex=0.5)
      min_cru = max(Monticchio$Prec_CRU[1,type]-Monticchio$Prec_CRU[2,type],0)
      rect(0, min_cru,110,Monticchio$Prec_CRU[1,type]+Monticchio$Prec_CRU[2,type], col = alpha(cols[2],0.2), border = NA)
    
    }
    } else if (substr(type,1,1) =='T' | substr(type,1,2)=="MT"){
    offset_text = 0.3
    if ("ClimExpl" %in% which_mod_clim){
      abline(h=Monticchio$Temp_ClimExpl[1,type],col=cols[1])
      text(x = 100,y= Monticchio$Temp_ClimExpl[1,type] -offset_text,labels='ClimExpl',offset =0, col=cols[1],cex=0.5)
      rect(0, Monticchio$Temp_ClimExpl[1,type]-Monticchio$Temp_ClimExpl[2,type],110,Monticchio$Temp_ClimExpl[1,type]+Monticchio$Temp_ClimExpl[2,type],col = alpha(cols[1],0.2), border = NA)
      
    }
    if ("CRU" %in% which_mod_clim){
      abline(h=Monticchio$Temp_CRU[type],col=cols[2])
      text(x = 100,y= Monticchio$Temp_CRU[type]+offset_text,labels='CRU',offset =0, col=cols[2],cex=0.5)
      }
  } 
  # else  if (substr(type,1,4)=="logP" | substr(type,1,5)=="logMP"){
  #   type <- substr(type,4,7)
  #   offset_text = 20
  #   if ("ClimExpl" %in% which_mod_clim){
  #     abline(h=Monticchio$Prec_ClimExpl[1,type],col='darkolivegreen3')
  #     text(x = 100,y= Monticchio$Prec_ClimExpl[1,type]-offset_text,labels='ClimExpl',offset =0, col='darkolivegreen3',cex=0.5)
  #     min_clim_expl = max(Monticchio$Prec_ClimExpl[1,type]-Monticchio$Prec_ClimExpl[2,type],0)
  #     rect(0,min_clim_expl ,110,Monticchio$Prec_ClimExpl[1,type]+Monticchio$Prec_ClimExpl[2,type], col = alpha("olivedrab3",0.2), border = NA)
  #     
  #   }
  #   if ("CRU" %in% which_mod_clim){
  #   abline(h=Monticchio$Prec_CRU[1,type],col='darkolivegreen4')
  #   text(x = 100,y= Monticchio$Prec_CRU[1,type]+offset_text,labels='CRU',offset =0, col='darkolivegreen4',cex=0.5)
  #   min_cru = max(Monticchio$Prec_CRU[1,type]-Monticchio$Prec_CRU[2,type],0)
  #   rect(0, min_cru,110,Monticchio$Prec_CRU[1,type]+Monticchio$Prec_CRU[2,type], col = alpha("darkolivegreen4",0.2), border = NA)
  #   
  #   }
  # }
}

scatt_plot_MP_vs_rec <- function(x_var,y_var,EMPD_climate_meta,reconstructions,name_ts = 'EMPD',name_fp = 'MNT', comp.to.plot = c(1:5),
                                 cols= c('darkgray',"black","blue",'red','gold','chocolate4'),legendbool=TRUE,legend.pos = 'topright',alphav = c(0.5,0.5,0.5,0.3,0.3,0.3)){
  require(scales)
  plot(EMPD_climate_meta[,x_var],EMPD_climate_meta[,y_var],pch=20,
       main=paste0(y_var,' ~ ', x_var, ' ',name_ts,' and ',name_fp,' recon.'),col=alpha(cols[1],alphav[1]),
       xlab = x_var,ylab=y_var,ylim = range(range(EMPD_climate_meta[,y_var]),range(reconstructions[[y_var]]$fit)),
       xlim =range(range(EMPD_climate_meta[,x_var]),range(reconstructions[[x_var]]$fit)))
  for (i in comp.to.plot){
    points(reconstructions[[x_var]]$fit[,i],reconstructions[[y_var]]$fit[,i],
           pch=20,col = alpha(cols[i+1],alphav[i+1]))
  }
  if (legendbool==TRUE){
    legendlab <- c("EMPD","1st comp",'2nd comp','3rd comp','4th comp','5th comp')
    cols_legend <- c(alpha(cols[1],alphav[1]),alpha(cols[2],alphav[2]),alpha(cols[3],alphav[3]),alpha(cols[4],alphav[4]),alpha(cols[5],alphav[5]),alpha(cols[6],alphav[6]))
    
    legend(legend.pos, legend=legendlab[c(1,comp.to.plot+1)], col=cols_legend[c(1,comp.to.plot+1)], pch=20, cex=0.7,bg ='white',box.col = alpha('black',0.2))
  }
}











## commented_out: old vertion of plot_components
#####
# plot_components <- function(Prediction,type, title,x=as.numeric(rownames(MNT_prc))*0.001,add_mod_clim = TRUE, positive_time = TRUE){
#   require(scales)
#   if (positive_time){
#     xlimi = rev(c(10,100))
#   } else {
#     xlimi = c(10,100)
#   }
#   # type = "Tann" "Tdjf" "Tmam" "Tjja" "Tson" "Tjan" "Tfeb" "Tmar" "Tapr" "Tmay" "Tjun" "Tjul" "Taug" "Tsep" "Toct" "Tnov" "Tdic"
#   # "Pann" "Pdjf" "Pmam" "Pjja" "Pson" "Pjan" "Pfeb" "Pmar" "Papr" "Pmay" "Pjun" "Pjul" "Paug" "Psep" "Poct" "Pnov" "Pdic"
#   if (substr(type,1,1)=="P"){ylab ='Precipitation [mm]'} else if (substr(type,1,1) =='T'){ylab='Temperature [C]'}
#   if (!is.null(title)){title = paste0(type,' ',title)}
#   require(scales)
#   plot(x,Prediction$fit[,1],'l', col='black',
#        ylim =c(min(apply(Prediction$fit,2,range))-1,max(apply(Prediction$fit,2,range))+1),
#        xlim= xlimi,
#        main = title,
#        xaxt='n', xlab = 'ka',ylab=ylab)
#   axis(1, at=c(10,20,30,40,50,60,70,80,90,100))
#   lines(x,Prediction$fit[,2],'l', col=alpha('chocolate4',0.5))
#   lines(x,Prediction$fit[,3],'l', col=alpha('blue',0.5))
#   lines(x,Prediction$fit[,4],'l', col=alpha('red',0.5))
#   lines(x,Prediction$fit[,5],'l', col=alpha('yellow',0.5))
#   abline(h = range(Prediction$fit[,1]), col = alpha('black',0.8))
#   abline(h = range(Prediction$fit[,2]), col = alpha('chocolate4',0.5))
#   abline(h = range(Prediction$fit[,3]), col = alpha('blue',0.5))
#   abline(h = range(Prediction$fit[,4]), col = alpha('red',0.5))
#   abline(h = range(Prediction$fit[,5]), col = alpha('yellow',0.5))
#   if (add_mod_clim == TRUE){
#     add_Modern_climate(Monticchio,type)
#   }
#   legend('top', legend=c("1st comp",'2nd comp','3rd comp','4th comp','5th comp'),
#          col=c("black",'chocolate4', "blue",'red','yellow'), lty=1, cex=0.7,bg ='white',box.col = alpha('black',0.2))
# }
#####