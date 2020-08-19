# Modern Pollen database plotting functions

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'




library(corrplot)
library(RColorBrewer)
library(pals)
library(maps)
library(scales)
library(TeachingDemos) #subplot
library(arm)
library(plotfunctions)
source(paste0(basedrive, "/sirius/scr/functions/plot_color_schemes.R"))
rm(col_ipcc_sequential_green)

'%!in%' <- function(x,y)!('%in%'(x,y))


# var name can be c('MTWA','MTCO','MPWT','MPDR')
plot_extreme_months <- function(var.name,MP_climate, return.index = FALSE, do.plot = TRUE, cex.hist.names = 0.4){
  if (var.name %in% c('MTWA')){
    MP_monthly_values_all_year <- MP_climate[,c("Tjan", "Tfeb", "Tmar", "Tapr" ,"Tmay", "Tjun", "Tjul", "Taug", "Tsep" ,"Toct", "Tnov", "Tdec")]
    index.var <- apply(MP_monthly_values_all_year, 1, which.max) #find maximum Temp index
  } else if (var.name %in% c('MTCO')){
    MP_monthly_values_all_year <- MP_climate[,c("Tjan", "Tfeb", "Tmar", "Tapr" ,"Tmay", "Tjun", "Tjul", "Taug", "Tsep" ,"Toct", "Tnov", "Tdec")]
    index.var <- apply(MP_monthly_values_all_year, 1, which.min) # find minimum Temp index
  } else if (var.name %in% c('MPWT')){
    MP_monthly_values_all_year <- MP_climate[,c("Pjan", "Pfeb", "Pmar" ,"Papr" ,"Pmay", "Pjun", "Pjul" ,"Paug" ,"Psep", "Poct", "Pnov", "Pdec")]
    index.var <- apply(MP_monthly_values_all_year, 1, which.max) #find maximum Prec index
  } else if (var.name %in% c('MPDR')){
    MP_monthly_values_all_year <- MP_climate[,c("Pjan", "Pfeb", "Pmar" ,"Papr" ,"Pmay", "Pjun", "Pjul" ,"Paug" ,"Psep", "Poct", "Pnov", "Pdec")]
    index.var <- apply(MP_monthly_values_all_year, 1, which.min) # find minimum Prec index
  } else {return(print('Error, invalid var.name'))}
  
  MP_longs <- MP_climate[,'Longitude']
  MP_lats <- MP_climate[,'Latitude']
  
  if (do.plot == TRUE){
    color_months <- c('deepskyblue','dodgerblue4','darkolivegreen1','chartreuse4','lightgreen','palevioletred1','red4','red','khaki','yellow','navajowhite1','dodgerblue1')
    
    plot(c(round(min(MP_longs)-5,0), round(max(MP_longs)+5,0)), c(round(min(MP_lats)-12,0), round(max(MP_lats)+3,0)), type = "n", xlab="longitude [°E]", ylab="latitude [°N]", main=paste0(var.name,' month'))
    map(database = "world", add = TRUE, col = "black", interior = FALSE)
    points(MP_longs,MP_lats, pch=21, bg = alpha(color_months[index.var],0.9))
    length(levels(factor(index.var)))
    legend('bottomright', legend=levels(factor(index.var)),
           col =color_months[as.numeric(levels(factor(index.var)))],
           pch=20, cex=0.7,bg='white',box.col = alpha('black',0.2))
    subplot(barplot(summary(factor(index.var)),
                    col= 'darkcyan',axes=FALSE, width = 0.25, xlim = c(0,8),cex.names = cex.hist.names) ,
            x=grconvertX(c(0.0,0.50), from='npc'),
            y=grconvertY(c(0.07,0.22), from='npc'),
            type='fig', pars=list( mar=c(0.5,0.5,0,0)+0.1))
  }
  if (return.index == TRUE){return(index.var)}
}




plot_temperature_gradient <- function(var, MP_climate, hist.inplot = TRUE){

colT <- rev(col_ipcc_temperature(800)) 
MP_longs <- MP_climate[,'Longitude']
MP_lats <- MP_climate[,'Latitude']

plot(c(round(min(MP_longs)-5,0), round(max(MP_longs)+5,0)), c(round(min(MP_lats)-15,0), round(max(MP_lats)+3,0)), type = "n", xlab="longitude [°E]", ylab="latitude [°N]", main=paste0(var))
map(database = "world", add = TRUE, col = "black", interior = FALSE)
values <- abs(round(MP_climate[,var]*10,0)-400) #centering at 400 and taking the mean value
values[which(values > 800)] <- 800
points(MP_longs,MP_lats, 
       pch=21, 
       bg = colT[values]) 
gradientLegend(valRange=c(-40,40),pos=0.15, side=4, color = rev(colT), nCol=800, pos.num = 2)
if (hist.inplot){
  subplot(hist(MP_climate[,var],breaks = 40, main = '',col='cyan4',cex.axis =0.6,cex.lab=0.6,ylab='',xlab = '[°C]'), 
          x=grconvertX(c(0.04,0.35), from='npc'),
          y=grconvertY(c(0.06,0.22), from='npc'),
          type='fig', pars=list( mar=c(0.5,0.5,0,0)+0.1))
}
}

color_precip_by_quart <- function(p_variable){
  colors <- c(col_ipcc_precip(10)[2:7],col_ipcc_precip(18)[c(14,15,16)],col_ipcc_sequential_blue(10)[c(6,8,9)])
  sommario <-   summary(p_variable)
  colpoints <- rep(NA,length(p_variable)) #
  for (i in c(1:length(p_variable))){
    if (p_variable[i] <= ((sommario[2]-sommario[1])/3)+sommario[1]){colpoints[i]<- colors[1]}
    else if (p_variable[i] <= ((sommario[2]-sommario[1])*2/3)+sommario[1]){colpoints[i]<-colors[2]}
    else if (p_variable[i] <= sommario[2]){colpoints[i]<-colors[3]} #1st Quartile
    else if (p_variable[i] <= ((sommario[3]-sommario[2])/3)+sommario[2]){colpoints[i]<-colors[4]}
    else if (p_variable[i] <= ((sommario[3]-sommario[2])*2/3)+sommario[2]){colpoints[i]<-colors[5]}
    else if (p_variable[i] <= sommario[3]){colpoints[i]<-colors[6]} #median
    else if (p_variable[i] <= ((sommario[5]-sommario[3])/3)+sommario[3]){colpoints[i]<-colors[7]}#!
    else if (p_variable[i] <= ((sommario[5]-sommario[3])*2/3)+sommario[3]){colpoints[i]<-colors[8]}
    else if (p_variable[i] <= sommario[5]){colpoints[i]<- colors[9]} #3rdQU
    else if (p_variable[i] <= ((sommario[6]-sommario[5])/3)+sommario[5]){colpoints[i]<-colors[10]}#!
    else if (p_variable[i] <= ((sommario[6]-sommario[5])*2/3)+sommario[5]){colpoints[i]<-colors[11]}
    else if (p_variable[i] <= sommario[6]){colpoints[i]<-colors[12]} 
  }
  return(colpoints)
}

plot_precip_gradient <- function(var, MP_climate,log = FALSE, col_by_quartiles= FALSE, hist.inplot = TRUE,ipcc_pal=TRUE, pal= rev(linearl(20))){

  
  MP_longs <- MP_climate[,'Longitude']
  MP_lats <- MP_climate[,'Latitude']
  
  if (!col_by_quartiles){  
    if (var %in% c('MPWA','MPCO','MPWT','MPDR',"Pjan", "Pfeb", "Pmar" ,"Papr" ,"Pmay", "Pjun", "Pjul" ,"Paug" ,"Psep", "Poct", "Pnov", "Pdec")){
      range_legend <-  round(max(MP_climate[,'MPWT']),0)
      nprec <- round(max(MP_climate[,'MPWT']),0)
      if (log){ nprec <- round(log(max(MP_climate[,'MPWT']))*100,0)
      range_legend <- round(log(max(MP_climate[,'MPWT'])),0)
      }
    } else if (var %in% c("Pdjf" ,"Pmam","Pjja","Pson")){ 
      range_legend <- round(max(MP_climate[,c("Pdjf" ,"Pmam","Pjja","Pson")]))
      nprec <- round(max(MP_climate[,c("Pdjf" ,"Pmam","Pjja","Pson")]),0)
      if (log){ nprec <- round(log(max(MP_climate[,c("Pdjf" ,"Pmam","Pjja","Pson")]))*100,0)
      range_legend <- round(log(max(MP_climate[,c("Pdjf" ,"Pmam","Pjja","Pson")])),0)
      }
    } else if (var == 'Pann'){
      range_legend <- round(max(MP_climate[,c('Pann')]),0)
      nprec <- round(max(MP_climate[,c('Pann')]),0)
      if (log){ nprec <- round(log(max(MP_climate[,c("Pann")]))*100,0)
      range_legend <- round(log(max(MP_climate[,'Pann'])),0)
      }
    }
    
    if (ipcc_pal){
    colP <- col_ipcc_sequential_blue(nprec)
    } else {colP <- colorRampPalette(pal)(nprec)}
    
    if (log){bgs <- colP[round(log(MP_climate[,var]+1)*100,0)]
    main = 'log'
    } else {bgs <- colP[round(MP_climate[,var]+1,0)]
    main = ''
    }
    
    plot(c(round(min(MP_longs)-5,0), round(max(MP_longs)+5,0)), c(round(min(MP_lats)-15,0), round(max(MP_lats)+3,0)), type = "n", xlab="longitude [°E]", ylab="latitude [°N]", main=paste0(var,' ',main))
    map(database = "world", add = TRUE, col = "black", interior = FALSE)
    points(MP_longs,MP_lats, 
           pch=21, 
           bg = bgs) 
    gradientLegend(valRange=c(0,range_legend),pos=0.15, side=4, color = colP, nCol=nprec, pos.num = 2)
    
    if (hist.inplot){
      if (log){values <- log(MP_climate[,var])} else {values<- MP_climate[,var]}
      subplot(hist(values,breaks = 40, main = '',col='cyan4',cex.axis =0.6,cex.lab=0.6,ylab='',xlab = '[mm]'), 
              x=grconvertX(c(0.04,0.35), from='npc'),
              y=grconvertY(c(0.06,0.22), from='npc'),
              type='fig', pars=list( mar=c(0.5,0.5,0,0)+0.1))
    }
  } else if (col_by_quartiles){
    bgs <- color_precip_by_quart(MP_climate[,var])
    plot(c(round(min(MP_longs)-5,0), round(max(MP_longs)+5,0)), c(round(min(MP_lats)-15,0), round(max(MP_lats)+3,0)), type = "n", xlab="longitude [°E]", ylab="latitude [°N]", main=paste0(var,' quartiles'))
    map(database = "world", add = TRUE, col = "black", interior = FALSE)
    points(MP_longs,MP_lats, 
           pch=21, 
           bg = bgs) 
    cols_legend <- c(col_ipcc_precip(10)[c(2:4,6,7,8)],col_ipcc_precip(18)[c(14,15,16)],col_ipcc_sequential_blue(10)[c(6,8,9)])
    gradientLegend(valRange=c(0,1),pos=0.15, side=4, color = cols_legend, nCol=12, pos.num = 2)
    if (hist.inplot){  
    subplot(hist(MP_climate[,var],breaks = 40, main = '',col='cyan4',cex.axis =0.6,cex.lab=0.6,ylab='',xlab = '[mm]'),
            x=grconvertX(c(0.04,0.35), from='npc'),
            y=grconvertY(c(0.06,0.22), from='npc'),
            type='fig', pars=list( mar=c(0.5,0.5,0,0)+0.1))
    }
    
  }  
}

hist_with_summary <- function(value, main=NULL,lwd =2){
  if (is.null(main)){mainstr <- paste0(deparse(substitute(value))) 
  }else{mainstr <- main}
  hist(value, breaks = 40,main=mainstr, col= 'cyan4',ylab='',xlab = '[mm]')
  abline(v = summary(value)[3], col = 'red',lwd=lwd)
  abline(v = summary(value)[4], col = 'red4',lwd=lwd)
  abline(v = summary(value)[2], col = 'blue',lwd=lwd)
  abline(v = summary(value)[5], col = 'blue',lwd=lwd)
  legend('topright', legend=c('1st Qu.','Median','Mean','3rd Qu'),
         col = c('blue','red','red4','blue'),
         lty=1, cex=0.7,bg='white',box.col = alpha('black',0.2))
}
  

