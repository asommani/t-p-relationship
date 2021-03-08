###3 Synthesis power spectra
basedrive = '/Users/annarella/Dropbox'
steep_err_arr<-readRDS(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/PSD_scalings_millennialorb.rds'))

plottedd_steep_err_arr <- readRDS(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/PSD_scalings_all_ts_recs.rds'))
# correction with only plotted betas:
steep_err_arr[,,,c('WA','WAPLS','MAT')] <- plottedd_steep_err_arr[,,,c('WA','WAPLS','MAT')]



#basedrive="/stacywork"

source(paste0(basedrive,'/sirius/src/functions/plot_fun_for_reconstructions_thesis.R'))



#import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))


models <- c('WA','WAPLS','MAT',names(lclimatem_wfilt))


#### test with inclined lines

colclimods <- c("#CC79A7", "#009E73",'blue2',"#D55E00" )
colrecs <- c('#648FFF','#DC267F','#FFB000') #
colmodels <- c(colrecs,colclimods)




#### Do big synthesis plot



index <- paste0(rep(models, length(sites)),'_',rep(sites,each=length(models)))

modelssensitiv <- array(dim=c(2,length(index),2),dimnames = list(dimnames(steep_err_arr)[[2]],index,dimnames(steep_err_arr)[[3]]))

for (s in sites){
  for (m in models){
    for (v in dimnames(steep_err_arr)[[2]]){
      modelssensitiv[v,paste0(m,'_',s),] <- steep_err_arr[s,v,,m]
    }
  }
}





test <- c(1,1.5,2,3.5,4,4.5,5) #position of points first concept 



a<-1
# points
xndata <- length(sites) # number of x different object in x axis
rec_sim_div <- rep(2.75,xndata)+ c(0:(xndata-1))*(test[length(test)]+1)


posvect <- a*(rep((test[length(test)]+1)*(c(1:xndata)-1),each= length(test))+ rep(test,xndata))
# divisions

length(posvect)
# 
# masksim <- seq(2,14,by=2)
# maskrec <- seq(1,13,by=2)

moddata <- a*(test[length(test)]+1)*(c(1:(xndata-1)))

# extramodern data point 


xlims<- a*c(0.5,max(posvect) + 0.5)

posbottomtxt <- moddata - 3


cexleg<-1.4
cexi <- 1.4 #balls
cexitx <- 1.2 #lateral text
cex.bottom.tx <- 1.5 #bottom text
len.bar.arrows <- 0.06
pch.rec <- 20
pch.sim <-4
lwdi <- 1
pchs <- rep(c(15,19,17,3,4,7,9), length(sites))
cols <- rep(colmodels,length(sites))
col_CRU <- 'black'
colCC <- 'red'
coleqev <- 'forestgreen'
widthp <- 7
prop <- 1.3

# modelssensitiv['TUL','WA_>10000',,] <-NA
# modelssensitiv['LIT','WA_>10000',,] <-NA
# 
# modelssensitiv['FAR','WA_>10000',,] <-NA
# modelssensitiv['FAR','WA_>5000',,] <-NA
# modelssensitiv['FAR','WA_>2000',,] <-NA
# 
# modelssensitiv[,'MIS_>10000',,] <-NA
# modelssensitiv[,'MIS_>5000',,] <-NA
# modelssensitiv[,'MIS_>2000',,] <-NA
logsi<-F


widthp <- 7
#prop <- 1.3
#pdf(paste0(basedrive,"/sirius/plots/plot_thesis/synthesis_PSD_scalings.pdf"), width = widthp, height = (widthp*prop))
#prop <- 1
#pdf(paste0(basedrive,"/sirius/plots/plot_thesis/synthesis_PSD_scalings2.pdf"), width = widthp, height = (widthp*prop))

prop <- 0.8
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/synthesis_PSD_scalings3.pdf"), width = widthp, height = (widthp*prop))


par(mfrow=c(4,1),mar = c(0,0,0,0),cex.axis=cexi,cex.lab=cexi, oma = c(3.5,7,0,2))



ylims <- apply(rbind(apply(modelssensitiv[,,1]-modelssensitiv[,,2],1,range, na.rm=T),apply(modelssensitiv[,,1]+modelssensitiv[,,2],1,range, na.rm=T)),
               2,range, na.rm=T)


plot(NULL,axes = FALSE,ylim=ylims[,1],xlim=xlims) #xaxs = 'i',yaxs = 'i')
# -0.69,

pos <- legend('bottomleft', legend = c(models[1:3],models[4:7]),
              col= c(colmodels[1:3],colmodels[4:7]),
              pch = c(15,16,17,3,4,7,9),
              pt.cex=1.7,bty='n', ncol=7,cex=cexleg)

# pos <- legend('bottomleft', legend = c(models[1:3],NA,models[4:7]),
#               col= c(colmodels[1:3],NA,colmodels[4:7]),
#               pch = c(15,16,17,NA,3,4,7,9),
#               pt.cex=1.7,bty='n', ncol=8,cex=cexleg)
#legend(x=pos$rect$w,y= pos$rect$top, legend= c('CRU observations (1901-2019) at loc.','Causius-Clapeyron range','Equilibrium evapotranspiration range')
 #      , col=c(col_CRU,colCC,coleqev), pch=c(1,NA,NA), lty=c(NA,1,1),bty='n', pt.cex=1.7,cex=cexleg)
#toadd <- c(pos$text$x[4],pos$text$y[4])
#points(c(toadd[1]-3.1,toadd[1]-2.1),c(toadd[2],toadd[2]),cex=1.7,col=colmodels[1:2])

for (v in c('Pann','Tann')){
  #toadd <- c(pos$text$x[length(pos$text$x)],pos$text$y[length(pos$text$x)])
  #points(c(toadd[1]-1.5,toadd[1]-2.3),c(toadd[2],toadd[2]),cex=1.8,col=colmodels[1:2])
  if (logsi){
  plot(NULL,xaxt='n',ylim=ylims[,v],xlim=xlims,xlab = '',yaxt='n',log='y') #xaxs = 'i',yaxs = 'i')
    abline(h = lgrid(exp.from = -1, exp.to = 1), col='grey92',lty=2)
    axis(2,las=1) #numbers
    
  } else {
    plot(NULL,xaxt='n',ylim=ylims[,v],xlim=xlims,xlab = '',yaxt='n') #xaxs = 'i',yaxs = 'i')
    abline(h = seq(0,4,by=0.5), col='grey92',lty=2)
    abline(h = seq(0,4,by=1), col='grey88',lty=2)
    axis(2,las=1, at=c(0,1,2,3)) #numbers
    axis(2, labels=F, at =seq(0,4,by=0.5)) #ticks
    
    
  }
  abline(v = moddata,lty=1,col='grey')
  abline(v = rec_sim_div,lty=2,col='grey85')

  if (v =='Tann'){
  mtext(expression(beta[Tann]),side = 2, line = 3.5, cex=cexitx,las=1,padj=-1.8)
  } else {   mtext(expression(beta[Pann]),side = 2, line = 3.5, cex=cexitx,las=1,padj=-1.8)

    
  }
  #mtext(expression(frac(1,'yr')),side = 2, line = 3.5, cex=cexitx*0.8,las=1)
  
  #axis(2, at=0, labels=F, tck=-0.1) #biggerone at 0

  
  points(posvect, modelssensitiv[v,,1], col =colmodels,
         pch=pchs, cex=cexi, lwd=lwdi)
  arrows(x0=posvect, x1=posvect, y0=modelssensitiv[v,,1]+modelssensitiv[v,,2],y1=modelssensitiv[v,,1]-modelssensitiv[v,,2],
         col=adjustcolor(colmodels,0.6), length = 0.05,angle=90,code=3)
  

  #points(extramodern,Cru_sites_sensitivities[s,2,1], col= colCC,cex=cexi)
  #points(extramodern,Cru_sites_sensitivities[s,3,1], col= coleqev,cex=cexi)
  
}



### Pann/ Tann


fracs <- modelssensitiv['Pann',,1]/ modelssensitiv['Tann',,1]
fracs_err <- fracs * sqrt( ((modelssensitiv['Tann',,2]/ modelssensitiv['Tann',,1])^2) + ((modelssensitiv['Pann',,2]/ modelssensitiv['Pann',,1])^2))

ylims <- range(c(fracs-fracs_err,fracs+fracs_err))

#points(c(toadd[1]-1.5,toadd[1]-2.3),c(toadd[2],toadd[2]),cex=1.8,col=colmodels[1:2])
if (logsi){
plot(NULL,xaxt='n',ylim=ylims,xlim=xlims,xlab = '',yaxt='n', log='y') #xaxs = 'i',yaxs = 'i')
  abline(h = lgrid(exp.from = -1, exp.to = 1), col='grey92',lty=2)
  
} else { plot(NULL,xaxt='n',ylim=ylims,xlim=xlims,xlab = '',yaxt='n')
  abline(h = seq(0,4,by=0.25), col='grey92',lty=2)
  abline(h = seq(0,4,by=0.5), col='grey88',lty=2)
  axis(2, labels=F, at =seq(0,4,by=0.25)) #ticks
  
  
  }
abline(v = moddata,lty=1,col='grey')
abline(v = rec_sim_div,lty=2,col='grey85')

mtext(expression(frac(beta[Pann], beta[Tann])),side = 2, line = 3.5, cex=cexitx,las=1)

axis(2, labels=F) #ticks
#axis(2, at=0, labels=F, tck=-0.1) #biggerone at 0
axis(2,las=1) #numbers

points(posvect, fracs, col =colmodels,
       pch=pchs, cex=cexi, lwd=lwdi)

arrows(x0=posvect, x1=posvect, y0=fracs+fracs_err,y1=fracs-fracs_err,
       col=adjustcolor(colmodels,0.5), length = 0.05,angle=90,code=3)






p5 <- c(0.1,0.3,0.5,0.7,0.9)
for (i in c(1:5)){
mtext(sites[i], side=1, line=1, cex= cexitx,adj=p5[i])
}


dev.off()



