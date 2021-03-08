#### Do sinthesis plot of reconstructions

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

colcorr <- '#f77c23'
colmi <- 'deepskyblue4'
coldiff <- 'navy'
colT <- 'goldenrod4'
colP <- '#526d7d'

v <-'MI'
mods <- rep(c('WA','WAPLS','MAT'),5)
cols <-rep(c('#648FFF','#DC267F','#FFB000'),5)
siteplos <- rep(sites,each=3)
cor_arr <- array(dim = c(2,15),dimnames = list(c('mean','sd'),paste0(siteplos,'_',mods)))
Mi_diff <- array(dim = c(2,15),dimnames = list(c('mean','sd'),paste0(siteplos,'_',mods)))
Mis <- array(dim = c(2,15),dimnames = list(c('mean','sd'),paste0(siteplos,'_',mods)))
Tanns <- array(dim = c(2,15),dimnames = list(c('mean','sd'),paste0(siteplos,'_',mods)))
Panns <- array(dim = c(2,15),dimnames = list(c('mean','sd'),paste0(siteplos,'_',mods)))
md_values <- array(dim = c(2,5,4),dimnames = list(c('mean','sd'),sites, c('MI','MI_diff','Tann','Pann')))
for (s in sites){
reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))

for (m in c('WA','WAPLS','MAT')){
cor_arr['mean',paste0(s,'_',m)] <- mean(MI_corrections[[s]][[m]][['MI']][['rec']]['pred',])
cor_arr['sd',paste0(s,'_',m)] <- sd(MI_corrections[[s]][[m]][['MI']][['rec']]['pred',])

Tanns['mean',paste0(s,'_',m)] <- mean(reconstructions_with_errors[[m]][['Tann']][['rec']]['pred',])
Tanns['sd',paste0(s,'_',m)] <- sd(reconstructions_with_errors[[m]][['Tann']][['rec']]['pred',])

Panns['mean',paste0(s,'_',m)] <- mean(reconstructions_with_errors[[m]][['Pann']][['rec']]['pred',])
Panns['sd',paste0(s,'_',m)] <- sd(reconstructions_with_errors[[m]][['Pann']][['rec']]['pred',])

Mis['mean',paste0(s,'_',m)] <- mean(reconstructions_with_errors[[m]][['MI']][['rec']]['pred',])
Mis['sd',paste0(s,'_',m)] <- sd(reconstructions_with_errors[[m]][['MI']][['rec']]['pred',])

for (v in c('MI','Tann','Pann')){
md_values['mean',s,v] <-foss.meta[[s]]$modern.clim.var.at.fossil.site[v,1]
md_values['sd',s,v] <-foss.meta[[s]]$modern.clim.var.at.fossil.site[v,2]
}
}
}
Mi_diff <- cor_arr-Mis


#posvect <- c(1:3,5:7,9:11,13:15,17:19)






###############PLOT
######################3
widthp <- 7
razi <- 0.9 #0.7
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/synthesis_recons.pdf"), width = widthp, height = (widthp*razi))

leftmar <- 0
bottomar <- 0
cexi <- 1.5
cexitx <- 1.25
posvect<- c(seq(1,by=1.25,length.out = 4)[-4],
seq(7.25,by=1.25,length.out = 4)[-4],
seq(13.25,by=1.25,length.out = 4)[-4],
seq(19.25,by=1.25,length.out = 4)[-4],
seq(25.25,by=1.25,length.out = 4)[-4])
moddata <-  c(seq(1,by=1.25,length.out = 4)[4],
              seq(7.25,by=1.25,length.out = 4)[4],
              seq(13.25,by=1.25,length.out = 4)[4],
              seq(19.25,by=1.25,length.out = 4)[4],
              seq(25.25,by=1.25,length.out = 4)[4])
### MI corr
par(mfrow=c(3,1),mar = c(bottomar,leftmar,0,0),cex.axis=cexi,cex.lab=cexi, oma = c(1.6,3.5,0.1,1.8))

ylims <- range(Mis['mean',]+Mis['sd',],cor_arr['mean',]+cor_arr['sd',],Mis['mean',]-Mis['sd',],cor_arr['mean',]-cor_arr['sd',],
               md_values['mean',,'MI']+ md_values['sd',,'MI'], md_values['mean',,'MI']- md_values['sd',,'MI'])
plot(0, col=cols,
     xaxt='n',ylim=ylims,xlim=c(0.5,29.5),xlab = '',yaxt='n',pch=0)
abline( h= seq(0,3,by=0.1), col='grey90', lty=2)
abline( h= seq(0,3,by=0.5), col='grey80', lty=2)
points(x=(posvect-0.25),Mis['mean',], col=cols,pch=0,cex=cexi)
points(x=(posvect+0.25),cor_arr['mean',], col=cols,pch=5,cex=cexi)
abline(v = c(6,12.125,18.250,24.375),lty=1,col='grey')
axis(2, padj=0.5)
axis(4, padj=-0.2)
mtext("MI", side = 2, line = 1.9, adj=0.5, cex=cexitx)
legend(x=6, y=2.92, legend=c('MI uncorrected','MI corrected'), col=c('black'),bty = 'n',pch=c(0,5), cex = cexi)
legend('topleft', legend=c('WA','WAPLS','MAT','Modern value'), col=c(cols[1:3],'black'),pch=19, cex = cexi)

#legend('topleft', legend=c('MI uncorrected','MI corrected','Modern value','Reconstructed', 'Tann & Pann'), col=c('black'),bty = 'n',pch=c(0,5,4,1,NA), cex = cexi)
#legend('topleft', legend=c('','',''), col=c('black'),bty = 'n',pch='|', cex = cexi)
arrows(x0=(posvect-0.25), y0=Mis['mean',]-Mis['sd',],
       x1=(posvect-0.25), y1= Mis['mean',]+Mis['sd',],
       code=3, #above and below arrows heads
       angle=90, #angle of the arrows heads (default 30)
       length = 0.08 #length of arrows heads
       , col = cols)
arrows(x0=(posvect+0.25), y0=cor_arr['mean',]-cor_arr['sd',],
       x1=(posvect+0.25), y1= cor_arr['mean',]+cor_arr['sd',],
       code=3, #above and below arrows heads
       angle=45, #angle of the arrows heads (default 30)
       length = 0.08 #length of arrows heads
       , col = cols)

points(moddata+0.25,md_values['mean',,'MI'],pch=1,cex=cexi)
arrows(x0=moddata+0.25, y0=md_values['mean',,'MI']-md_values['sd',,'MI'],
       x1=moddata+0.25, y1= md_values['mean',,'MI']+md_values['sd',,'MI'],
       code=3, #above and below arrows heads
       angle=90, #angle of the arrows heads (default 30)
       length = 0.08 #length of arrows heads
       , col = 'black')


### T corr
ylims <- range(Tanns['mean',]+Tanns['sd',],Tanns['mean',]-Tanns['sd',],
               md_values['mean',,'Tann']+ md_values['sd',,'Tann'], md_values['mean',,'Tann']- md_values['sd',,'Tann'])
plot(-50,xaxt='n',ylim=ylims,xlim=c(0.5,29.5),xlab = '',yaxt='n')
abline(v = c(6,12.125,18.250,24.375),lty=1,col='grey')
abline( h= seq(ceiling(ylims)[1],ceiling(ylims)[2],by=1), col='grey90', lty=2)
abline( h= seq(-10,25,by=5), col='grey80', lty=2)
points(x=(posvect-0.25),Tanns['mean',], col=cols,cex=cexi)

axis(2, padj=0.5)
axis(4, padj=-0.2)

mtext("Tann [°C]", side = 2, line = 1.9, adj=0.5, cex=cexitx)
arrows(x0=(posvect-0.25), y0=Tanns['mean',]-Tanns['sd',],
       x1=(posvect-0.25), y1= Tanns['mean',]+Tanns['sd',],
       code=3, #above and below arrows heads
       angle=90, #angle of the arrows heads (default 30)
       length = 0.08 #length of arrows heads
       , col = cols)
points(moddata+0.25,md_values['mean',,'Tann'],pch=1,cex=cexi)
arrows(x0=moddata+0.25, y0=md_values['mean',,'Tann']-md_values['sd',,'Tann'],
       x1=moddata+0.25, y1= md_values['mean',,'Tann']+md_values['sd',,'Tann'],
       code=3, #above and below arrows heads
       angle=90, #angle of the arrows heads (default 30)
       length = 0.08 #length of arrows heads
       , col = 'black')



### P
ylims <- range(Panns['mean',]+Panns['sd',],Panns['mean',]-Panns['sd',],
               md_values['mean',,'Pann']+ md_values['sd',,'Pann'], md_values['mean',,'Pann']- md_values['sd',,'Pann'])
plot(0, xaxt='n',ylim=ylims,xlim=c(0.5,29.5),xlab = '',yaxt='n')
abline(v = c(6,12.125,18.250,24.375),lty=1,col='grey')
abline( h= seq(0,2000,by=100), col='grey90', lty=2)
abline( h= seq(0,2000,by=500), col='grey80', lty=2)
points(x=(posvect-0.25),Panns['mean',], col=cols,cex=cexi)
axis(2, padj=0.5)
axis(4, padj=-0.2)

mtext("Pann [mm/yr]", side = 2, line = 1.9, adj=0.5, cex=cexitx)
arrows(x0=(posvect-0.25), y0=Panns['mean',]-Panns['sd',],
       x1=(posvect-0.25), y1= Panns['mean',]+Panns['sd',],
       code=3, #above and below arrows heads
       angle=90, #angle of the arrows heads (default 30)
       length = 0.08 #length of arrows heads
       , col = cols)
points(moddata+0.25,md_values['mean',,'Pann'],pch=1,cex=cexi)
arrows(x0=moddata+0.25, y0=md_values['mean',,'Pann']-md_values['sd',,'Pann'],
       x1=moddata+0.25, y1= md_values['mean',,'Pann']+md_values['sd',,'Pann'],
       code=3, #above and below arrows heads
       angle=90, #angle of the arrows heads (default 30)
       length = 0.08 #length of arrows heads
       , col = 'black')


axis(1, outer = T, padj = -0.3, line = -bottomar, labels = sites, at= c(3,9.125,15.25,21.375,27.5),tick=F, cex.axis=cexi*1.2)
dev.off()


#axis(4, padj=-0.2, labels = mods, at)
# cv table
reconstructions_with_errors$MAT$MI$cv$l

library(stringr)
s<-'LIT'
reconstructions_with_errors <- readRDS(file = paste0(basedrive,'/sirius/data/Processed_data/recons/',s,'_reconstructions_with_errors.rds'))

for (v in varstoreconstr_list[[s]]){
outs <-c(format(mean(reconstructions_with_errors[['WA']][[v]][['cv']][['l']]['RMSEP',]),digits=3)
,format(mean(reconstructions_with_errors[['WAPLS']][[v]][['cv']][['l']]['RMSEP',]),digits=3)
,format(mean(reconstructions_with_errors[['MAT']][[v]][['cv']][['l']]['RMSE']),digits=3)
,format(mean(reconstructions_with_errors[['WA']][[v]][['cv']][['h']]['RMSEP',]),digits=3)
,format(mean(reconstructions_with_errors[['WAPLS']][[v]][['cv']][['h']]['RMSEP',]),digits=3)
,format(mean(reconstructions_with_errors[['MAT']][[v]][['cv']][['h']]['RMSE']),digits=3)
)
print(paste(paste0('&',outs), collapse = ''))
}





### only MI

leftmar <- 0
bottomar <- 0
cexi <- 1.5
cexitx <- 1.25
posvect<- c(seq(1,by=1.25,length.out = 4)[-4],
            seq(7.25,by=1.25,length.out = 4)[-4],
            seq(13.25,by=1.25,length.out = 4)[-4],
            seq(19.25,by=1.25,length.out = 4)[-4],
            seq(25.25,by=1.25,length.out = 4)[-4])
moddata <-  c(seq(1,by=1.25,length.out = 4)[4],
              seq(7.25,by=1.25,length.out = 4)[4],
              seq(13.25,by=1.25,length.out = 4)[4],
              seq(19.25,by=1.25,length.out = 4)[4],
              seq(25.25,by=1.25,length.out = 4)[4])
### MI corr

widthp<-7.5
razi <-3

cexi <- 1
cexitx <- 1.25
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/synthesis_recons_onlyMI.pdf"), width = widthp, height = (widthp/razi))

par(mfrow=c(1,1),mar = c(bottomar,leftmar,0,0),cex.axis=cexi,cex.lab=cexi, oma = c(1.8,3.5,0.1,1.8))
ylims <- range(Mis['mean',]+Mis['sd',],cor_arr['mean',]+cor_arr['sd',],Mis['mean',]-Mis['sd',],cor_arr['mean',]-cor_arr['sd',],
               md_values['mean',,'MI']+ md_values['sd',,'MI'], md_values['mean',,'MI']- md_values['sd',,'MI'])
plot(0, col=cols,
     xaxt='n',ylim=ylims,xlim=c(0.5,29.5),xlab = '',yaxt='n',pch=0)
abline( h= seq(0,3,by=0.1), col='grey90', lty=2)
abline( h= seq(0,3,by=0.5), col='grey80', lty=2)
points(x=(posvect-0.25),Mis['mean',], col=cols,pch=0,cex=cexi)
points(x=(posvect+0.25),cor_arr['mean',], col=cols,pch=9,cex=cexi)
abline(v = c(6,12.125,18.250,24.375),lty=1,col='grey')
axis(2, padj=0.5)
axis(4, padj=-0.2)
mtext("MI", side = 2, line = 1.9, adj=0.5, cex=cexitx)
legend(x=6, y=2.92, legend=c('MI uncorrected','MI corrected'), col=c('black'),bty = 'n',pch=c(0,9), cex = cexi)
legend('topleft', legend=c('WA','WAPLS','MAT','Modern value'), col=c(cols[1:3],'black'),pch=19, cex = cexi,bty = 'n')

#legend('topleft', legend=c('MI uncorrected','MI corrected','Modern value','Reconstructed', 'Tann & Pann'), col=c('black'),bty = 'n',pch=c(0,5,4,1,NA), cex = cexi)
#legend('topleft', legend=c('','',''), col=c('black'),bty = 'n',pch='|', cex = cexi)
arrows(x0=(posvect-0.25), y0=Mis['mean',]-Mis['sd',],
       x1=(posvect-0.25), y1= Mis['mean',]+Mis['sd',],
       code=3, #above and below arrows heads
       angle=90, #angle of the arrows heads (default 30)
       length = 0.08 #length of arrows heads
       , col = cols)
arrows(x0=(posvect+0.25), y0=cor_arr['mean',]-cor_arr['sd',],
       x1=(posvect+0.25), y1= cor_arr['mean',]+cor_arr['sd',],
       code=3, #above and below arrows heads
       angle=45, #angle of the arrows heads (default 30)
       length = 0.08 #length of arrows heads
       , col = cols)

points(moddata+0.25,md_values['mean',,'MI'],pch=1,cex=cexi)
arrows(x0=moddata+0.25, y0=md_values['mean',,'MI']-md_values['sd',,'MI'],
       x1=moddata+0.25, y1= md_values['mean',,'MI']+md_values['sd',,'MI'],
       code=3, #above and below arrows heads
       angle=90, #angle of the arrows heads (default 30)
       length = 0.08 #length of arrows heads
       , col = 'black')

axis(1, outer = T, padj = -0.3, line = -bottomar, labels = sites, at= c(3,9.125,15.25,21.375,27.5),tick=F, cex.axis=cexi*1.2)
dev.off()














test <- c(1:3) #position of points first concept 
a<-1
# points
xndata <- length(sites) # number of x different object in x axis


posvect <- a*(rep((test[length(test)]+1)*(c(1:xndata)-1),each= length(test))+ rep(test,xndata))

length(posvect)

moddata <- a*(test[length(test)]+1)*(c(1:(xndata-1)))



xlims<- a*c(0.5,max(posvect) + 0.5)

posbottomtxt <- seq(2,18,by=4)

increases <- cor_arr['mean',]/Mis['mean',]

widthp<-7.5
razi <-3

cexi <- 1.2
cexitx <- 1.25
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/synthesis_recons_onlyMI_percentage.pdf"), width = widthp, height = (widthp/razi))

par(mfrow=c(1,1),mar = c(bottomar,leftmar,0,0),cex.axis=cexi,cex.lab=cexi, oma = c(1.8,3.5,0.1,1.8))
ylims <- range(increases)
plot(0, col=cols,
     xaxt='n',ylim=ylims,xlim=xlims,xlab = '',yaxt='n',pch=0)
abline( h= seq(1,2,by=0.05), col='grey90', lty=2)
abline( h= seq(1,2,by=0.1), col='grey88', lty=2)

abline(v = moddata,lty=1,col='grey')

x1<-c(0,moddata)
x2<-c(moddata,moddata[4]+4)

for (i in c(1:5)){
media <- mean(increases[(3*(i-1)+1):(3*(i-1) +3)])
sdev <- sd(increases[(3*(i-1)+1):(3*(i-1) +3)])
print(media)
lines(c(x1[i],x2[i]),rep(media,2),lty=5,lwd=1.4, col='green4')
arrows(x0=mean(c(x1[i],x2[i])), y0=media-sdev,
       x1=mean(c(x1[i],x2[i])), y1= media+sdev,
       code=3, #above and below arrows heads
       angle=90, #angle of the arrows heads (default 30)
       length = 0.15 #length of arrows heads
       , col = 'green4')
}
points(x=(posvect),increases, col=cols,pch=c(15,19,17),cex=cexi)

#points(x=(posvect+0.25),cor_arr['mean',], col=cols,pch=9,cex=cexi)
axis(2, padj=0.5)
axis(4, padj=-0.2)
mtext("MIcorr/MI", side = 2, line = 1.9, adj=0.5, cex=1.3)
legend('topright', legend=c('WA','WAPLS','MAT','mean ratio'), col=c(cols[1:3],'green4'),pch=c(15,19,17,NA),lty=c(NA,NA,NA,5),lwd = 2, cex = 1.1,box.col = 'black',bg='grey95')

axis(1, outer = T, padj = -0.3, line = -bottomar, labels = sites, at=posbottomtxt,tick=F, cex.axis=cexi*1.2)


dev.off()



