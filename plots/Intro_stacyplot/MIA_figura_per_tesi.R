# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive="/stacywork"
library(zoo)
library(TeachingDemos)
library(nest)
library(ncdf4)


load("/Users/annarella/Desktop/Mia_figura_per_tesi/MIA_figura_per_tesi.Rdata")
basedrive = '/Users/annarella/Dropbox'

rm(INS)

insolation <- function(times, astrosol=ber78, long=pi/2, lat=40*pi/180){
  sapply(times, function(tt) Insol(orbit=astrosol(tt), long=long, lat=lat))}

tts <- seq(from = -100000, to = 0, by = 200)


lats <- 40
isl_summer <- insolation(tts, ber78, long=pi/2, lat=lats*pi/180)
names(isl_summer) <- tts
isl_winter <- insolation(tts, ber78, long=3*pi/2, lat=lats*pi/180)
names(isl_winter) <- tts
INS <- list()
INS$summer <- isl_summer
INS$winter <- isl_winter

range(INS$summer/INS$winter)
range(INS$winter)
range(INS$summer)

# maybe:
# Minimal plot:
xlimz<-c(-80000,500)
#x11(width=6,height=5)
#pdf(width=6,height=5,file="~/Documents/Presentable/Antraege/DFG/EmmyNoether/latex/figs/Fig1.pdf")
#pdf(width=6,height=6,file=paste(outputdir,"Fig1.pdf",sep=""))
#pdf(width=6,height=6,file=paste("Fig1.pdf",sep=""))
pdf(width=6.2,height=6,file=paste0("/Users/annarella/Desktop/Mia_figura_per_tesi/Mia_figura_per_tesi",lats,".pdf"),encoding="MacRoman")
#pdf(width=6,height=6,file=paste0("Users/annarella/Desktop/MIA_figura_per_tesi.pdf"))


CO2_data <- read.table(paste0(basedrive,'/sirius/data/Raw_data/Koehler-etal_2017/CO2_stack_156K_spline_V2.tab') , skip = 13)
colnames(CO2_data) <-c('Age [ka BP]',	'CO2 [µmol/mol]','CO2 std dev [±]','dR_[CO2] [W/m**2]','dR_[CO2] std dev [±]')

cotimemask <- (CO2_data$`Age [ka BP]` > floor(0*0.001) & CO2_data$`Age [ka BP]` < ceiling(100000*0.001))
CO2_data_res <- CO2_data[cotimemask,]
CO2 <- zoo(CO2_data_res$`CO2 [µmol/mol]`,order.by = CO2_data_res$`Age [ka BP]`)

# par(mfcol=c(2,1),mar=c(0,3,0,4),oma=c(3,1,2,1),xaxs="i",yaxs="i",cex=1)
par(mar=c(0,0,0,0),oma=c(0,8,4,14),xaxs="i",yaxs="i") #2,12,4,12
# layout(matrix(c(1,1,2,2,3,3),3,2,byrow=TRUE),heights=c(1,1,0.5))
# layout(matrix(c(1,1,2,2,3,3,4,4),4,2,byrow=TRUE),heights=c(1,1,1,1))
layout(matrix(c(1,1,2,2,3,3,4,4,5,5,6,6,7,7),7,2,byrow=TRUE),heights=c(0.2,1,1,1,1,1,1))
num_ts<-7
layout(matrix(rep(1:(num_ts+1),each=2),num_ts+1,2,byrow=TRUE),heights=c(0.2,rep(1,num_ts)))

col_ngrip <-'black'
summercol <-'goldenrod'
co2colr <- 'darkorchid4'
modelcolr<-"blue4"
proxycolr<-"red3"
hadcm3col<-modelcolr
echamcol<-"dodgerblue"
sealcolr<-"slategray"
wintercol<-"lightblue4"
insolcolr<-'orangered2'
axisnumscex<-0.8
axslinno<-0.75
unitscex<-0.75
unitslinno<-2.5
namlin<-0.5
namcex<-1
txtcol<-"darkslategray"
#______________________ Global mean temperature
tlims<-range(TS$famous.T,TS$shakun,TS$marcott,na.rm=TRUE)
plot(xlimz,c(0,1),axes=FALSE,type="n",xlab="",ylab="")
# annotation.arrow(x0=0,x1=-11300,y0=0.1,y1=0.1,annotext="Holocene",angle=90,length=0.025)
arrows(x0=0,x1=-11300,y0=0.01,y1=0.01,code=3,angle=90,length=0.025,col=txtcol)
arrows(x0=-19000,x1=-27000,y0=0.01,y1=0.01,code=3,angle=90,length=0.025,col=txtcol)

#annotation.arrow(x0=-19000,x1=-27000,y0=0.1,y1=0.1,annotext="LGM",angle=90,length=0.025)
text(MIS.t[-c(1:2)],rep(0.5,length(MIS.t[-c(1:2)])),MIS.n[-c(1:2)],col=txtcol)
text(mean(c(-12300,0)),0.5,"Holocene",col=txtcol)
text(mean(c(-27000,-19000)),0.5,"LGM",col=txtcol)



mtext(side=3,line=2.25,"ka BP")
tmp.y <- cnvrt.coords(x=NA,y=par('usr')[4])$dev$y
axis(3,at=seq(-80,0,by=10)*1000,labels=FALSE);
# axis(3,at=seq(-80,0,by=10)*1000,labels=FALSE);
mtext(side=3,at=seq(-80,0,by=10)*1000,-1*seq(-80,0,by=10),line=0.5,cex=axisnumscex)
#text(-DO.t*1000,DO.val,labels=DO.l,adj=c(0.25,-2),cex=0.9,col="gray20")
#text(-DO.t*1000,DO.val,labels="*",adj=c(0.25,-1),cex=2,col="gray20")
#text(-HE.t*1000,,labels=HE.l,adj=c(0.25,-2),cex=0.9,col="gray20")
DO.val<-approx(index(TS$ngrip.r),coredata(TS$ngrip.r),DO.t)$y

#points(DO.t,rep(0,length(DO.t)),pch=1,cex=0.5,bg=txtcol,col=txtcol)

#SHL
# y-axis extent:
range_shl <- c(0,100)
# Start plot
plot(xlimz,range_shl,axes=FALSE,type="n",xlab="",ylab="")
# Add full and filtered timeseries
lines(-rev(foss.time),rev(ap),type="l",col=adjustcolor(col_shl,0.3))
lines(-rev(foss.time),gaussdetr(zoo(rev(ap),order.by=-rev(foss.time)),tsc.in=2000)$Xsmooth,type="l",col=col_shl)
# Add proxy name (on left side)
#mtext(side=2,expression(paste(plain(AP)plain(Sihailongwan)," ",plain(AP))),cex=namcex,line=namlin,las=1,col=col_shl)

mtext(side=2,paste0('AP \n SHL'),cex=namcex,line=namlin,las=1,col=col_shl)

# Add units (on right side)
mtext(side=4,"[%]",line=unitslinno,cex=1,las=1,col=col_shl)
# Add axis (on right side)
axis(4,at=seq(0,100,by=25),labels=FALSE,col=col_shl)
axis(2,at=seq(0,100,by=25),labels=FALSE,tck=0.08);
axis(4,at=seq(0,100,by=25),labels=FALSE,tck=0.08);
mtext(side=4,at=seq(0,100,by=25),seq(0,100,by=25),line=axslinno,las=1,cex=axisnumscex,col=col_shl)



###### insolation
par(new=F)
plot(xlimz,range(INS$winter),axes=FALSE,type="n",xlab="",ylab="")
lines(names(INS$winter), INS$winter,col=wintercol)
axis(4,col=adjustcolor(wintercol,1),at=c(140,150,160),labels=FALSE,cex=axisnumscex)
axis(4,at=c(140,150,160),labels=FALSE,tck=0.08,col=wintercol);
mtext(side=4,col=adjustcolor(wintercol,1),at=c(140,150,160),c(140,150,160),line=axslinno,las=1,cex=axisnumscex)

mtext(side=4,col=wintercol,units$INS,line=2.5,cex=1,las=1,padj = 1.5)
mtext(side=4,paste0('W ',lats,'°N'),cex=1,line=2.3,las=1,col=wintercol)

par(new=TRUE)
plot(xlimz,range(INS$summer),axes=FALSE,type="n",xlab="",ylab="")
lines(names(INS$summer),INS$summer,col=summercol,xlim=xlimz)
axis(2,col=summercol,at=c(475,500,525),labels=FALSE,cex=axisnumscex);
mtext(side=2,at=c(475,500,525),c(475,500,525),col=summercol,line=0.5,cex=axisnumscex,las=1)
axis(2,at=c(475,500,525),labels=FALSE,tck=0.08,col=summercol);
mtext(side=2,col=summercol,units$INS,line=2.5,cex=1,las=1,padj = 1.5)
mtext(side=2,paste0('S ',lats,'°N  '),cex=namcex,line=2,las=1,col=summercol)

par(new=TRUE)
plot(xlimz,range(INS$summer/INS$winter),axes=FALSE,type="n",xlab="",ylab="")
lines(names(INS$summer),(INS$summer/INS$winter),col=insolcolr,xlim=xlimz)
mtext(side=4,at=c(3,3.4,3.8),c(3,3.4,3.8),col=insolcolr,line=8,cex=axisnumscex,las=1)
axis(4,col=insolcolr,at=c(3,3.4,3.8),labels=FALSE,cex=axisnumscex,line=7.5)
mtext(side=4,paste0('S/W\n',lats,'°N'),cex=namcex,line=10,las=1,col=insolcolr)

#NGRIP
rgngrp<-range(ngrip[which(index(ngrip) <= 0 & index(ngrip) >= -80000)])
plot(xlimz,rgngrp,axes=FALSE,type="n",xlab="",ylab="")
lines(ngrip,col=adjustcolor(col_ngrip,0.3))
lines(gaussdetr(ngrip,tsc.in=2000)$Xsmooth,col=col_ngrip)
xtkz <-axTicks(2)[seq(1,by=2,length(axTicks(2))-1)]
axis(4,col=col_ngrip,at=xtkz,labels=FALSE)
axis(2,at=xtkz,labels=FALSE,tck=0.08);
axis(4,at=xtkz,labels=FALSE,tck=0.08);
mtext(side=4,col=col_ngrip,at=xtkz,xtkz,line=axslinno,las=1,cex=axisnumscex)
mtext(side=2,expression(paste(delta^{plain(18)}, plain(O))),cex=1,col=col_ngrip,line=1,las=1)
mtext(side=4,expression("[\u2030]"),cex=1,col=col_ngrip,line=2.8,las=1)
mtext(side=2,expression(plain(NGRIP)),cex=namcex,col="black",line=namlin,las=1,padj = -1)

#EPICA
epica <- prxlist[[107]]
rgepica<-range(epica[which(index(epica) >= 0 & index(epica) <= 80000)])
plot(xlimz,rgepica,axes=FALSE,type="n",xlab="",ylab="")
lines( index(epica)*-1, epica,col=adjustcolor(col_epica,0.3))
sm <-gaussdetr(epica,tsc.in=2000)$Xsmooth
lines(index(epica)*-1,sm,col=col_epica)
xtkz <-axTicks(2)[seq(1,by=2,length(axTicks(2))-1)]
axis(2,col=col_epica,at=xtkz,labels=FALSE)
mtext(side=2,col=col_epica,at=xtkz,xtkz,line=axslinno,las=1,cex=axisnumscex)
axis(2,at=xtks,labels=FALSE,tck=0.08);
axis(4,at=xtks,labels=FALSE,tck=0.08);
mtext(side=4,expression(paste(delta^{plain(18)}, plain(O))),cex=1,col=col_epica,line=1,las=1)
mtext(side=2,"[\u2030]",cex=1,col=col_epica,line=2.8,las=1)
mtext(side=4,expression(plain(EPICA)),cex=namcex,col=col_epica,line=namlin,las=1,padj = -1)
#mtext(side=2,expression(paste("\u0394",bgroup("[","\u2030" ,"]"))),cex=unitscex,col="black",line=unitslinno,las=1)



## points(index(TS$ngrip.hadcm3),coredata(TS$ngrip.hadcm3[,1]),col=hadcm3col,pch=19,cex=0.75)
#arrows(x0=index(TS$ngrip.hadcm3),y0=coredata(TS$ngrip.hadcm3[,1])-2*coredata(TS$ngrip.hadcm3[,2]),y1=coredata(TS$ngrip.hadcm3[,1])+2*coredata(TS$ngrip.hadcm3[,2]),col=hadcm3col,length=0.01,angle=90,code=3,lwd=1)
## points(TS$ngrip.echam5[,1],pch=4,col=echamcol,bg=echamcol,cex=2)
#arrows(x0=index(TS$ngrip.echam5),y0=coredata(TS$ngrip.echam5[,1])-2*coredata(TS$ngrip.echam5[,2])/sqrt(100),y1=coredata(TS$ngrip.echam5[,1])+2*coredata(TS$ngrip.echam5[,2])/sqrt(100),col=echamcol,length=0.01,angle=90,code=3,lwd=1)

plot(xlimz,range(CO2),xlab="",ylab="",axes=FALSE,type="n")
lines(index(CO2)*-1000 ,CO2,col=adjustcolor(co2colr,))
#CIplot(TS$co2_orig[,1],TS$co2_orig[,1]+2*TS$co2_orig[,2],TS$co2_orig[,1]-2*TS$co2_orig[,2],col=co2colr,add=TRUE,alpha=0.1)
xtks<-c(200,250,300)#axTicks(2)[seq(1,by=2,length(axTicks(2)))]
axis(4,at=xtks,labels=FALSE,col=co2colr);
mtext(side=4,at=xtks,xtks,line=axslinno,col=co2colr,las=1,cex=axisnumscex)
axis(2,at=xtks,labels=FALSE,tck=0.08);
axis(4,at=xtks,labels=FALSE,tck=0.08);

mtext(side=4,units$co2_orig2,line=3,col=co2colr,las=1,cex=1)
mtext(side=2,bquote(atop(NA, atop(textstyle(plain(CO)[2])))),line=namlin,col=co2colr,las=1.5,cex=1)



#SIMULATIONS
tlims <- c(-6.5,0.5)#range(famous_ts-famous_ts[which.min(abs(famous_time))],trace_ts-trace_ts[which.min(abs(trace_time))],bridge_ts-bridge_ts[which.min(abs(bridge_time))],na.rm=TRUE)
plot(xlimz,tlims,axes=FALSE,type="n",xlab="",ylab="")
lines(famous_time*10,famous_ts-famous_ts[which.min(abs(famous_time))],type="l",ylim=c(-6.5,0.5),col=adjustcolor(col_famous,0.3))
lines(trace_time*1000,trace_ts-trace_ts[which.min(abs(trace_time))],type="l",col=adjustcolor(col_trace,0.3))
lines(famous_time*10,gaussdetr(zoo(famous_ts-famous_ts[which.min(abs(famous_time))],order.by=famous_time*10),tsc.in=2000)$Xsmooth,type="l",ylim=c(-6.5,0.5),xlim=c(-66,0),col=col_famous)
lines(trace_time*1000,gaussdetr(zoo(trace_ts-trace_ts[which.min(abs(trace_time))],order.by=trace_time*1000),tsc.in=2000)$Xsmooth,type="l",col=col_trace)
lines(-bridge_time*1000,bridge_ts-bridge_ts[which.min(abs(bridge_time))],type="l",col=col_bridge)
units$tanom<-expression(bgroup("[", paste("",{}^{o}, plain(C)),"]"))
mtext(side=2,units$tanom,line=unitslinno,cex=1,las=1,col='firebrick3')
axis(2,at=seq(-6,0,by=2),col='firebrick3',labels=FALSE);
axis(4,at=seq(-6,0,by=2),labels=FALSE,tck=0.08);
axis(2,at=seq(-6,0,by=2),labels=FALSE,tck=0.08);

mtext(side=2,at=seq(-6,0,by=2),seq(-6,0,by=2),line=axslinno,las=1,cex=axisnumscex,col='firebrick3')
mtext(side=4,expression('Global Temp.'),cex=namcex,col='black',line=namlin,las=1,padj=-1)
mtext(side=4,expression("HadCM3"),cex=namcex,col=col_bridge,line=namlin,las=1,padj=0)
mtext(side=4,expression("TraCE-21ka"),cex=namcex,col=col_trace,line=namlin,las=1,padj=1.5)
mtext(side=4,expression("FAMOUS"),cex=namcex,col=col_famous,line=namlin,las=1,padj=3)

axis(1,at=seq(-80,0,by=10)*1000,labels=FALSE);
axis(1,at=seq(-80,0,by=10)*1000,labels=FALSE,tck=0.08);

mtext(side=1,at=seq(-80,0,by=10)*1000,-1*seq(-80,0,by=10),line=1,cex=axisnumscex)

par(xpd=NA)
tmp.y2 <- cnvrt.coords(x=NA, y=tmp.y, input='dev')$usr$y

segz<-c(-11500,-19000,-27000)
segments(c(min(xlimz),max(xlimz)),par('usr')[3],c(par('usr')[1],par('usr')[2]),tmp.y2)

# segments(x0=c(-11500),x1=c(-11500),y1=min(INS$summer/INS$winter),y0=1*tmp.y2,lty=2,col="grey")
segments(x0=MIS.trans,x1=MIS.trans,y1=-0.1+bridge_ts-bridge_ts[which.min(abs(bridge_time))],y0=1*tmp.y2,lty=2,col="grey")



dev.off()


#save.image(file = paste0(basedrive,'/sirius/plots/Intro_stacyplot/MIA_figura_per_tesi.Rdata'))


