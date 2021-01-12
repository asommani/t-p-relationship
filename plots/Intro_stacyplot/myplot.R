### Do my Stacyplot

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"
library(zoo)
library(TeachingDemos)
library(nest)
library(ncdf4)
# Age limits
xlimz<-c(-67000,500)

AP_list <- readRDS(file=paste0(basedrive,"/sirius/data/Processed_data/Pollen_calibation_fossil/AP_list.rds"))


# Number of timeseries in the plot
num_ts <- 5
# Set layout:

# Set standard colors for the timeseries
col_shl <- "darkgreen"
col_famous <- "red3"
col_bridge <- "brown"
col_trace <- "orangered2"#"slategray"
col_ngrip <- "black"
col_epica <- "blue"
col_co2 <- "orangered2"
col_model <- "blue4"
col_proxy <- "red3"
col_hadcm3 <- "modelcolr"
col_echam <- "dodgerblue"
col_sealevel <-"slategray"
col_insolation <- "springgreen4"
col_txt <- "darkslategray"
txtcol<-'black' 
# Settings for size of axes, units, and names
axisnumscex <- 1.5 #0.75
axslinno <- 1.5 #0.75
unitscex <- 1.5 #0.75
unitslinno <- 6 #2.5
namlin <- 1 #0.5
namcex <- 1.75 #1

#Start graphics device
#Vector graphic:
#cairo_pdf(width=12,height=8,file=paste0(basedrive,'/sirius/plots/Intro_stacyplot/myplot.pdf'))
# Raster graphic:
#png(width=12,height=8,units = "cm",file=paste(outputdir,"/Fig1_talk.png",sep=""),res=150)


# Set margins, out margin, axes styles, standard text size, and line width
par(mar=c(0,0,0,0),oma=c(2,19,6,21),xaxs="i",yaxs="i",cex=1,lwd=2)

# The first row denotes the header (e.g. names of geologic periods), the remaining rows correspond to the individual timeseries plots
layout(matrix(rep(1:(num_ts+1),each=2),num_ts+1,2,byrow=TRUE),heights=c(0.2,1,1,1,1))

#HEADER
# Start plot
plot(xlimz,c(0,1),axes=FALSE,type="n",xlab="",ylab="")
# Lines to mark Holocene and LGM
arrows(x0=0,x1=-11300,y0=0.01,y1=0.01,code=3,angle=90,length=0.025,col=txtcol)
arrows(x0=-19000,x1=-27000,y0=0.01,y1=0.01,code=3,angle=90,length=0.025,col=txtcol)
# Text for MIS3, Holocene, and LGM
text(MIS.t[3],rep(0.5,length(MIS.t[3])),MIS.n[3],col=txtcol,cex=1.5*namcex)
text(mean(c(-12300,0)),0.5,"Holocene",col=txtcol,cex=1.5*namcex)
text(mean(c(-27000,-19000)),0.5,"LGM",col=txtcol,cex=1.5*namcex)
# Add top axis
mtext(side=3,line=3.25,"time [kyrs BP]",cex=unitscex)
tmp.y <- cnvrt.coords(x=NA,y=par('usr')[4])$dev$y
axis(3,at=seq(-60,0,by=10)*1000,labels=FALSE);
mtext(side=3,at=seq(-60,0,by=10)*1000,seq(60,0,by=-10),line=0.5,cex=axisnumscex)

#SHL
# y-axis extent:
range_shl <- c(0,100)
# Start plot
plot(xlimz,range_shl,axes=FALSE,type="n",xlab="",ylab="")
# Add full and filtered timeseries
lines(-rev(foss.time),rev(ap),type="l",col=adjustcolor(col_shl,0.3))
lines(-rev(foss.time),gaussdetr(zoo(rev(ap),order.by=-rev(foss.time)),tsc.in=2000)$Xsmooth,type="l",col=col_shl)
# Add proxy name (on left side)
mtext(side=2,expression(paste(plain(Sihailongwan)," ",plain(AP))),cex=namcex,line=namlin,las=1,col=col_shl)
# Add units (on right side)
mtext(side=4,"[%]",line=unitslinno,cex=unitscex,las=1,col=col_shl)
# Add axis (on right side)
axis(4,at=seq(0,100,by=25),labels=FALSE,col=col_shl)
mtext(side=4,at=seq(0,100,by=25),seq(0,100,by=25),line=axslinno,las=1,cex=axisnumscex,col=col_shl)

#EPICA
epica <- zoo(rev(epica),order.by = -rev(index(epica)))
rgepica<-range(epica[which(index(epica) <= 0 & index(epica) >= -67000)])
plot(xlimz,rgepica,axes=FALSE,type="n",xlab="",ylab="")
lines(epica,col=adjustcolor(col_epica,0.3))
lines(gaussdetr(epica,tsc.in=2000)$Xsmooth,col=col_epica)
xtkz <-axTicks(2)[seq(1,by=2,length(axTicks(2))-1)]
axis(2,col=col_epica,at=xtkz,labels=FALSE)
mtext(side=2,col=col_epica,at=xtkz,xtkz,line=axslinno,las=1,cex=axisnumscex)
#mtext(side=2,expression(paste("\u0394",bgroup("[","\u2030" ,"]"))),cex=unitscex,col="black",line=unitslinno,las=1)
mtext(side=2,expression(paste("[",delta^{plain(18)}, plain(O),"]")),cex=unitscex,col=col_epica,line=unitslinno,las=1)
mtext(side=4,expression(plain(EPICA)^{12}),cex=namcex,col=col_epica,line=namlin,las=1)

#NGRIP
rgngrp<-range(ngrip[which(index(ngrip) <= 0 & index(ngrip) >= -67000)])
plot(xlimz,rgngrp,axes=FALSE,type="n",xlab="",ylab="")
lines(ngrip,col=adjustcolor(col_ngrip,0.3))
lines(gaussdetr(ngrip,tsc.in=2000)$Xsmooth,col=col_ngrip)
xtkz <-axTicks(2)[seq(1,by=2,length(axTicks(2))-1)]
axis(4,col=col_ngrip,at=xtkz,labels=FALSE)
mtext(side=4,col=col_ngrip,at=xtkz,xtkz,line=axslinno,las=1,cex=axisnumscex)
mtext(side=4,expression(paste("[",delta^{plain(18)}, plain(O),"]")),cex=unitscex,col=col_ngrip,line=unitslinno,las=1)
mtext(side=2,expression(plain(NGRIP)^{11}),cex=namcex,col="black",line=namlin,las=1)

#SIMULATIONS
tlims <- c(-6.5,0.5)#range(famous_ts-famous_ts[which.min(abs(famous_time))],trace_ts-trace_ts[which.min(abs(trace_time))],bridge_ts-bridge_ts[which.min(abs(bridge_time))],na.rm=TRUE)
plot(xlimz,tlims,axes=FALSE,type="n",xlab="",ylab="")
lines(famous_time*10,famous_ts-famous_ts[which.min(abs(famous_time))],type="l",ylim=c(-6.5,0.5),col=adjustcolor(col_famous,0.3))
lines(trace_time*1000,trace_ts-trace_ts[which.min(abs(trace_time))],type="l",col=adjustcolor(col_trace,0.3))
lines(famous_time*10,gaussdetr(zoo(famous_ts-famous_ts[which.min(abs(famous_time))],order.by=famous_time*10),tsc.in=2000)$Xsmooth,type="l",ylim=c(-6.5,0.5),xlim=c(-66,0),col=col_famous)
lines(trace_time*1000,gaussdetr(zoo(trace_ts-trace_ts[which.min(abs(trace_time))],order.by=trace_time*1000),tsc.in=2000)$Xsmooth,type="l",col=col_trace)
lines(-bridge_time*1000,bridge_ts-bridge_ts[which.min(abs(bridge_time))],type="l",col=col_bridge)
units$tanom<-expression(bgroup("[", paste("",{}^{o}, plain(C)),"]"))
mtext(side=2,units$tanom,line=unitslinno,cex=unitscex,las=1)
axis(2,at=seq(-6,0,by=2),labels=FALSE);
mtext(side=2,at=seq(-6,0,by=2),seq(-6,0,by=2),line=axslinno,las=1,cex=axisnumscex)
mtext(side=4,expression(paste(plain(Global)," ",plain(temperature))),cex=namcex,col="black",line=namlin,las=1,padj=-1)
mtext(side=4,expression("HadCM3"),cex=namcex,col=col_bridge,line=namlin,las=1,padj=0)
mtext(side=4,expression("TraCE-21ka"),cex=namcex,col=col_trace,line=namlin,las=1,padj=1.5)
mtext(side=4,expression("FAMOUS"),cex=namcex,col=col_famous,line=namlin,las=1,padj=3)

#FORCINGS

par(xpd=NA)
tmp.y2 <- cnvrt.coords(x=NA, y=tmp.y, input='dev')$usr$y
segments(c(min(xlimz),max(xlimz),min(xlimz),min(xlimz)),c(par('usr')[3],par('usr')[3],par('usr')[3],tmp.y2),c(par('usr')[1],par('usr')[2],max(xlimz),max(xlimz)),c(tmp.y2,tmp.y2,par('usr')[3],tmp.y2))
segments(x0=MIS.trans[2:4],x1=MIS.trans[2:4],y1=par('usr')[3],y0=1*tmp.y2,lty=2,col="grey")

#dev.off()


