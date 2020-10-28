# maybe:
# Minimal plot:
xlimz<-c(-80000,500)
#x11(width=6,height=5)
#pdf(width=6,height=5,file="~/Documents/Presentable/Antraege/DFG/EmmyNoether/latex/figs/Fig1.pdf")
#pdf(width=6,height=6,file=paste(outputdir,"Fig1.pdf",sep=""))
pdf(width=6,height=6,file=paste("Fig1.pdf",sep=""))

#dev.copy2pdf(file=paste(outputdir,"/Fig1.pdf",sep=""))


# par(mfcol=c(2,1),mar=c(0,3,0,4),oma=c(3,1,2,1),xaxs="i",yaxs="i",cex=1)
par(mar=c(0,0,0,0),oma=c(2,12,4,12),xaxs="i",yaxs="i")
# layout(matrix(c(1,1,2,2,3,3),3,2,byrow=TRUE),heights=c(1,1,0.5))
# layout(matrix(c(1,1,2,2,3,3,4,4),4,2,byrow=TRUE),heights=c(1,1,1,1))
layout(matrix(c(1,1,2,2,3,3,4,4,5,5,6,6,7,7),7,2,byrow=TRUE),heights=c(0.2,1,1,1,1,1,1))
modelcolr<-"blue4"
proxycolr<-"red3"
hadcm3col<-modelcolr
echamcol<-"dodgerblue"
sealcolr<-"slategray"
insolcolr<-"springgreen4"
axisnumscex<-0.75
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



mtext(side=3,line=2.25,"time [kyrs BP]")
tmp.y <- cnvrt.coords(x=NA,y=par('usr')[4])$dev$y
axis(3,at=seq(-80,0,by=10)*1000,labels=FALSE);
# axis(3,at=seq(-80,0,by=10)*1000,labels=FALSE);
mtext(side=3,at=seq(-80,0,by=10)*1000,seq(-80,0,by=10),line=0.5,cex=axisnumscex)
#text(-DO.t*1000,DO.val,labels=DO.l,adj=c(0.25,-2),cex=0.9,col="gray20")
#text(-DO.t*1000,DO.val,labels="*",adj=c(0.25,-1),cex=2,col="gray20")
#text(-HE.t*1000,,labels=HE.l,adj=c(0.25,-2),cex=0.9,col="gray20")
DO.val<-approx(index(TS$ngrip.r),coredata(TS$ngrip.r),DO.t)$y

#points(DO.t,rep(0,length(DO.t)),pch=1,cex=0.5,bg=txtcol,col=txtcol)

#_______________________a global mean temperature
tlims<-range(TS$famous.T,TS$shakun,TS$marcott,na.rm=TRUE)
plot(xlimz,tlims,axes=FALSE,type="n",xlab="",ylab="")


lines(TS$famous.T,xlim=xlimz,col=adjustcolor(modelcolr,0.15))
lines(rollmean(TS$famous.T,k=100,fill=NA),col=modelcolr)

(S <- grconvertY(2, "user", "ndc"))


CIplot(TS$marcott[,1],TS$marcott[,2],TS$marcott[,3],col=proxycolr,add=TRUE,alpha=0.1)
TS$shakun<-window(TS$shakun,start=start(TS$shakun),end=start(TS$marcott))
CIplot(TS$shakun[,1],TS$shakun[,2],TS$shakun[,3],add=TRUE,col=proxycolr,lty=2,alpha=0.1)
units$tanom<-expression(bgroup("[", paste("",{}^{o}, plain(C)),"]"))
mtext(side=4,units$tanom,line=unitslinno,cex=unitscex,las=1)
mtext(side=2,expression(atop(NA, atop(textstyle('Global'), textstyle('Temperature')))),cex=namcex,col="black",line=namlin,las=1)
axis(4,at=seq(-3,0,by=1),labels=FALSE);
mtext(side=4,at=seq(-3,0,by=1),seq(-3,0,by=1),line=axslinno,las=1,cex=axisnumscex)

mtext(side=3,adj=0.01,"a",line=-2,col=modelcolr)

#_______________________ Greenland

rgngrp<-range(TS$ngrip.r,TS$ngrip.echam5[,1],TS$ngrip.hadcm3[,1])

plot(xlimz,rgngrp,axes=FALSE,type="n",xlab="",ylab="")
lines(window(TS$ngrip.r,start=xlimz[1],end=xlimz[2]),col=adjustcolor(proxycolr,0.15))
lines(rollmean(TS$ngrip.r,k = 25),col=proxycolr)
xtkz<-axTicks(2)[seq(1,by=2,length(axTicks(2))-1)]

axis(2,col=proxycolr,at=xtkz,labels=FALSE)
mtext(side=2,col=proxycolr,at=xtkz,xtkz,line=axslinno,las=1,cex=axisnumscex)
#mtext(side=2,expression(paste("\u0394",bgroup("[","\u2030" ,"]"))),cex=unitscex,col="black",line=unitslinno,las=1)
mtext(side=2,expression(paste(bgroup("[","\u2030" ,"]"))),cex=unitscex,col=proxycolr,line=unitslinno,las=1)

xpr<-expression(paste(plain(Greenland)," ", delta^{plain(18)}, plain(O)))
mtext(side=4,xpr,cex=namcex,col="black",line=namlin,las=1)



## points(index(TS$ngrip.hadcm3),coredata(TS$ngrip.hadcm3[,1]),col=hadcm3col,pch=19,cex=0.75)
#arrows(x0=index(TS$ngrip.hadcm3),y0=coredata(TS$ngrip.hadcm3[,1])-2*coredata(TS$ngrip.hadcm3[,2]),y1=coredata(TS$ngrip.hadcm3[,1])+2*coredata(TS$ngrip.hadcm3[,2]),col=hadcm3col,length=0.01,angle=90,code=3,lwd=1)
## points(TS$ngrip.echam5[,1],pch=4,col=echamcol,bg=echamcol,cex=2)
#arrows(x0=index(TS$ngrip.echam5),y0=coredata(TS$ngrip.echam5[,1])-2*coredata(TS$ngrip.echam5[,2])/sqrt(100),y1=coredata(TS$ngrip.echam5[,1])+2*coredata(TS$ngrip.echam5[,2])/sqrt(100),col=echamcol,length=0.01,angle=90,code=3,lwd=1)
mtext(side=3,adj=0.01,"b",line=-2,col=proxycolr)



# ---------------- pollen record
library(readxl)
library(tidyverse)
shl <- read_xlsx('../Sihailongwan/SHL Gesamt.xlsx', sheet = 'Prozentwerte', col_names = TRUE) %>% select(., UQ(sym('age (V 1 )')), '..227', '..228') %>% rename(age = 'age (V 1 )', AP = '..227', NAP = '..228') %>% 
  drop_na(.) %>% mutate(new_age = -age) %>% select(-age) %>% rename(age = new_age) %>% select(age, AP, NAP)
shl <- as.zoo(as.matrix(select(shl, AP, NAP)), order.by = unique(shl$age))
shl_smooth <- loess(y ~ ind.a, span = 0.02)$fitted

ap_colr <- 'steelblue3'
plot(xlimz,range(shl$AP),axes=FALSE,xlab="",ylab="",type="n")

#####
#plot(xlimz,range(shl$AP),xlab="",ylab="",axes=FALSE,type="n")
lines(shl[,1],col=adjustcolor(ap_colr,0.25))
lines(x = index(shl) ,y = shl_smooth, col=adjustcolor(ap_colr,1))

#CIplot(TS$co2_orig[,1],TS$co2_orig[,1]+2*TS$co2_orig[,2],TS$co2_orig[,1]-2*TS$co2_orig[,2],col=co2colr,add=TRUE,alpha=0.1)
#points(TS$co2_orig[length(TS$co2_orig[,1]),1],col=ap_colr,pch=19)
xtks<-c(20, 50, 100)#axTicks(2)[seq(1,by=2,length(axTicks(2)))]
axis(2,at=xtks,labels=FALSE,col=ap_colr);
mtext(side=4,at=xtks,xtks,line=axslinno,col=ap_colr,las=1,cex=axisnumscex)
mtext(side=4,paste('[%]'),line=unitslinno,col=ap_colr,las=1,cex=unitscex)
mtext(side=2,bquote(atop(NA, atop(textstyle('Arboreal'), textstyle('Pollen')))),line=namlin,col=ap_colr,las=1,cex=namcex)
mtext(side=3,adj=0.01,"c",line=-1,col=ap_colr)


####### sea level
plot(xlimz,range(window(TS$sealevel,start=-80000,end=0)),axes=FALSE,xlab="",ylab="",type="n")
CIplot(TS$sealevel[,1],TS$sealevel[,2],TS$sealevel[,3],col=sealcolr,add=TRUE,alpha=0.1)
# units$tanom<-expression(paste("[ ", {}^{o}, plain(C),"]"))
mtext(side=2,expression(paste(bgroup("[",plain(m),"]"))),line=unitslinno,cex=unitscex,col=sealcolr,las=1)
mtext(side=4,bquote(atop(NA, atop(textstyle('Relative'), textstyle('Sealevel')))),cex=namcex,col=sealcolr,line=namlin,las=1)
xtks<-seq(-100,0,by=25)
axis(4,at=xtks,labels=FALSE,col=sealcolr);
mtext(side=2,at=xtks,xtks,col=sealcolr,line=axslinno,las=1,cex=axisnumscex)
mtext(side=3,adj=0.01,"d",line=-1,col=sealcolr)

#####
co2colr<-"orangered2"
plot(xlimz,range(TS$co2),xlab="",ylab="",axes=FALSE,type="n")
lines(TS$co2_orig[,1],col=adjustcolor(co2colr,0.25))
lines(TS$co2_orig_smooth,col=adjustcolor(co2colr,1))

#CIplot(TS$co2_orig[,1],TS$co2_orig[,1]+2*TS$co2_orig[,2],TS$co2_orig[,1]-2*TS$co2_orig[,2],col=co2colr,add=TRUE,alpha=0.1)
points(TS$co2_orig[length(TS$co2_orig[,1]),1],col=co2colr,pch=19)
xtks<-c(250,350)#axTicks(2)[seq(1,by=2,length(axTicks(2)))]
axis(2,at=xtks,labels=FALSE,col=co2colr);
mtext(side=4,at=xtks,xtks,line=axslinno,col=co2colr,las=1,cex=axisnumscex)
mtext(side=4,units$co2_orig2,line=unitslinno,col=co2colr,las=1,cex=unitscex)
mtext(side=2,bquote(atop(NA, atop(textstyle(plain(CO)[2]), textstyle('concentration')))),line=namlin,col=co2colr,las=1,cex=namcex)
mtext(side=3,adj=0.01,"e",line=-1,col=co2colr)
#= 5.35 * ln(CO2/(278 ppm))

###############################

# plot(xlimz,range(INS$summer),axes=FALSE,type="n",xlab="",ylab="")
# lines(INS$summer,col="goldenrod",xlim=xlimz)
# axis(2,col="goldenrod",at=c(450,500),labels=FALSE);
# mtext(side=2,at=c(450,500),c(450,500),col="goldenrod",line=0.5)
# mtext(side=2,col="goldenrod",units$INS,line=1.5,cex=0.75,las=1)
# units$insdeg<-expression(paste("Insolation 65", {}^{o}, plain(N),"]"))
# mtext(side=2,col="goldenrod",units$insdeg,line=1,cex=0.75,las=1)
# mtext(side=3,adj=0.01,"d",line=-1,col="goldenrod")
# par(new=TRUE)
plot(xlimz,range(INS$summer/INS$winter)*c(0.95,1.01),axes=FALSE,type="n",xlab="",ylab="")
lines(INS$summer/INS$winter,lwd=2,col=insolcolr)
#lines(INS$winter,col=insolcolr)
axis(4,col=insolcolr,at=c(15,20,25),labels=FALSE);
mtext(side=2,col=insolcolr,at=c(15,20,25),c(15,20,25),line=axslinno,las=1,cex=axisnumscex)
#mtext(side=4,units$INS,col=insolcolr,line=3,cex=0.75)
mtext(side=4,expression(plain(Seasonality)),col=insolcolr,line=namlin,cex=namcex,las=1)
mtext(side=2,expression(bgroup("[",frac(plain(June),plain(Dec.)),"]")),col=insolcolr,line=unitslinno,cex=unitscex,las=1)

axis(1,at=seq(-80,0,by=10)*1000,labels=FALSE);
mtext(side=1,at=seq(-80,0,by=10)*1000,seq(-80,0,by=10),line=1,cex=axisnumscex)
mtext(side=3,adj=0.01,"f",line=-1,col=insolcolr)

# box()
# (Y <- grconvertX(-c(0,11.5), "user", "ndc"))
# (S <- grconvertX(30, "user", "ndc"))
# pushViewport(viewport())
# for (i in 1:length(Y)){
#   #grid.lines(y = c(0.05,0.95), x = Y[i], gp = gpar(col = "gray90",lty=2,lwd=3))
#   grid.lines(y = c(0,S), x = Y[i], gp = gpar(col = "gray90",lty=2,lwd=2))
#   
#   }
# popViewport()
par(xpd=NA)
tmp.y2 <- cnvrt.coords(x=NA, y=tmp.y, input='dev')$usr$y

segz<-c(-11500,-19000,-27000)
segments(c(min(xlimz),max(xlimz)),par('usr')[3],c(par('usr')[1],par('usr')[2]),tmp.y2)

# segments(x0=c(-11500),x1=c(-11500),y1=min(INS$summer/INS$winter),y0=1*tmp.y2,lty=2,col="grey")
segments(x0=MIS.trans,x1=MIS.trans,y1=min(INS$summer/INS$winter),y0=1*tmp.y2,lty=2,col="grey")

#segments(x0=min(xlimz),x1=max(xlimz),y0=c(0,tmp.y2))#,c(-80,0)*1000,1.025*tmp.y2)
#segments(x0=c(min(xlimz),max(xlimz)),y0=c(0,tmp.y2))#,c(-80,0)*1000,1.025*tmp.y2)
#dev.copy2pdf(file=paste(outputdir,"/Fig1.pdf",sep=""))

dev.off()


