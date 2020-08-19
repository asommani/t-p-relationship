#lowtime_years_ago <- mis_transitions[5]
#hightime_years_ago <- mis_transitions[2]
# xbar <- 14

lowtime_years_ago <- 100000
hightime_years_ago <- 0
xbar <- 0


xlimi = c(lowtime_years_ago*0.001,hightime_years_ago*0.001)
xlimi = c(100,0)
colT = "black"
colP = "blue"
alphats = 0.6
alphamean = 0.4


if (withSHL == TRUE){
par(mfrow = c(5,1))

#### plotting SHL

ylimiPann = c(0,1000)
ylimiTann = c(-10,6)

time_mask <- as.numeric(rownames(SHL_prc)) > hightime_years_ago & as.numeric(rownames(SHL_prc)) < lowtime_years_ago

ft <- as.numeric(rownames(SHL_prc)[time_mask])*0.001

yT <- SHL.array[time_mask,tvar,2,1]
yP <- SHL.array[time_mask,pvar,2,1]

yTsmooth <- SHL.array[time_mask,tvar,2,4]
yPsmooth <- SHL.array[time_mask,pvar,2,4]
par(mar=c(3,4,3,5))

#par(mar=c(2,4,2,4))
plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=xlimi,col=alpha(colT,alphats),xlab='',main =paste0('Sihailongwan, ',tvar,' and ', pvar), cex.main =1.5)
lines(ft,yTsmooth,col=colT)

arrows(xbar,JingyuClim[[tvar]]$avg[6],
      xbar, JingyuClim[[tvar]]$avg[5],
       col=colT,lwd=2,code = 3,angle=90)
points(xbar,JingyuClim[[tvar]]$avg[1], col= colT)

mtext(paste0(tvar, "  [°C]"), side = 2, col = colT, line = 2)
abline(h = mean(yT, na.rm = T), col = alpha(colT,alphamean), lty = 6)


par(new = TRUE)
plot(ft, yP, col = alpha(colP,alphats), type = "l", axes = FALSE, xlab = "", ylab = "",xlim=xlimi)
lines(ft,yPsmooth,col=colP)

arrows(xbar, JingyuClim[[pvar]]$avg[6],
       xbar,JingyuClim[[pvar]]$avg[5],
       col=colP,lwd=2,code = 3,angle=90)
points(xbar,JingyuClim[[pvar]]$avg[1], col= colP)


axis(4, col.axis = colP, col = colP)
mtext(side = 4,paste0(pvar," [mm]") ,col = colP, padj = 4)
abline(h = mean(yP, na.rm = T), col = alpha(colP,alphamean), lty = 6)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2)

grid()
} else{par(mfrow = c(4,1))}

#### Plotting Monticchio! remember to NA the too big ISR point

#ylimiPann = c(200,1200)
ylimiTann = c(5,14)

time_mask <- as.numeric(rownames(MNT_prc)) > hightime_years_ago & as.numeric(rownames(MNT_prc)) < lowtime_years_ago
new_NA_index <- which((1:length(rownames(MNT_prc)))[time_mask] == 188)

ft <- append(as.numeric(rownames(MNT_prc)[time_mask])*0.001,NA,new_NA_index)

yT <- append(MNT.array[time_mask,tvar,2,1],NA,new_NA_index)
yP <- append(MNT.array[time_mask,pvar,2,1],NA,new_NA_index)

yTsmooth <- append(MNT.array[time_mask,tvar,2,4],NA,new_NA_index)
yPsmooth <- append(MNT.array[time_mask,pvar,2,4],NA,new_NA_index)
par(mar=c(3,4,3,5))

#par(mar=c(2,4,2,4))
plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=xlimi,col=alpha(colT,alphats),xlab='',main =paste0('Lago Grande di Monticchio, ',tvar,' and ', pvar), cex.main =1.5)
lines(ft,yTsmooth,col=colT)

arrows(xbar,Monticchio$Temp_ClimExpl['T',tvar]+Monticchio$Temp_ClimExpl['sd',tvar],
       xbar,Monticchio$Temp_ClimExpl['T',tvar]-Monticchio$Temp_ClimExpl['sd',tvar],
       col=colT,lwd=2,code = 3,angle=90)
points(xbar,Monticchio$Temp_ClimExpl['T',tvar], col= colT)

mtext(paste0(tvar, "  [°C]"), side = 2, col = colT, line = 2)
abline(h = mean(yT, na.rm = T), col = alpha(colT,alphamean), lty = 6)


par(new = TRUE)
plot(ft, yP, col = alpha(colP,alphats), type = "l", axes = FALSE, xlab = "", ylab = "",xlim=xlimi)
lines(ft,yPsmooth,col=colP)
arrows(xbar,Monticchio$Prec_ClimExpl['P',pvar]+Monticchio$Prec_ClimExpl['sd',pvar],
       xbar,Monticchio$Prec_ClimExpl['P',pvar]-Monticchio$Prec_ClimExpl['sd',pvar],
       col=colP,lwd=2,code = 3,angle=90)
points(xbar,Monticchio$Prec_ClimExpl['P',pvar], col= colP)

axis(4, col.axis = colP, col = colP)
mtext(side = 4,paste0(pvar," [mm]") ,col = colP, padj = 4)
abline(h = mean(yP, na.rm = T), col = alpha(colP,alphamean), lty = 6)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2)

grid()



### Plotting Tulane!

ylimiTann = c(5,24)
ylimiPann = c(500,1500)

time_mask <- as.numeric(rownames(TUL_prc)) > hightime_years_ago & as.numeric(rownames(TUL_prc)) < lowtime_years_ago

ft <- append(as.numeric(rownames(TUL_prc)[time_mask])*0.001,NA,after=which(TUL_meta$ISR[time_mask]>1500))

yT <- append(TUL.array[time_mask,tvar,2,1],NA,after=which(TUL_meta$ISR[time_mask]>1500))
yP <- append(TUL.array[time_mask,pvar,2,1],NA,after=which(TUL_meta$ISR[time_mask]>1500))

yTsmooth <- append(TUL.array[time_mask,tvar,2,4],NA,after=which(TUL_meta$ISR[time_mask]>1500))
yPsmooth <- append(TUL.array[time_mask,pvar,2,4],NA,after=which(TUL_meta$ISR[time_mask]>1500))

#par(mar=c(2,4,2,4))
plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=xlimi,col=alpha(colT,alphats),xlab='',main =paste0('Lake Tulane, ',tvar,' and ', pvar), cex.main =1.5)
lines(ft,yTsmooth,col=colT)
arrows(xbar,TUL_meta$Temp_CRU$MTCO+1,
       xbar,TUL_meta$Temp_CRU$MTCO-1,
       col=colT,lwd=2,code = 3,angle=90)
####!!!!! Porcoddio
arrows(xbar,TUL_meta$Temp_CRU[tvar]+1,
       xbar,TUL_meta$Temp_CRU[tvar]-1,
       col=colT,lwd=2,code = 3,angle=90)
mtext(paste0(tvar, "  [°C]"), side = 2, col = colT, line = 2)
abline(h = mean(yT, na.rm = T), col = alpha(colT,alphamean), lty = 6)
points(xbar,TUL_meta$Temp_CRU[tvar], col= colT)
par(new = TRUE)
plot(ft, yP, col = alpha(colP,alphats), type = "l", axes = FALSE, xlab = "", ylab = "",xlim=xlimi)
lines(ft,yPsmooth,col=colP)
arrows(xbar,TUL_meta$Prec_CRU[pvar][1] +TUL_meta$Prec_CRU[2,pvar],
       xbar,TUL_meta$Prec_CRU[pvar][1]-TUL_meta$Prec_CRU[2,pvar],
       col=colP,lwd=2,code = 3,angle=90)
axis(4, col.axis = colP, col = colP)
mtext(side = 4,paste0(pvar," [mm]") ,col = colP, padj = 4)
abline(h = mean(yP, na.rm = T), col = alpha(colP,alphamean), lty = 6)
points(xbar,TUL_meta$Prec_CRU[pvar][1], col= colP)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2)

grid()

#dev.off()

# pdf(paste0(plotsdir,"/T-P_timeseries2.pdf"),bg= "transparent", width = 10, height = 6)
# par(mfrow = c(2,1))
xlimi = c(lowtime_years_ago*0.001,hightime_years_ago*0.001)
colT = "black"
colP = "blue"
alphats = 0.6
alphamean = 0.4


### Plotting Little Lake!

ylimiTann = c(0,15)
ylimiPann = c(500,1500)

time_mask <- as.numeric(rownames(LIT_prc)) > hightime_years_ago & as.numeric(rownames(LIT_prc)) < lowtime_years_ago

ft <- as.numeric(rownames(LIT_prc)[time_mask])*0.001
yT <- LIT.array[time_mask,tvar,2,1]
yP <- LIT.array[time_mask,pvar,2,1]

yTsmooth <- LIT.array[time_mask,tvar,2,4]
yPsmooth <- LIT.array[time_mask,pvar,2,4]

#par(mar=c(2,4,2,4))
plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=xlimi,col=alpha(colT,alphats),xlab='',main =paste0('Little Lake, ',tvar,' and ', pvar),cex.main =1.5)
lines(ft,yTsmooth,col=colT)

arrows(xbar,LIT_meta$Temp_CRU[tvar]+1,
       xbar,LIT_meta$Temp_CRU[tvar]-1,
       col=colT,lwd=2,code = 3,angle=90)
mtext(paste0(tvar, "  [°C]"), side = 2, col = colT, line = 2)
abline(h = mean(yT, na.rm = T), col = alpha(colT,alphamean), lty = 6)
points(xbar,LIT_meta$Temp_CRU[tvar], col= colT)
par(new = TRUE)
plot(ft, yP, col = alpha(colP,alphats), type = "l", axes = FALSE, xlab = "", ylab = "",xlim=xlimi)
lines(ft,yPsmooth,col=colP)
arrows(xbar,LIT_meta$Prec_CRU[pvar][1] +LIT_meta$Prec_CRU[2,pvar],
       xbar,LIT_meta$Prec_CRU[pvar][1]-LIT_meta$Prec_CRU[2,pvar],
       col=colP,lwd=2,code = 3,angle=90)
axis(4, col.axis = colP, col = colP)
mtext(side = 4,paste0(pvar," [mm]") ,col = colP, padj = 4)
abline(h = mean(yP, na.rm = T), col = alpha(colP,alphamean), lty = 6)
points(xbar,LIT_meta$Prec_CRU[pvar][1], col= colP)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2)

grid()



### Plotting Fargher!

ylimiTann = c(0,10)
ylimiPann = c(500,1500)

time_mask <- as.numeric(rownames(FAR_prc)) > hightime_years_ago & as.numeric(rownames(FAR_prc)) < lowtime_years_ago

ft <- append(as.numeric(rownames(FAR_prc)[time_mask])*0.001,NA,after=which(FAR_meta$ISR[time_mask]>1500))

yT <- append(FAR.array[time_mask,tvar,2,1],NA,after=which(FAR_meta$ISR[time_mask]>1500))
yP <- append(FAR.array[time_mask,pvar,2,1],NA,after=which(FAR_meta$ISR[time_mask]>1500))

yTsmooth <- append(FAR.array[time_mask,tvar,2,4],NA,after=which(FAR_meta$ISR[time_mask]>1500))
yPsmooth <- append(FAR.array[time_mask,pvar,2,4],NA,after=which(FAR_meta$ISR[time_mask]>1500))

#par(mar=c(3,4,3,4))
plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=xlimi ,col=alpha(colT,alphats),xlab='',main =paste0('Fargher Lake, ',tvar,' and ', pvar), cex.main =1.5)
lines(ft,yTsmooth,col=colT)

arrows(xbar,FAR_meta$Temp_CRU[tvar]+1,
       xbar,FAR_meta$Temp_CRU[tvar]-1,
       col=colT,lwd=2,code = 3,angle=90)
mtext(paste0(tvar, "  [°C]"), side = 2, col = colT, line = 2)
abline(h = mean(yT, na.rm = T), col = alpha(colT,alphamean), lty = 6)
points(xbar,FAR_meta$Temp_CRU[tvar], col= colT)
par(new = TRUE)
plot(ft, yP, col = alpha(colP,alphats), type = "l", axes = FALSE, xlab = "", ylab = "",xlim=xlimi)
lines(ft,yPsmooth,col=colP)
arrows(xbar,FAR_meta$Prec_CRU[pvar][1] +FAR_meta$Prec_CRU[2,pvar],
       xbar,FAR_meta$Prec_CRU[pvar][1]-FAR_meta$Prec_CRU[2,pvar],
       col=colP,lwd=2,code = 3,angle=90)
axis(4, col.axis = colP, col = colP)
mtext(side = 4,paste0(pvar," [mm]") ,col = colP, padj = 4)
abline(h = mean(yP, na.rm = T), col = alpha(colP,alphamean), lty = 6)
points(xbar,FAR_meta$Prec_CRU[pvar][1], col= colP)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2)

grid()


