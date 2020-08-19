
xlimi = c(mis_transitions[5]*0.001,mis_transitions[2]*0.001)
colT = "black"
colP = "blue"
alphats = 0.6
alphamean = 0.4

#### Plotting Monticchio! remember to NA the too big ISR point

#ylimiPann = c(200,1200)

pdf(paste0(plotsdir,"/T-P_timeseries.pdf"),bg= "transparent", width = 7, height = 9)
#svg(paste0(plotsdir,"/T-P_timeseries.svg"),bg= "transparent", width = 9, height = 11)
#svg(paste0(plotsdir,"/T-P_timeseries.svg"),bg= "transparent", width = 7, height = 9)

par(mfrow = c(4,1))

# pdf(paste0(plotsdir,"/T-P_timeseries1.pdf"),bg= "transparent", width = 10, height = 6)
# par(mfrow = c(2,1))

ylimiTann = c(5,14)

time_mask <- as.numeric(rownames(MNT_prc)) > mis_transitions[2] & as.numeric(rownames(MNT_prc)) < mis_transitions[5]
new_NA_index <- which((1:length(rownames(MNT_prc)))[time_mask] == 188)

ft <- append(as.numeric(rownames(MNT_prc)[time_mask])*0.001,NA,new_NA_index)

yT <- append(MNT.array[time_mask,'Tann',2,1],NA,new_NA_index)
yP <- append(MNT.array[time_mask,'Pann',2,1],NA,new_NA_index)

yTsmooth <- append(MNT.array[time_mask,'Tann',2,4],NA,new_NA_index)
yPsmooth <- append(MNT.array[time_mask,'Pann',2,4],NA,new_NA_index)
par(mar=c(3,4,3,5))

#par(mar=c(2,4,2,4))
plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=xlimi,ylim=ylimiTann,col=alpha(colT,alphats),xlab='',main =paste0('Lago Grande di Monticchio, Tann and Pann, r(T,P)=',round(cor(MNT.array[time_mask,'Tann',2,1],MNT.array[time_mask,'Pann',2,1]),2)), cex.main =1.5)
lines(ft,yTsmooth,col=colT)

arrows(14,Monticchio$Temp_ClimExpl['T','Tann']+Monticchio$Temp_ClimExpl['sd','Tann'],
       14,Monticchio$Temp_ClimExpl['T','Tann']-Monticchio$Temp_ClimExpl['sd','Tann'],
       col=colT,lwd=2,code = 3,angle=90)
points(14,Monticchio$Temp_ClimExpl['T','Tann'], col= colT)

mtext("Tann [°C]", side = 2, col = colT, line = 2, padj = -0.5)
abline(h = mean(yT, na.rm = T), col = alpha(colT,alphamean), lty = 6)


par(new = TRUE)
plot(ft, yP, col = alpha(colP,alphats), type = "l", axes = FALSE, xlab = "", ylab = "",xlim=xlimi)
lines(ft,yPsmooth,col=colP)
arrows(14,Monticchio$Prec_ClimExpl['P','Pann']+Monticchio$Prec_ClimExpl['sd','Pann'],
       14,Monticchio$Prec_ClimExpl['P','Pann']-Monticchio$Prec_ClimExpl['sd','Pann'],
       col=colP,lwd=2,code = 3,angle=90)
points(14,Monticchio$Prec_ClimExpl['P','Pann'], col= colP)

axis(4, col.axis = colP, col = colP)
mtext(side = 4,"Pann [mm]" ,col = colP, padj = 3)
abline(h = mean(yP, na.rm = T), col = alpha(colP,alphamean), lty = 6)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2)

grid()



### Plotting Tulane!

ylimiTann = c(5,24)
ylimiPann = c(500,1500)

time_mask <- as.numeric(rownames(TUL_prc)) > mis_transitions[2] & as.numeric(rownames(TUL_prc)) < mis_transitions[5]

ft <- append(as.numeric(rownames(TUL_prc)[time_mask])*0.001,NA,after=which(TUL_meta$ISR[time_mask]>1500))

yT <- append(TUL.array[time_mask,'Tann',2,1],NA,after=which(TUL_meta$ISR[time_mask]>1500))
yP <- append(TUL.array[time_mask,'Pann',2,1],NA,after=which(TUL_meta$ISR[time_mask]>1500))

yTsmooth <- append(TUL.array[time_mask,'Tann',2,4],NA,after=which(TUL_meta$ISR[time_mask]>1500))
yPsmooth <- append(TUL.array[time_mask,'Pann',2,4],NA,after=which(TUL_meta$ISR[time_mask]>1500))

#par(mar=c(2,4,2,4))
plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=xlimi,ylim=ylimiTann ,col=alpha(colT,alphats),xlab='',main =paste0('Lake Tulane, Tann and Pann, r(T,P)=',round(cor(TUL.array[time_mask,'Tann',2,1],TUL.array[time_mask,'Pann',2,1]),2)), cex.main =1.5)
lines(ft,yTsmooth,col=colT)

arrows(14,TUL_meta$Temp_CRU$Tann+1,
       14,TUL_meta$Temp_CRU$Tann-1,
       col=colT,lwd=2,code = 3,angle=90)
mtext("Tann [°C]", side = 2, col = colT, line = 2, padj = -0.5)
abline(h = mean(yT, na.rm = T), col = alpha(colT,alphamean), lty = 6)
points(14,TUL_meta$Temp_CRU$Tann, col= colT)
par(new = TRUE)
plot(ft, yP, col = alpha(colP,alphats), type = "l", axes = FALSE, xlab = "", ylab = "",xlim=xlimi)
lines(ft,yPsmooth,col=colP)
arrows(14,TUL_meta$Prec_CRU$Pann[1] +TUL_meta$Prec_CRU$Pann[2],
       14,TUL_meta$Prec_CRU$Pann[1]-TUL_meta$Prec_CRU$Pann[2],
       col=colP,lwd=2,code = 3,angle=90)
axis(4, col.axis = colP, col = colP)
mtext(side = 4,"Pann [mm]" ,col = colP, padj = 3)
abline(h = mean(yP, na.rm = T), col = alpha(colP,alphamean), lty = 6)
points(14,TUL_meta$Prec_CRU$Pann[1], col= colP)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2)

grid()

#dev.off()

# pdf(paste0(plotsdir,"/T-P_timeseries2.pdf"),bg= "transparent", width = 10, height = 6)
# par(mfrow = c(2,1))
xlimi = c(mis_transitions[5]*0.001,mis_transitions[2]*0.001)
colT = "black"
colP = "blue"
alphats = 0.6
alphamean = 0.4


### Plotting Little Lake!

ylimiTann = c(0,15)
ylimiPann = c(500,1500)

time_mask <- as.numeric(rownames(LIT_prc)) > mis_transitions[2] & as.numeric(rownames(LIT_prc)) < mis_transitions[5]

ft <- as.numeric(rownames(LIT_prc)[time_mask])*0.001
yT <- LIT.array[time_mask,'Tann',2,1]
yP <- LIT.array[time_mask,'Pann',2,1]

yTsmooth <- LIT.array[time_mask,'Tann',2,4]
yPsmooth <- LIT.array[time_mask,'Pann',2,4]

#par(mar=c(2,4,2,4))
plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=xlimi,ylim=ylimiTann ,col=alpha(colT,alphats),xlab='',main =paste0('Little Lake, Tann and Pann, r(T,P)=',round(cor(LIT.array[time_mask,'Tann',2,1],LIT.array[time_mask,'Pann',2,1]),2)),cex.main =1.5)
lines(ft,yTsmooth,col=colT)

arrows(14,LIT_meta$Temp_CRU$Tann+1,
       14,LIT_meta$Temp_CRU$Tann-1,
       col=colT,lwd=2,code = 3,angle=90)
mtext("Tann [°C]", side = 2, col = colT, line = 2, padj = -0.5)
abline(h = mean(yT, na.rm = T), col = alpha(colT,alphamean), lty = 6)
points(14,LIT_meta$Temp_CRU$Tann, col= colT)
par(new = TRUE)
plot(ft, yP, col = alpha(colP,alphats), type = "l", axes = FALSE, xlab = "", ylab = "",xlim=xlimi)
lines(ft,yPsmooth,col=colP)
arrows(14,LIT_meta$Prec_CRU$Pann[1] +LIT_meta$Prec_CRU$Pann[2],
       14,LIT_meta$Prec_CRU$Pann[1]-LIT_meta$Prec_CRU$Pann[2],
       col=colP,lwd=2,code = 3,angle=90)
axis(4, col.axis = colP, col = colP)
mtext(side = 4,"Pann [mm]" ,col = colP, padj = 3)
abline(h = mean(yP, na.rm = T), col = alpha(colP,alphamean), lty = 6)
points(14,LIT_meta$Prec_CRU$Pann[1], col= colP)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2)

grid()



### Plotting Fargher!

ylimiTann = c(0,10)
ylimiPann = c(500,1500)

time_mask <- as.numeric(rownames(FAR_prc)) > mis_transitions[2] & as.numeric(rownames(FAR_prc)) < mis_transitions[5]

ft <- append(as.numeric(rownames(FAR_prc)[time_mask])*0.001,NA,after=which(FAR_meta$ISR[time_mask]>1500))

yT <- append(FAR.array[time_mask,'Tann',2,1],NA,after=which(FAR_meta$ISR[time_mask]>1500))
yP <- append(FAR.array[time_mask,'Pann',2,1],NA,after=which(FAR_meta$ISR[time_mask]>1500))

yTsmooth <- append(FAR.array[time_mask,'Tann',2,4],NA,after=which(FAR_meta$ISR[time_mask]>1500))
yPsmooth <- append(FAR.array[time_mask,'Pann',2,4],NA,after=which(FAR_meta$ISR[time_mask]>1500))

#par(mar=c(3,4,3,4))
plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=xlimi,ylim=ylimiTann ,col=alpha(colT,alphats),xlab='',main =paste0('Fargher Lake, Tann and Pann, r(T,P)=',format(round(cor(FAR.array[time_mask,'Tann',2,1],FAR.array[time_mask,'Pann',2,1]),2),nsmall=2)), cex.main =1.5)
lines(ft,yTsmooth,col=colT)

arrows(14,FAR_meta$Temp_CRU$Tann+1,
       14,FAR_meta$Temp_CRU$Tann-1,
       col=colT,lwd=2,code = 3,angle=90)
mtext("Tann [°C]", side = 2, col = colT, line = 2, padj = -0.5)
abline(h = mean(yT, na.rm = T), col = alpha(colT,alphamean), lty = 6)
points(14,FAR_meta$Temp_CRU$Tann, col= colT)
par(new = TRUE)
plot(ft, yP, col = alpha(colP,alphats), type = "l", axes = FALSE, xlab = "", ylab = "",xlim=xlimi)
lines(ft,yPsmooth,col=colP)
arrows(14,FAR_meta$Prec_CRU$Pann[1] +FAR_meta$Prec_CRU$Pann[2],
       14,FAR_meta$Prec_CRU$Pann[1]-FAR_meta$Prec_CRU$Pann[2],
       col=colP,lwd=2,code = 3,angle=90)
axis(4, col.axis = colP, col = colP)
mtext(side = 4,"Pann [mm]" ,col = colP, padj = 3)
abline(h = mean(yP, na.rm = T), col = alpha(colP,alphamean), lty = 6)
points(14,FAR_meta$Prec_CRU$Pann[1], col= colP)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2)

grid()
dev.off()
