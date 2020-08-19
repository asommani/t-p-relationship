cexmtex <- 0.8
cexmain <- 1.2
BBCcolP <- "darkorchid4"
LOV800colP <- "cyan"


#svg(paste0(plotsdir,"/ts_with_simulations.svg"),bg= "transparent", width = 9, height = 11)
BBC_time_mask <- abs(as.numeric(dimnames(BBC)[[3]])) > mis_transitions[2]*0.001 & abs(as.numeric(dimnames(BBC)[[3]])) < mis_transitions[5]*0.001
LOVECLIM800_time_mask <- abs(as.numeric(dimnames(LOVECLIM800)[[3]])) > mis_transitions[2] & abs(as.numeric(dimnames(LOVECLIM800)[[3]])) < mis_transitions[5]



pdf(paste0(plotsdir,"/with_also_BBC_and_LOVE800_1.pdf"),bg= "transparent", width = 10.5, height =6) # 6.9
par(mfcol=c(2,2))
#par(mar = c(0, 0, 0, 0))
par(mar=c(2.5,3,2,0.3))


xlimi = c(mis_transitions[5]*0.001,mis_transitions[2]*0.001)

ylimiTann = c(5,22)
ylimiPann = c(200,1300)

time_mask <- as.numeric(rownames(MNT_prc)) > mis_transitions[2] & as.numeric(rownames(MNT_prc)) < mis_transitions[5]

if (length(which((1:length(rownames(MNT_prc)))[time_mask] == 188))==0){
  ft <- as.numeric(rownames(MNT_prc)[time_mask])*0.001
  
  yT <-MNT.array[time_mask,'Tann',2,1]
  yP <- MNT.array[time_mask,'Pann',2,1]
  
  yTsmooth <- MNT.array[time_mask,'Tann',2,4]
  yPsmooth <- MNT.array[time_mask,'Pann',2,4]
  
} else {
  new_NA_index <- which((1:length(rownames(MNT_prc)))[time_mask] == 188)
  
  ft <- append(as.numeric(rownames(MNT_prc)[time_mask])*0.001,NA,new_NA_index)
  
  yT <- append(MNT.array[time_mask,'Tann',2,1],NA,new_NA_index)
  yP <- append(MNT.array[time_mask,'Pann',2,1],NA,new_NA_index)
  
  yTsmooth <- append(MNT.array[time_mask,'Tann',2,4],NA,new_NA_index)
  yPsmooth <- append(MNT.array[time_mask,'Pann',2,4],NA,new_NA_index)
}
# Reconstructions plot
plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=xlimi,ylim=ylimiTann,col=alpha(colT,alphats),xlab='',main ='Lago Grande di Monticchio, Tann', cex.main = cexmain)
lines(ft,yTsmooth,col=colT)

arrows(14,Monticchio$Temp_ClimExpl['T','Tann']+Monticchio$Temp_ClimExpl['sd','Tann'],
       14,Monticchio$Temp_ClimExpl['T','Tann']-Monticchio$Temp_ClimExpl['sd','Tann'],
       col=colT,lwd=1.5,code = 3,angle=90)
points(14,Monticchio$Temp_ClimExpl['T','Tann'], col= colT)

mtext("[°C]", side = 2, col = colT, line = 2, cex = cexmtex)
abline(h = mean(yT, na.rm = T), col = alpha(colT,alphamean), lty = 6)
time <- abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]]))*0.001

# add loveclim
lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])), array.LOVECLIMMis3["MNT","Tann",,1], 'l', xlim= xlimi, col = alpha("coral",0.2))
lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])),array.LOVECLIMMis3["MNT","Tann",,"smoothed"], col = "coral", xlim = xlimi)
abline(h = mean(array.LOVECLIMMis3["MNT","Tann",,1]), col = alpha("coral",alphamean), lty = 6)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2,cex = cexmtex)
legend("topleft", legend = c("LOVECLIM800","LOVECLIM-MIS3","BBC","Proxy"), col = c("goldenrod","coral","Maroon","black"), lty=1, bty='n')

grid()

timebbc <- as.numeric(dimnames(BBC)[[3]])
lines(timebbc[BBC_time_mask], BBC["MNT","Tann",BBC_time_mask], 'l', xlim= xlimi, ylim = ylimiTann, col = "Maroon")
abline(h = mean(BBC["MNT","Tann",BBC_time_mask]), col = alpha("Maroon",alphamean), lty = 6)

timeloveclim8 <- abs(as.numeric(dimnames(LOVECLIM800)[[3]]))*0.001
lines(timeloveclim8[LOVECLIM800_time_mask], LOVECLIM800["MNT","Tann",LOVECLIM800_time_mask], 'l', xlim= xlimi, ylim = ylimiTann, col = "goldenrod")
abline(h = mean(LOVECLIM800["MNT","Tann",LOVECLIM800_time_mask]), col = alpha("goldenrod",alphamean), lty = 6)

# par(new = TRUE)
# Prec pot
plot(ft, yP, col = alpha(colP,alphats), type = "l", axes = T, xlab = "", ylab = "",xlim=xlimi, ylim=ylimiPann,
     main ='Lago Grande di Monticchio, Pann',cex.main = cexmain)
lines(ft,yPsmooth,col=colP)
arrows(14,Monticchio$Prec_ClimExpl['P','Pann']+Monticchio$Prec_ClimExpl['sd','Pann'],
       14,Monticchio$Prec_ClimExpl['P','Pann']-Monticchio$Prec_ClimExpl['sd','Pann'],
       col=colP,lwd=1.5,code = 3,angle=90)
points(14,Monticchio$Prec_ClimExpl['P','Pann'], col= colP)

axis(2, col.axis = colP, col = colP)
mtext(side = 2,"[mm]" ,col = colP, padj = -3.2,cex = cexmtex) 
abline(h = mean(yP, na.rm = T), col = alpha(colP,alphamean), lty = 6)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2,cex = cexmtex)

lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])), array.LOVECLIMMis3["MNT","Pann",,1], 'l', xlim= xlimi,ylim=ylimiPann, col = alpha("darkcyan",0.2))
lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])),array.LOVECLIMMis3["MNT","Pann",,"smoothed"], col = "darkcyan", xlim = xlimi, ylim=ylimiPann)
abline(h = mean(array.LOVECLIMMis3["MNT","Pann",,1]), col = alpha("darkcyan",alphamean), lty = 6)
legend("topleft", legend = c("LOVECLIM800","LOVECLIM-MIS3","BBC","Proxy"), col = c(LOV800colP,"darkcyan",BBCcolP,"blue"), lty=1, bty='n')

grid()

timebbc <- as.numeric(dimnames(BBC)[[3]])
lines(timebbc[BBC_time_mask], BBC["MNT","Pann",BBC_time_mask], 'l', xlim= xlimi, ylim = ylimiTann, col = BBCcolP)
abline(h = mean(BBC["MNT","Pann",BBC_time_mask]), col = alpha(BBCcolP,alphamean), lty = 6)

lines(timeloveclim8[LOVECLIM800_time_mask], LOVECLIM800["MNT","Pann",LOVECLIM800_time_mask], 'l', xlim= xlimi, ylim = ylimiPann, col = LOV800colP)
abline(h = mean(LOVECLIM800["MNT","Pann",LOVECLIM800_time_mask]), col = alpha(LOV800colP,alphamean), lty = 6)


### Plotting Tulane!

ylimiTann = c(10,30)
ylimiPann = c(400,2100)

time_mask <- as.numeric(rownames(TUL_prc)) > mis_transitions[2] & as.numeric(rownames(TUL_prc)) < mis_transitions[5]

ft <- append(as.numeric(rownames(TUL_prc)[time_mask])*0.001,NA,after=which(TUL_meta$ISR[time_mask]>1500))

yT <- append(TUL.array[time_mask,'Tann',2,1],NA,after=which(TUL_meta$ISR[time_mask]>1500))
yP <- append(TUL.array[time_mask,'Pann',2,1],NA,after=which(TUL_meta$ISR[time_mask]>1500))

yTsmooth <- append(TUL.array[time_mask,'Tann',2,4],NA,after=which(TUL_meta$ISR[time_mask]>1500))
yPsmooth <- append(TUL.array[time_mask,'Pann',2,4],NA,after=which(TUL_meta$ISR[time_mask]>1500))

plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=xlimi,ylim=ylimiTann ,col=alpha(colT,alphats),xlab='',main ='Lake Tulane, Tann'
     ,cex.main = cexmain)
lines(ft,yTsmooth,col=colT)

arrows(14,TUL_meta$Temp_CRU$Tann+1,
       14,TUL_meta$Temp_CRU$Tann-1,
       col=colT,lwd=1.5,code = 3,angle=90)
mtext("[°C]", side = 2, col = colT, line = 2,cex = cexmtex)
abline(h = mean(yT, na.rm = T), col = alpha(colT,alphamean), lty = 6)
points(14,TUL_meta$Temp_CRU$Tann, col= colT)

# add loveclim
lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])), array.LOVECLIMMis3["TUL","Tann",,1], 'l', xlim= xlimi, col = alpha("coral",0.2))
lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])),array.LOVECLIMMis3["TUL","Tann",,"smoothed"], col = "coral", xlim = xlimi)
abline(h = mean(array.LOVECLIMMis3["TUL","Tann",,1]), col = alpha("coral",alphamean), lty = 6)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2,cex = cexmtex)
legend("topleft", legend = c("LOVECLIM800","LOVECLIM-MIS3","BBC","Proxy"), col = c("goldenrod","coral","Maroon","black"), lty=1, bty='n')

grid()

timebbc <- as.numeric(dimnames(BBC)[[3]])
lines(timebbc[BBC_time_mask], BBC["TUL","Tann",BBC_time_mask], 'l', xlim= xlimi, ylim = ylimiTann, col = "Maroon")
abline(h = mean(BBC["TUL","Tann",BBC_time_mask]), col = alpha("Maroon",alphamean), lty = 6)

lines(timeloveclim8[LOVECLIM800_time_mask], LOVECLIM800["TUL","Tann",LOVECLIM800_time_mask], 'l', xlim= xlimi, ylim = ylimiTann, col = "goldenrod")
abline(h = mean(LOVECLIM800["TUL","Tann",LOVECLIM800_time_mask]), col = alpha("goldenrod",alphamean), lty = 6)

#par(new = TRUE)

plot(ft, yP, col = alpha(colP,alphats), type = "l", axes = T, xlab = "", ylab = "",xlim=xlimi,ylim = ylimiPann, main = 'Lake Tulane, Pann', cex.main = cexmain)
lines(ft,yPsmooth,col=colP)
arrows(14,TUL_meta$Prec_CRU$Pann[1] +TUL_meta$Prec_CRU$Pann[2],
       14,TUL_meta$Prec_CRU$Pann[1]-TUL_meta$Prec_CRU$Pann[2],
       col=colP,lwd=1.5,code = 3,angle=90)
axis(2, col.axis = colP, col = colP)
mtext(side = 2,"[mm]" ,col = colP, padj = -3.2,cex = cexmtex)
abline(h = mean(yP, na.rm = T), col = alpha(colP,alphamean), lty = 6)
points(14,TUL_meta$Prec_CRU$Pann[1], col= colP)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2,cex = cexmtex)

lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])), array.LOVECLIMMis3["TUL","Pann",,1], 'l', xlim= xlimi,ylim=ylimiPann, col = alpha("darkcyan",0.2))
lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])),array.LOVECLIMMis3["TUL","Pann",,"smoothed"], col = "darkcyan", xlim = xlimi, ylim=ylimiPann)
abline(h = mean(array.LOVECLIMMis3["TUL","Pann",,1]), col = alpha("darkcyan",alphamean), lty = 6)

legend("topleft", legend = c("LOVECLIM800","LOVECLIM-MIS3","BBC","Proxy"), col = c(LOV800colP,"darkcyan",BBCcolP,"blue"), lty=1, bty='n')
grid()

timebbc <- as.numeric(dimnames(BBC)[[3]])
lines(timebbc[BBC_time_mask], BBC["TUL","Pann",BBC_time_mask], 'l', xlim= xlimi, ylim = ylimiTann, col = BBCcolP)
abline(h = mean(BBC["TUL","Pann",BBC_time_mask]), col = alpha(BBCcolP,alphamean), lty = 6)

lines(timeloveclim8[LOVECLIM800_time_mask], LOVECLIM800["TUL","Pann",LOVECLIM800_time_mask], 'l', xlim= xlimi, ylim = ylimiPann, col = LOV800colP)
abline(h = mean(LOVECLIM800["TUL","Pann",LOVECLIM800_time_mask]), col = alpha(LOV800colP,alphamean), lty = 6)

dev.off()
pdf(paste0(plotsdir,"/with_also_BBC_and_LOVE800_2.pdf"),bg= "transparent", width = 10.5, height = 6)
par(mfcol=c(2,2))
### Plotting Little Lake!
par(mar=c(2.5,3,2,0.3))

ylimiTann = c(-7,18)
ylimiPann = c(200,2100)

time_mask <- as.numeric(rownames(LIT_prc)) > mis_transitions[2] & as.numeric(rownames(LIT_prc)) < mis_transitions[5]

ft <- as.numeric(rownames(LIT_prc)[time_mask])*0.001
yT <- LIT.array[time_mask,'Tann',2,1]
yP <- LIT.array[time_mask,'Pann',2,1]

yTsmooth <- LIT.array[time_mask,'Tann',2,4]
yPsmooth <- LIT.array[time_mask,'Pann',2,4]


# 
plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=xlimi,ylim=ylimiTann ,col=alpha(colT,alphats),xlab='',main ='Little Lake, Tann', cex.main = cexmain)
lines(ft,yTsmooth,col=colT)

arrows(14,LIT_meta$Temp_CRU$Tann+1,
       14,LIT_meta$Temp_CRU$Tann-1,
       col=colT,lwd=1.5,code = 3,angle=90)
mtext("[°C]", side = 2, col = colT, line = 2,cex = cexmtex)
abline(h = mean(yT, na.rm = T), col = alpha(colT,alphamean), lty = 6)
points(14,LIT_meta$Temp_CRU$Tann, col= colT)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2,cex = cexmtex)

#Temp Loveclim
lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])), array.LOVECLIMMis3["LIT","Tann",,1], 'l', xlim= xlimi,ylim=ylimiTann, col = alpha("coral",0.2))
lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])),array.LOVECLIMMis3["LIT","Tann",,"smoothed"], col = "coral", xlim = xlimi, ylim=ylimiTann)
abline(h = mean(array.LOVECLIMMis3["LIT","Tann",,1]), col = alpha("coral",alphamean), lty = 6)

legend("topleft", legend = c("LOVECLIM800","LOVECLIM-MIS3","BBC","Proxy"), col = c("goldenrod","coral","Maroon","black"), lty=1, bty='n')

grid()

timebbc <- as.numeric(dimnames(BBC)[[3]])
lines(timebbc[BBC_time_mask], BBC["LIT","Tann",BBC_time_mask], 'l', xlim= xlimi, ylim = ylimiTann, col = "Maroon")
abline(h = mean(BBC["LIT","Tann",BBC_time_mask]), col = alpha("Maroon",alphamean), lty = 6)

lines(timeloveclim8[LOVECLIM800_time_mask], LOVECLIM800["LIT","Tann",LOVECLIM800_time_mask], 'l', xlim= xlimi, ylim = ylimiTann, col = "goldenrod")
abline(h = mean(LOVECLIM800["LIT","Tann",LOVECLIM800_time_mask]), col = alpha("goldenrod",alphamean), lty = 6)

#par(new = TRUE)

#par(new = TRUE)


# prec
plot(ft, yP, col = alpha(colP,alphats), type = "l", axes = T, xlab = "", ylab = "",xlim=xlimi,ylim = ylimiPann, main = 'Little Lake, Pann',cex.main = cexmain)
lines(ft,yPsmooth,col=colP)
arrows(14,LIT_meta$Prec_CRU$Pann[1] +LIT_meta$Prec_CRU$Pann[2],
       14,LIT_meta$Prec_CRU$Pann[1]-LIT_meta$Prec_CRU$Pann[2],
       col=colP,lwd=1.5,code = 3,angle=90)
axis(2, col.axis = colP, col = colP)
mtext(side = 2,"[mm]" ,col = colP, padj = -3.2,cex = cexmtex)
abline(h = mean(yP, na.rm = T), col = alpha(colP,alphamean), lty = 6)
points(14,LIT_meta$Prec_CRU$Pann[1], col= colP)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2,cex = cexmtex)

#Prec Loveclim
lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])), array.LOVECLIMMis3["LIT","Pann",,1], 'l', xlim= xlimi,ylim=ylimiPann, col = alpha("darkcyan",0.2))
lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])),array.LOVECLIMMis3["LIT","Pann",,"smoothed"], col = "darkcyan", xlim = xlimi, ylim=ylimiPann)
abline(h = mean(array.LOVECLIMMis3["LIT","Pann",,1]), col = alpha("darkcyan",alphamean), lty = 6)

legend("topleft", legend = c("LOVECLIM800","LOVECLIM-MIS3","BBC","Proxy"), col = c(LOV800colP,"darkcyan",BBCcolP,"blue"), lty=1, bty='n')
grid()

timebbc <- as.numeric(dimnames(BBC)[[3]])
lines(timebbc[BBC_time_mask], BBC["LIT","Pann",BBC_time_mask], 'l', xlim= xlimi, ylim = ylimiTann, col = BBCcolP)
abline(h = mean(BBC["LIT","Pann",BBC_time_mask]), col = alpha(BBCcolP,alphamean), lty = 6)

lines(timeloveclim8[LOVECLIM800_time_mask], LOVECLIM800["LIT","Pann",LOVECLIM800_time_mask], 'l', xlim= xlimi, ylim = ylimiPann, col = LOV800colP)
abline(h = mean(LOVECLIM800["LIT","Pann",LOVECLIM800_time_mask]), col = alpha(LOV800colP,alphamean), lty = 6)

### Plotting Fargher!

ylimiTann = c(-7,12)
ylimiPann = c(400,1800)

time_mask <- as.numeric(rownames(FAR_prc)) > mis_transitions[2] & as.numeric(rownames(FAR_prc)) < mis_transitions[5]

ft <- append(as.numeric(rownames(FAR_prc)[time_mask])*0.001,NA,after=which(FAR_meta$ISR[time_mask]>1500))

yT <- append(FAR.array[time_mask,'Tann',2,1],NA,after=which(FAR_meta$ISR[time_mask]>1500))
yP <- append(FAR.array[time_mask,'Pann',2,1],NA,after=which(FAR_meta$ISR[time_mask]>1500))

yTsmooth <- append(FAR.array[time_mask,'Tann',2,4],NA,after=which(FAR_meta$ISR[time_mask]>1500))
yPsmooth <- append(FAR.array[time_mask,'Pann',2,4],NA,after=which(FAR_meta$ISR[time_mask]>1500))

plot(ft,yT , type = "l",axes=TRUE,ylab="",xlim=xlimi,ylim=ylimiTann ,col=alpha(colT,alphats),xlab='',main ='Fargher Lake, Tann',cex.main = cexmain)
lines(ft,yTsmooth,col=colT)

arrows(14,FAR_meta$Temp_CRU$Tann+1,
       14,FAR_meta$Temp_CRU$Tann-1,
       col=colT,lwd=1.5,code = 3,angle=90)
mtext("[°C]", side = 2, col = colT, line = 2,cex = cexmtex)
abline(h = mean(yT, na.rm = T), col = alpha(colT,alphamean), lty = 6)
points(14,FAR_meta$Temp_CRU$Tann, col= colT)

# add loveclim
lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])), array.LOVECLIMMis3["FAR","Tann",,1], 'l', xlim= xlimi, col = alpha("coral",0.2))
lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])),array.LOVECLIMMis3["FAR","Tann",,"smoothed"], col = "coral", xlim = xlimi)
abline(h = mean(array.LOVECLIMMis3["FAR","Tann",,1]), col = alpha("coral",alphamean), lty = 6)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2,cex = cexmtex)

legend("topleft", legend = c("LOVECLIM800","LOVECLIM-MIS3","BBC","Proxy"), col = c("goldenrod","coral","Maroon","black"), lty=1, bty='n')

grid()

timebbc <- as.numeric(dimnames(BBC)[[3]])
lines(timebbc[BBC_time_mask], BBC["FAR","Tann",BBC_time_mask], 'l', xlim= xlimi, ylim = ylimiTann, col = "Maroon")
abline(h = mean(BBC["FAR","Tann",BBC_time_mask]), col = alpha("Maroon",alphamean), lty = 6)

lines(timeloveclim8[LOVECLIM800_time_mask], LOVECLIM800["FAR","Tann",LOVECLIM800_time_mask], 'l', xlim= xlimi, ylim = ylimiTann, col = "goldenrod")
abline(h = mean(LOVECLIM800["FAR","Tann",LOVECLIM800_time_mask]), col = alpha("goldenrod",alphamean), lty = 6)

#par(new = TRUE)

plot(ft, yP, col = alpha(colP,alphats), type = "l", axes = T, xlab = "", ylab = "",xlim=xlimi,ylim = ylimiPann, main = 'Fargher Lake, Pann',cex.main = cexmain)
lines(ft,yPsmooth,col=colP)
arrows(14,FAR_meta$Prec_CRU$Pann[1] +FAR_meta$Prec_CRU$Pann[2],
       14,FAR_meta$Prec_CRU$Pann[1]-FAR_meta$Prec_CRU$Pann[2],
       col=colP,lwd=1.5,code = 3,angle=90)
axis(2, col.axis = colP, col = colP)
mtext(side = 2,"[mm]" ,col = colP, padj = -3.2,cex = cexmtex)
abline(h = mean(yP, na.rm = T), col = alpha(colP,alphamean), lty = 6)
points(14,FAR_meta$Prec_CRU$Pann[1], col= colP)
mtext(side = 1,"ka BP" ,col = 'black', padj = 2,cex = cexmtex)

lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])), array.LOVECLIMMis3["FAR","Pann",,1], 'l', xlim= xlimi,ylim=ylimiPann, col = alpha("darkcyan",0.2))
lines(abs(as.numeric(dimnames(array.LOVECLIMMis3)[[3]])),array.LOVECLIMMis3["FAR","Pann",,"smoothed"], col = "darkcyan", xlim = xlimi, ylim=ylimiPann)
abline(h = mean(array.LOVECLIMMis3["FAR","Pann",,1]), col = alpha("darkcyan",alphamean), lty = 6)

legend("topleft", legend = c("LOVECLIM800","LOVECLIM-MIS3","BBC","Proxy"), col = c(LOV800colP,"darkcyan",BBCcolP,"blue"), lty=1, bty='n')
grid()

timebbc <- as.numeric(dimnames(BBC)[[3]])
lines(timebbc[BBC_time_mask], BBC["FAR","Pann",BBC_time_mask], 'l', xlim= xlimi, ylim = ylimiTann, col = BBCcolP)
abline(h = mean(BBC["FAR","Pann",BBC_time_mask]), col = alpha(BBCcolP,alphamean), lty = 6)

lines(timeloveclim8[LOVECLIM800_time_mask], LOVECLIM800["FAR","Pann",LOVECLIM800_time_mask], 'l', xlim= xlimi, ylim = ylimiPann, col = LOV800colP)
abline(h = mean(LOVECLIM800["FAR","Pann",LOVECLIM800_time_mask]), col = alpha(LOV800colP,alphamean), lty = 6)

dev.off()
