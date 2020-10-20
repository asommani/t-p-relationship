
tsg_scal <- apply(scaledT, 3, weighted_global_mean) 
psg_scal <- apply(scaledP, 3, weighted_global_mean) 
vapg_scal <- apply(scaledV, 3, weighted_global_mean) 

tsg_scal_sd <- apply(scaledT, 3, weighted_global_sd) 
psg_scal_sd <- apply(scaledP, 3, weighted_global_sd) 
vapg_scal_sd <- apply(scaledV, 3, weighted_global_sd) 

plot_width= 6.8
plot_heigth =  8.6
cexs.ax=1.8
cexs.main = 1.8
cexs = 1.8
cex.leg =1.3

##### Absolute vlaues
#######
pdf(paste0(plotdrive,"/Global_trends/Scaled_T-P-Vapor_on_land_timeseries_with_gauss_smooth_",lowpass,"yr.pdf"), width = plot_width, height = plot_heigth*(3/3))
par(mfrow=c(3,1))
par(mar=c(4.1,5.1,4.1,1.1))
par(family='serif')
plot(c(1901:2019),tsg_scal, type='l', xlab="yr", ylab="[°C]",
     main= paste0("Global scaled mean annual temperature on land"),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(tsg_scal), col="grey20",lty=3)

zts <- gaussdetr(zoo(tsg_scal, order.by = as.numeric(names(tsg_scal))),lowpass)$Xsmooth
lines(zts, col="brown")
lm <- lm(tsg_scal ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("topleft", 
       legend = c("Scaled yearly mean", paste0("Gauss. smooth, lowp=",lowpass," yrs"),
                  paste0("Linear fit slope m=",round(lm$coefficients[2]*100,2),"%")), 
       col = c("black","brown","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)

plot(c(1901:2019),vapg_scal, type='l', xlab="yr", ylab="[hPa]",
     main= paste0("Global scaled mean annual vapor pressure on land \n corr T-Vap: ", 
                  round(cor(tsg_scal,vapg_scal),2),", corr P-Vap: ",
                  round(cor(psg_scal,vapg_scal),2), ", corr P-T: ",
                  round(cor(tsg_scal,psg_scal),2))
     ,col="darkorange4",cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(vapg_scal), col="grey20",lty=3)

zvap <- gaussdetr(zoo(vapg_scal, order.by = as.numeric(names(vapg_scal))),lowpass)$Xsmooth
lines(zvap, col="goldenrod2")
lm <- lm(vapg_scal ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("topleft", legend = c("Scaled yearly mean", paste0("Gauss. smooth, lowp=",lowpass," yrs"),paste0("Linear fit slope m=",round(lm$coefficients[2]*100,2),"%")), 
       col = c("darkorange4","goldenrod2","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)

# mean annual prec
zps<- gaussdetr(zoo(psg_scal, order.by = as.numeric(names(psg_scal))),lowpass)$Xsmooth
plot(c(1901:2019),psg_scal,type='l', col="darkslateblue", xlab="yr", ylab="[mm/yr]",
     main=paste0("Global scaled mean annual precipitation on land  \n corr Gauss. smoother T-Vap: ",
                 round(cor(zts,zvap),2),", P-Vap: ",
                 round(cor(zps,zvap),2), ", P-T: ",
                 round(cor(zts,zps),2)),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(psg_scal), col="grey20",lty=3)
lines(zps, col="dodgerblue2")
lm <- lm(psg_scal ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("topleft", legend = c("Scaled yearly mean", paste0("Gauss. smooth, lowp=",lowpass," yrs"),paste0("Linear fit slope m=",round(lm$coefficients[2]*100,2),"%")),
       col = c("darkslateblue","dodgerblue2","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)
dev.off()
#####

### sd
plot_width= 6.8
plot_heigth =  10
pdf(paste0(plotdrive,"/Global_trends/Scaled_variability_of_T-P-Vapor_on_land_timeseries_with_gauss_smooth_",lowpass,"yr.pdf"), width = plot_width, height = plot_heigth)
par(mfrow=c(3,1))
par(mar=c(4.1,5.1,4.1,1.1))
par(family='serif')
plot(c(1901:2019),tsg_scal_sd, type='l', xlab="yr", ylab="[°C]",
     main= paste0("Global scaled standard deviation of mean annual temperature on land per year"),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(tsg_scal_sd), col="grey20",lty=3)
lm <- lm(tsg_scal_sd ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
zts <- gaussdetr(zoo(tsg_scal_sd, order.by = as.numeric(names(tsg_scal))),lowpass)$Xsmooth
lines(zts, col="brown")
legend("bottomleft", legend = c("Scaled yearly sd", paste0("Gauss. smooth, lowp=",lowpass," yrs"), paste0("Linear fit slope m= ",round(lm$coefficients[2]*100,2),"%")), 
       col = c("black","brown","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)

plot(c(1901:2019),vapg_scal_sd, type='l', xlab="yr", ylab="[hPa]",
     main= paste0("Global scaled standard deviation of mean annual vapor pressure on land per year \n corr sd T-Vap: ", 
                  round(cor(tsg_scal_sd,vapg_scal_sd),2),", corr sd P-Vap: ",
                  round(cor(psg_scal_sd,vapg_scal_sd),2), ", corr sd P-T: ",
                  round(cor(tsg_scal_sd,psg_scal_sd),2))
     ,col="darkorange4",
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(vapg_scal_sd), col="grey20",lty=3)
zvap <- gaussdetr(zoo(vapg_scal_sd, order.by = as.numeric(names(vapg_scal))),lowpass)$Xsmooth
lines(zvap, col="goldenrod2")
lm <- lm(vapg_scal_sd ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("topleft", legend = c("Scaled yearly sd", paste0("Gauss. smooth, lowp=",lowpass," yrs"), paste0("Linear fit slope m= ",round(lm$coefficients[2]*100,2),"%")), 
       col = c("darkorange4","goldenrod2","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)

zps<- gaussdetr(zoo(psg_scal_sd, order.by = as.numeric(names(psg_scal))),lowpass)$Xsmooth
plot(c(1901:2019),psg_scal_sd,type='l', col="darkslateblue", xlab="yr", ylab="[mm/yr]",
     main=paste0("Global scaled standard deviation of annual precipitation on land per year \n corr Gauss. smoother T-Vap: ", 
                 round(cor(zts,zvap),2),", P-Vap: ",
                 round(cor(zps,zvap),2), ", P-T: ",
                 round(cor(zts,zps),2)),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)

abline(h=mean(psg_scal_sd), col="grey20",lty=3)
lines(zps, col="dodgerblue2")
lm <- lm(psg_scal_sd ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("topleft", legend = c("Scaled yearly sd", paste0("Gauss. smooth, lowp=",lowpass," yrs"),paste0("Linear fit slope m=",round(lm$coefficients[2]*100,2),"%")),
       col = c("darkslateblue","dodgerblue2","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)
dev.off()

rm(tsg_scal,psg_scal,vapg_scal,tsg_scal_sd,psg_scal_sd,vapg_scal_sd)

