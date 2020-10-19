# global means and variability plot

# pdf(paste0(plotdrive,"/Global_T-P-Vapor_on_land_timeseries_with_loess.pdf"), width = 6.8, height = 8.6)
# cexs.ax=1.8
# cexs.main = 1.8
# cexs = 1.8
# cex.leg =1.6
# par(mfrow=c(3,1))
# par(mar=c(4.1,5.1,4.1,1.1))
# par(family='serif')
# plot(c(1901:2019),ts_global, type='l', xlab="year", ylab="[°C]",
#      main= paste0("Global mean annual temperature on land"),
#      cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
# abline(h=mean(ts_global), col="grey20",lty=3)
# 
# loe <- loess(ts_global ~ names(ts_global))
# lines(names(ts_global),predict(loe),col='brown')
# legend("topleft", legend = c("Global mean", "Loess", "1901-2019 mean value"), 
#        col = c("black","brown","grey20"), lty=c(1,1,3),bty="n", cex=cex.leg)
# 
# plot(c(1901:2019),vap_global, type='l', xlab="year", ylab="[hPa]",
#      main= paste0("Global mean annual vapor pressure on land \n corr T-Vap: ", 
#                   round(cor(ts_global,vap_global),2),", corr P-Vap: ",
#                   round(cor(ps_global,vap_global),2), ", corr P-T: ",
#                   round(cor(ts_global,ps_global),2))
#      ,col="darkorange4",cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
# abline(h=mean(vap_global), col="grey20",lty=3)
# 
# loe <- loess(vap_global ~ names(vap_global))
# lines(names(vap_global),predict(loe),col='goldenrod2')
# legend("topleft", legend = c("Global mean", "Loess", "1901-2019 mean value"), 
#        col = c("darkorange4","goldenrod2","grey20"), lty=c(1,1,3),bty="n", cex=cex.leg)
# 
# plot(c(1901:2019),ps_global,type='l', col="darkslateblue", xlab="year", ylab="[mm/yr]",
#      main=paste0("Global annual precipitation on land  \n corr Loess T-Vap: ", 
#                  round(cor(predict(loess(vap_global ~ names(vap_global))),predict(loess(ts_global ~ names(ts_global)))),2),", corr Loess P-Vap: ",
#                  round(cor(predict(loess(vap_global ~ names(vap_global))),predict(loess(ps_global ~ names(ps_global)))),2), ", corr Loess P-T: ",
#                  round(cor(predict(loess(ps_global ~ names(ps_global))),predict(loess(ts_global ~ names(ts_global)))),2)),
#      cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
# abline(h=mean(ps_global), col="grey20",lty=3)
# loe <- loess(ps_global ~ names(ps_global))
# lines(names(ps_global),predict(loe),col='dodgerblue2')
# legend("topleft", legend = c("Global mean", "Loess", "1901-2019 mean value"), 
#        col = c("darkslateblue","dodgerblue2","grey20"), lty=c(1,1,3),bty="n", cex=cex.leg)
# dev.off()

library(nest)

### gaussian band pass
lowpass = 10

pdf(paste0(plotdrive,"/Global_T-P-Vapor_on_land_timeseries_with_gauss_smooth_",lowpass,"yr.pdf"), width = 6.8, height = 8.6)
cexs.ax=1.8
cexs.main = 1.8
cexs = 1.8
cex.leg =1.6
par(mfrow=c(3,1))
par(mar=c(4.1,5.1,4.1,1.1))
par(family='serif')
plot(c(1901:2019),ts_global, type='l', xlab="yr", ylab="[°C]",
     main= paste0("Global mean annual temperature on land"),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(ts_global), col="grey20",lty=3)

zts <- gaussdetr(zoo(ts_global, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
lines(zts, col="brown")
legend("topleft", legend = c("Global mean", paste0("Gauss. smooth, lowp=",lowpass," yrs"), "1901-2019 mean value"), 
       col = c("black","brown","grey20"), lty=c(1,1,3),bty="n", cex=cex.leg)

plot(c(1901:2019),vap_global, type='l', xlab="yr", ylab="[hPa]",
     main= paste0("Global mean annual vapor pressure on land \n corr T-Vap: ", 
                  round(cor(ts_global,vap_global),2),", corr P-Vap: ",
                  round(cor(ps_global_sum,vap_global),2), ", corr P-T: ",
                  round(cor(ts_global,ps_global_sum),2))
     ,col="darkorange4",cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(vap_global), col="grey20",lty=3)

zvap <- gaussdetr(zoo(vap_global, order.by = as.numeric(names(vap_global))),lowpass)$Xsmooth
lines(zvap, col="goldenrod2")
legend("topleft", legend = c("Global mean", paste0("Gauss. smooth, lowp=",lowpass," yrs"), "1901-2019 mean value"), 
       col = c("darkorange4","goldenrod2","grey20"), lty=c(1,1,3),bty="n", cex=cex.leg)

zpsum<- gaussdetr(zoo(ps_global_sum, order.by = as.numeric(names(ps_global_sum))),lowpass)$Xsmooth

plot(c(1901:2019),ps_global_sum,type='l', col="darkslateblue", xlab="yr", ylab="[mm/yr]",
     main=paste0("Global annual precipitation on land  \n corr Gauss. smoother T-Vap: ", 
                 round(cor(zts,zvap),2),", P-Vap: ",
                 round(cor(zpsum,zvap),2), ", P-T: ",
                 round(cor(zts,zpsum),2)),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(ps_global_sum), col="grey20",lty=3)
lines(zpsum, col="dodgerblue2")
legend("topleft", legend = c("Global precipitation", paste0("Gauss. smooth, lowp=",lowpass," yrs"), "1901-2019 mean value"), 
       col = c("darkslateblue","dodgerblue2","grey20"), lty=c(1,1,3),bty="n", cex=cex.leg)



# zps<- gaussdetr(zoo(ps_global, order.by = as.numeric(names(ps_global))),lowpass)$Xsmooth
# plot(c(1901:2019),ps_global,type='l', col="darkslateblue", xlab="yr", ylab="[mm/yr]",
#      main=paste0("Global annual precipitation on land  \n corr Gauss. smoother T-Vap: ", 
#                  round(cor(zts,zvap),2),", P-Vap: ",
#                  round(cor(zps,zvap),2), ", P-T: ",
#                  round(cor(zts,zps),2)),
#      cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
# abline(h=mean(ps_global), col="grey20",lty=3)
# lines(zps, col="dodgerblue2")
# legend("topleft", legend = c("Global mean", paste0("Gauss. smooth, lowp=",lowpass," yrs"), "1901-2019 mean value"), 
#        col = c("darkslateblue","dodgerblue2","grey20"), lty=c(1,1,3),bty="n", cex=cex.leg)
dev.off()


movave = 5
pdf(paste0(plotdrive,"/Global_T-P-Vapor_on_land_timeseries_with_movave_",movave,"yr.pdf"), width = 6.8, height = 8.6)
cexs.ax=1.8
cexs.main = 1.8
cexs = 1.8
cex.leg =1.6
par(mfrow=c(3,1))
par(mar=c(4.1,5.1,4.1,1.1))
par(family='serif')
plot(c(1901:2019),ts_global, type='l', xlab="year", ylab="[°C]",
     main= paste0("Global mean annual temperature on land"),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(ts_global), col="grey20",lty=3)
lines(c((1901+ceiling(movave/2)-1):(2019-floor(movave/2))),rollmean(ts_global,movave), type="l", col="brown")
legend("topleft", legend = c("Global mean", paste0(movave,"-yr moving average"), "1901-2019 mean value"), 
       col = c("black","brown","grey20"), lty=c(1,1,3),bty="n", cex=cex.leg)

plot(c(1901:2019),vap_global, type='l', xlab="year", ylab="[hPa]",
     main= paste0("Global mean annual vapor pressure on land  \n corr T-Vap: ", 
                  round(cor(ts_global,vap_global),2),", corr P-Vap: ",
                  round(cor(ps_global,vap_global),2), ", corr P-T: ",
                  round(cor(ts_global,ps_global),2))
     ,col="darkorange4",
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
lines(c((1901+ceiling(movave/2)-1):(2019-floor(movave/2))),rollmean(vap_global,movave), type="l", col="goldenrod2")
abline(h=mean(vap_global), col="grey20",lty=3)
legend("topleft", legend = c("Global mean", paste0(movave,"-yr moving average"), "1901-2019 mean value"), 
       col = c("darkorange4","goldenrod2","grey20"), lty=c(1,1,3),bty="n", cex=cex.leg)

plot(c(1901:2019),ps_global,type='l', col="darkslateblue", xlab="year", ylab="[mm/yr]",
     main=paste0("Global annual precipitation on land  \n corr mov.ave.: T-Vap: ", 
                 round(cor(rollmean(ts_global,movave),rollmean(vap_global,movave)),2),", P-Vap: ",
                 round(cor(rollmean(ps_global,movave),rollmean(vap_global,movave)),2), ", P-T: ",
                 round(cor(rollmean(ts_global,movave),rollmean(ps_global,movave)),2)),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(ps_global), col="grey20",lty=3)
lines(c((1901+ceiling(movave/2)-1):(2019-floor(movave/2))),rollmean(ps_global,movave), type="l", col="dodgerblue2")
legend("topleft", legend = c("Global mean", paste0(movave,"-yr moving average"), "1901-2019 mean value"), 
       col = c("darkslateblue","dodgerblue2","grey20"), lty=c(1,1,3),bty="n", cex=cex.leg)

dev.off()







pdf(paste0(plotdrive,"/Global_variability_of_T-P-Vapor_on_land_timeseries_with_five_yr_movave.pdf"), width = 6.8, height = 8.6)
cexs.ax=1.8
cexs.main = 1.8
cexs = 1.8
par(mfrow=c(3,1))
par(mar=c(4.1,5.1,4.1,1.1))
par(family='serif')
plot(c(1901:2019),ts_global_sd, type='l', xlab="year", ylab="[°C]",
     main= paste0("Global standard deviation of mean annual temperature on land per year"),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)

lines(c(1903:2017),rollmean(ts_global_sd,5), type="l", col="brown")
abline(h=mean(ts_global_sd), col="grey20",lty=3)

plot(c(1901:2019),vap_global_sd, type='l', xlab="year", ylab="[hPa]",
     main= paste0("Global standard deviation of mean annual vapor pressure on land per year")
     ,col="darkorange4",
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
lines(c(1903:2017),rollmean(vap_global_sd,5), type="l", col="goldenrod2")
abline(h=mean(vap_global_sd), col="grey20",lty=3)

plot(c(1901:2019),ps_global_sd,type='l', col="darkslateblue", xlab="year", ylab="[mm/yr]",
     main=paste0("Global standard deviation of annual precipitation on land per year \n corr sd T-Vap: ", 
                 round(cor(ts_global_sd,vap_global_sd),2),", corr sd P-Vap: ",
                 round(cor(ps_global_sd,vap_global_sd),2), ", corr sd P-T: ",
                 round(cor(ts_global_sd,ps_global_sd),2)),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)

lines(c(1903:2017),rollmean(ps_global_sd,5), col="dodgerblue2")
abline(h=mean(ps_global_sd), col="grey20",lty=3)

dev.off()

