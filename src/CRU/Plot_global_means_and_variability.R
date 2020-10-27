#### Global temperature on land 

### do a weighted mean (by latitudes) of the global values!!
wi <- rep(cos(lat*pi/180), each=length(lon))

ts_global <- apply(tmp.annual, 3, weighted_global_mean, wi) 
ps_global_sum <- apply(pre.annual, 3, sum, na.rm = T) 
ps_global <- apply(pre.annual, 3, weighted_global_mean, wi) 
vap_global <- apply(vap.annual, 3, weighted_global_mean, wi) 

ts_global_sd <- apply(tmp.annual, 3, weighted_global_sd, wi) 
ps_global_sd <- apply(pre.annual, 3, weighted_global_sd, wi) 
vap_global_sd <- apply(vap.annual, 3, weighted_global_sd, wi) 



# global means and variability plot
plot_width= 6.8
plot_heigth =  8.6
cexs.ax=1.8
cexs.main = 1.8
cexs = 1.8
cex.leg =1.3

library(nest)

#### Global mean with gaussian band pass
######

lowpass = 10

# plot(c(1901:2019),ts_global - mean(ts_global), type='l', xlab="yr", ylab="°C",
#      main= paste0("Global mean annual temperature on land, deviation from 1901-2019 mean"),
#      cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
# abline(h=mean(ts_global - mean(ts_global)), col="grey20",lty=3)
# zts <- gaussdetr(zoo(ts_global - mean(ts_global), order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
# lines(zts, col="brown")
# lm <- lm(ts_global - mean(ts_global) ~ c(1901:2019))
# lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
# legend("topleft", 
#        legend = c("Global mean", paste0("Gauss. smooth, lowp= ",lowpass," yrs"),
#                   paste0("Centering mean = ",round(mean(ts_global),1),"°C"),
#                   paste0("Linear fit slope m= ",round(lm$coefficients[2]*100,2),"%")), 
#        col = c("black","brown","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)





#### % change from mean
########
pdf(paste0(plotdrive,"/Global_trends/Global_percental_change_from_mean_T-P-Vapor_on_land_timeseries_with_gauss_smooth_",lowpass,"yr.pdf"), width = plot_width, height = plot_heigth*(4/3))
par(mfrow=c(4,1))
par(mar=c(4.1,5.1,4.1,1.1))
par(family='serif')
plot(c(1901:2019),ts_global/mean(ts_global), type='l', xlab="yr", ylab="%",
     main= paste0("Global percental change of mean annual temperature on land"),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(ts_global)/mean(ts_global), col="grey20",lty=3)
zts <- gaussdetr(zoo(ts_global/mean(ts_global), order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
lines(zts, col="brown")
lm <- lm(ts_global/mean(ts_global) ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("topleft", 
       legend = c("Global mean", paste0("Gauss. smooth, lowp= ",lowpass," yrs"), paste0("1901-2019 mean = ",round(mean(ts_global),1),"°C"),
                  paste0("Linear fit slope m= ",round(lm$coefficients[2]*100,2),"%")), 
       col = c("black","brown","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)

plot(c(1901:2019),vap_global/mean(vap_global), type='l', xlab="yr", ylab="%",
     main= paste0("Global percental change of mean annual vapor pressure on land \n corr T-Vap: ", 
                  round(cor(ts_global/mean(ts_global),vap_global/mean(vap_global)),2),", corr Psum-Vap: ",
                  round(cor(ps_global_sum/mean(ps_global_sum),vap_global/mean(vap_global)),2), ", corr Psum-T: ",
                  round(cor(ts_global/mean(ts_global),ps_global_sum/mean(ps_global_sum)),2))
     ,col="darkorange4",cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(vap_global)/mean(vap_global), col="grey20",lty=3)

zvap <- gaussdetr(zoo(vap_global/mean(vap_global), order.by = as.numeric(names(vap_global))),lowpass)$Xsmooth
lines(zvap, col="goldenrod2")
lm <- lm(vap_global/mean(vap_global) ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("topleft", legend = c("Global mean", paste0("Gauss. smooth, lowp= ",lowpass," yrs"), paste0("1901-2019 mean= ",round(mean(vap_global),1),"hPa"),paste0("Linear fit slope m= ",round(lm$coefficients[2]*100,2),"%")), 
       col = c("darkorange4","goldenrod2","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)

zpsum<- gaussdetr(zoo(ps_global_sum/mean(ps_global_sum), order.by = as.numeric(names(ps_global_sum))),lowpass)$Xsmooth
plot(c(1901:2019),ps_global_sum/mean(ps_global_sum),type='l', col="darkslateblue", xlab="yr", ylab="%",
     main=paste0("Global percental change of annual precipitation on land  \n corr Gauss. smoother T-Vap: ", 
                 round(cor(zts,zvap),2),", P-Vap: ",
                 round(cor(zpsum,zvap),2), ", P-T: ",
                 round(cor(zts,zpsum),2)),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(ps_global_sum)/mean(ps_global_sum), col="grey20",lty=3)
lines(zpsum, col="dodgerblue2")
lm <- lm(ps_global_sum/mean(ps_global_sum) ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("topleft", legend = c("Global precipitation", paste0("Gauss. smooth, lowp= ",lowpass," yrs"), paste0("1901-2019 mean= ",round(mean(ps_global_sum)*10^-6,0),"·10^6 mm/yr"),paste0("Linear fit slope m= ",round(lm$coefficients[2]*100,2),"%")), 
       col = c("darkslateblue","dodgerblue2","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)


zpsum<- gaussdetr(zoo(ps_global/mean(ps_global), order.by = as.numeric(names(ps_global))),lowpass)$Xsmooth
plot(c(1901:2019),ps_global/mean(ps_global),type='l', col="darkslateblue", xlab="yr", ylab="%",
     main=paste0("Global percental change of mean annual precipitation on land  \n corr Gauss. smoother T-Vap: ", 
                 round(cor(zts,zvap),2),", P-Vap: ",
                 round(cor(zpsum,zvap),2), ", P-T: ",
                 round(cor(zts,zpsum),2)),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(ps_global)/mean(ps_global), col="grey20",lty=3)
lines(zpsum, col="dodgerblue2")
lm <- lm(ps_global/mean(ps_global) ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("topleft", legend = c("Global mean", paste0("Gauss. smooth, lowp= ",lowpass," yrs"),
                             paste0("1901-2019 mean= ",round(mean(ps_global),0),"mm/yr"),paste0("Linear fit slope m= ",round(lm$coefficients[2]*100,2),"%")), 
       col = c("darkslateblue","dodgerblue2","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)
dev.off()
#####

#### Aboslute global values 
#####
pdf(paste0(plotdrive,"/Global_trends/Global_T-P-Vapor_on_land_timeseries_with_gauss_smooth_",lowpass,"yr.pdf"), width = plot_width, height = plot_heigth*(4/3))
par(mfrow=c(4,1))
par(mar=c(4.1,5.1,4.1,1.1))
par(family='serif')
plot(c(1901:2019),ts_global, type='l', xlab="yr", ylab="[°C]",
     main= paste0("Global mean annual temperature on land"),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(ts_global), col="grey20",lty=3)

zts <- gaussdetr(zoo(ts_global, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
lines(zts, col="brown")
lm <- lm(ts_global ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("topleft", 
       legend = c("Global mean", paste0("Gauss. smooth, lowp=",lowpass," yrs"),  paste0("Normalizing mean= ",round(mean(ts_global),1)," °C"),
                  paste0("Linear fit slope m=",round(lm$coefficients[2]*100,2),"%")), 
       col = c("black","brown","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)

plot(c(1901:2019),vap_global, type='l', xlab="yr", ylab="[hPa]",
     main= paste0("Global mean annual vapor pressure on land \n corr T-Vap: ", 
                  round(cor(ts_global,vap_global),2),", corr P-Vap: ",
                  round(cor(ps_global_sum,vap_global),2), ", corr P-T: ",
                  round(cor(ts_global,ps_global_sum),2))
     ,col="darkorange4",cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(vap_global), col="grey20",lty=3)

zvap <- gaussdetr(zoo(vap_global, order.by = as.numeric(names(vap_global))),lowpass)$Xsmooth
lines(zvap, col="goldenrod2")
lm <- lm(vap_global ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("topleft", legend = c("Global mean", paste0("Gauss. smooth, lowp=",lowpass," yrs"), paste0("Normalizing mean= ",round(mean(vap_global),1)," hPa"),paste0("Linear fit slope m=",round(lm$coefficients[2]*100,2),"%")), 
       col = c("darkorange4","goldenrod2","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)

zpsum<- gaussdetr(zoo(ps_global_sum, order.by = as.numeric(names(ps_global_sum))),lowpass)$Xsmooth

plot(c(1901:2019),ps_global_sum,type='l', col="darkslateblue", xlab="yr", ylab="[mm/yr]",
     main=paste0("Global annual precipitation on land  \n corr Gauss. smoother T-Vap: ", 
                 round(cor(zts,zvap),2),", P-Vap: ",
                 round(cor(zpsum,zvap),2), ", P-T: ",
                 round(cor(zts,zpsum),2)),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(ps_global_sum), col="grey20",lty=3)
lines(zpsum, col="dodgerblue2")
lm <- lm(ps_global_sum ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("topleft", legend = c("Global precipitation", paste0("Gauss. smooth, lowp=",lowpass," yrs"), paste0("Normalizing mean= ",round(mean(ps_global_sum)*10^-6,0),"·10^6 mm/yr"),paste0("Linear fit slope m=",round(lm$coefficients[2]*100,-4)*0.00001,"·10^4")), 
       col = c("darkslateblue","dodgerblue2","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)

# mean annual prec
zps<- gaussdetr(zoo(ps_global, order.by = as.numeric(names(ps_global))),lowpass)$Xsmooth
plot(c(1901:2019),ps_global,type='l', col="darkslateblue", xlab="yr", ylab="[mm/yr]",
     main=paste0("Global mean annual precipitation on land  \n corr Gauss. smoother T-Vap: ",
                 round(cor(zts,zvap),2),", P-Vap: ",
                 round(cor(zps,zvap),2), ", P-T: ",
                 round(cor(zts,zps),2)),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(ps_global), col="grey20",lty=3)
lines(zps, col="dodgerblue2")
lm <- lm(ps_global ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("topleft", legend = c("Global mean", paste0("Gauss. smooth, lowp=",lowpass," yrs"), paste0("Normalizing mean= ",round(mean(ps_global),0)," mm/yr"),paste0("Linear fit slope m=",round(lm$coefficients[2]*100,2),"%")),
       col = c("darkslateblue","dodgerblue2","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)
dev.off()
#####


#### SD PLOT
#######
plot_width= 6.8
plot_heigth =  10
pdf(paste0(plotdrive,"/Global_trends/Global_variability_of_T-P-Vapor_on_land_timeseries_with_gauss_smooth_",lowpass,"yr.pdf"), width = plot_width, height = plot_heigth)
par(mfrow=c(3,1))
par(mar=c(4.1,5.1,4.1,1.1))
par(family='serif')
plot(c(1901:2019),ts_global_sd, type='l', xlab="yr", ylab="[°C]",
     main= paste0("Global standard deviation of mean annual temperature on land per year"),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(ts_global_sd), col="grey20",lty=3)
lm <- lm(ts_global_sd ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
zts <- gaussdetr(zoo(ts_global_sd, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
lines(zts, col="brown")
legend("bottomleft", legend = c("Global standard deviation", paste0("Gauss. smooth, lowp=",lowpass," yrs"), paste0("1901-2019 mean sd= ",round(mean(ts_global_sd),1)," °C"),paste0("Linear fit slope m= ",round(lm$coefficients[2]*100,2),"%")), 
       col = c("black","brown","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)

plot(c(1901:2019),vap_global_sd, type='l', xlab="yr", ylab="[hPa]",
     main= paste0("Global standard deviation of mean annual vapor pressure on land per year \n corr sd T-Vap: ", 
                  round(cor(ts_global_sd,vap_global_sd),2),", corr sd P-Vap: ",
                  round(cor(ps_global_sd,vap_global_sd),2), ", corr sd P-T: ",
                  round(cor(ts_global_sd,ps_global_sd),2))
     ,col="darkorange4",
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(vap_global_sd), col="grey20",lty=3)
zvap <- gaussdetr(zoo(vap_global_sd, order.by = as.numeric(names(vap_global))),lowpass)$Xsmooth
lines(zvap, col="goldenrod2")
lm <- lm(vap_global_sd ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("topleft", legend = c("Global standard deviation", paste0("Gauss. smooth, lowp=",lowpass," yrs"), paste0("1901-2019 mean sd= ",round(mean(vap_global_sd),1)," hPa"),paste0("Linear fit slope m= ",round(lm$coefficients[2]*100,2),"%")), 
       col = c("darkorange4","goldenrod2","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)

zps<- gaussdetr(zoo(ps_global_sd, order.by = as.numeric(names(ps_global))),lowpass)$Xsmooth
plot(c(1901:2019),ps_global_sd,type='l', col="darkslateblue", xlab="yr", ylab="[mm/yr]",
     main=paste0("Global standard deviation of annual precipitation on land per year \n corr Gauss. smoother T-Vap: ",
                 round(cor(zts,zvap),2),", P-Vap: ",
                 round(cor(zps,zvap),2), ", P-T: ",
                 round(cor(zts,zps),2)),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)

abline(h=mean(ps_global_sd), col="grey20",lty=3)
lines(zps, col="dodgerblue2")
lm <- lm(ps_global_sd ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("topleft", legend = c("Global standard deviation", paste0("Gauss. smooth, lowp=",lowpass," yrs"), paste0("1901-2019 mean sd= ",round(mean(ps_global_sd),0)," mm/yr"),paste0("Linear fit slope m=",round(lm$coefficients[2]*100,2),"%")),
       col = c("darkslateblue","dodgerblue2","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)
dev.off()
#######

ts_global_in_k <- apply(tmp.annual+273.15, 3, weighted_global_mean, wi) 
ts_global_sd_in_k <- apply(tmp.annual+273.15, 3, weighted_global_sd, wi) 

# same as in C
# plot(c(1901:2019),ts_global_sd_in_k, type='l', xlab="yr", ylab="%",
#      main= paste0("Global standard deviation of mean annual temperature (in K) on land per year"),
#      cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
# abline(h=mean(ts_global_sd_in_k), col="grey20",lty=3)
# lm <- lm(ts_global_sd_in_k ~ c(1901:2019))
# lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
# zts <- gaussdetr(zoo(ts_global_sd_in_k, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
# lines(zts, col="brown")
# legend("bottomleft", legend = c("CV", paste0("Gauss. smooth, lowp=",lowpass," yrs"), 
#                                 paste0("1901-2019 mean sd= ",round(mean(ts_global_sd_in_k),2)," K"),
#                                        paste0("Linear fit slope m= ",round(lm$coefficients[2]*100,2),"%")), 
#        col = c("black","brown","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)
# 


# # instead for the coefficent t in kelvin of variation is very different:
# par(mfrow=c(1,1))
# plot(c(1901:2019),ts_global_sd_in_k/ts_global_in_k, type='l', xlab="yr", ylab="%",
#      main= paste0("Coefficent of variation of global mean annual temperature in Kelvin"),
#      cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
# abline(h=mean(ts_global_sd_in_k/ts_global_in_k), col="grey20",lty=3)
# lm <- lm(ts_global_sd_in_k/ts_global_in_k ~ c(1901:2019))
# lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
# ztsg <- gaussdetr(zoo(ts_global_in_k, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
# zts <- gaussdetr(zoo(ts_global_sd_in_k, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
# lines(zts/ztsg, col="brown")
# legend("bottomleft", legend = c("CV", paste0("Gauss. smooth, lowp=",lowpass," yrs"), paste0("1901-2019 mean sd= ",round(mean(ts_global_sd_in_k/ts_global_in_k),2)," %"),paste0("Linear fit slope m= ",round(lm$coefficients[2]*100,4),"%")), 
#        col = c("black","brown","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)


### Coefficient of variation: dispertion of prob distribution
#######
plot_width= 6.8
plot_heigth =  10
pdf(paste0(plotdrive,"/Global_trends/Global_Coefficent_of_variation_of_T-P-Vapor_on_land_timeseries_with_gauss_smooth_",lowpass,"yr.pdf"), width = plot_width, height = plot_heigth*4/3)
par(mfrow=c(4,1))
par(mar=c(4.1,5.1,5.1,1.1))
par(family='serif')
plot(c(1901:2019),ts_global_sd/ts_global, type='l', xlab="yr", ylab="%",
     main= paste0("Coefficent of variation of global mean annual temperature on land per year"),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(ts_global_sd/ts_global), col="grey20",lty=3)
lm <- lm(ts_global_sd/ts_global ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
ztsg <- gaussdetr(zoo(ts_global, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
zts <- gaussdetr(zoo(ts_global_sd, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
lines(zts/ztsg, col="brown")
legend("bottomleft", legend = c("CV", paste0("Gauss. smooth, lowp=",lowpass," yrs"), paste0("1901-2019 mean CV= ",round(mean(ts_global_sd/ts_global),2)," %"),paste0("Linear fit slope m= ",round(lm$coefficients[2]*100,2),"%")), 
       col = c("black","brown","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)

plot(c(1901:2019),ts_global_sd_in_k/ts_global_in_k, type='l', xlab="yr", ylab="%",
     main= paste0("Coefficent of variation of global mean annual temperature in Kelvin"),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(ts_global_sd_in_k/ts_global_in_k), col="grey20",lty=3)
lm <- lm(ts_global_sd_in_k/ts_global_in_k ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
ztsg <- gaussdetr(zoo(ts_global_in_k, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
zts <- gaussdetr(zoo(ts_global_sd_in_k, order.by = as.numeric(names(ts_global))),lowpass)$Xsmooth
lines(zts/ztsg, col="brown")
legend("bottomleft", legend = c("CV", paste0("Gauss. smooth, lowp=",lowpass," yrs"), paste0("1901-2019 mean CV= ",round(mean(ts_global_sd_in_k/ts_global_in_k),2)," %"),paste0("Linear fit slope m= ",round(lm$coefficients[2]*100,4),"%")), 
       col = c("black","brown","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)


plot(c(1901:2019),vap_global_sd/vap_global, type='l', xlab="yr", ylab="%",
     main= paste0("Coefficent of variation of global mean annual vapor pressure on land per year \n corr sd T-Vap: ", 
                  round(cor(ts_global_sd/ts_global,vap_global_sd/vap_global),2),", corr sd P-Vap: ",
                  round(cor(ps_global_sd/ts_global,vap_global_sd/vap_global),2), ", corr sd P-T: ",
                  round(cor(ts_global_sd/ts_global,ps_global_sd/ps_global),2))
     ,col="darkorange4",
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
abline(h=mean(vap_global_sd/vap_global), col="grey20",lty=3)

zvapg <- gaussdetr(zoo(vap_global, order.by = as.numeric(names(vap_global))),lowpass)$Xsmooth
zvap <- gaussdetr(zoo(vap_global_sd, order.by = as.numeric(names(vap_global))),lowpass)$Xsmooth
lines(zvap/zvapg, col="goldenrod2")
lm <- lm(vap_global_sd/vap_global ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("bottomleft", legend = c("CV", paste0("Gauss. smooth, lowp= ",lowpass," yrs"), paste0("1901-2019 mean CV= ",round(mean(vap_global_sd/vap_global),2)," %"),paste0("Linear fit slope m= ",round(lm$coefficients[2]*100,2),"%")), 
       col = c("darkorange4","goldenrod2","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)

zpsg<- gaussdetr(zoo(ps_global, order.by = as.numeric(names(ps_global))),lowpass)$Xsmooth
zps<- gaussdetr(zoo(ps_global_sd, order.by = as.numeric(names(ps_global))),lowpass)$Xsmooth
plot(c(1901:2019),ps_global_sd/ps_global,type='l', col="darkslateblue", xlab="yr", ylab="%",
     main=paste0("Coefficent of variation of global mean annual precipitation on land per year \n corr smoothed sd T-Vap: ", 
                 round(cor(zts/ztsg,zvap/zvapg),2),", P-Vap: ",
                 round(cor(zps/zpsg,zvap/zvapg),2), ", P-T: ",
                 round(cor(zps/zpsg,zts/ztsg),2)),
     cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)

abline(h=mean(ps_global_sd/ps_global), col="grey20",lty=3)
lines(zps/zpsg, col="dodgerblue2")

lm <- lm(ps_global_sd/ps_global ~ c(1901:2019))
lines(c(1901:2019), predict(lm),col='midnightblue',lty=5)
legend("bottomleft", legend = c("CV", paste0("Gauss. smooth, lowp= ",lowpass," yrs"), paste0("1901-2019 mean CV= ",format(mean(ps_global_sd/ps_global),digits=3)," %"),paste0("Linear fit slope m= ",round(lm$coefficients[2]*100,2),"%")),
       col = c("darkslateblue","dodgerblue2","grey20","midnightblue"), lty=c(1,1,3),bty="n", cex=cex.leg)
dev.off()

rm(ts_global,ps_global,ps_global_sum,vap_global,ts_global_in_k,
   vap_global_sd,ps_global_sd,ts_global_sd,ts_global_sd_in_k)
rm(zps,zpsg,zpsum,zts,ztsg,zvap,zvapg)

######## Commented past code:
######
###### Global means with loess
# pdf(paste0(plotdrive,"/Global_T-P-Vapor_on_land_timeseries_with_loess.pdf"), width = 6.8, height = 8.6)
# cexs.ax=1.8
# cexs.main = 1.8
# cexs = 1.8
# cex.leg =1.6
# par(mfrow=c(3,1))
# par(mar=c(4.1,5.1,4.1,1.1))
# par(family='serif')
# plot(c(1901:2019),ts_global, type='l', xlab="yr", ylab="[°C]",
#      main= paste0("Global mean annual temperature on land"),
#      cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
# abline(h=mean(ts_global), col="grey20",lty=3)
# 
# loe <- loess(ts_global ~ names(ts_global))
# lines(names(ts_global),predict(loe),col='brown')
# legend("topleft", legend = c("Global mean", "Loess", "1901-2019 mean value"), 
#        col = c("black","brown","grey20"), lty=c(1,1,3),bty="n", cex=cex.leg)
# 
# plot(c(1901:2019),vap_global, type='l', xlab="yr", ylab="[hPa]",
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
# plot(c(1901:2019),ps_global,type='l', col="darkslateblue", xlab="yr", ylab="[mm/yr]",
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

### Global means with movave
# movave = 5
# pdf(paste0(plotdrive,"/Global_T-P-Vapor_on_land_timeseries_with_movave_",movave,"yr.pdf"), width = 6.8, height = 8.6)
# cexs.ax=1.8
# cexs.main = 1.8
# cexs = 1.8
# cex.leg =1.6
# par(mfrow=c(3,1))
# par(mar=c(4.1,5.1,4.1,1.1))
# par(family='serif')
# plot(c(1901:2019),ts_global, type='l', xlab="yr", ylab="[°C]",
#      main= paste0("Global mean annual temperature on land"),
#      cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
# abline(h=mean(ts_global), col="grey20",lty=3)
# lines(c((1901+ceiling(movave/2)-1):(2019-floor(movave/2))),rollmean(ts_global,movave), type="l", col="brown")
# legend("topleft", legend = c("Global mean", paste0(movave,"-yr moving average"), "1901-2019 mean value"), 
#        col = c("black","brown","grey20"), lty=c(1,1,3),bty="n", cex=cex.leg)
# 
# plot(c(1901:2019),vap_global, type='l', xlab="yr", ylab="[hPa]",
#      main= paste0("Global mean annual vapor pressure on land  \n corr T-Vap: ", 
#                   round(cor(ts_global,vap_global),2),", corr P-Vap: ",
#                   round(cor(ps_global,vap_global),2), ", corr P-T: ",
#                   round(cor(ts_global,ps_global),2))
#      ,col="darkorange4",
#      cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
# lines(c((1901+ceiling(movave/2)-1):(2019-floor(movave/2))),rollmean(vap_global,movave), type="l", col="goldenrod2")
# abline(h=mean(vap_global), col="grey20",lty=3)
# legend("topleft", legend = c("Global mean", paste0(movave,"-yr moving average"), "1901-2019 mean value"), 
#        col = c("darkorange4","goldenrod2","grey20"), lty=c(1,1,3),bty="n", cex=cex.leg)
# 
# plot(c(1901:2019),ps_global,type='l', col="darkslateblue", xlab="yr", ylab="[mm/yr]",
#      main=paste0("Global annual precipitation on land  \n corr mov.ave.: T-Vap: ", 
#                  round(cor(rollmean(ts_global,movave),rollmean(vap_global,movave)),2),", P-Vap: ",
#                  round(cor(rollmean(ps_global,movave),rollmean(vap_global,movave)),2), ", P-T: ",
#                  round(cor(rollmean(ts_global,movave),rollmean(ps_global,movave)),2)),
#      cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
# abline(h=mean(ps_global), col="grey20",lty=3)
# lines(c((1901+ceiling(movave/2)-1):(2019-floor(movave/2))),rollmean(ps_global,movave), type="l", col="dodgerblue2")
# legend("topleft", legend = c("Global mean", paste0(movave,"-yr moving average"), "1901-2019 mean value"), 
#        col = c("darkslateblue","dodgerblue2","grey20"), lty=c(1,1,3),bty="n", cex=cex.leg)
# 
# dev.off()
#########