# Do big corr plot for all of the CRU TMP_PRE years 1901-2019

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

plotdrive = paste0(basedrive,"/sirius/plots/CRU_plots")

source(paste0(basedrive,"/sirius/src/functions/plot_color_schemes.R"))
source(paste0(basedrive,"/sirius/src/functions/CRU_funs.R"))
library(ncdf4)
library(raster) # package for raster manipulation
library(rgdal) # package for geospatial analysis
library(ggplot2) # package for plotting
library(RColorBrewer)

nc_pre <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.pre.dat.nc'))
nc_tmp <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.tmp.dat.nc'))
#nc_vap <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.vap.dat.nc'))

lon <- ncvar_get(nc_pre, "lon")
lat <- ncvar_get(nc_pre, "lat")
time <- ncvar_get(nc_pre,"time") #monthly means from 1901 to 2019

pre.array <- ncvar_get(nc_pre,"pre")
tmp.array <- ncvar_get(nc_tmp,"tmp")
#vap.array <- ncvar_get(nc_vap,"vap")

# es.monthly <- apply(tmp.array, c(1,2), es)
# es.monthly <- aperm(es.monthly, c(2,3,1))


dim(pre.array)
dim(tmp.array)
tmp_name_units <- c(nc_tmp$var$tmp$longname,nc_tmp$var$tmp$units)
print(tmp_name_units)
pre_name_units <- c(nc_pre$var$pre$longname,nc_pre$var$pre$units)
print(pre_name_units)

nc_close(nc_tmp)
nc_close(nc_pre)
rm(nc_tmp,nc_pre)





sd_as_vect <- function(matrix){return(sqrt(var(as.vector(matrix),na.rm=T)))}
ts_global_monthly_sd <- apply(tmp.array,3,sd_as_vect)
ps_global_monthly_sd <- apply(pre.array,3,sd_as_vect)
#vap_global_monthly_sd <- apply(vap.array,3,sd_as_vect)
library(zoo)

# ###### Global_monthly_variability plot #naaah
# pdf(paste0(plotdrive,"/Global_monthly_variability_of_T-P-Vapor_on_land_timeseries_with_five_yr_movave.pdf"), width = 6.8, height = 8.6)
# cexs.ax=1.8
# cexs.main = 1.8
# cexs = 1.8
# par(mfrow=c(3,1))
# par(mar=c(4.1,5.1,4.1,1.1))
# par(family='serif')
# plot(seq(from=1901,to=2020, length.out = 1428),ts_global_monthly_sd, type='l', xlab="year", ylab="[°C]",
#      main= paste0("Global standard deviation of mean annual temperature on land per year"),
#      cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
# 
# lines(seq(from=1903,to=2017, length.out = 1393),rollmean(ts_global_monthly_sd,36), type="l", col="brown")
# abline(h=mean(ts_global_monthly_sd), col="grey20",lty=3)
# 
# plot(seq(from=1901,to=2020, length.out = 1428),vap_global_monthly_sd, type='l', xlab="year", ylab="[hPa]",
#      main= paste0("Global standard deviation of mean annual vapor pressure on land per year")
#      ,col="darkorange4",
#      cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
# lines(seq(from=1903,to=2017, length.out = 1393),rollmean(vap_global_monthly_sd,36), type="l", col="goldenrod2")
# abline(h=mean(vap_global_monthly_sd), col="grey20",lty=3)
# 
# plot(seq(from=1901,to=2020, length.out = 1428),ps_global_monthly_sd,type='l', col="darkslateblue", xlab="year", ylab="[mm/yr]",
#      main=paste0("Global standard deviation of annual precipitation on land per year \n corr sd T-Vap: ", 
#                  round(cor(ts_global_monthly_sd,vap_global_monthly_sd),2),", corr sd P-Vap: ",
#                  round(cor(ps_global_monthly_sd,vap_global_monthly_sd),2), ", corr sd P-T: ",
#                  round(cor(ts_global_monthly_sd,ps_global_monthly_sd),2)),
#      cex.axis=cexs.ax, cex.lab=cexs, cex.main=cexs.main)
# 
# lines(seq(from=1903,to=2017, length.out = 1393),rollmean(ps_global_monthly_sd,36), col="dodgerblue2")
# abline(h=mean(ps_global_monthly_sd), col="grey20",lty=3)
# dev.off()
# ######
# 
# rm(vap.array,vap_global_monthly_sd,ts_global_monthly_sd,ps_global_monthly_sd)
# 






corr.montly <- correlation_array_nc_element_wise(tmp.array,pre.array) #it takes time, I have found no other way in R than do it via loops...

tmp.annual <- annual_mean_values(tmp.array) # it takes time
prec.annual <- annual_sum_values(pre.array) # it takes time
#es.annual <- annual_mean_values(es.monthly)

pdiff <-  apply(prec.annual[,,100:119],c(1,2),mean, na.rm=T)-apply(prec.annual[,,60:89],c(1,2),mean, na.rm=T)
tdiff <-  apply(tmp.annual[,,100:119],c(1,2),mean, na.rm=T)-apply(tmp.annual[,,60:89],c(1,2),mean, na.rm=T)

pdf(paste0(plotdrive,"/CRU_TMP_PRE_anomaly_2019-2000_1989-1960.pdf"),width = 6, height = 8)
par(mfrow=c(2,1))
plot_CRU_slices(tdiff, colp = col_ipcc_temperature(21)[-7], 
                moveticks=c(-6,-5,-4,-3.5,-3,-2.5,-2,-1.5,-1,-0.5,0,0.5,1,1.5,2,2.5,3,3.5,4,5,6), colorbarlab ="[°C]")
plot_CRU_slices(pdiff, colp=col_ipcc_precip(200), colorbarlab = "[mm/year]")  #colorRampPalette(col_ipcc_precip(13)[-7])(200))
dev.off()


corr.annual <- correlation_array_nc_element_wise(tmp.annual,prec.annual)

indexes <- c(2,4,8,16,10)
plist <- list()
tlist <- list()
corrlist <- list()
for (i in seq(length(indexes))){
  plist[[i]] <- nyears_mean_values(prec.annual,indexes[i])
  tlist[[i]] <- nyears_mean_values(tmp.annual,indexes[i])
  corrlist[[i]] <- correlation_array_nc_element_wise(tlist[[i]],plist[[i]])
}
names(corrlist) <- indexes
names(tlist) <- indexes
names(plist) <- indexes

pdf(paste0(plotdrive,"/T-P_cors_different_timescales_1901-2019.pdf"),width = 8.4, height = 7)
par(mfrow=c(3,2))
par(mar=c(2.1,2.1,3.1,2.1))
plot_CRU_slices(corr.montly, colp = col_ipcc_temperature(255), 
                title = paste0("Montly mean T-P correlation for 1901-2019 \n total mean montly corr on land: "
                               ,round(mean(corr.montly,na.rm=T),2)),colNAs = "gray")

plot_CRU_slices(corr.annual, colp = col_ipcc_temperature(255), 
                title = paste0("Annual mean T-P correlation for 1901-2019 \n total annual corr on land: "
                               ,round(mean(corr.annual,na.rm=T),2),", n=",dim(tmp.annual)[3]), colNAs = "gray")
for (i in seq(length(indexes)-1)){
plot_CRU_slices(corrlist[[i]], colp = col_ipcc_temperature(255), 
                title = paste0(indexes[i],"-annual mean T-P correlation for 1901-2019 \n total annual corr on land: "
                               ,round(mean(corrlist[[i]],na.rm=T),2),", n=",dim(plist[[i]])[3]), colNAs = "gray")
}
dev.off()

pdf(paste0(plotdrive,"/T-P_cors_with_decadal_1901-2019.pdf"),width = 5, height = 7)
par(mfrow=c(3,1))
par(mar=c(2.1,2.1,3.1,2.1))
plot_CRU_slices(corr.montly, colp = col_ipcc_temperature(255), 
                title = paste0("Montly mean T-P correlation for 1901-2019 \n total mean montly corr on land: "
                               ,round(mean(corr.montly,na.rm=T),2)),colNAs = "gray")

plot_CRU_slices(corr.annual, colp = col_ipcc_temperature(255), 
                title = paste0("Annual mean T-P correlation for 1901-2019 \n total annual corr on land: "
                               ,round(mean(corr.annual,na.rm=T),2),", n=",dim(tmp.annual)[3]), colNAs = "gray")

plot_CRU_slices(corrlist[[5]], colp = col_ipcc_temperature(255), 
                  title = paste0(indexes[5],"-annual mean T-P correlation for 1901-2019 \n total annual corr on land: "
                                 ,round(mean(corrlist[[5]],na.rm=T),2),", n=",dim(plist[[5]])[3]), colNAs = "gray")

dev.off()

dimnames(tmp.annual) <- list(lon,lat,c(1901:2019))
dimnames(prec.annual) <- list(lon,lat,c(1901:2019))
saveRDS(tmp.annual, file = paste0(basedrive,"/sirius/data/CRU/tmp_annual_1901-2019.rds"))
saveRDS(prec.annual, file = paste0(basedrive,"/sirius/data/CRU/pre_annual_1901-2019.rds"))
#saveRDS(es.annual, file = paste0(basedrive,"/sirius/data/CRU/es_annual_1901-2019.rds"))

#save(corr.montly,corr.annual, plist, tlist,corrlist, file = paste0(basedrive,"/sirius/data/CRU/TPcors.RData"))
