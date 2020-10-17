# construct corrected es_monthly values

# Create month_es matrix

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"

library(ncdf4)

nc_tmp <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.tmp.dat.nc'))
nc_dtr <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.dtr.dat.nc'))

tmp.array <- ncvar_get(nc_tmp,"tmp")
dtr.array <- ncvar_get(nc_dtr,"dtr")

nc_close(nc_dtr)
nc_close(nc_tmp)
rm(nc_dtr,nc_tmp)
es <- function(Temp){ 
  es = 6.1094*exp(17.625*Temp/(Temp +243.04))
  return(es)}
es.monthly <- array(dim=dim(tmp.array))


# takes time ~ 50min
timesteps <- 40
oscillation <- 0.5*cos(seq(0,pi, length.out = timesteps))

ptm <- proc.time()
for (j in seq(360))  #202
{
 es.monthly[,j,] <- apply(es(array(dtr.array[,j,],dim=c(720,1428,timesteps))*array(rep(oscillation,each=720*1428),dim = c(720,1428,timesteps))+array(tmp.array[,j,],dim=c(720,1428,timesteps))),
                          c(1,2),mean, na.rm=T)
print(j)
gc()
}
proc.time() - ptm
saveRDS(es.monthly, file= paste0(basedrive,"/sirius/datasets/Modern_climates/CRU/outputs_not_used/es_monthly_reconstructed_from_diurnal_range_1901-2019.rds"))

#es.monthly <- readRDS(file= paste0(basedrive,"/sirius/datasets/Modern_climates/CRU/outputs_not_used/es_monthly_reconstructed_from_diurnal_range_1901-2019.rds"))


# takes memory, possible only on dumbledore ~ 57GB on dumbledore !!!
#  Error: cannot allocate vector of size 24.5 Gb :( 
#  it doesnt work, depite the Ram is ok!
# timesteps <- 10
# oscillation <- 0.5*cos(seq(0,pi, length.out = timesteps))
# 
# ptm <- proc.time()
# es.monthly <- apply(es(array(dtr.array,dim=c(720,320,1428,timesteps))*array(rep(oscillation,each=720*320*1428),dim = c(720,320,1428,timesteps))+array(tmp.array,dim=c(720,320,1428,timesteps))),c(1,2,3),mean,na.rm=T)
#proc.time() - ptm 
#  Error: cannot allocate vector of size 24.5 Gb :( 


##### Check the es.monthly
# source(paste0(basedrive,"/sirius/src/CRU/CRU_funs.R"))
# library(raster) # package for raster manipulation
# library(rgdal) # package for geospatial analysis
# library(ggplot2) # package for plotting
# nc_tmp <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.tmp.dat.nc'))
# lon <- ncvar_get(nc_tmp, "lon")
# lat <- ncvar_get(nc_tmp, "lat")
# nc_close(nc_tmp)
# rm(nc_tmp)
# plotdrive = paste0(basedrive,"/sirius/temp")
# pdf(paste0(plotdrive,"/es_month_Dec_2019.pdf"), width = 6, height = 4)
# plot_CRU_slices(es.monthly[,,1248])
# dev.off() #yeaaaah!
