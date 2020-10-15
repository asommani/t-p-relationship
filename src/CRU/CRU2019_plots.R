# PLOT annual mean PET, MTP, PRE, VAP, CLOUD, Saturation water vapor pressure, RH, Moisture Index MI
# pre, cld, pet, tmp,vap, es,MI,RH

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

plotdrive = paste0(basedrive,"/sirius/plots/CRU_plots")
source(paste0(basedrive,"/sirius/src/functions/plot_color_schemes.R"))
library(ncdf4)
library(raster) # package for raster manipulation
library(rgdal) # package for geospatial analysis
library(ggplot2) # package for plotting
library(RColorBrewer)
#2019

# you should unzip PET_VAT_CRU_TS_v4.04_1961-1990 before opening those.
nc_pet <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/PET_VAT_CRU_TS_v4.04_1961-1990/cru_ts4.04.2011.2019.pet.dat.nc'))
nc_tmp <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/PET_VAT_CRU_TS_v4.04_1961-1990/cru_ts4.04.2011.2019.tmp.dat.nc'))
nc_pre <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/PET_VAT_CRU_TS_v4.04_1961-1990/cru_ts4.04.2011.2019.pre.dat.nc'))
nc_vap <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/PET_VAT_CRU_TS_v4.04_1961-1990/cru_ts4.04.2011.2019.vap.dat.nc'))
nc_cld <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/PET_VAT_CRU_TS_v4.04_1961-1990/cru_ts4.04.2011.2019.cld.dat.nc'))

es <- function(Temp){ 
  es = 6.1094*exp(17.625*Temp/(Temp +243.04))
  return(es)}

lon <- ncvar_get(nc_pet, "lon")
lat <- ncvar_get(nc_pet, "lat")
time <- ncvar_get(nc_pet,"time") #monthly means from 2011 to 2019

# potential evapotranspiration pet
pet.array <- ncvar_get(nc_pet,"pet")
pet_name_units <- c(nc_pet$var$pet$longname,nc_pet$var$pet$units)
print(pet_name_units)
nc_petyear2019<- pet.array[,,97:108]
nc_close(nc_pet)
meanpet2019 <- apply(nc_petyear2019,c(1,2),mean, na.rm=TRUE)
dim(meanpet2019) #lon #lat #time
rm(pet.array,nc_pet)

# annual PET flux
month_length <- c(31,28,31,30,31,30,31,31,30,31,30,31)
nc_monthlyPETyear2019 <- nc_petyear2019
for (i in c(1:12)){
  nc_monthlyPETyear2019[,,i] <- nc_petyear2019[,,i]*month_length[i]
  }
meanannualPET <- apply(nc_monthlyPETyear2019,c(1,2),sum)
#meanannualPET <- meanpet2019*365
min(meanannualPET,na.rm = T)
sum(meanannualPET<1, na.rm = T)
# adding 1 for
lon[which(meanannualPET==0, arr.ind = T)[,1]]
lat[which(meanannualPET==0, arr.ind = T)[,1]] # again it's greenland, only 20 values
meanannualPET[which(meanannualPET <1, arr.ind = T)] <- 1 #adding 1 to zero values

# monthly prec pre
pre.array <- ncvar_get(nc_pre,"pre")
pre_name_units <- c(nc_pre$var$pre$longname,nc_pre$var$pre$units)
print(pre_name_units)
nc_preyear2019<- pre.array[,,97:108]
nc_close(nc_pre)
meanpre2019 <- apply(nc_preyear2019,c(1,2),sum)
dim(meanpre2019) #lon #lat #time
#rm(pre.array,nc_pre)



# 2-m surface temperature tmp
tmp.array <- ncvar_get(nc_tmp,"tmp")
tmp_name_units <- c(nc_tmp$var$tmp$longname,nc_tmp$var$tmp$units)
print(tmp_name_units)
nc_tmpyear2019<- tmp.array[,,97:108]
nc_close(nc_tmp)
meantmp2019 <- apply(nc_tmpyear2019,c(1,2),mean, na.rm=TRUE)
dim(meantmp2019) #lon #lat #time
#rm(tmp.array,nc_tmp)

# water vapor pressure vap
vap.array <- ncvar_get(nc_vap,"vap")
vap_name_units <- c(nc_vap$var$vap$longname,nc_vap$var$vap$units)
print(vap_name_units)
nc_vapyear2019<- vap.array[,,97:108]
nc_close(nc_vap)
meanvap2019 <- apply(nc_vapyear2019,c(1,2),mean, na.rm=TRUE)
dim(meanvap2019) #lon #lat #time
rm(vap.array,nc_vap)

### Clouds cld
cld.array <- ncvar_get(nc_cld,"cld")
cld_name_units <- c(nc_cld$var$cld$longname,nc_cld$var$cld$units)
print(cld_name_units)
nc_cldyear2019<- cld.array[,,97:108]
nc_close(nc_cld)
meancld2019 <- apply(nc_cldyear2019,c(1,2),mean, na.rm=TRUE)
dim(meancld2019) #lon #lat #time
rm(cld.array,nc_cld)

# saturation water vapor pressure!
nc_esyear2019 <- apply(nc_tmpyear2019, c(1,2), es)
es_name_units <- c("saturation water vapour pressure", vap_name_units[2])
nc_esyear2019 <- aperm(nc_esyear2019, c(2,3,1))
dim(nc_esyear2019)
meanes2019 <- apply(nc_esyear2019, c(1,2), mean, na.rm=TRUE)

# RH = vap/es
nc_RHyear2019 <- nc_vapyear2019/nc_esyear2019
dim(nc_esyear2019)
meanRH2019 <- apply(nc_RHyear2019, c(1,2), mean, na.rm=TRUE) 
# in greenland somehow the vapor pressure is higher than the saturation vapor pressure!
# those places are too coold and the august roshe magnus formula probably doesn't work well with ice
sum(meanRH2019 >1, na.rm = T) #1511 supersaturated

satur_meanRH2019 <- meanRH2019
meanRH2019corr <- meanRH2019
meanRH2019corr[which(meanRH2019corr >1, arr.ind = T)] <- 1 #assing a value of 1 (100%)
meanRH2019[which(meanRH2019 >1, arr.ind = T)] <- NA  
satur_meanRH2019[which(satur_meanRH2019 <=1, arr.ind = T)] <- NA 

satur_meanRH2019<-satur_meanRH2019*100
meanRH2019<- meanRH2019*100
meanRH2019corr <- meanRH2019corr*100


### mean annual moisture index = Pann/PETann
meanMI2019 <- meanpre2019/meanannualPET 
#hist(meanMI2019)
#mean(meanMI2019,na.rm=T)
#median(meanMI2019,na.rm=T)
sum(meanMI2019 >4, na.rm = T)/sum(meanMI2019 >0, na.rm = T) #only 1% bigger than 1

meanMI2019corr <-meanMI2019
meanMI2019corr[which(meanMI2019>4,arr.ind = T)]<-4.2 #adding value of 4.2 for the super moistured areas 

plot_CRU_slices <- function(CRUslice, title ="",colorbarlab = "",
                            colp=rev(terrain.colors(255)), 
                                     moveticks = NA, colNAs='transparent'){
  r <- raster(t(CRUslice), xmn=min(lon), xmx=max(lon), ymn=min(lat), ymx=max(lat), crs=CRS("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs+ towgs84=0,0,0"))
  r <- flip(r, direction='y')
  #png(paste0(plotdrive_temp,"/PET.png"), width = 654, height =505)
  par(family = 'serif')
  if (is.na(moveticks)){
    plot(r, main=title, col=colp, colNA=colNAs)
  } else {plot(r, main=title, col=colp, colNA=colNAs, breaks=moveticks)} #, xlab= 'Longitude', ylab = 'Latitude') #it's raster plot!
  #rotation = 0
  rotation = 0
  text(x = 210, y = 60, labels = colorbarlab, xpd = NA,srt = rotation, cex = 1)
}

######

#precip_better <-c(colorRampPalette(col_ipcc_sequential_blue(250)[c(1:125)])(100),
                 # colorRampPalette(col_ipcc_sequential_blue(250)[c(125:250)])(1000))

#prec
cutsp=c(0,100,200,300,400,500,600,700,1000,2000,3000,4000,10000) #set breaks
plot_CRU_slices(meanpre2019, colp=col_ipcc_sequential_blue(13), moveticks = cutsp, title = "Annual precipitation 2019",colorbarlab = "[mm/yr]")

#plot(r, main="Prec", col=rev(viridis(255))) #col_ipcc_sequential_blue(13), breaks=cutsp, legend=T)

# clouds
plot_CRU_slices(meancld2019, colp=colorRampPalette(brewer.pal(9,"Greys")[-9])(255), 
                title = "Mean annual cloud cover 2019", colorbarlab = "%")
# Potential evapo transpiration
plot_CRU_slices(meanannualPET, colp = colorRampPalette(brewer.pal(9,"Spectral")[-1])(255),
             title = "Annual potential evapotranspiration 2019", colorbarlab = "[mm/yr]")
#plot_CRU_slices(meanpet2019, colp = colorRampPalette(brewer.pal(9,"Spectral")[-1])(255))

plot_CRU_slices(meantmp2019, colp=col_ipcc_temperature(255),
                title = "Mean annual temperature 2019", colorbarlab = "[°C]")
plot_CRU_slices(meanvap2019, title = "Mean annual water vapor pressure 2019", colorbarlab = "[hPa]")
plot_CRU_slices(meanes2019, title = "Mean annual saturation vapor pressure 2019", colorbarlab = "[hPa]")
plot_CRU_slices(meanMI2019corr, title = "Annual climatic moisture index 2019", colorbar="MI")
plot_CRU_slices(meanRH2019, title="Mean annual relative humidity 2019", colorbarlab = "%")
#####
# cuts=c(0,0.05,0.25,0.50,0.75,1,2,3,4,5,24) #set breaks
# cuts= c(seq(0,1,by=0.05)[-21],seq(1,24, length.out = 21))
#plot_CRU_slices(meanMI2019, colp = rev(viridis(41)), moveticks = cuts)
# 


### DO big plot!
larghe= 8
pdf(paste0(plotdrive,"/CRU2019_climatology.pdf"),width = larghe, height = larghe*1.325)
par(mfrow=c(4,2))
#par(c(2.1, 2.1, 2.1, 2.1))
#par(c(1, 1, 1, 3))

plot_CRU_slices(meantmp2019, colp=col_ipcc_temperature(255),
                title = "Mean annual temperature 2019", colorbarlab = "[°C]")
cutsp=c(0,100,200,300,400,500,600,700,1000,2000,3000,4000,10000) #set breaks
plot_CRU_slices(meanpre2019, colp=col_ipcc_sequential_blue(13), moveticks = cutsp, title = "Annual precipitation 2019",colorbarlab = "[mm/yr]")
plot_CRU_slices(meanvap2019, 
                title = "Mean annual water vapor pressure 2019", colorbarlab = "[hPa]")
plot_CRU_slices(meanannualPET, colp = colorRampPalette(brewer.pal(9,"Spectral")[-1])(255),
                title = "Annual potential evapotranspiration 2019", colorbarlab = "[mm/yr]")
plot_CRU_slices(meanes2019, 
                title = "Mean annual saturation vapor pressure 2019", colorbarlab = "[hPa]")
plot_CRU_slices(meanMI2019corr, 
                title = "Annual climatic moisture index 2019", colorbar="MI")
plot_CRU_slices(meanRH2019, 
                title="Mean annual relative humidity 2019", colorbarlab = "%")
plot_CRU_slices(meancld2019, colp=colorRampPalette(brewer.pal(9,"Greys")[-9])(255), 
                title = "Mean annual cloud cover 2019", colorbarlab = "%")
dev.off()



## plot the saturated RH
pdf(paste0(plotdrive,"/supersaturatedRH2019.pdf"),width = 6.5, height = 6.5*0.66)
rRH <- raster(t(meanRH2019), xmn=min(lon), xmx=max(lon), ymn=min(lat), ymx=max(lat), crs=CRS("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs+ towgs84=0,0,0"))
rRH <- flip(rRH, direction='y')
sRH <- raster(t(satur_meanRH2019), xmn=min(lon), xmx=max(lon), ymn=min(lat), ymx=max(lat), crs=CRS("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs+ towgs84=0,0,0"))
sRH <- flip(sRH, direction='y')
par(family = 'serif')
plot(rRH, main="Mean annual relative humidity 2019 \n pink values are supersaturated (MI=e/es of vapor)", colNA='transparent')
plot(sRH, main="", col="#DD3497", add=T, legend=F)
text(x = 210, y = 60, labels = "%", xpd = NA,srt = 270, cex = 1)
dev.off()







##### zonal inspection however since the data are only on 
pdf(paste0(plotdrive,"/zonal2019.pdf"),width = 8, height = 9)
par(mfrow=c(2,2))
test<- apply(meantmp2019, 2, mean, na.rm=T)
plot(seq(-89.5,90,0.5),test,"l", main="Zonal temperature distribution on land 2019",
     xaxt="n", ylab="[°C]", cex.axis = 1.1, xlab="Latitude")
axis(1, at = seq(-90, 90, by = 30), cex.axis=1.1)

test<- apply(meanpre2019, 2, mean, na.rm=T)
plot(seq(-89.5,90,0.5),test,"l", main="Zonal precipitation distribution on land 2019",
     xaxt="n", ylab="[mm/yr]", cex.axis = 1.1, xlab="Latitude")
axis(1, at = seq(-90, 90, by = 30), cex.axis=1.1)

test<- apply(meanvap2019, 2, mean, na.rm=T)
plot(seq(-89.5,90,0.5),test,"l", main="Zonal vapor pressure distribution \n on land 2019",
     xaxt="n", ylab="[hPa]", cex.axis = 1.1, xlab="Latitude")
axis(1, at = seq(-90, 90, by = 30), cex.axis=1.1)

test<- apply(meanpet2019, 2, mean, na.rm=T)
plot(seq(-89.5,90,0.5),test,"l", main="Zonal potential evapotranspiration \n distribution on land 2019",
     xaxt="n", ylab="[mm/yr]", cex.axis = 1.1, xlab="Latitude")
axis(1, at = seq(-90, 90, by = 30), cex.axis=1.1)
dev.off()

Ts <- tmp.array
Ps <- pre.array

correlation_array_nc_element_wise <- function(Ts,Ps){
corr.matix <- array(dim = dim(Ts)[c(1,2)])
for (i in seq(dim(Ts)[1])){
  for (j in seq(dim(Ts)[2])){
    corr.matix[i,j] <- cor(Ts[i,j,],Ps[i,j,])
  }
}
return(corr.matix)
}

annual_mean_values <- function(Ts){
  if (dim(Ts)[3]%%12){return(print("Error, years not complete!"))}
  else {
    i=1
    no.years <- dim(Ts)[3]/12
    Tsann <- array(dim = c(dim(Ts)[c(1,2)],no.years))
    for (z in c(1:no.years)){
      index <- 1 + 12*(z-1)
      Tsann[,,z] <- apply(Ts[,,index:(index+11)],c(1,2),mean, na.rm=TRUE)
      }
  }
  return(Tsann)
}
annual_sum_values <- function(Ps){
  if (dim(Ps)[3]%%12){return(print("Error, years not complete!"))}
  else {
    i=1
    no.years <- dim(Ps)[3]/12
    Psann <- array(dim = c(dim(Ps)[c(1,2)],no.years))
    for (z in c(1:no.years)){
      index <- 1 + 12*(z-1)
      Psann[,,z] <- apply(Ps[,,index:(index+11)],c(1,2),sum)
    }
  }
  return(Psann)
}

Ts_ann <-  annual_mean_values(Ts)
dim(Ts_ann)
Ps_ann <- annual_sum_values(Ps)
dim(Ps_ann)

corr.montly <- correlation_array_nc_element_wise(Ts,Ps)
corr.annual <- correlation_array_nc_element_wise(Ts_ann,Ps_ann)
mean(corr.montly,na.rm=T)
mean(corr.annual,na.rm=T)

pdf(paste0(plotdrive,"/Montly_and_annual_T-P_2011-2019.pdf"),width = 8, height = 9)
par(mfrow=c(2,1))
plot_CRU_slices(corr.montly, colp = col_ipcc_temperature(255), 
                title = paste0("Montly mean temperature to precipitation correlation for 2011-2019 \n tot montly corr on land: "
                               ,round(mean(corr.montly,na.rm=T),2)),colNAs = "gray")
plot_CRU_slices(corr.annual, colp = col_ipcc_temperature(255), 
                title = paste0("Annual mean temperature to precipitation correlation for 2011-2019 \n tot annual corr on land: "
                               ,round(mean(corr.annual,na.rm=T),2)), colNAs = "gray")
dev.off()

par(mfrow=c(3,3))
par(mar = c(1, 1, 2.5, 2.5))

for (i in c(1:9)){
plot_CRU_slices(Ps_ann[,,i], colp=col_ipcc_sequential_blue(13), moveticks = cutsp,
                title = paste0("Annual precipitation ", 2010+i),colorbarlab = "[mm/yr]",
                colNAs = "gray")
}
par(mfrow=c(3,3))
for (i in c(1:9)){
  plot_CRU_slices(Ts_ann[,,i], colp=col_ipcc_temperature(255),
                  title = paste0("Annual temperatyre ", 2010+i),colorbarlab = "[°C]",
                  colNAs = "gray")
}

#boh! the Ts_ann and Ps_ann seems fine... then why do I have NA on the Sahara in the corr plot? 
# by some extent I have it also in the monthly ones!
par(mfrow=c(1,1))


