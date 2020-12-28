#Do rds for PET VAP and CLD

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
source(paste0(basedrive,"/sirius/src/functions/plot_color_schemes.R"))
source(paste0(basedrive,"/sirius/src/functions/CRU_funs.R"))

#Script that created:
pet.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/pet_annual_1901-2019.rds"))
vap.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/vap_annual_1901-2019.rds"))
cld.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/cld_annual_1901-2019.rds"))
RH.annual <- readRDS(file=  paste0(basedrive,"/sirius/data/CRU/RH_annual_1901-2019.rds"))


#########
nc_vap <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.vap.dat.nc'))
nc_pet <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.pet.dat.nc'))
nc_cld <- nc_open(paste0(basedrive,'/sirius/datasets/Modern_climates/CRU/T-P-vap-Pet_1901-2019/cru_ts4.04.1901.2019.cld.dat.nc'))

lon <- ncvar_get(nc_pet, "lon")
lat <- ncvar_get(nc_pet, "lat")
time <- ncvar_get(nc_pet,"time") #monthly means from 1901 to 2019

pet.array <- ncvar_get(nc_pet,"pet") #takes time
vap.array <- ncvar_get(nc_vap,"vap") #takes time
cld.array <- ncvar_get(nc_cld,"cld") #takes time

dim(pet.array)
dim(vap.array)
dim(cld.array)

vap_name_units <- c(nc_vap$var$vap$longname,nc_vap$var$vap$units)
print(vap_name_units)
pet_name_units <- c(nc_pet$var$pet$longname,nc_pet$var$pet$units)
print(pet_name_units)
cld_name_units <- c(nc_cld$var$cld$longname,nc_cld$var$cld$units)
print(cld_name_units)

nc_close(nc_vap)
nc_close(nc_pet)
nc_close(nc_cld)
rm(nc_vap,nc_pet, nc_cld)

vap.annual <- annual_mean_values(vap.array) # it takes time
cld.annual <- annual_mean_values(cld.array) # it takes time

#Pet is given as mm/day but! I want the annual means!
monthslenght <- c(rep(c(rep(c(31,28,31,30,31,30,31,31,30,31,30,31),3),c(31,29,31,30,31,30,31,31,30,31,30,31))
    ,29),rep(c(31,28,31,30,31,30,31,31,30,31,30,31),3))

pet.array.mm.month <- array(dim = dim(pet.array))
for (i in seq(dim(pet.array)[3])) {
  pet.array.mm.month[,,i] <- pet.array[,,i]*monthslenght[i]
}

pet.annual <- annual_sum_values(pet.array.mm.month) #it takes time
sum(pet.annual<=3, na.rm = T) 
sum(pet.annual==0, na.rm = T) #the same... 

#adding 3 to the places with 0 PET
pet.annual[which(pet.annual <3, arr.ind = T)] <- 3

dimnames(vap.annual) <- list(lon,lat,c(1901:2019))
dimnames(pet.annual) <- list(lon,lat,c(1901:2019))
dimnames(cld.annual) <- list(lon,lat,c(1901:2019))

saveRDS(vap.annual, file = paste0(basedrive,"/sirius/data/CRU/vap_annual_1901-2019.rds"))
saveRDS(pet.annual, file = paste0(basedrive,"/sirius/data/CRU/pet_annual_1901-2019.rds"))
saveRDS(cld.annual, file = paste0(basedrive,"/sirius/data/CRU/cld_annual_1901-2019.rds"))



##### Create RH.annual

#### RH.annual
es.monthly <- readRDS(file=  paste0(basedrive,"/sirius/datasets/Modern_climates/CRU/outputs_not_used/es_monthly_reconstructed_from_diurnal_range_1901-2019.rds"))
RH.monthly <- vap.array*100/es.monthly
rm(es.monthly,vap.array)
RH.annual <- annual_mean_values(RH.monthly) #takes time
saveRDS(RH.annual, file=  paste0(basedrive,"/sirius/data/CRU/RH_annual_1901-2019.rds"))



