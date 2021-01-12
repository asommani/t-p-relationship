### Do mean Tann and Pann in Famous.

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.

#basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
load(paste0(basedrive,'/sirius/Markdown_projects/004_Extract_Simulation_data/bbc_array_wm.RData'))
names(bbc_array_wm)<-c('mod','coors')
load(paste0(basedrive,'/sirius/Markdown_projects/004_Extract_Simulation_data/loveclim_800krs_wm.RData'))
names(loveclim_800krs_wm)<-c('mod','coors')
load(paste0(basedrive,'/sirius/Markdown_projects/004_Extract_Simulation_data/famous_array_wm.RData'))
names(famous_array_wm)<-c('mod','coors')
load(paste0(basedrive,'/sirius/Markdown_projects/004_Extract_Simulation_data/loveclim_mis3_wm.RData'))
names(loveclim_mis3_wm)<-c('mod','coors')


dimnames(bbc_array_wm$mod)
dimnames(loveclim_mis3_wm$mod)
dimnames(loveclim_800krs_wm$mod)
dimnames(famous_array_wm$mod)[[3]][1:100]

# 
# Models we have for LGP: 
#   ##### 1. LOVECLIM MIS3 (10.5194/cp-10-63-2014)
#   only  mean annual surf T and P other possible variables (annual): surface evaporation could also be interesting to me! (http://apdrc.soest.hawaii.edu/las/v6/dataset?catitem=17891)
# ##### 2. LOVECLIM 800kyr  (http://dx.doi.org/10.1038/s41586-019-1529-0)
# For the 800kyr LOVECLIM run, data is only available every 1000 years! (only mean annual temp/precip are available)
# ##### 3. BBC - BRIDGE: HadCM3 (10.5194/gmd-10-3715-2017)
# Already processed: a processed dataset of temperature (annual, jja, djf), precip (annual), and pfts
# However, monthly values avaliable! Each 4,2,1 kyears (depending how back in time)
# 
# ##### 4. FAMOUS (10.1007/s00382-011-1283-y)
# Monthly surface temperature and precip from -120ka to 2380 year available. 10 years! (The simulation starts with December -121kyrs and ends with January 2390, yeas -118050 -118040 -118030 -118020 and -990 are missing from the simulation!
#                                                                                         
#   
## Tann means Famous
load(paste0(basedrive,"/sirius/Markdown_projects/004_Extract_Simulation_data/Famous_time_correction.Rdata"))
removeinds <- c(1,length(months))

#Ts : dim=(sites, time)
Ts <- famous_array_wm$mod[,"Tmonth",-removeinds]
if (dim(Ts)[2]%%12 != 0){return(print("Error, years not complete!"))
  } else {
    i=1
    no.years <- dim(Ts)[2]/12
    Tsann <- array(dim = c(dim(Ts)[1],no.years))
    for (z in c(1:no.years)){
      index <- 1 + 12*(z-1)
      Tsann[,z] <- apply(Ts[,index:(index+11)],1,mean, na.rm=TRUE)
    }
  }

Ps <- famous_array_wm$mod[,"Pmonth",-removeinds]
if (dim(Ps)[2]%%12 != 0){return(print("Error, years not complete!"))
} else {
  i=1
  no.years <- dim(Ps)[2]/12
  Psann <- array(dim = c(dim(Ps)[1],no.years))
  for (z in c(1:no.years)){
    index <- 1 + 12*(z-1)
    Psann[,z] <- apply(Ps[,index:(index+11)],1,sum, na.rm=TRUE)
  }
}

years[143942:length(years)]<-years[143942:length(years)]*-1
yr <- years[-removeinds][months[-removeinds] == 1]

famous_annual_means <- array(dim = c(5,2,length(yr)),
                             dimnames = list(dimnames(Ps)[[1]],c('Tann','Pann'),yr))

famous_annual_means[,'Tann',]<- Tsann
famous_annual_means[,'Pann',]<- Psann

famous_annual <- list()
famous_annual[['mod']] <- famous_annual_means
famous_annual[['coors']] <- famous_array_wm$coors

save(famous_annual,
     file=paste0(basedrive,'/sirius/Markdown_projects/004_Extract_Simulation_data/famous_annual_wm.RData'))
     
#######

#do useful  list

lclimate_models <- list()
mods <- c('MIS','LOV','BBC','FAM')
## put all of the models in yr BP

## lov mis3
t <-as.numeric(dimnames(loveclim_mis3_wm$mod)[[3]])*-1
dimnames(loveclim_mis3_wm$mod)[[3]]<-t
loveclim_mis3_wm$t <- t
lclimate_models[['MIS']]<-loveclim_mis3_wm     

## lov 800kyr
t<-as.numeric(dimnames(loveclim_800krs_wm$mod)[[3]])*-1
loveclim_800krs_wm$t <- t
lclimate_models[['LOV']] <- loveclim_800krs_wm

#bbc
t<-as.numeric(dimnames(bbc_array_wm$mod)[[3]])*1000
bbc_array_wm$t <-t
lclimate_models[['BBC']] <- bbc_array_wm

#fam
t<- as.numeric(dimnames(famous_annual$mod)[[3]])
famous_annual$t<-t
lclimate_models[['FAM']] <- famous_annual

saveRDS(lclimate_models, 
        file= paste0(basedrive,'/sirius/data/Processed_data/Clim_models/lclimate_models.rds'))
        
        
        

