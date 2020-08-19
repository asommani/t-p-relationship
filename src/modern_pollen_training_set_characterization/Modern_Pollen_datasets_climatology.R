# Climatology modern pollen 

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'

# DATA
load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))
rm(MNT_prc,MNT_foss.time,EMPD_prc,EMPD_selected_subsets)
load(paste0(basedrive, "/sirius/datasets/SHL_Cao_reconstructions/SHL_moderndata.RData"))
rm(foss.poll,foss.time,mod.poll,mod.poll.meta)
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/NAMPD_Climate.RData"))
source(paste0(basedrive, "/sirius/scr/functions/Modern_pollen_plots.R"))

extremes <- c('MTWA','MTCO','MPWT','MPDR')
#pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_extreme_months.pdf"),width = 9, height  = 7)
for (i in extremes){
plot_extreme_months(i,EMPD_climate_meta)
}
#dev.off()
#pdf(paste0(basedrive,"/sirius/temp/plots/NAMPD_extreme_months.pdf"),width = 9, height  = 7)
for (i in extremes){
  plot_extreme_months(i,Climate)
}
#dev.off()
#pdf(paste0(basedrive,"/sirius/temp/plots/CAO_extreme_months.pdf"),width = 9, height  = 7)
for (i in extremes){
  plot_extreme_months(i,mod.clim)
}
#dev.off()

relevtemp <- c('Tann',"Tdjf" ,"Tmam","Tjja","Tson",'MTWA','MTCO','MTWT','MTDR')

plot_temperature_gradient('Tann',mod.clim)

#pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_temperature_gradients.pdf"),width = 9, height  = 7)
for (i in relevtemp){
  plot_temperature_gradient(i,EMPD_climate_meta)
}
#dev.off()
#pdf(paste0(basedrive,"/sirius/temp/plots/NAMPD_temperature_gradients.pdf"),width = 9, height  = 7)
for (i in relevtemp){
  plot_temperature_gradient(i,Climate)
}
#dev.off()
#pdf(paste0(basedrive,"/sirius/temp/plots/CAO_temperature_gradients.pdf"),width = 9, height  = 7)
for (i in relevtemp){
  plot_temperature_gradient(i,mod.clim)
}
#dev.off()

relevprec <- c('Pann',"Pdjf" ,"Pmam","Pjja","Pson",'MPWA','MPCO','MPWT','MPDR')

# max(Climate[,c("Pdjf" ,"Pmam","Pjja","Pson")])
# max(mod.clim[,c("Pdjf" ,"Pmam","Pjja","Pson")])
# max(EMPD_climate_meta[,c("Pdjf" ,"Pmam","Pjja","Pson")])
# 
# max(Climate[,'Pann'])
# max(mod.clim[,'Pann'])
# max(EMPD_climate_meta[,'Pann'])
# 
# max(Climate[,'MPWT'])
# max(mod.clim[,'MPWT'])
# max(EMPD_climate_meta[,'MPWT'])


quartz()

relevprec <- c('Pann',"Pdjf" ,"Pmam","Pjja","Pson",'MPWA','MPCO','MPWT','MPDR')

ts_climate <- EMPD_climate_meta
#pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_precip_summary.pdf"),width = 9, height  = 7)
#ts_climate <- Climate
#pdf(paste0(basedrive,"/sirius/temp/plots/NAMPD_precip_summary.pdf"),width = 9, height  = 7)
#ts_climate <- mod.clim
#pdf(paste0(basedrive,"/sirius/temp/plots/CAO_precip_summary.pdf"),width = 9, height  = 7)
for (i in relevprec){
par(mfrow=c(2,2))
plot_precip_gradient(i,ts_climate, hist.inplot = FALSE)
plot_precip_gradient(i,ts_climate,log=TRUE, hist.inplot = FALSE)
plot_precip_gradient(i,ts_climate,col_by_quartiles = TRUE,hist.inplot = FALSE)
hist_with_summary(ts_climate[,i],lwd = 1.5, main =paste0('Frequency ', i))
}
#dev.off()


par(mfrow=c(1,1))

#ts_climate <- EMPD_climate_meta
#pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_precip_maps_bad_colors.pdf"),width = 9, height  = 7)
#ts_climate <- Climate
#pdf(paste0(basedrive,"/sirius/temp/plots/NAMPD_precip_maps_bad_colors.pdf"),width = 9, height  = 7)
#ts_climate <- mod.clim
#pdf(paste0(basedrive,"/sirius/temp/plots/CAO_precip_maps_bad_colors.pdf"),width = 9, height  = 7)
for (i in relevprec){
  plot_precip_gradient(i,ts_climate, hist.inplot = TRUE)
  plot_precip_gradient(i,ts_climate,log=TRUE, hist.inplot = TRUE)
  plot_precip_gradient(i,ts_climate,col_by_quartiles = TRUE,hist.inplot = TRUE)
}
#dev.off()
vars1 <- c('Tann','Pann',"Tdjf" ,"Tmam","Tjja","Tson","Pdjf" ,"Pmam","Pjja","Pson",'MTWA','MTCO')
vars2<- c('Tann','Pann',"Tdjf" ,"Tmam","Tjja","Tson","Pdjf" ,"Pmam","Pjja","Pson",'MTWA','MTCO',
          "Tjan", "Tfeb", "Tmar", "Tapr" ,"Tmay", "Tjun", "Tjul", "Taug", "Tsep" ,"Toct", "Tnov", "Tdec",
          "Pjan", "Pfeb", "Pmar" ,"Papr" ,"Pmay", "Pjun", "Pjul" ,"Paug" ,"Psep", "Poct", "Pnov", "Pdec")


#pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_cors.pdf"),width = 6, height  = 6)
corrplot::corrplot(cor(EMPD_climate_meta[,vars1]),mar=c(1,0,2,0),title="EMPD",col= corrcol)
corrplot::corrplot(cor(EMPD_climate_meta[,vars2]),mar=c(1,0,2,0),title="EMPD",col= corrcol)
#dev.off()
#pdf(paste0(basedrive,"/sirius/temp/plots/CAO_cors.pdf"),width = 6, height  = 6)
corrplot::corrplot(cor(mod.clim[,vars1]),mar=c(1,0,2,0),title="SHL",col= corrcol)
corrplot::corrplot(cor(mod.clim[,vars2]),mar=c(1,0,2,0),title="SHL",col= corrcol)
#dev.off()
#pdf(paste0(basedrive,"/sirius/temp/plots/NAMPD_cors.pdf"),width = 6, height  = 6)
corrplot::corrplot(cor(Climate[,vars1]),mar=c(1,0,2,0),title="NAMPD",col= corrcol)
corrplot::corrplot(cor(Climate[,vars2]),mar=c(1,0,2,0),title="NAMPD",col= corrcol)
#dev.off()

#pdf(paste0(basedrive,"/sirius/temp/plots/Modern_TSP_cors.pdf"),width = 12, height  = 4)
#par(mfrow=c(1,3))
corrplot::corrplot(cor(EMPD_climate_meta[,vars1]),mar=c(1,0,2,0),title="EMPD",col= corrcol)
corrplot::corrplot(cor(Climate[,vars1]),mar=c(1,0,2,0),title="NAMPD",col= corrcol)
corrplot::corrplot(cor(mod.clim[,vars1]),mar=c(1,0,2,0),title="SHL",col= corrcol)

corrplot::corrplot(cor(EMPD_climate_meta[,vars2]),mar=c(1,0,2,0),title="EMPD",col= corrcol)
corrplot::corrplot(cor(Climate[,vars2]),mar=c(1,0,2,0),title="NAMPD",col= corrcol)
corrplot::corrplot(cor(mod.clim[,vars2]),mar=c(1,0,2,0),title="SHL",col= corrcol)
#dev.off()


######### T & P 
library(pals)
relevtemp <- c('Tann',"Tdjf" ,"Tmam","Tjja","Tson",'MTWA','MTCO','MTWT','MTDR')
relevprec <- c('Pann',"Pdjf" ,"Pmam","Pjja","Pson",'MPWA','MPCO','MPWT','MPDR')

#pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_TP_summary.pdf"),width = 16, height  = 12)
for(i in c(1:length(relevprec))){
par(mfrow = c(2,2))
plot_temperature_gradient(relevtemp[i],EMPD_climate_meta, hist.inplot = FALSE)
plot_precip_gradient(relevprec[i],EMPD_climate_meta, ipcc_pal = FALSE, hist.inplot = FALSE)
hist_with_summary(EMPD_climate_meta[,relevtemp[i]], main = relevtemp[i])
hist_with_summary(EMPD_climate_meta[,relevprec[i]], main = relevprec[i])
}
#dev.off()

# Possible palettes:
#pal <- brewer.pal(n = 9, name = "YlGnBu")
#colorRampPalette(pal)(800)
# or pals::linarl  <- I really like it! default one! 

# plot_precip_gradient('Pjja',EMPD_climate_meta)
# plot_precip_gradient('Pjja',EMPD_climate_meta, ipcc_pal = FALSE)
# plot_precip_gradient('Pjja',EMPD_climate_meta, ipcc_pal = FALSE, pal = rev(linearl(20)))
# 
# plot_precip_gradient('Pann',EMPD_climate_meta, ipcc_pal = TRUE)
# plot_precip_gradient('Pann',EMPD_climate_meta, ipcc_pal = FALSE)
# plot_precip_gradient('Pann',EMPD_climate_meta, ipcc_pal = FALSE, pal = rev(linearl(100)))
# 
# hist_with_summary(EMPD_climate_meta[,'Tann'], main = 'Tann')

#########

#pdf(paste0(basedrive,"/sirius/temp/plots/Cao_TP_summary.pdf"),width = 16, height  = 12)
for(i in c(1:length(relevprec))){
  par(mfrow = c(2,2))
  plot_temperature_gradient(relevtemp[i],mod.clim, hist.inplot = FALSE)
  plot_precip_gradient(relevprec[i],mod.clim, ipcc_pal = FALSE, hist.inplot = FALSE)
  hist_with_summary(mod.clim[,relevtemp[i]], main = relevtemp[i])
  hist_with_summary(mod.clim[,relevprec[i]], main = relevprec[i])
}
#dev.off()

#pdf(paste0(basedrive,"/sirius/temp/plots/NAMPD_TP_summary.pdf"),width = 16, height  = 12)
for(i in c(1:length(relevprec))){
  par(mfrow = c(2,2))
  plot_temperature_gradient(relevtemp[i],Climate, hist.inplot = FALSE)
  plot_precip_gradient(relevprec[i],Climate, ipcc_pal = FALSE, hist.inplot = FALSE)
  hist_with_summary(Climate[,relevtemp[i]], main = relevtemp[i])
  hist_with_summary(Climate[,relevprec[i]], main = relevprec[i])
}
#dev.off()

######## Save better precip maps:
pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_precip_maps.pdf"),width = 9, height  = 7)
for(i in c(1:length(relevprec))){
  plot_precip_gradient(relevprec[i],EMPD_climate_meta, ipcc_pal = FALSE, hist.inplot = TRUE)
}
dev.off()

pdf(paste0(basedrive,"/sirius/temp/plots/CAO_precip_maps.pdf"),width = 9, height  = 7)
for(i in c(1:length(relevprec))){
  plot_precip_gradient(relevprec[i],mod.clim, ipcc_pal = FALSE, hist.inplot = TRUE)
}
dev.off()

pdf(paste0(basedrive,"/sirius/temp/plots/NAMPD_precip_maps.pdf"),width = 9, height  = 7)
for(i in c(1:length(relevprec))){
  plot_precip_gradient(relevprec[i],Climate, ipcc_pal = FALSE, hist.inplot = TRUE)
}
dev.off()




#####################
### Idea!! Mapp of the temperature/precip relation
ts_climate <- EMPD_climate_meta
corr_pal <- c("#67001F", "#B2182B", "#D6604D", "#F4A582",
              "#FDDBC7", "#FFFFFF", "#D1E5F0", "#92C5DE",
              "#4393C3", "#2166AC", "#053061")


logistict <-function(x){
  logistic <- 1/(1+exp(-x))
  return((logistic - 0.5)*2)
}
ts_climate <- mod.clim

#period <- 'jja'
n.months <- 3
#pdf(paste0(basedrive,"/sirius/temp/plots/CAO_anomaly_experiment.pdf"),width = 9, height  = 7)
for (period in c('djf','mam','jja','son')){
Tvar <- ts_climate[,paste0('T',period)] + 273 #convert in kelvin
Pvar <- ts_climate[,paste0('P',period)]+1
Pann <- ts_climate[,'Pann']
Tann <- ts_climate[,'Tann'] + 273

#var <- (Pvar/(Pann*meanPann))/(Tvar/Tann)

ps <- logistict(scale(((Pann*(n.months/12))-Pvar),center=FALSE))
ts <- logistict(scale(Tann - Tvar, center=FALSE))
var <- ts*ps

ncols <- 200
cols <- (colorRampPalette(rev(corr_pal)))(ncols)[round(var*100,0)+100]

map(xlim=c(min(ts_climate[,'Longitude'])-5 ,max(ts_climate[,'Longitude'])+5),ylim=c(min(ts_climate[,'Latitude'])-5,max(ts_climate[,'Latitude'])+5),interior=FALSE)
points(ts_climate$Longitude,ts_climate$Latitude,pch=21,bg = cols)
gradientLegend(valRange=c(-1,1),pos=0.15, side=4, color = rev(corr_pal), nCol=ncols, pos.num = 2)
title(paste0(period,'\n Panom * Tanom scaled, logistic stansformed, \n  red = both wetter&warmer or dryer&colder \n blue = dyer&warmer or wetter&colder'))
}
#dev.off()


##############################
# correlarions per latitudes
ts_climate <- EMPD_climate_meta
name <- 'EMPD'
vars1 <- c('Tann','Pann',"Tdjf" ,"Tmam","Tjja","Tson","Pdjf" ,"Pmam","Pjja","Pson",'MTWA','MTCO')

print(range(ts_climate[,'Latitude']))

#pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_corrs_per_latitudes.pdf"),width = 6*3, height  = 6*4)
par(mfrow= c(4,3))
for (i in c(40,45,50,55,60,65,70)){
latlim <- i
mask <- ts_climate[,'Latitude'] < latlim
corrplot::corrplot(cor(ts_climate[mask,vars1]),mar=c(1,0,2,0),title=paste0(name, ' lat < ',latlim),col= corrcol)
}
for (i in rev(c(60,55,45,40,30))){
latlim <- i
mask2 <- ts_climate[,'Latitude'] > latlim
corrplot::corrplot(cor(ts_climate[mask2,vars1]),mar=c(1,0,2,0),title=paste0(name, ' lat > ',latlim),col= corrcol)
}
#dev.off()

#### Plotting correlations of masks of EMPD for MNT reconstructions 
#####
# name = 'EMPD'
# latlim = 45
# ts_climate <- EMPD_climate_meta
# mask <- ts_climate[,'Latitude'] < latlim
# mask2 <- ts_climate[,'Latitude'] > latlim
# 
# pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_corrs_above45.pdf"),width = 6, height  = 6)
# corrplot::corrplot(cor(ts_climate[mask2,vars1]),mar=c(1,0,2,0),title=paste0(name, ' lat > ',latlim,', ',sum(mask2),' sites'),col= corrcol)
# dev.off()
# pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_corrs_below45.pdf"),width = 6, height  = 6)
# corrplot::corrplot(cor(ts_climate[mask,vars1]),mar=c(1,0,2,0),title=paste0(name, ' lat < ',latlim,' ,',sum(mask),' sites'),col= corrcol)
# dev.off()
# # 
# pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_corrs_mediterraneo.pdf"),width = 6, height  = 6)
# ts_climate <- EMPD_climate_meta[EMPD_selected_subsets$maskmediterraneo,vars1]
# corrplot::corrplot(cor(ts_climate),mar=c(1,0,2,0),title=paste0('EMPD mediterraneo, ',sum(EMPD_selected_subsets$maskmediterraneo),' sites'),col= corrcol)
# dev.off()
# 
# pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_corrs_bettermask.pdf"),width = 6, height  = 6)
# ts_climate <- EMPD_climate_meta[EMPD_selected_subsets$bettermask,vars1]
# corrplot::corrplot(cor(ts_climate),mar=c(1,0,2,0),title=paste0('EMPD bettermask, ',sum(EMPD_selected_subsets$bettermask),' sites'),col= corrcol)
# dev.off()
# 
# pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_corrs_within1500km.pdf"),width = 6, height  = 6)
# ts_climate <- EMPD_climate_meta[EMPD_selected_subsets$maskdist1500,vars1]
# corrplot::corrplot(cor(ts_climate),mar=c(1,0,2,0),title=paste0('EMPD within 1500km, ',sum(EMPD_selected_subsets$maskdist1500),' sites'),col= corrcol)
# dev.off()
# 
# pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_corrs_within2000km.pdf"),width = 6, height  = 6)
# ts_climate <- EMPD_climate_meta[EMPD_selected_subsets$maskdist2000,vars1]
# corrplot::corrplot(cor(ts_climate),mar=c(1,0,2,0),title=paste0('EMPD within 2000km, ',sum(EMPD_selected_subsets$maskdist2000),' sites'),col= corrcol)
# dev.off()
# 
# pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_corrs_within2500km.pdf"),width = 6, height  = 6)
# ts_climate <- EMPD_climate_meta[EMPD_selected_subsets$distances_to_MNT <= 2500000,vars1]
# corrplot::corrplot(cor(ts_climate),mar=c(1,0,2,0),title=paste0('EMPD within 2500km, ', sum(EMPD_selected_subsets$distances_to_MNT <= 2500000),' sites'),col= corrcol)
# dev.off()
# 
# pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_corrs_within3000km.pdf"),width = 6, height  = 6)
# ts_climate <- EMPD_climate_meta[EMPD_selected_subsets$distances_to_MNT <= 3000000,vars1]
# corrplot::corrplot(cor(ts_climate),mar=c(1,0,2,0),title=paste0('EMPD within 3000km, ', sum(EMPD_selected_subsets$distances_to_MNT <= 3000000),' sites'),col= corrcol)
# dev.off()
###



