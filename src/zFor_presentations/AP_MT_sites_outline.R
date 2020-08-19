#### MT Arboreal percentages

#rm(list = ls(all.names = TRUE)) #will clear all objects includes hidden objects.
#gc() #free up memrory and report the memory usage.

#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive="/Users/annarella/OneDrive/STACY_Tesi"
plotdrive_temp = paste0(basedrive,"/sirius/temp")
pollenpcndrive = "/Users/annarella"

#### From SHL
#load(paste0(basedrive,"/sirius/datasets/SHL_data/moderndata.RData"))
########### create data frame with information about arboreal pollen
# foss.poll.taxa = colnames(foss.poll)
# fp.taxa.clean <- sub('\\..*', '', foss.poll.taxa)
# library("readxl")
# taxa_harmoniz <- read_excel(paste0(basedrive,"/sirius/pollenpcn-data/data/harmonisation/arboreal_pollen/new_matchfile_harm_taxa_1_arb_pollen_match_0.01_min_occur_frac.xlsx"))
# '%!in%' <- function(x,y)!('%in%'(x,y))
# 
# fp.taxa.clean[fp.taxa.clean %!in% taxa_harmoniz$taxon_harmonized]
# sum(fp.taxa.clean %in% taxa_harmoniz$taxon_harmonized)
# 
# df.fp.taxa.clean <- data.frame(taxa_name_full = foss.poll.taxa, taxa_name_short = fp.taxa.clean, in_mo_harmoniz = fp.taxa.clean %in% taxa_harmoniz$taxon_harmonized)
# 
# df.fp.taxa.clean$is_arboreal_pollen <- rep(NA, length(foss.poll.taxa))
# 
# for (i in fp.taxa.clean[fp.taxa.clean %in% taxa_harmoniz$taxon_harmonized]){
#   df.fp.taxa.clean[df.fp.taxa.clean$taxa_name_short == i,]$is_arboreal_pollen <-taxa_harmoniz[taxa_harmoniz$taxon_harmonized == i,]$is_arboreal_pollen
#   }
# 
# #I guess that the pollen in SHL is actually ordered, first the arboreal ones, then the not arboreal.
# #there it is also an error in Mo classification: "Salix" is a tree (is the willow)
# df.fp.taxa.clean[df.fp.taxa.clean$taxa_name_short == "Salix",]$is_arboreal_pollen = TRUE
# 
# #From no. 30 they are all arboreal
# #from 31 to 82 are not arboreal
# #excepption for Liquidambar (42) that is a tree
# 
# df.fp.taxa.clean[df.fp.taxa.clean$taxa_name_short == "Taxaceae",]$is_arboreal_pollen = TRUE #Gimnosperme
# df.fp.taxa.clean[df.fp.taxa.clean$taxa_name_short == "Ostryopsis",]$is_arboreal_pollen = TRUE #Betulla
# df.fp.taxa.clean[df.fp.taxa.clean$taxa_name_short == "Platycarya",]$is_arboreal_pollen = TRUE #Zapfelnnuss
# df.fp.taxa.clean[df.fp.taxa.clean$taxa_name_short == "Caprifoliaceae",]$is_arboreal_pollen = FALSE #Caprifoglio, shrub
# df.fp.taxa.clean[df.fp.taxa.clean$taxa_name_short == "Cornaceae",]$is_arboreal_pollen = FALSE #mostly shrub
# df.fp.taxa.clean[df.fp.taxa.clean$taxa_name_short %in% c("Vitaceae","Violaceae","Geraniaceae","Balsaminaceae","Koenigia","Rheum","Humulus","Cerealia","Nitraria"),]$is_arboreal_pollen = FALSE # viti, viole, gerani
# df.fp.taxa.clean[df.fp.taxa.clean$taxa_name_short == "Guttiferae",]$is_arboreal_pollen = TRUE #trees or shrub
# 
# write.csv(df.fp.taxa.clean,paste0(basedrive,"/sirius/datasets/SHL_data/SHLpollen_type.csv"))
########### ## commented out, creating dataset with arboreal type
# df.fp.taxa.clean = read.csv(paste0(basedrive,"/sirius/datasets/SHL_data/SHLpollen_type.csv"))
# 
# arboreal.poll <- df.fp.taxa.clean[df.fp.taxa.clean$is_arboreal_pollen == TRUE,]$taxa_name_full
# 
# #AP_SHL <- rowSums(foss.poll[,arboreal.poll]) #doesn't work
# all(colnames(foss.poll[,df.fp.taxa.clean$is_arboreal_pollen]) == arboreal.poll)
# View(foss.poll[,df.fp.taxa.clean$is_arboreal_pollen])
# AP_SHL <- rowSums(foss.poll[,df.fp.taxa.clean$is_arboreal_pollen])
# 
# dfSHLAP <- data.frame(foss.time, AP_SHL)
# save(dfSHLAP,file = paste0(basedrive,"/sirius/temp/AP_SHL_timeseries.Rda"))
load(paste0(basedrive,"/sirius/datasets/SHL_data/AP_SHL_timeseries.Rda"))
AP_SHL = dfSHLAP$AP_SHL
foss.time = dfSHLAP$foss.time
options(scipen= 999) #don't want ages in scientific notation
minage= 0
maxage= 100000
load(paste0(basedrive,"/sirius/datasets/ACER_data/MT_sites.Rda"))

par(mfrow=c(1,1), mar=c(1,1,1,1))
quartz()
plot(foss.time,AP_SHL, "l", col="darkolivegreen4", main = paste0("SHL Sihailongwan, arboreal percentage, (",MT_sites[MT_sites$site_id == "SHL",]$lat," lat, ",MT_sites[MT_sites$site_id == "SHL",]$long," lon), ", MT_sites[MT_sites$site_id == "SHL",]$elev," m elev"), xlab = "ka BP", ylab = "AP perc",xlim=c(minage,maxage))
plot(foss.time*0.001,AP_SHL, "l", col="darkolivegreen4", main = paste0("SHL Sihailongwan, arboreal percentage, (",MT_sites[MT_sites$site_id == "SHL",]$lat," lat, ",MT_sites[MT_sites$site_id == "SHL",]$long," lon), ", MT_sites[MT_sites$site_id == "SHL",]$elev," m elev"), xlab = "ka BP", ylab = "AP perc",xlim=c(0,100))

#### Plotting also the ACER sites

########## Plot of AP percentages:
library(pollenpcn)
load.configuration(path= paste0(pollenpcndrive,"/pollenpcn-data"))
ACER <- ACERdataset()
ACER$mix_sample_dating_and_err()
ACER$harmonized_pollen_to_db()
ACER$arboreal_pollen_to_db()
# options(scipen= 999) #don't want ages in scientific notation
# minage= 0
# maxage= 100000
 load(paste0(basedrive,"/sirius/datasets/ACER_data/MT_sites.Rda"))
MTsitesID <- MT_sites$site_id[c(-1)]
#subset for the ages for samples with arboral pollen percentages
MTdating <- ACER$db$sample_dating[ACER$db$sample_dating$sample_id %in% ACER$db$arb_pollen_data$sample_id & ACER$db$sample_dating$site_id %in% MTsitesID,]



################### Plot everything
svg(paste0(plotdrive_temp,"/MT_sites_AP_timeseries_trans.svg"), width = 5.7, height = 9.8, bg=NA)
#png(paste0(plotdrive_temp,"/MT_sites_AP_timeseries_trans.png"), width = 447, height = 840)
#cairo_pdf(paste0(plotdrive_temp,"/MT_sites_AP_timeseries.pdf"), width = 10, height = 15)
par(mfrow=c(5,1))
par(bg=NA)

#plot(foss.time,AP_SHL, "l", col="darkolivegreen4", main = paste0("SHL Sihailongwan, arboreal percentage, (42.28 lat, ",MT_sites[MT_sites$site_id == "SHL",]$long," lon), ", MT_sites[MT_sites$site_id == "SHL",]$elev," m elev"), xlab = "years ago", ylab = "AP perc",xlim=c(minage,maxage))
plot(foss.time*0.001,AP_SHL, "l", col="darkolivegreen4", main = paste0("SHL Sihailongwan, arboreal percentage, (42.28 lat, ",MT_sites[MT_sites$site_id == "SHL",]$long," lon), ", MT_sites[MT_sites$site_id == "SHL",]$elev," m elev"), xlab = "ka BP", ylab = "AP perc",xlim=c(80,0))

for (i in MTsitesID) {
  #plot(MTdating[MTdating$site_id == i,]$original_age, ACER$db$arb_pollen_data[ACER$db$arb_pollen_data$site_id == i,]$pcnt_arb_pollen, "l", col="darkolivegreen4", main = paste0(i," ",MT_sites[MT_sites$site_id == i,]$site_name,", arboreal percentage", ", (",MT_sites[MT_sites$site_id == i,]$lat," lat, ",MT_sites[MT_sites$site_id == i,]$long," lon), ", MT_sites[MT_sites$site_id == i,]$elev," m elev"), xlab = "years ago", ylab = "AP perc",xlim=c(minage,maxage))
  plot((MTdating[MTdating$site_id == i,]$original_age)*0.001, ACER$db$arb_pollen_data[ACER$db$arb_pollen_data$site_id == i,]$pcnt_arb_pollen, "l", col="darkolivegreen4", main = paste0(i," ",MT_sites[MT_sites$site_id == i,]$site_name,", arboreal percentage", ", (",MT_sites[MT_sites$site_id == i,]$lat," lat, ",MT_sites[MT_sites$site_id == i,]$long," lon), ", MT_sites[MT_sites$site_id == i,]$elev," m elev"), xlab = "ka BP", ylab = "AP perc",xlim=c(80,0))
  
}
dev.off()



# png(paste0(plotdrive_temp,"/MT_sites_AP_timeseries.png"), width = 500, height = 700)
# par(mfrow=c(5,1))
# plot(foss.time,AP_SHL, "l", col="darkolivegreen4", main = paste0("SHL Sihailongwan, arboreal percentage, (",MT_sites[MT_sites$site_id == "SHL",]$lat," lat, ",MT_sites[MT_sites$site_id == "SHL",]$long," lon), ", MT_sites[MT_sites$site_id == "SHL",]$elev," m elev"), xlab = "a BP", ylab = "AP perc",xlim=c(minage,maxage))
# for (i in MTsitesID) {
#   plot(MTdating[MTdating$site_id == i,]$original_age, ACER$db$arb_pollen_data[ACER$db$arb_pollen_data$site_id == i,]$pcnt_arb_pollen, "l", col="darkolivegreen4", main = paste0(i," ",MT_sites[MT_sites$site_id == i,]$site_name,", arboreal percentage", ", (",MT_sites[MT_sites$site_id == i,]$lat," lat, ",MT_sites[MT_sites$site_id == i,]$long," long), ", MT_sites[MT_sites$site_id == i,]$elev," m elev"), xlab = "a BP", ylab = "AP perc",xlim=c(minage,maxage))
# }
# dev.off()


dfMonticchioAP <- data.frame(foss.time = MTdating[MTdating$site_id == 37,]$original_age, pcnt_arb_pollen = ACER$db$arb_pollen_data[ACER$db$arb_pollen_data$site_id == 37,]$pcnt_arb_pollen)
dfTulaneAP <-  data.frame(foss.time = MTdating[MTdating$site_id == 24,]$original_age, pcnt_arb_pollen = ACER$db$arb_pollen_data[ACER$db$arb_pollen_data$site_id == 24,]$pcnt_arb_pollen)
dflittlelakeAP <-  data.frame(foss.time = MTdating[MTdating$site_id == 27,]$original_age, pcnt_arb_pollen = ACER$db$arb_pollen_data[ACER$db$arb_pollen_data$site_id == 27,]$pcnt_arb_pollen)
dfFargherAP <-  data.frame(foss.time = MTdating[MTdating$site_id == 7,]$original_age, pcnt_arb_pollen = ACER$db$arb_pollen_data[ACER$db$arb_pollen_data$site_id == 7,]$pcnt_arb_pollen)
colnames(dfSHLAP) <- c('foss.time', 'pcnt_arb_pollen')

AP_list <- list(SHL=dfSHLAP,Monticchio=dfMonticchioAP,Tulane=dfTulaneAP,Little=dflittlelakeAP,Fargher=dfFargherAP)
View(AP_list[[1]]$foss.time)

save(AP_list,file = paste0(basedrive,"/sirius/temp/AP_list.Rda"))

#look how the time series look like  between 
max_time_diff = c()
min_time_diff = c()
for (j in c(1:5)){
  time.diff = c()
  interesting.time = AP_list[[j]]$foss.time[AP_list[[j]]$foss.time >= 20000 & AP_list[[j]]$foss.time <= 40000]
  for (i in c(2:length(interesting.time))){
    time.diff = c(time.diff,interesting.time[i]-interesting.time[i-1])
  }
  min_time_diff = c(min_time_diff, min(time.diff))
  max_time_diff = c(max_time_diff, max(time.diff))
  
}

print(max_time_diff) #monticchio has a hole between 27ka and 30ka



# tpoint1 <- seq(20000,27000,by=1000)
# tpoint2 <- seq(27000,40000, by=1000)
# length(tpoint1)
# 
# dfmeans_AP1 <- data.frame(meanAPSHL = rep(0,length(tpoint1)-1),meanAPMON = rep(0,length(tpoint1-1)-1),meanAPTul = rep(0,length(tpoint1)-1),meanAPLL = rep(0,length(tpoint1)-1),meanAPFar = rep(0,length(tpoint1)-1))
# for (j in c(1:5)){
# for(i in c(2:length(tpoint1))){
#   dfmeans_AP1[i-1,j] <- mean(AP_list[[j]]$pcnt_arb_pollen[AP_list[[j]]$foss.time >= tpoint1[i-1] & AP_list[[j]]$foss.time <= tpoint1[i]])
# }
# }
# 
# dfmeans_AP2 <- data.frame(meanAPSHL = rep(0,length(tpoint2)-1),meanAPMON = rep(0,length(tpoint2-1)-1),meanAPTul = rep(0,length(tpoint2)-1),meanAPLL = rep(0,length(tpoint2)-1),meanAPFar = rep(0,length(tpoint2)-1))
# for (j in c(1:5)){
#   for(i in c(2:length(tpoint2))){
#     dfmeans_AP2[i-1,j] <- mean(AP_list[[j]]$pcnt_arb_pollen[AP_list[[j]]$foss.time >= tpoint2[i-1] & AP_list[[j]]$foss.time <= tpoint2[i]])
#   }
# }

##### correlation plot with spacing 500 years
library(corrplot)
quartz()


###################################
mini = 20000
maxi = 40000
meant= 10000

tpoint <- seq(mini,maxi,by=meant)
dfmeans_AP <- data.frame(meanAPSHL = rep(0,length(tpoint)-1),meanAPMON = rep(0,length(tpoint-1)-1),meanAPTul = rep(0,length(tpoint)-1),meanAPLL = rep(0,length(tpoint)-1),meanAPFar = rep(0,length(tpoint)-1))
for (j in c(1:5)){
  for(i in c(2:length(tpoint))){
    dfmeans_AP[i-1,j] <- mean(AP_list[[j]]$pcnt_arb_pollen[AP_list[[j]]$foss.time >= tpoint[i-1] & AP_list[[j]]$foss.time <= tpoint[i]])
  }
}
#Nan -> values were in bigger ranges
#removing NAN value

rownames(dfmeans_AP) <- (tpoint[c(1:(length(tpoint)-1))]+tpoint[c(2:length(tpoint))])*0.5
colnames(dfmeans_AP) <- MT_sites$site_name
colnames(dfmeans_AP)[2] <- "Monticchio"

no_nan = sum(!complete.cases(dfmeans_AP))



dfmeans_AP_no_nan = dfmeans_AP[complete.cases(dfmeans_AP),]
#svg(paste0(plotdrive_temp,"/AP_MT_corr.svg"), width = 5, height = 5, bg=NA)
#svg(paste0(plotdrive_temp,"/",round(maxi*0.001,0),"-",round(mini*0.001,0),"ka_corr_mean_each_", meant,"a.svg"), width = 6, height = 6.8, bg=NA)
#png(paste0(plotdrive_temp,"/",round(maxi*0.001,0),"-",round(mini*0.001,0),"ka_corr_mean_each_", meant,"a.png"), width = 500, height = 530, bg=NA)
corrplot(cor(dfmeans_AP_no_nan))
#title(paste0(round(maxi*0.001,0),"-",round(mini*0.001,0),"ka corr, mean each ", meant,"a \n (",no_nan ,"nan removed (",(no_nan/(round((maxi-mini)/meant,0)))*100,"%), ",(round((maxi-mini)/meant,0))-no_nan," values)"), line= 0) #-6
title(paste0(round(maxi*0.001,0),"-",round(mini*0.001,0),"ka corr, mean each ", meant,"a \n (",no_nan ,"nan removed, ",(round((maxi-mini)/meant,0))-no_nan," values)"), line= 0) #-6

#dev.off()
#############################################

###############################
#Looop of plots

mini = 20000
maxi = 40000

meantv = c(200,300,400,500,600,700,800,900,1000,2000,3000,4000,5000,6000,7000,8000,9000,10000)

for (k in meantv){
meant= k

tpoint <- seq(mini,maxi,by=meant)
dfmeans_AP <- data.frame(meanAPSHL = rep(0,length(tpoint)-1),meanAPMON = rep(0,length(tpoint-1)-1),meanAPTul = rep(0,length(tpoint)-1),meanAPLL = rep(0,length(tpoint)-1),meanAPFar = rep(0,length(tpoint)-1))
for (j in c(1:5)){
  for(i in c(2:length(tpoint))){
    dfmeans_AP[i-1,j] <- mean(AP_list[[j]]$pcnt_arb_pollen[AP_list[[j]]$foss.time >= tpoint[i-1] & AP_list[[j]]$foss.time <= tpoint[i]])
  }
}
#Nan -> values were in bigger ranges
#removing NAN value

rownames(dfmeans_AP) <- (tpoint[c(1:(length(tpoint)-1))]+tpoint[c(2:length(tpoint))])*0.5
colnames(dfmeans_AP) <- MT_sites$site_name
colnames(dfmeans_AP)[2] <- "Monticchio"

no_nan = sum(!complete.cases(dfmeans_AP))



dfmeans_AP_no_nan = dfmeans_AP[complete.cases(dfmeans_AP),]
#svg(paste0(plotdrive_temp,"/AP_MT_corr.svg"), width = 5, height = 5, bg=NA)
svg(paste0(plotdrive_temp,"/corrAP_MT/",round(maxi*0.001,0),"-",round(mini*0.001,0),"ka_corr_AP_mean_each_", meant,"a.svg"), width = 6, height = 6.8, bg=NA)
par(bg=NA)
#png(paste0(plotdrive_temp,"/",round(maxi*0.001,0),"-",round(mini*0.001,0),"ka_corr_mean_each_", meant,"a.png"), width = 500, height = 530, bg=NA)
corrplot(cor(dfmeans_AP_no_nan))
#title(paste0(round(maxi*0.001,0),"-",round(mini*0.001,0),"ka corr, mean each ", meant,"a \n (",no_nan ,"nan removed (",(no_nan/(round((maxi-mini)/meant,0)))*100,"%), ",(round((maxi-mini)/meant,0))-no_nan," values)"), line= 0) #-6
title(paste0(round(maxi*0.001,0),"-",round(mini*0.001,0),"ka, AP mean corr each", meant,"a \n (",no_nan ,"nan removed, ",(round((maxi-mini)/meant,0))-no_nan," values)"), line= 0) #-6
dev.off()

}

########################################################################
#ALL TOGETHER

mini = 20000
maxi = 40000

meantv = c(200,300,400,500,600,700,800,900,1000,2000,3000,4000,5000,6000,7000,8000,9000,10000)

svg(paste0(plotdrive_temp,"/corrAP_MT/",round(maxi*0.001,0),"-",round(mini*0.001,0),"ka_corr_AP_mean_all.svg"), width = 20, height = 40, bg=NA)

par(mfrow=c(6,3))
par(bg=NA)
for (k in meantv){
  meant= k
  
  tpoint <- seq(mini,maxi,by=meant)
  dfmeans_AP <- data.frame(meanAPSHL = rep(0,length(tpoint)-1),meanAPMON = rep(0,length(tpoint-1)-1),meanAPTul = rep(0,length(tpoint)-1),meanAPLL = rep(0,length(tpoint)-1),meanAPFar = rep(0,length(tpoint)-1))
  for (j in c(1:5)){
    for(i in c(2:length(tpoint))){
      dfmeans_AP[i-1,j] <- mean(AP_list[[j]]$pcnt_arb_pollen[AP_list[[j]]$foss.time >= tpoint[i-1] & AP_list[[j]]$foss.time <= tpoint[i]])
    }
  }
  #Nan -> values were in bigger ranges
  #removing NAN value
  
  rownames(dfmeans_AP) <- (tpoint[c(1:(length(tpoint)-1))]+tpoint[c(2:length(tpoint))])*0.5
  colnames(dfmeans_AP) <- MT_sites$site_name
  colnames(dfmeans_AP)[2] <- "Monticchio"
  
  no_nan = sum(!complete.cases(dfmeans_AP))
  
  
  
  dfmeans_AP_no_nan = dfmeans_AP[complete.cases(dfmeans_AP),]
  #svg(paste0(plotdrive_temp,"/AP_MT_corr.svg"), width = 5, height = 5, bg=NA)
  #png(paste0(plotdrive_temp,"/",round(maxi*0.001,0),"-",round(mini*0.001,0),"ka_corr_mean_each_", meant,"a.png"), width = 500, height = 530, bg=NA)
  #par(mar=c(1,1,1,1))
  corrplot(cor(dfmeans_AP_no_nan),tl.cex = 2)
  title(paste0(round(maxi*0.001,0),"-",round(mini*0.001,0),"ka, AP mean corr each ", meant,"a \n (",no_nan ,"nan removed, ",(round((maxi-mini)/meant,0))-no_nan," values)"), line= -1, cex.main=2.3) #-6

}
dev.off()

##########################-fine_all_tog


###################Rimuovo little lake
AP_list_noll <- list(AP_list[[1]],AP_list[[2]],AP_list[[3]],AP_list[[5]])

#######################
#Looop of plots - little lake rimosso

mini = 20000
maxi = 60000

meantv = c(200,300,400,500,600,700,800,900,1000,2000,3000,4000,5000,6000,7000,8000,9000,10000,20000)
#meantv = c(200,300,400,500,600,700,800,900,1000,2000,3000,4000,5000,6000,7000,8000,9000,10000)

for (k in meantv){
  meant= k
  print(meant)
  tpoint <- seq(mini,maxi,by=meant)
  dfmeans_AP <- data.frame(meanAPSHL = rep(0,length(tpoint)-1),meanAPMON = rep(0,length(tpoint-1)-1),meanAPTul = rep(0,length(tpoint)-1),meanAPFar = rep(0,length(tpoint)-1))
  for (j in c(1:4)){
    for(i in c(2:length(tpoint))){
      dfmeans_AP[i-1,j] <- mean(AP_list_noll[[j]]$pcnt_arb_pollen[AP_list_noll[[j]]$foss.time >= tpoint[i-1] & AP_list_noll[[j]]$foss.time <= tpoint[i]])
    }
  }
 colnames(dfmeans_AP) <- MT_sites$site_name[-4]
  colnames(dfmeans_AP)[2] <- "Monticchio"
  
  no_nan = sum(!complete.cases(dfmeans_AP))
  
  
  
  dfmeans_AP_no_nan = dfmeans_AP[complete.cases(dfmeans_AP),]
  svg(paste0(plotdrive_temp,"/corrAP_MT/no_ll_",round(maxi*0.001,0),"-",round(mini*0.001,0),"ka_corr_AP_mean_each_", meant,"a.svg"), width = 6, height = 6.8, bg=NA)
  par(bg=NA)
  corrplot(cor(dfmeans_AP_no_nan))
  title(paste0(round(maxi*0.001,0),"-",round(mini*0.001,0),"ka, AP mean corr each ", meant,"a \n (",no_nan ,"nan removed, ",(round((maxi-mini)/meant,0))-no_nan," values)"), line= 0) #-6
  dev.off()
  
}

######################### ALL together LL rimosso

mini = 20000
maxi = 60000

meantv = c(200,300,400,500,600,700,800,900,1000,2000,3000,4000,5000,6000,7000,8000,9000,10000)

svg(paste0(plotdrive_temp,"/corrAP_MT/no_ll_",round(maxi*0.001,0),"-",round(mini*0.001,0),"ka_corr_AP_mean_all.svg"), width = 20, height = 40, bg=NA)
par(mfrow=c(6,3))

par(bg=NA)

for (k in meantv){
  meant= k
  print(meant)
  tpoint <- seq(mini,maxi,by=meant)
  dfmeans_AP <- data.frame(meanAPSHL = rep(0,length(tpoint)-1),meanAPMON = rep(0,length(tpoint-1)-1),meanAPTul = rep(0,length(tpoint)-1),meanAPFar = rep(0,length(tpoint)-1))
  for (j in c(1:4)){
    for(i in c(2:length(tpoint))){
      dfmeans_AP[i-1,j] <- mean(AP_list_noll[[j]]$pcnt_arb_pollen[AP_list_noll[[j]]$foss.time >= tpoint[i-1] & AP_list_noll[[j]]$foss.time <= tpoint[i]])
    }
  }
  colnames(dfmeans_AP) <- MT_sites$site_name[-4]
  colnames(dfmeans_AP)[2] <- "Monticchio"
  
  no_nan = sum(!complete.cases(dfmeans_AP))
  
  
  
  dfmeans_AP_no_nan = dfmeans_AP[complete.cases(dfmeans_AP),]

  corrplot(cor(dfmeans_AP_no_nan),tl.cex = 2)
  title(paste0(round(maxi*0.001,0),"-",round(mini*0.001,0),"ka, AP mean corr each ", meant,"a \n (",no_nan ,"nan removed, ",(round((maxi-mini)/meant,0))-no_nan," values)"), line= -1, cex.main=2.3) #-6
  
}
dev.off()
##################