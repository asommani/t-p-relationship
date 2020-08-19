library(pollenpcn)
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'


load.configuration(path= paste0(basedrive,"/sirius/pollenpcn-data")) 
ACER <- ACERdataset()
ACER$mix_sample_dating_and_err()
ACER$harmonized_pollen_to_db()
ACER$arboreal_pollen_to_db()

load(paste0(basedrive,"/sirius/datasets/ACER_data/ACER_subsets/ACER_european.Rda"))
eurositesID <- ACER_european$site_id
#problem that the sample dating entries have different length than the pollen data ones
# for (i in eurositesID){
# print(all(ACER$db$arb_pollen_data[ACER$db$arb_pollen_data$site_id == eurositesID[i],]$sample_id == ACER$db$sample_dating[ACER$db$sample_dating$site_id ==  eurositesID[i], ]$sample_id))
#   }
# 
# i = 6
# all(ACER$db$arb_pollen_data[ACER$db$arb_pollen_data$site_id == eurositesID[i],]$sample_id == ACER$db$sample_dating[ACER$db$sample_dating$site_id ==  eurositesID[i], ]$sample_id)
# 
# View(ACER$db$sample_dating) # 20265 entries 
# View(ACER$db$arb_pollen_data) #only  19812 entries
#453 sample dating are missing

#its because only 19812 entries have actual pollen data!
#length(levels(factor(ACER$db$pollen_data$sample_id))) #19812

'%!in%' <- function(x,y)!('%in%'(x,y))

#subsert for the ages for samples with arboral pollen percentages
eurodating <- ACER$db$sample_dating[ACER$db$sample_dating$sample_id %in% ACER$db$arb_pollen_data$sample_id & ACER$db$sample_dating$site_id %in% eurositesID,]

options(scipen= 999)

minage= 0
maxage= 100000
#svg(paste0(basedrive,"/sirius/temp/AP_timeseries.svg"), width = 10, height = 50)
cairo_pdf(paste0(basedrive,"/sirius/temp/AP_timeseries.pdf"), width = 10, height = 50)
par(mfrow=c(22,1))
for (i in eurositesID) {
plot(eurodating[eurodating$site_id == i,]$original_age, ACER$db$arb_pollen_data[ACER$db$arb_pollen_data$site_id == i,]$pcnt_arb_pollen, "l", col="darkolivegreen4", main = paste0(i," ",ACER_european[ACER_european$site_id == i,]$site_name,", arboreal percentage", ", (",ACER_european[ACER_european$site_id == i,]$lat," lat, ",ACER_european[ACER_european$site_id == i,]$long," long), ", ACER_european[ACER_european$site_id == i,]$elev," m elev"), xlab = "years ago", ylab = "AP perc",xlim=c(minage,maxage))
}
dev.off()

#par(mfrow=c(2,1), mar=c(1,1,1,1))
#lines(eurodating[eurodating$site_id == i,]$CLAM_best, ACER$db$arb_pollen_data[ACER$db$arb_pollen_data$site_id == i,]$pcnt_arb_pollen, col="blue", )
euroarbpollen <- ACER$db$arb_pollen_data
euroarbpollen <- euroarbpollen[euroarbpollen$site_id %in% eurositesID,]


save(eurodating, file= "/stacywork/teamhuman/data_th/eurodating.Rda")
save(euroarbpollen, file= "/stacywork/teamhuman/data_th/euroarbpollen.Rda")
load("/stacywork/teamhuman/data_th/eurodating.Rda")
load("/stacywork/teamhuman/data_th/euroarbpollen.Rda")
save(euro_ap_with_dates, file= "/stacywork/teamhuman/data_th/euro_ap_with_dates.Rda")


#svg("/stacywork/teamhuman/plots_th/AP_percentages/AP_timeseries.pdf", width = 10, height = 20)
cairo_pdf("/stacywork/teamhuman/plots_th/AP_percentages/AP_timeseries.pdf", width = 10, height = 50)
par(mfrow=c(22,1))
for (i in eurositesID) {
  plot(euro_ap_with_dates[euro_ap_with_dates$site_id == i,]$original_age, euro_ap_with_dates[euro_ap_with_dates$site_id == i,]$pcnt_arb_pollen, "l", col="darkolivegreen4", main = paste0(i," ",ACER_european[ACER_european$site_id == i,]$site_name,", arboreal percentage", ", (",ACER_european[ACER_european$site_id == i,]$lat," lat, ",ACER_european[ACER_european$site_id == i,]$long," long), ", ACER_european[ACER_european$site_id == i,]$elev," m elev"), xlab = "years ago", ylab = "AP perc",xlim=c(minage,maxage))
}
dev.off()




###############################Da metter su teamhuman:




minage= 0
maxage= 10000
i =1


find_AP_means_for_european_ACER <- function(minage, maxage){
  # rRturns a dataframe of arboreal pollen means and arboreal pollen standard deviations for the given time interval for each ACER site
  # NA if no value was avaliable for that site at a given time intervall
  load("/stacywork/teamhuman/data_th/euro_ap_with_dates.Rda") #loads ages and ap%
  load("/stacywork/teamhuman/data_th/ACER_european.Rda") #loads sites informations
  eurositesID <- ACER_european$site_id
  AP_mean <- rep("ooops_something_wrong", length(eurositesID))
  AP_sd <- rep("ooops_something_wrong", length(eurositesID))

  for (i in c(1:length(eurositesID))) {
    mask <- euro_ap_with_dates$site_id == eurositesID[i] & euro_ap_with_dates$original_age <= maxage & euro_ap_with_dates$original_age >= minage
    AP_mean[i] <- mean(euro_ap_with_dates$pcnt_arb_pollen[mask], na.rm = TRUE)
    AP_sd[i] <- sd(euro_ap_with_dates$pcnt_arb_pollen[mask], na.rm = TRUE)
  }
  AP_mean[AP_mean == "NaN"] <- NA
  return(data.frame(site_id = eurositesID, AP_mean = AP_mean, AP_sd = AP_sd))
}

find_AP_means_for_european_ACER(10000,15000)






