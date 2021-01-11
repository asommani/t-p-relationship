##### check differences with my old vertion of EMPD and this one

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"Raw_data
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

library("readxl")
library(maps)
my_data <- read_excel(paste0(basedrive,"/sirius/data/Raw_data/EMPD2_count_v1.xlsx"), sheet = 4)
my_data_meta <- read_excel(paste0(basedrive,"/sirius/data/Raw_data/EMPD2_count_v1.xlsx"), sheet = 1)

meta_EMPD_dirty <- read.csv(file =paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/meta.tsv'),sep = '\t', header = TRUE)


'%!in%' <- function(x,y)!('%in%'(x,y))

length(levels(factor(my_data$SampleName))) # 8746
length(levels(factor(EMPD_mio$samplename))) #6900
length(levels(factor(meta_EMPD_dirty$SampleName))) # 9429
# 683 samples have been discarted!

all(levels(factor(my_data$SampleName)) %in% levels(factor(meta_EMPD_dirty$SampleName)))
# FALSE
all(levels(factor(my_data$SampleName)) %in% levels(factor(EMPD_mio$samplename)))
# FALSE

sum(levels(factor(my_data$SampleName)) %in% levels(factor(meta_EMPD_dirty$SampleName)))
# 8629 in ar also old one 

sum(levels(factor(my_data$SampleName)) %!in% levels(factor(meta_EMPD_dirty$SampleName)))
# 117 in new one!!

sum(levels(factor(meta_EMPD_dirty$SampleName)) %!in% levels(factor(my_data$SampleName)))
# 800 in old one are missing in the new one

sum(levels(factor(EMPD_mio$samplename)) %!in% levels(factor(my_data$SampleName)))
# I have 2 that have been discarted 

newsamples <- levels(factor(my_data$SampleName))[which(levels(factor(my_data$SampleName)) %!in% levels(factor(meta_EMPD_dirty$SampleName)))]
# New data

discarted <- levels(factor(meta_EMPD_dirty$SampleName))[which(levels(factor(meta_EMPD_dirty$SampleName)) %!in% levels(factor(my_data$SampleName)))]

discarted_that_I_am_still_using <- levels(factor(EMPD_mio$samplename))[which(levels(factor(EMPD_mio$samplename)) %!in% levels(factor(my_data$SampleName)))]







View(EMPD_mio[EMPD_mio$samplename %in% discarted_that_I_am_still_using,])

quartz()
plot(c(-12, 100), c(24, 70), type = "n", xlab="longitude [°E]", ylab="latitude [°N]",
     main = paste0('Samples that I was using and have been removed n=',
                   length(discarted_that_I_am_still_using)))
map(database = "world", add = TRUE, col = "black", interior = FALSE)
points(EMPD_mio[EMPD_mio$samplename %in% discarted_that_I_am_still_using,]$Longitude,
       EMPD_mio[EMPD_mio$samplename %in% discarted_that_I_am_still_using,]$Latitude,
       col='red', pch= 16
       )

View(my_data_meta[my_data_meta$SampleName %in% newsamples,] )

plot(c(-12, 100), c(24, 70), type = "n", xlab="longitude [°E]", ylab="latitude [°N]",
     main = paste0('New samples n=', length(newsamples)))
map(database = "world", add = TRUE, col = "black", interior = FALSE)
points(my_data_meta[my_data_meta$SampleName %in% newsamples,]$Longitude,
       my_data_meta[my_data_meta$SampleName %in% newsamples,]$Latitude,
       col='blue', pch= 20)

longitudes <- my_data_meta$Longitude

convert_longs <-function(longitudes){
long <- longitudes
for (l in c(1:length(longitudes))){
  if(longitudes[l] < -160 & !is.na(longitudes[l])){
    long[l] <- longitudes[l] + 360
  }
}
return(long)
}

plot(c(-55, 182), c(24, 80), type = "n", xlab="longitude [°E]", ylab="latitude [°N]",
     main = paste0('Pangaea EMPD'))
points(convert_longs(meta_EMPD_dirty[meta_EMPD_dirty$SampleName %in% discarted,]$Longitude),
       meta_EMPD_dirty[meta_EMPD_dirty$SampleName %in% discarted,]$Latitude,
       col='navajowhite2', pch=4, cex = 0.5
) # removed
map(database = "world", add = TRUE, col = "black", interior = FALSE)
points(convert_longs(my_data_meta$Longitude),
       my_data_meta$Latitude,
       col='gray', pch= 20, cex=0.7)
points(EMPD_mio$Longitude, EMPD_mio$Latitude,  col='black', pch= 4, cex=0.5,lwd=0.5)

  points(EMPD_mio[EMPD_mio$samplename %in% discarted_that_I_am_still_using,]$Longitude,
       EMPD_mio[EMPD_mio$samplename %in% discarted_that_I_am_still_using,]$Latitude,
       col='red', pch= 20, cex = 0.9)
points(my_data_meta[my_data_meta$SampleName %in% newsamples,]$Longitude,
       my_data_meta[my_data_meta$SampleName %in% newsamples,]$Latitude,
       col='blue', pch= 20, cex = 0.9)
legend('bottomleft', legend = c('Pangea EMPD samples','new samples','Good samples I was using', ' discated samples I was using', 'discated samples between versions' ), col = c('gray','blue','black','red','navajowhite2'), 
       pch = c(16,16,4,16,4), bty='n')
#points(my_data_meta[my_data_meta$SampleName %in% newsamples,]$Longitude,
 #      my_data_meta[my_data_meta$SampleName %in% newsamples,]$Latitude,
  #     col='blue', pch= 20)





### check siberia

mask <-(my_data_meta$Longitude > 120 & my_data_meta$Longitude < 140) &(my_data_meta$Latitude > 55 & my_data_meta$Latitude < 65) 
mask2 <-  (my_data_meta$SampleMethod== "hand picking") & (my_data_meta$Longitude > 120 & my_data_meta$Longitude < 140) &(my_data_meta$Latitude > 55 & my_data_meta$Latitude < 65) 

plot(c(75, 170), c(24, 80), type = "n", xlab="longitude [°E]", ylab="latitude [°N]",
     main = paste0('Pangaea EMPD'))
map(database = "world", add = TRUE, col = "black", interior = FALSE)
points(my_data_meta$Longitude[mask],my_data_meta$Latitude[mask])



load(paste0(basedrive, "/sirius/data/Processed_data/Pollen_calibation_fossil/SHL_moderndata_no_MI.RData"))
maskcao <- CAO_climate$Longitude %in% my_data_meta$Longitude & CAO_climate$Latitude %in% my_data_meta$Latitude
maskempd <- my_data_meta$Longitude %in% CAO_climate$Longitude & my_data_meta$Latitude %in% CAO_climate$Latitude


#View(CAO_climate[maskcao,])
#View(my_data_meta[maskempd,])
alf <- 0.5
plot(c(65, 170), c(20, 80), type = "n", xlab="longitude [°E]", ylab="latitude [°N]",
     main = paste0('Pangaea EMPD'))
map(database = "world", add = TRUE, col = "black", interior = FALSE)
points(CAO_climate[!maskcao,]$Longitude,CAO_climate[!maskcao,]$Latitude, col=adjustcolor('blue',alf))
points(my_data_meta[!maskempd,]$Longitude,my_data_meta[!maskempd,]$Latitude, col=adjustcolor('green',alf))
points(my_data_meta[maskempd,]$Longitude,my_data_meta[maskempd,]$Latitude, col=adjustcolor('red'))

m2 <- my_data_meta[maskempd,]$SampleMethod =="hand picking"                    
points(my_data_meta[maskempd,]$Longitude[m2],my_data_meta[maskempd,]$Latitude[m2], col=adjustcolor('purple'))
points(CAO_climate[maskcao,]$Longitude,CAO_climate[maskcao,]$Latitude, col=adjustcolor('red'))

# load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))
# points(EMPD_climate_meta$Longitude,EMPD_climate_meta$Latitude,col='red')
# 
