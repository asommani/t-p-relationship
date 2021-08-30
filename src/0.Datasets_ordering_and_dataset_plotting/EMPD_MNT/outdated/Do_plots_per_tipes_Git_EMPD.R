# Goal of the script:
## Ordering the EMPD git repositoir


#rm(list = ls(all.names = TRUE)) #will clear all objects includes hidden objects.
#gc() #free up memrory and report the memory usage.

library(maps)
library(graphics)
library(raster)
library(rgdal) #for axes plotting
library(grDevices)
library(RColorBrewer)
#library(wesanderson) #color blind friendly palette
library(randomcoloR)
library(pals)




#datadrive="/stacywork"
#datadrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#datadrive="/Users/annarella/OneDrive/STACY_Tesi"
plotdrive="/Users/annarella/Dropbox/sirius/temp"

#meta_EMPD_dirty <- read.csv(file =paste0(datadrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/meta.tsv'),sep = '\t', header = TRUE)
meta_EMPD_dirty <- read.csv(file =paste0(basedrive,'/sirius/datasets/EMPD_data/EMPD-data_V2/meta.tsv'),sep = '\t', header = TRUE)

### Do table with number of samples per type
#write.csv(summary(meta_EMPD_dirty$SampleType), file = '/Users/annarella/Dropbox/sirius/temp/EMPD_sample_types.csv')
#as.data.frame(summary(meta_EMPD_dirty$LocationReliability))

### removing sites with reliability X
meta_EMPD <- meta_EMPD_dirty[which(meta_EMPD_dirty$LocationReliability != "X"),]



meta_clim_NA <- meta_EMPD[which(meta_EMPD$Temperature == 'nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan'),]

samples_types <- levels(meta_EMPD$SampleType)

mondo <- brick(paste0(basedrive,"/sirius/naturalearth/HYP_HR_SR_OB_DR/HYP_HR_SR_OB_DR.tif"))


#create lot's of different colors:
#color_discrete = grDevices::colors()[grep('gr(a|e)y', grDevices::colors(), invert = T)]

###### Do plots
tipo = 9 #sediments
mask <- meta_EMPD$SampleType == samples_types[tipo]
meta_sub <- as.data.frame(meta_EMPD)
meta_sub <- as.data.frame(meta_EMPD[mask,])
summary(droplevels(meta_sub$SampleType))
sample_context <- levels(droplevels(meta_sub$SampleContext))
#col_samples <- rainbow(length(sample_context))
#col_samples <- sample(color_discrete, length(sample_context))
#col_samples <- distinctColorPalette(length(sample_context))
col_samples <- glasbey(length(sample_context))

points_colors <- rep(0,dim(meta_sub)[1])
for (i in c(1:length(points_colors))){
  points_colors[i] <- col_samples[which(sample_context == meta_sub$SampleContext[i])]
}



Climate_data <- c("yes", "nope")

points_shape <- rep(21, dim(meta_sub)[1])
points_shape[meta_sub$Temperature == 'nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan'] <- 25


lats <- range(meta_sub$Latitude)
long <- range(meta_sub$Longitude)

quartz()

plotRGB(mondo,ext = extent(round(long[1]-2,0),round(long[2]+2,0),round(lats[1]-2,0),round(lats[2]+2,0)), interpolate= TRUE, axes=TRUE, xlab="Longitude",ylab="Latitude", main=paste0('EMPD with sample type: ', samples_types[tipo],'; # samples: ', dim(meta_sub)[1]),cex.main=1.5, cex.lab=1.3)
points(x = meta_sub$Longitude,y = meta_sub$Latitude,cex=1,bg = points_colors, pch = points_shape)
par(xpd=TRUE)
legend('top', title="Sample content",legend=c("NA",sample_context[-1]),pt.bg =col_samples,pch=21, bty = 'n', ncol = 4)
legend(long[1]-4,lats[1]-4,title="Has climate data?",legend=Climate_data,pt.bg ="white",pch=c(21,25), bty = 'n')

#legend(-26,107, title="Sample content",legend=c("NA",sample_context[-1]),pt.bg =col_samples,pch=21, bty = 'n', ncol = 4)
#legend(-26,28,title="Has climate data?",legend=Climate_data,pt.bg ="white",pch=c(21,25), bty = 'n')
par(xpd=FALSE)


######### Do loop out of it
#Climate_data <- c("yes", "nope")
#mondo <- brick(paste0(datadrive,"/sirius/naturalearth/HYP_HR_SR_OB_DR/HYP_HR_SR_OB_DR.tif"))
ratioplot <- 10.99/6.68


############## DO plots of samples per each sites
for (tipo in c(1:length(samples_types))){
  print(samples_types[tipo])
  mask <- meta_EMPD$SampleType == samples_types[tipo]
  meta_sub <- as.data.frame(meta_EMPD[mask,])
  summary(droplevels(meta_sub$SampleType))
  sample_context <- levels(droplevels(meta_sub$SampleContext))
  print(length(sample_context))
  
  col_samples <- glasbey(length(sample_context))
  points_colors <- rep(0,dim(meta_sub)[1])
  for (i in c(1:length(points_colors))){
    points_colors[i] <- col_samples[which(sample_context == meta_sub$SampleContext[i])]
  }
  
  points_shape <- rep(21, dim(meta_sub)[1])
  points_shape[meta_sub$Temperature == 'nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan'] <- 25

  
  lats <- range(meta_sub$Latitude)
  long <- range(meta_sub$Longitude)
  
  if (samples_types[tipo] == ""){
    titolo_del_plot <- paste0('EMPD with sample type: NA; # samples: ', dim(meta_sub)[1])
  }
  else if (samples_types[tipo] != ""){
    titolo_del_plot <- paste0('EMPD with sample type: ', samples_types[tipo],'; # samples: ', dim(meta_sub)[1])
  }
  

  
  if (dim(meta_sub)[1] > 100){
    ratio <- (long[2]-long[1])/(lats[2]-lats[1])
    y <- (long[2]-long[1])
    x <- (lats[2]-lats[1])
    print(paste0(ratio, ' ', samples_types[tipo]))
    cairo_pdf(paste0('/Users/annarella/Dropbox/sirius/temp/EMPD_',samples_types[tipo],'.pdf'),width=10.99, height = 6.68)
    plotRGB(mondo,ext = extent(round(long[1]-2,0),round(long[2]+2,0),round(lats[1]-2,0),round(lats[2]+2,0)), interpolate= TRUE, axes=TRUE, xlab="Longitude",ylab="Latitude", main=titolo_del_plot,cex.main=1.5, cex.lab=1.3)
    points(x = meta_sub$Longitude,y = meta_sub$Latitude,cex=1,bg = points_colors, pch = points_shape)
    par(xpd=TRUE)
    legend(long[1]-15,lats[2]+y/(ratioplot*3.6), title="Sample content",legend=c("NA",sample_context[-1]),pt.bg =col_samples,pch=21, bty = 'n', ncol = 4)
    
    #legend(long[1]-17,lats[2]+ratioplot/ratio*100, title="Sample content",legend=c("NA",sample_context[-1]),pt.bg =col_samples,pch=21, bty = 'n', ncol = 4)
    legend(long[1]-4,lats[1]-4,title="Has climate data?",legend=Climate_data,pt.bg = NA,pch=c(21,25), bty = 'n')
    par(xpd=FALSE)
    dev.off()
    }
  else if (dim(meta_sub)[1] <= 100){
      long <- c(-20,85)
      lats <- c(30, 70)
    cairo_pdf(paste0('/Users/annarella/Dropbox/sirius/temp/EMPD_',samples_types[tipo],'.pdf'),width=10.99, height = 6.68)
    plotRGB(mondo,ext = extent(round(long[1]-2,0),round(long[2]+2,0),round(lats[1]-2,0),round(lats[2]+2,0)), interpolate= TRUE, axes=TRUE, xlab="Longitude",ylab="Latitude", main=titolo_del_plot,cex.main=1.5, cex.lab=1.3)
     points(x = meta_sub$Longitude,y = meta_sub$Latitude,cex=1,bg = points_colors, pch = points_shape)
    par(xpd=TRUE)
    legend(long[1]+20,lats[2]+10, title="Sample content",legend=c("NA",sample_context[-1]),pt.bg =col_samples,pch=21, bty = 'n', ncol = 4)
    legend(long[1],lats[1]+7,title="Has climate data?",legend=Climate_data,pt.bg =NA,pch=c(21,25), bty = 'n')
    par(xpd=FALSE)
    dev.off()
    
      }

}

#########################################################################
#################### Select interesting calibration sites

# Maybe the very eastern sites like Japan or Siberia should be removed

### core_top and sediments SampleType should be appropriate for us!

# But, from the core_top ones I would remove the ones without climate data because they are tipically in 'marine context'
# from the sediments types I would also remove the ones without climate data beacause they are tipically in the 'marine context'

# the 4 of "epiphytic moss" should be good: the site description is: shore of a small lake	

# the moss category has many lakes and wetlands in the sample context,
# I would inlclude the 'lake' (5 ones from italy),'wetland','wetland bog','wetland bog/treeless vegetation','wetland bog/scattered trees/shrubs','ephemeral lake/pond', 'maquis' (very mediterranean),'riverine'
#c('lake','wetland','wetland bog','wetland bog/treeless vegetation','wetland bog/scattered trees/shrubs','ephemeral lake/pond', 'maquis','riverine')


# lichen, litter, pollen trap, tussok rejected

# I think I would include also the peat samples

# from 'soil' I would keep the samples in the context of 'lake' (1), 'estuarine' (6), 'ephemeral lake/pond' (7), 'riverine' (16), 'wetland' (12), 'wetland bog' (13)
# '' con la restrizione 'ephemeral lake/pond' (2), 'estuarine' (1), 'lake' (223),'terrestrial' (109), 'wetland' (11), 'wetland bog' (5), 'lagoon' (3)




# SamplesTypes che rimuovo fin da principio:
#c('lichen', 'litter', 'pollen trap', 'tussok')
# climate NA # sono i meno affidabili
# Japan


#SamplesTypes che accetto:

# 'core_top' (rimuovi nan climate) 370 - 5 = 365
# 'sediment' (rimuovi nan climate) 1482 - 128 = 1354
# 'epiphytic moss' = 4
# 'moss' con la restrizione alle categorie (rimuovi clim NA) c('lake','wetland','wetland bog','wetland bog/treeless vegetation','wetland bog/scattered trees/shrubs','ephemeral lake/pond','riverine')
# 'soil'  con la restrizione al context c('lake', 'estuarine', 'ephemeral lake/pond','riverine', 'wetland', 'wetland bog')
# 'submerged' 2
# '' con la restrizione c('ephemeral lake/pond', 'estuarine', 'lake','terrestrial', 'wetland', 'wetland bog', 'lagoon')
# '' '' prendo quelli con un SampleMethod non vuoto, quelli che hanno lag nel nome

# ? Unsure
# - should I includ the peat? # 'peat' (rimuovi clim NA) = 250 - 3 = 247
# - should I include sphagnum peat? # 58

#yes I will include the peat ones


meta_EMPD_per_plot <- meta_EMPD

### Clean and select chosen sites

#removing nan climate
meta_EMPD <- meta_EMPD_per_plot[which(meta_EMPD_per_plot$Temperature != 'nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan'),]




### Extracting interesting sites from the uncategorized samples
x <- meta_EMPD[meta_EMPD$SampleType == '',]
super_vuoti <- x[x$SampleType == '',]

site_names_to_take <- c('Lago','Lagu','Fonte', 'Lac', 'Lleg', 'Lake', 'Delta', 'see') 


# choosen_index <- c()
# 
# for (i in site_names_to_take){
#   print(i)
#   choosen_index <- c(choosen_index, grep(i, x$SiteName, ignore.case = TRUE))
# }
# 
# choosen_index <- c(choosen_index,grep('core', x$OriginalSampleName, ignore.case = TRUE))
# 
# choosen_index <- unique(choosen_index)
# 
# View(x[choosen_index,])

# simply doing it with the whole dataset:
index_EMPD <- grep('core', meta_EMPD$OriginalSampleName, ignore.case = TRUE)

for (i in site_names_to_take){
  print(i)
  index_EMPD <- c(index_EMPD, grep(i, meta_EMPD$SiteName, ignore.case = TRUE))
}

index_EMPD <- c(index_EMPD, which(meta_EMPD$SampleType == 'core_top'))  #all core_top, sediment, epiphytic_moss, peat, sphagnum peat
index_EMPD <- c(index_EMPD, which(meta_EMPD$SampleType == 'sediment'))
index_EMPD <- c(index_EMPD, which(meta_EMPD$SampleType == 'epiphytic moss'))
index_EMPD <- c(index_EMPD, which(meta_EMPD$SampleType == 'peat'))
index_EMPD <- c(index_EMPD, which(meta_EMPD$SampleType == 'sphagnum peat'))
#moss with restriction to sample context c('lake','wetland','wetland bog','wetland bog/treeless vegetation','wetland bog/scattered trees/shrubs','ephemeral lake/pond','riverine')
index_EMPD <- c(index_EMPD,which(meta_EMPD$SampleType == 'moss' & meta_EMPD$SampleContext %in% c('lake','wetland','wetland bog','wetland bog/treeless vegetation','wetland bog/scattered trees/shrubs','ephemeral lake/pond','riverine')))
# soil with restriction to sample contect c('lake', 'estuarine', 'ephemeral lake/pond','riverine', 'wetland', 'wetland bog')
index_EMPD <- c(index_EMPD,which(meta_EMPD$SampleType == 'soil' & meta_EMPD$SampleContext %in% c('lake', 'estuarine', 'ephemeral lake/pond','riverine', 'wetland', 'wetland bog')))
#'' with restriction to sample contect c('ephemeral lake/pond', 'estuarine', 'lake','terrestrial', 'wetland', 'wetland bog', 'lagoon')
index_EMPD <- c(index_EMPD,which(meta_EMPD$SampleType == '' & meta_EMPD$SampleContext %in% c('ephemeral lake/pond', 'estuarine', 'lake','terrestrial', 'wetland', 'wetland bog', 'lagoon')))

index_EMPD <- unique(index_EMPD)

#I am left with only a dataset of 3097 :( 

meta_EMPD_chosen <- meta_EMPD[index_EMPD,]

lats <- range(meta_EMPD_chosen$Latitude)
long <- range(meta_EMPD_chosen$Longitude)

quartz()
plotRGB(mondo,ext = extent(round(long[1]-2,0),round(long[2]+2,0),round(lats[1]-2,0),round(lats[2]+2,0)), interpolate= TRUE, axes=TRUE, xlab="Longitude",ylab="Latitude", main=paste0('selected sites n=',dim(meta_EMPD_chosen)[1]),cex.main=1.5, cex.lab=1.3)
points(x = meta_EMPD_chosen$Longitude,y = meta_EMPD_chosen$Latitude,cex=0.4,bg = 'red', pch = 21)

# I will further remove the ones with long > 100 or long < -50
mask <- which(meta_EMPD_chosen$Longitude < 100 & meta_EMPD_chosen$Longitude > -20 & meta_EMPD_chosen$Latitude < 70)
EMPD <- meta_EMPD_chosen[mask,]

lats <- range(EMPD$Latitude)
long <- range(EMPD$Longitude)

plotRGB(mondo,ext = extent(round(long[1]-2,0),round(long[2]+2,0),round(lats[1]-2,0),round(lats[2]+2,0)), interpolate= TRUE, axes=TRUE, xlab="Longitude",ylab="Latitude", main=paste0('selected sites ', dim(EMPD)[1]),cex.main=1.5, cex.lab=1.3)
points(x = EMPD$Longitude,y = EMPD$Latitude,cex=0.4,bg = 'red', pch = 21)



mask <- which(meta_EMPD$Longitude < 100 & meta_EMPD$Longitude > - 20 & meta_EMPD$Latitude < 70)
EMPD <- meta_EMPD[mask,]

lats <- range(EMPD$Latitude)
long <- range(EMPD$Longitude)

plotRGB(mondo,ext = extent(round(long[1]-2,0),round(long[2]+2,0),round(lats[1]-2,0),round(lats[2]+2,0)), interpolate= TRUE, axes=TRUE, xlab="Longitude",ylab="Latitude", main=paste0('all sites in range ', dim(EMPD)[1]),cex.main=1.5, cex.lab=1.3)
points(x = EMPD$Longitude,y = EMPD$Latitude,cex=0.4,bg = 'red', pch = 21)

### all meaningfull sites are 8872
## with my subselection I get only 2533


##############################

#Plot all sites with different colors:
meta_sub <- as.data.frame(meta_EMPD)

sample_type <- levels(droplevels(meta_sub$SampleType))
col_samples <- glasbey(length(sample_context))
for (i in c(1:length(points_colors))){
  points_colors[i] <- col_samples[which(sample_type == meta_sub$SampleType[i])]
}

lats <- range(meta_sub$Latitude)
long <- range(meta_sub$Longitude)

quartz()

plotRGB(mondo,ext = extent(round(long[1]-2,0),round(long[2]+2,0),round(lats[1]-2,0),round(lats[2]+2,0)), interpolate= TRUE, axes=TRUE, xlab="Longitude",ylab="Latitude", main=paste0('no. samples: ', dim(meta_sub)[1]),cex.main=1.5, cex.lab=1.3)
points(x = meta_sub$Longitude,y = meta_sub$Latitude,cex=1,bg = points_colors, pch = points_shape)
par(xpd=TRUE)
legend('top', title="Sample content",legend=c("NA",sample_context[-1]),pt.bg =col_samples,pch=21, bty = 'n', ncol = 4)
#legend(long[1]-4,lats[1]-4,title="Has climate data?",legend=Climate_data,pt.bg ="white",pch=c(21,25), bty = 'n')
par(xpd=FALSE)

#########################
# Plot all sites, restricted range, different colors per types
mask <- which(meta_EMPD$Longitude < 100 & meta_EMPD$Longitude > - 20 & meta_EMPD$Latitude < 70)
meta_sub <- meta_EMPD[mask,]

sample_type <- levels(droplevels(meta_sub$SampleType))
col_samples <- glasbey(length(sample_context))
for (i in c(1:length(points_colors))){
  points_colors[i] <- col_samples[which(sample_type == meta_sub$SampleType[i])]
}

lats <- range(meta_sub$Latitude)
long <- range(meta_sub$Longitude)

quartz()

plotRGB(mondo,ext = extent(round(long[1]-2,0),round(long[2]+2,0),round(lats[1]-2,0),round(lats[2]+2,0)), interpolate= TRUE, axes=TRUE, xlab="Longitude",ylab="Latitude", main=paste0('no. samples: ', dim(meta_sub)[1]),cex.main=1.5, cex.lab=1.3)
points(x = meta_sub$Longitude,y = meta_sub$Latitude,cex=1,bg = points_colors, pch = points_shape)
par(xpd=TRUE)
legend('top', title="Sample content",legend=c("NA",sample_context[-1]),pt.bg =col_samples,pch=21, bty = 'n', ncol = 4)
#legend(long[1]-4,lats[1]-4,title="Has climate data?",legend=Climate_data,pt.bg ="white",pch=c(21,25), bty = 'n')
par(xpd=FALSE)