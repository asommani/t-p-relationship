#Plot Master thesis sites
#### Create MT dataset

#------setting basefolder
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive="/Users/annarella/OneDrive/STACY_Tesi"
plotdrive_temp = paste0(basedrive,"/sirius/temp")

#-------

load(paste0(basedrive,"/sirius/datasets/ACER_data/ACER_sites.Rda")) #load ACER sites information dataset
load(paste0(basedrive,"/datasets/SHL_data/moderndata.RData"))
rm(mod.clim,mod.poll,mod.poll.meta,mod.poll.meta.full)

# We want to use Sihailongwan lake, Monticchio lake (ID: 37),Tulane lake (ID: 24), and a fourth one to be selected in west north america. 
#SHL_loc = c(126.600000,42.283300) #lon, lat
#Monticchio
#Tulane
ISR_SHL = round((max(foss.time)-min(foss.time))/length(foss.time),0)
colnames(df_sites)
# [1] "site_id"        "site_name"      "lat"            "long"           "elev"           "site_type"     
# [7] "min_age"        "max_age"        "ISR"            "count_type"     "dated_samples"  "no_unique_taxa"
# [13] "basin_size"     "catch_size"    

#takin informations from https://figshare.com/articles/Varve_record_of_Lake_Sihailongwan_sediment_cores/8923019/1

SHL_site_df = data.frame("SHL", "Sihailongwan", 42.283300,126.600000,797.0,"TERR",min(foss.time),max(foss.time),ISR_SHL,"PCNT",length(foss.time),length(colnames(foss.poll)),"SMAL","SMAL")
colnames(SHL_site_df) = colnames(df_sites)

MT_site_df =rbind(SHL_site_df,df_sites[df_sites$site_id==37,],df_sites[df_sites$site_id==24,])
MT_site_df$site_id <- c("SHL",37,24)

MT_site_df$lat
#42.2833 40.9400 29.8300
MT_site_df$long
#126.60  15.61 -81.95


type.color.map <- data.frame(site_type = c("MARI","TERR"), color = c("deepskyblue3","darkolivegreen4"))
type.col <-c()
for (i in df_sites$site_type){
  print(i)
  type.col <- c(type.col,  as.character(type.color.map$color[type.color.map$site_type == i]))
}


##########----Searching for ACER sites in West Nord america, ad mid latitudes (23-66 lat).
#have a look
plot(c(-130, -100), c(23,55), type = "n", xlab="longitude", ylab="latitude [°N]", main="ACER plot sites in West America")
map(database = "world", add = TRUE, col = "black", interior = FALSE)
points(x = df_sites$long, y = df_sites$lat, cex=2,pch=17, col= type.col)
text(x = df_sites$long, y = df_sites$lat, labels=df_sites$site_id, cex= 0.7, pos=3)

#ok! let's restrict to this sites


WA_sites <- df_sites[df_sites$long >= -130 & df_sites$long <= -100,]
WA_sites <- WA_sites[WA_sites$lat >= 23 & WA_sites$lat <= 55,]
#no marine sites as well
WA_sites <- WA_sites[WA_sites$site_type =="TERR",]

### more detailed:

#----------------------Elevation maps
lab_elev <- c("> 3000 m","3000,2100 m","2100,1700 m","1700,1300 m","1300,1000 m","1000,750 m","750,500 m","500,250 m","250,100 m","100,0 m", "0,-500 m","-500,-1000 m","-1000,-2000","-2000,-3000","-3000,-4000 m","< -4000 m")
lab_col <- c("aliceblue","azure","antiquewhite2","lightsalmon4","tan4","tan3" ,"peachpuff","darkolivegreen1","chartreuse3","forestgreen","skyblue1","royalblue1","royalblue2","royalblue3","royalblue4","navy")
color_elev <- function(altitudes){
  col=c()
  for (x in altitudes) {
    if (x <= -4000) { col= c(col, "navy")}
    else if (x>-4000 &x <= -3000){col = c(col,"royalblue4")}
    else if (x>-3000 &x <= -2000){col = c(col,"royalblue3")}
    else if (x>-2000 &x <= -1000){col = c(col,"royalblue2")}
    else if (x>-1000 &x <= -500){col = c(col,"royalblue1")}
    else if (x>-500 &x < 0){col = c(col,"skyblue1")}
    else if (x>=0 &x < 100){col = c(col,"forestgreen")}
    else if (x>=100 &x < 250){col = c(col,"chartreuse3")}
    else if (x>=250 &x < 500){col = c(col,"darkolivegreen1")}
    else if (x>=500 &x < 750){col=c(col,"peachpuff")}
    else if (x>=750 &x < 1000){col= c(col,"tan3")}
    else if (x>=1000 & x <1300){col = c(col,"tan4")}
    else if (x>=1300 & x <1700){col =c(col,"lightsalmon4")}
    else if (x>=1700 & x <2100){col =c(col,"antiquewhite2")}
    else if (x>=2100 & x <3000){col =c(col,"azure")}
    else if (x >=3000){col =c(col,"aliceblue")}
    
  }
  return(col)
}
#-------------------------

shape.count.type <- data.frame(count_type = c("DIGI","COUN","PCNT"), pch = c(8,24,22))
shape.count <- c()
for (i in WA_sites$count_type){
  shape.count <- c(shape.count,  as.numeric(as.character(shape.count.type$pch[shape.count.type$count_type == i])))
}


elev_col <- color_elev(WA_sites$elev)
options(scipen = 999)
lab <- paste0(gsub('.{3}$', '',round(WA_sites$min_age,-3)),"-",gsub('.{3}$', '',round(WA_sites$max_age,-3))," ka")


#jpeg(paste0(basedrive,"/sirius/plots/North_America/WA_terr_sites.jpeg"),width=700,height = 700)
plot(c(-130, -100), c(23,55), type = "n", xlab="longitude", ylab="latitude [°N]", main="ACER plot sites in West America")
legend("topright", legend=lab_elev,fill=lab_col, cex=1, title="site elevation",bty="n")
legend(-115,56, legend=shape.count.type$count_type, pch = c(8,24,22), title="Count type",bty="n")
map(database = "world", add = TRUE, col = "black", interior = FALSE)
points(x = WA_sites$long,factor=200, y = WA_sites$lat, cex=1.8, pch=shape.count , bg=elev_col)
text(x = WA_sites$long, y = WA_sites$lat, labels=WA_sites$site_id, cex= 0.7, pos=3)
text(x = WA_sites$long, y = WA_sites$lat, labels=WA_sites$ISR, cex= 0.4, pos=4, offset = 0.5, col="gray30")
text(x = WA_sites$long, y = WA_sites$lat, labels=lab, cex= 0.7, pos=1, offset = 0.5, col="Maroon")
#dev.off()

###############################------ Rectricting for sites with ISR < 400

WA_sites_ISR <- WA_sites[WA_sites$ISR < 400,]

shape.count.type <- data.frame(count_type = c("DIGI","COUN","PCNT"), pch = c(8,24,22))
shape.count <- c()
for (i in WA_sites_ISR$count_type){
  shape.count <- c(shape.count,  as.numeric(as.character(shape.count.type$pch[shape.count.type$count_type == i])))
}
elev_col <- color_elev(WA_sites_ISR$elev)
options(scipen = 999)
lab <- paste0(gsub('.{3}$', '',round(WA_sites_ISR$min_age,-3)),"-",gsub('.{3}$', '',round(WA_sites_ISR$max_age,-3))," ka")

jpeg(paste0(basedrive,"/sirius/plots/North_America/WA_terr_sites_ISR400.jpeg"),width=700,height = 800)
plot(c(-130, -100), c(23,55), type = "n", xlab="longitude", ylab="latitude [°N]", main="ACER plot sites in West America with ISR < 400")
legend("topright", legend=lab_elev,fill=lab_col, cex=1, title="site elevation",bty="n")
legend(-115,56, legend=shape.count.type$count_type, pch = c(8,24,22), title="Count type",bty="n")
map(database = "world", add = TRUE, col = "black", interior = FALSE)
points(x = WA_sites_ISR$long, y = WA_sites_ISR$lat, cex=1.8, pch=shape.count , bg=elev_col)
text(x = WA_sites_ISR$long, y = WA_sites_ISR$lat, labels=WA_sites_ISR$site_id, cex= 0.9, pos=3,offset=0.6)
text(x = WA_sites_ISR$long, y = WA_sites_ISR$lat, labels=paste0("ISR: \n",WA_sites_ISR$ISR), cex= 0.7, pos=4, offset = 0.5, col="gray10")
text(x = WA_sites_ISR$long, y = WA_sites_ISR$lat, labels=lab, cex= 0.9, pos=1, offset = 0.5, col="Maroon")
legend("bottomleft",bty="n",legend = c("2 Walker Lake","7 Fargher Lake","27 Little Lake","74 Kalaloch","90 Rice Lake (Rice Lake 79)"),cex=0.9)
dev.off()

write.csv(WA_sites,paste0(basedrive,"/sirius/datasets/ACER_data/ACER_subsets/ACER_West_north_american_sites.csv"))
save(WA_sites,file=paste0(basedrive,"/sirius/datasets/ACER_data/ACER_subsets/ACER_West_north_american_sites.Rda"))
#------------------------------------------
# I can see 3 best candidates: 7 Fargher Lake, 27 Little Lake, and 90 Rice Lake. (Walker lake is too far high)
WA_canditates <- WA_sites_ISR[WA_sites_ISR$site_id %in% c(7,27,90),]

MT_site_df <- rbind(MT_site_df, WA_canditates)

rm(df_sites,fodd.poll,shape.count.type,SHL_site_df,type.color.map,WA_canditates,WA_sites,WA_sites_ISR,elev_col,foss.time,ISR_SHL,i,lab,shape.count,type.col)
#-----------------------------------------


### Plotting the fossil sites map:

elev_col <- color_elev(MT_site_df$elev)
options(scipen = 999)
lab <- paste0(gsub('.{3}$', '',round(MT_site_df$min_age,-3)),"-",gsub('.{3}$', '',round(MT_site_df$max_age,-3))," ka")


jpeg(paste0(basedrive,"/sirius/plots/Fossil_pollen_sites.jpeg"),width=1600,height = 400)
plot(c(-130, 138), c(23,55), type = "n", xlab="longitude", ylab="latitude [°N]")
title("Pollen fossil sites",adj = 0)
map(database = "world", add = TRUE, col = "gray50", interior = FALSE)
points(x = MT_site_df$long, y = MT_site_df$lat, cex=1.8, pch=24, bg=elev_col)
text(x = MT_site_df$long, y = MT_site_df$lat, labels=MT_site_df$site_id, cex= 0.9, pos=2,offset=0.6)
text(x = MT_site_df$long, y = MT_site_df$lat, labels =paste0(MT_site_df$ISR), cex= 0.7, pos=1, offset = 0.5, col="gray10")
text(x = MT_site_df$long, y = MT_site_df$lat, labels=lab, cex= 0.9, pos=4, offset = 0.5, col="Maroon")
par(xpd=TRUE)
legend(-110,60, legend=lab_elev,pch=24,pt.bg =lab_col, cex=0.8, title="Site elevation",bty="n", ncol= 16)
par(xpd=FALSE)
dev.off()



#write.csv(MT_site_df,paste0(basedrive,"/sirius/data_tidy/MT_sites.csv"))
#save(MT_site_df,file=paste0(basedrive,"/sirius/data_tidy/MT_sites.Rda"))

#### plotta di nuovo con raster file:
load(paste0(basedrive,"/sirius/datasets/ACER_data/MT_sites.Rda"))
library(graphics)
library(raster)
library(rgdal) #for axes plotting
library(grDevices)

mondo <- brick(paste0(basedrive,"/sirius/naturalearth/HYP_HR_SR_OB_DR/HYP_HR_SR_OB_DR.tif"))

options(scipen = 999)
lab = paste0(gsub('.{3}$', '',round(MT_sites$min_age,-3)),"-",gsub('.{3}$', '',round(MT_sites$max_age,-3))," ka")[-5]
png(paste0(basedrive,"/sirius/plots/Fossil_pollen_sites_only name.png"), width=1500,height = 500)

plotRGB(mondo,ext = extent(-130,143,15,70), interpolate= TRUE, axes=TRUE, xlab="Latitude",ylab="Longitude", main="Pollen sites")
points(x = MT_sites$long[-5],y = MT_sites$lat[-5],cex=2,col="Maroon")
#text(x = MT_sites$long[-5], y = MT_sites$lat[-5], labels=lab, cex= 1.3, pos=4, offset = 0.5, col="Maroon")
text(x = MT_sites$long[-5], y = MT_sites$lat[-5], labels=MT_sites$site_name[-5], cex= 1, pos=1, offset = 0.5, col="gray20")

dev.off()

c <- MT_sites$site_name
c[4] <- "         Little Lake" 
c[5] <- "           Fargher Lake"

#with Fargher lake
lab = paste0(gsub('.{3}$', '',round(MT_sites$min_age,-3)),"-",gsub('.{3}$', '',round(MT_sites$max_age,-3))," ka")
lab[4]="           14-43 ka"


quartz()
svg(paste0(plotdrive_temp,"/MT_sites_name_with_Fargher.svg"), width=15,height = 5)
plotRGB(mondo,ext = extent(-130,143,15,70), interpolate= TRUE, axes=TRUE, xlab="Latitude",ylab="Longitude", main="Pollen sites")
points(x = MT_sites$long,y = MT_sites$lat,cex=1.5,pch=3,lwd = 2,col="Maroon")
#text(x = MT_sites$long, y = MT_sites$lat, labels=lab, cex= 1.3, pos=4, offset = 0.5, col="Maroon")
text(x = MT_sites$long, y = MT_sites$lat, labels=c, cex= 1, pos=c(1,1,1,1,3), offset = 0.5, col="black")
dev.off()

svg(paste0(plotdrive_temp,"/MT_sites_with_Fargher.svg"), width=15,height = 5)
plotRGB(mondo,ext = extent(-130,143,15,70), interpolate= TRUE, axes=TRUE, xlab="Latitude",ylab="Longitude", main="Pollen sites")
points(x = MT_sites$long,y = MT_sites$lat,cex=1.5,pch=3,lwd = 2,col="Maroon")
text(x = MT_sites$long[5], y = MT_sites$lat[5], labels=lab[5], cex= 1.3, pos=4, offset = c(0.5,-0.5), col="Maroon")
text(x = MT_sites$long[-5], y = MT_sites$lat[-5], labels=lab[-5], cex= 1.3, pos=c(1,1,1,1), offset = 1.4, col="Maroon")
text(x = MT_sites$long, y = MT_sites$lat, labels=c, cex= 1.4, pos=c(1,1,1,1,3), offset = 0.5, col="black")
dev.off()





########## Plot of AP percentages:
library(pollenpcn)
load.configuration(path= paste0(basedrive,"/sirius/pollenpcn-data"))
ACER <- ACERdataset()
ACER$mix_sample_dating_and_err()
ACER$harmonized_pollen_to_db()
ACER$arboreal_pollen_to_db()

MTsitesID <- MT_sites$site_id[c(-1)]


#subsert for the ages for samples with arboral pollen percentages
MTdating <- ACER$db$sample_dating[ACER$db$sample_dating$sample_id %in% ACER$db$arb_pollen_data$sample_id & ACER$db$sample_dating$site_id %in% MTsitesID,]

options(scipen= 999)

minage= 0
maxage= 100000
svg(paste0(basedrive,"/sirius/plots/AP_timeseries.svg"), width = 10, height = 50)
cairo_pdf(paste0(basedrive,"/sirius/plots/MT_sites_AP_timeseries.pdf"), width = 10, height = 15)
par(mfrow=c(4,1))
for (i in MTsitesID) {
  plot(MTdating[MTdating$site_id == i,]$original_age, ACER$db$arb_pollen_data[ACER$db$arb_pollen_data$site_id == i,]$pcnt_arb_pollen, "l", col="darkolivegreen4", main = paste0(i," ",MT_sites[MT_sites$site_id == i,]$site_name,", arboreal percentage", ", (",MT_sites[MT_sites$site_id == i,]$lat," lat, ",MT_sites[MT_sites$site_id == i,]$long," long), ", MT_sites[MT_sites$site_id == i,]$elev," m elev"), xlab = "years ago", ylab = "AP perc",xlim=c(minage,maxage))
}
dev.off()




