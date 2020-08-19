#Create dataset of acer sites for human project

library(maps) #maps

#have a look of humans sites map
#table <- read("/stacywork/teamhuman/teamhuman code/JS Homines Data Bea edited.csv", filetype = 'csv')
#cat(min(table$Longitude)," ",max(table$Longitude),"",min(table$Latitude)," ", max(table$Latitude))
#-2.403899   35.6 lon; 26.1   50.59148 lat;
#rm(table)

load("/stacywork/sirius/data_tidy/ACER_sites.Rda")

#have a look
#plot(c(-17.4, 50.6), c(16.1,60.59), type = "n", xlab="longitude [°E]", ylab="latitude [°N]", main="Homo Sapiens and Homo Neanderthalensis in Europe and North Africa")
#map(database = "world", add = TRUE, col = "black", interior = FALSE)
#points(x = df_sites$long, y = df_sites$lat, cex=3,pch=20)

#Mask for sites with only -22 , 5 long and 16 , 60 lat

ACER_european = df_sites[df_sites$long >= -17.4 & df_sites$long <= 50.6,]
ACER_european = ACER_european[ACER_european$lat >= 16.1 & ACER_european$lat <= 60.59,]

save(ACER_european,file="/stacywork/teamhuman/teamhuman_data/ACER_europan.Rda")
write.csv(ACER_european,file="/stacywork/teamhuman/teamhuman_data/ACER_europan.csv")

#--------------------------Elevation maps
lab_elev <- c("1300,1000 m","1000,750 m","750,500 m","500,250 m","250,100 m","100,0 m", "0,-500 m","-500,-1000 m","-1000,-2000","-2000,-3000","-3000,-4000 m","< -4000 m")
lab_col <- c("tan4","tan3" ,"peachpuff","darkolivegreen1","chartreuse3","forestgreen","skyblue1","royalblue1","royalblue2","royalblue3","royalblue4","navy")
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
    else if (x> 1000 & x <1300){col = c(col,"tan4")}
  }
  return(col)
}
#-------------------------

elev_col <- color_elev(ACER_european$elev)
options(scipen = 999)
lab <- paste0(gsub('.{3}$', '',round(ACER_european$min_age,-3)),"-",gsub('.{3}$', '',round(ACER_european$max_age,-3))," ka")


plot(c(-12, 40), c(24,58), type = "n", xlab="longitude [°E]", ylab="latitude [°N]", main="Homo Sapiens and Homo Neanderthalensis in Europe and North Africa")
legend("topright", legend=lab_elev,fill=lab_col, cex=0.5, title="site elevation",bty="n",box.cex=c(0.5,0.5))
map(database = "world", add = TRUE, col = "black", interior = FALSE)
points(x = ACER_european$long, y = ACER_european$lat, cex=1.8, pch=24 , bg=elev_col)
text(x = ACER_european$long, y = ACER_european$lat, labels=paste0("ID: ",ACER_european$site_id), cex= 0.7, pos=3)
text(x = ACER_european$long, y = ACER_european$lat, labels=paste0("ISR: ",ACER_european$ISR), cex= 0.4, pos=1, offset = 0.5, col="gray30")
text(x = ACER_european$long, y = ACER_european$lat, labels=lab, cex= 0.7, pos=2, offset = 0.5, col="Maroon")




