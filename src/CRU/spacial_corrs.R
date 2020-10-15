pdf(paste0(plotdrive,"/",titleclim,"_spacial_correlations.pdf"),width = 10, height = 8)
par(mfrow=c(2,3))
par(mar=c(4.1,4.1,3.1,1.1))

temps <- as.vector(tmp.mean)
precs <- as.vector(pre.mean)
temps <- temps[!is.na(temps)]
precs <- precs[!is.na(precs)]
plot(temps,precs, main="Global spacial correlation on land",xlab="[°C]",ylab="[mm/yr]")
text(-20,6000,paste0("R: ",round(cor(temps,precs),2)))

## SHL region
coord <- c(126.6,42.286)
lonrange <- c(coord[1]-30,coord[1]+30)
latrange <- c(coord[2]-12,coord[2]+24)
lonrange <-round((lonrange+180)*2,0)
latrange<-round((latrange+90)*2,0)
temps <- as.vector(tmp.mean[lonrange[1]:lonrange[2],latrange[1]:latrange[2]])
precs <- as.vector(pre.mean[lonrange[1]:lonrange[2],latrange[1]:latrange[2]])
temps <- temps[!is.na(temps)]
precs <- precs[!is.na(precs)]
plot(temps,precs, main="SHL region",xlab="[°C]",ylab="[mm/yr]")
text(-15,2500,paste0("R: ",round(cor(temps,precs),2)))
cor(temps,precs)


## Monticchio region
coord <- c(15.605,40.931) #lon lat
lonrange <- c(coord[1]-30,coord[1]+30)
latrange <- c(coord[2]-12,coord[2]+24)
lonrange <-round((lonrange+180)*2,0)
latrange<-round((latrange+90)*2,0)
temps <- as.vector(tmp.mean[lonrange[1]:lonrange[2],latrange[1]:latrange[2]])
precs <- as.vector(pre.mean[lonrange[1]:lonrange[2],latrange[1]:latrange[2]])
temps <- temps[!is.na(temps)]
precs <- precs[!is.na(precs)]
plot(temps,precs, main="MNT region",xlab="[°C]",ylab="[mm/yr]")
text(-2,2800,paste0("R: ",round(cor(temps,precs),2)))
cor(temps,precs)


# Tulane region
coord <- c(-81.50,27.58) #lon lat
lonrange <- c(coord[1]-30,coord[1]+30)
latrange <- c(coord[2]-5,coord[2]+24) #the modern training data doesn't go souther than tulane...
lonrange <-round((lonrange+180)*2,0)
latrange<-round((latrange+90)*2,0)
temps <- as.vector(tmp.mean[lonrange[1]:lonrange[2],latrange[1]:latrange[2]])
precs <- as.vector(pre.mean[lonrange[1]:lonrange[2],latrange[1]:latrange[2]])
temps <- temps[!is.na(temps)]
precs <- precs[!is.na(precs)]
plot(temps,precs, main="TUL region",xlab="[°C]",ylab="[mm/yr]")
text(-1,1700,paste0("R: ",round(cor(temps,precs),2)))
cor(temps,precs)

## Little Lake region
coord <- c(-123.58,44.16) #lon lat
lonrange <- c(coord[1]-30,coord[1]+30)
latrange <- c(coord[2]-12,coord[2]+24)
lonrange <-round((lonrange+180)*2,0)
latrange<-round((latrange+90)*2,0)
temps <- as.vector(tmp.mean[lonrange[1]:lonrange[2],latrange[1]:latrange[2]])
precs <- as.vector(pre.mean[lonrange[1]:lonrange[2],latrange[1]:latrange[2]])
temps <- temps[!is.na(temps)]
precs <- precs[!is.na(precs)]
plot(temps,precs, main="LIT region",xlab="[°C]",ylab="[mm/yr]")
text(-10,3200,paste0("R: ",round(cor(temps,precs),2)))
cor(temps,precs)

## Fargher Lake region
coord <- c(-122.58,45.88) #lon lat
lonrange <- c(coord[1]-30,coord[1]+30)
latrange <- c(coord[2]-12,coord[2]+24)
lonrange <-round((lonrange+180)*2,0)
latrange<-round((latrange+90)*2,0)
temps <- as.vector(tmp.mean[lonrange[1]:lonrange[2],latrange[1]:latrange[2]])
precs <- as.vector(pre.mean[lonrange[1]:lonrange[2],latrange[1]:latrange[2]])
temps <- temps[!is.na(temps)]
precs <- precs[!is.na(precs)]
plot(temps,precs, main="FAR region",xlab="[°C]",ylab="[mm/yr]")
text(-10,3200,paste0("R: ",round(cor(temps,precs),2)))
cor(temps,precs)

dev.off()


