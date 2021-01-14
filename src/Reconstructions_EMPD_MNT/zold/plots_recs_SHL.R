basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive="/Users/annarella/OneDrive/STACY_Tesi"
plotdrive_temp = paste0(basedrive,"/sirius/temp")
load(paste0(basedrive,"/sirius/datasets/SHL_data/moderndata.RData"))

relevTaxa <- which(colSums(foss.poll) > 100) #% 32 relevant taxa

library(rioja)
mod <- rioja::crossval(WAPLS(sqrt(mod.poll), mod.clim[["Tann"]]), nboot = 100)
modP <- rioja::crossval(WAPLS(sqrt(mod.poll), mod.clim$Pann), nboot = 100)  #

#lalala
pred.P <- predict(modP, foss.poll[,relevTaxa])
pred <- predict(mod, foss.poll[,relevTaxa])
#names(pred)
#quartz()

quartz()
###########################plotT-P
par(mar = c(4, 4, 2, 4)) #mar gives the margine sizes!
plot(foss.time, pred$fit[, 2], type = "l",ylab="",xlab="", main="Reconstructed Tann and Pann", font.main = 2)
par(new = TRUE) #add another plot
plot(  foss.time,
       pred.P$fit[, 2],
       col = "red",
       type = "l",
       axes = FALSE,
       xlab = "",
       ylab = ""
)

axis(4, col.axis = "red", col = "red")
mtext("Precip [mm]",
      side = 4,
      col = "red",
      line = 2)
mtext("Tann [°C]",side=2,col="black",line=2)
mtext("Years ago",side=1,col="black",line=2)

###################### with C-C
August_Roche_Magnus_formula <- function(Temp){6.1094*exp(17.625*Temp/(Temp+243.04))}
#quartz()
par(mar=c(4,4,2,4))
par(mfrow = c(2,1))
plot(foss.time, pred$fit[, 2], type = "l",ylab="",xlab="", main="Reconstructed Tann and Pann", font.main = 2)
par(new = TRUE) #add another plot
plot(  foss.time,
       pred.P$fit[, 2],
       col = "red",
       type = "l",
       axes = FALSE,
       xlab = "",
       ylab = ""
)

axis(4, col.axis = "red", col = "red")
mtext("Precip [mm]",
      side = 4,
      col = "red",
      line = 2)
mtext("Tann [°C]",side=2,col="black",line=2)
mtext("a BP",side=1,col="black",line=2)
plot(foss.time,pred$fit[, 2], type ="l",xlab="a BP",ylab="Tann [°C]", main= "Reconstructed Tann [°C] and saturation water pressure [hPA]")
par(new=TRUE)
plot(foss.time,August_Roche_Magnus_formula(pred$fit[, 2]), type ="l", col="blue", axes=FALSE, xlab="",ylab="")
axis(4, col.axis = "blue", col = "blue")
mtext("Water pressure [hPa]", side = 4,  col = "blue",    line = 2)

# par(new=TRUE)
# plot(  foss.time,
#        pred.P$fit[, 2],
#        col = "red",
#        type = "l",
#        axes = FALSE,
#        xlab = "",
#        ylab = ""
# )
# axis(4, col.axis = "red", col = "red", outer=TRUE)
# mtext("Pann [mm]", side = 4,  col = "red",    line = 2)


###################################
quartz()
par(mfrow=c(1,1))
plot(foss.time,pred.P$fit[, 2], type ="l",xlab="a BP",ylab="Pann [°C]", main= "Reconstructed Tann [°C] and saturation water pressure [hPA]")
par(new=TRUE)
plot(foss.time,August_Roche_Magnus_formula(pred$fit[, 2]), type ="l", col="blue", axes=FALSE, xlab="",ylab="")
axis(4, col.axis = "blue", col = "blue")
mtext("Water pressure [hPa]", side = 4,  col = "blue",    line = 2)





####################scatterplots


predicted.temp <- pred$fit[, 2]
predicted.precip <- pred.P$fit[, 2]
#
foss.clim <- cbind(pred$fit[, 2], pred.P$fit[, 2])
colnames(foss.clim) <- c("Tann", "Pann")
rownames(foss.clim) <- foss.time

foss.clim <- as.data.frame(foss.clim)

assign_MIS <- function(years_vector){
   age = c()
   for (x in years_vector){
      if(x > 11500 & x <= 12800){age<-c(age,"MIS1 Younger Dyras")}
      else if(x <= 14500){ age<-c(age,"MIS1")}
      else if(x > 14500 & x <= 19000){age<- c(age, "MIS2")}
      else if(x >19000& x<=26500){age<-c(age,"MIS2 Last Glacial Maximum")}
      else if(x > 26500 & x <= 29000){age<- c(age, "MIS2")}
      else if(x > 29000 & x <= 57000){age<- c(age, "MIS3")}
      else if(x > 57000 & x <= 74000){age<- c(age, "MIS4")}
      else if(x > 74000){age<- c(age, "MIS5")}
      #else if(x > 71000 & x<= 84740){age<- c(age, "MIS5a")}
      #else if(x > 84740 & x<= 92840){age<- c(age, "MIS5b")}
      #else if(x > 92840 & x<= 105920){age<- c(age, "MIS5c")}
   }
   return(age)
}


plot(foss.time,pred.P$fit[, 2], type ="l",xlab="a BP",ylab="Tann [°C]", main= "Reconstructed Tann [°C] and saturation water pressure [hPA]")
par(new=TRUE)
plot(rownames(foss.clim),August_Roche_Magnus_formula(pred$fit[, 2]), type ="l", col="blue", axes=FALSE, xlab="",ylab="")
axis(4, col.axis = "blue", col = "blue")
mtext("Water pressure [hPa]", side = 4,  col = "blue",    line = 2)



foss.clim_with_ages <- foss.clim
foss.clim_with_ages$ages <- assign_MIS(as.numeric(rownames(foss.clim)))
foss.clim_with_ages$years_ago <- as.numeric(rownames(foss.clim))
library(ggplot2)

quartz()
ggplot(foss.clim_with_ages, aes(x=Tann,y=Pann, colour=ages))+geom_point()+ggtitle("Reconstructed Tann and Pann relations with MIS ages")


