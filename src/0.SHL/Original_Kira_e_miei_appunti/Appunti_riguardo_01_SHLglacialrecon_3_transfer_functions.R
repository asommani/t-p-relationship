##### Copia ed incolla della sezione #3 Characterizing & testing transfer functions 
##### che è completamente commentata nello script di Kira "01-Sihailongwan-Glacial-Recon.R"
##### apparently, questa sezione commentata riappare alla fine dello script.


library(rioja)
mod <- rioja::crossval(WAPLS(sqrt(mod.poll), mod.clim[["Mtwa"]]), nboot = 100)

###%===#inspecting how it works with 2 climate variables:
##%prova <- cbind(mod.clim[["Tann"]],mod.clim[["Mtwa"]])
##%wapls2_clim_var <- WAPLS(sqrt(mod.poll), prova) 
##% is accept 2 vectors give as einviromental variables, but considers only the first one
##% one can check it looking at the x element returned.

# leave-one-out-crossvalidation - important for WAPLS
#quartz()
screeplot(mod)
##% % change RMSE given by 100*((performance(mod)$crossval[c(2:5),1]/performance(mod)$crossval[c(1:4),1])-1)
# which number of analogues gives a good rmse (in modern climate space) and for
# either weighted mean (with dissimilarity) or averaging (uniform)
rioja::performance(mod)
# diagnostics -> RMSE (variable space of climate variable, for modern analog no
# 1-N)/R2 (0-1),Skill (percentages!)

##
modP <- rioja::crossval(WAPLS(sqrt(mod.poll), mod.clim$Pann), nboot = 100)  #
# leave-one-out-crossvalidation - important for WAPLS
screeplot(modP)
rioja::performance(modP)

quartz()
# plot(mod, k=5, wMean=TRUE) # modeled via MAT vs. predicted variable
plot(
  mod,
  npls = 3,
  xval = TRUE,
  xlab = "true",
  ylab = "est",
  resid = TRUE, main = "residuals of true vs. est. (modern) -- underestimates high/overestimates low"
)
# residuals of true vs. est. (modern) -- underestimates high/overestimates low
dev.off()

###
pred.P <- predict(modP, foss.poll[,relevTaxa])
pred <- predict(mod, foss.poll[,relevTaxa])
names(pred)
quartz()

par(mar = c(4, 4, 2, 4)) #mar gives the margine sizes!
plot(foss.time, pred$fit[, 2], type = "l",ylab="",xlab="", main="Reconstructed Mtwa and Pann", font.main = 2)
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
mtext("Mtwa [°C]",side=2,col="black",line=2)
mtext("Years ago",side=1,col="black",line=2)
#mtext("Reconstructed Mtwa and Pann",side=3,col="black",line=2)
dev.off()

#### Why there is such a difference in trent between the holocene and the glacial period?
### mathematical reason: Mtwa and Pann aren't linearly related.


predicted.temp <- pred$fit[, 2]
predicted.precip <- pred.P$fit[, 2]
#
foss.clim <- cbind(pred$fit[, 2], pred.P$fit[, 2])
colnames(foss.clim) <- c("Mtwa", "Pann")
rownames(foss.clim) <- foss.time

foss.clim <- as.data.frame(foss.clim)

###checking Clausius–Clapeyron relation
#saturation vapor pressure e_s(T); pressure in hPa and temperature in °C.
August_Roche_Magnus_formula <- function(Temp){6.1094*exp(17.625*Temp/(Temp+243.04))}
par(mar=c(4,4,4,4))
plot(rownames(foss.clim),foss.clim$Mtwa, type ="l",xlab="years ago",ylab="Mtwa [°C]", main= "Reconstructed Mtwa [°C] and saturation water pressure [hPA]")
par(new=TRUE)
plot(rownames(foss.clim),August_Roche_Magnus_formula(foss.clim$Mtwa), type ="l", col="blue", axes=FALSE, xlab="",ylab="")
axis(4, col.axis = "blue", col = "blue")
mtext("Water pressure [hPa]", side = 4,  col = "blue",    line = 2)

#plotting Mtwa and Pann for see a possible relationship...
plot(foss.clim$Mtwa, foss.clim$Pann) #looks very cahotic

#restricting in holocene:
sum(as.numeric(rownames(foss.clim)) < 11500) #first 190 elements in Holocene
Holo <- c(1:190)
plot(foss.clim$Mtwa[Holo], foss.clim$Pann[Holo])
plot(foss.clim$Mtwa[-Holo], foss.clim$Pann[-Holo])

foss.clim_with_ages <- foss.clim
foss.clim_with_ages$ages <- assign_MIS(as.numeric(rownames(foss.clim)))
foss.clim_with_ages$years_ago <- as.numeric(rownames(foss.clim))
library(ggplot2)

ggplot(foss.clim_with_ages, aes(x=Mtwa,y=Pann, colour=ages))+geom_point()+ggtitle("Reconstructed Mtwa and Pann relations with MIS ages")
ggplot(foss.clim_with_ages, aes(x=Mtwa,y=Pann, colour=years_ago))+geom_point()+ggtitle("Reconstructed Mtwa and Pann relations years gradient")+  scale_color_gradient(low="blue", high="red")  #scale_color_gradientn(colours = rainbow(10))


