basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'

load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))

library(rioja)

# Training model with all sites in range and all pollen
modT <- rioja::crossval(WAPLS(sqrt(EMPD_prc), EMPD_climate_meta$t_ann), nboot = 100)
modP <- rioja::crossval(WAPLS(sqrt(EMPD_prc), EMPD_climate_meta$p_ann), nboot = 100)
modTjja <- rioja::crossval(WAPLS(sqrt(EMPD_prc), EMPD_climate_meta$t_jja), nboot = 100)

predT <- predict(modT, MNT_prc)
predP <- predict(modP, MNT_prc)
predTjja <- predict(modTjja , MNT_prc)



##### selected 
EMPD_climate_meta_selected  <- EMPD_climate_meta[as.vector(EMPD_selected_subsets$selected_for_MNT),]
EMPD_climate_meta_selected <- droplevels(EMPD_climate_meta_selected)
EMPD_prc_selected <- EMPD_prc[as.vector(EMPD_selected_subsets$selected_for_MNT),]
EMPD_prc_selected <- EMPD_prc_selected[,which(colSums(EMPD_prc_selected) != 0)]
EMPD_prc_selected <- droplevels(EMPD_prc_selected)

# Training model with selected sites and all pollen
selT <- rioja::crossval(WAPLS(sqrt(EMPD_prc_selected), EMPD_climate_meta_selected$t_ann), nboot = 100)
selP <- rioja::crossval(WAPLS(sqrt(EMPD_prc_selected), EMPD_climate_meta_selected$p_ann), nboot = 100)
selTjja <- rioja::crossval(WAPLS(sqrt(EMPD_prc_selected), EMPD_climate_meta_selected$t_jja), nboot = 100)


predselT <- predict(selT, MNT_prc)
predselP <- predict(selP, MNT_prc)
predselTjja <- predict(selTjja , MNT_prc)



screeplot(selT)

save(modP,modT,modTjja, predP,predT,predTjja,selT,selP,selTjja,predselT,predselP,predselTjja, file = paste0(basedrive,'/sirius/temp/MNTrecons.Rdata'))





#######################


par(mar = c(4, 4, 2, 4)) #mar gives the margine sizes!
plot(rownames(MNT_prc), predT$fit[, 2], type = "l",ylab="",xlab="", main="Reconstructed Tann and Pann", font.main = 2)
par(new = TRUE) #add another plot
plot(rownames(MNT_prc),predP$fit[,2],'l', col='red',ylab='',xlab='',axes=FALSE)
axis(4, col.axis = "red", col = "red")
mtext("Precip [mm]",  side = 4, col = "red",  line = 2)
mtext("Tann [°C]",side=2,col="black",line=2)
mtext("Years ago",side=1,col="black",line=2)
par(new=FALSE)


library(scales)

plot(rownames(MNT_prc),predP$fit[,1],'l', col='black', ylim = c(-40, 1840))
lines(rownames(MNT_prc),predP$fit[,2],'l', col=alpha('chocolate4',0.5))
lines(rownames(MNT_prc),predP$fit[,3],'l', col=alpha('blue',0.5))
lines(rownames(MNT_prc),predP$fit[,4],'l', col=alpha('red',0.5))
lines(rownames(MNT_prc),predP$fit[,5],'l', col=alpha('yellow',0.5))

x = as.numeric(rownames(MNT_prc))*0.001

pdf(paste0(basedrive,"/sirius/temp/plots/recT_MNT_allsite_alltax_with_screeplot.pdf"),width = 9, height  = 5.2) 
#pdf(paste0(basedrive,"/sirius/temp/plots/recT_MNT_allsite_alltax.pdf"),width = 9, height  = 5.2) 
plot(x,predT$fit[,1],'l', col='black',
     ylim = c(-10, 20), xlim= c(10,100),
     main = "Temperature MNT, all site in range, all taxa",
     xaxt='n', xlab = 'ka',ylab='Reconstructed temperature [C]')
axis(1, at=c(10,20,30,40,50,60,70,80,90,100))
lines(x,predT$fit[,2],'l', col=alpha('chocolate4',0.5))
lines(x,predT$fit[,3],'l', col=alpha('blue',0.5))
lines(x,predT$fit[,4],'l', col=alpha('red',0.5))
lines(x,predT$fit[,5],'l', col=alpha('yellow',0.5))
abline(h = range(predT$fit[,1]), col = alpha('black',0.8))
abline(h = range(predT$fit[,2]), col = alpha('chocolate4',0.5))
abline(h = range(predT$fit[,3]), col = alpha('blue',0.5))
abline(h = range(predT$fit[,4]), col = alpha('red',0.5))
abline(h = range(predT$fit[,5]), col = alpha('yellow',0.5))
legend('bottomright', legend=c("1st comp",'2nd comp','3rd comp','4th comp','5th comp'),
       col=c("black",'chocolate4', "blue",'red','yellow'), lty=1, cex=0.8)
#dev.off()
screeplot(modT)
dev.off()

pdf(paste0(basedrive,"/sirius/temp/plots/recPrec_MNT_allsite_alltax.pdf"),width = 9, height  = 5.2) 
#pdf(paste0(basedrive,"/sirius/temp/plots/recPrec_MNT_allsite_alltax_with_screeplot.pdf"),width = 9, height  = 5.2) 
plot(x,predP$fit[,1],'l', col='black',
     ylim =c(-40, 1840), xlim= c(10,100),
     main = "Precipitation MNT, all site in range, all taxa",
     xaxt='n', xlab = 'ka',ylab='Reconstructed precipitation [mm]')
axis(1, at=c(10,20,30,40,50,60,70,80,90,100))
lines(x,predP$fit[,2],'l', col=alpha('chocolate4',0.5))
lines(x,predP$fit[,3],'l', col=alpha('blue',0.5))
lines(x,predP$fit[,4],'l', col=alpha('red',0.5))
lines(x,predP$fit[,5],'l', col=alpha('yellow',0.5))
abline(h = range(predP$fit[,1]), col = alpha('black',0.8))
abline(h = range(predP$fit[,2]), col = alpha('chocolate4',0.5))
abline(h = range(predP$fit[,3]), col = alpha('blue',0.5))
abline(h = range(predP$fit[,4]), col = alpha('red',0.5))
abline(h = range(predP$fit[,5]), col = alpha('yellow',0.5))
legend('bottomright', legend=c("1st comp",'2nd comp','3rd comp','4th comp','5th comp'),
       col=c("black",'chocolate4', "blue",'red','yellow'), lty=1, cex=0.8)
dev.off()
screeplot(modP)
#dev.off()



plot_components <- function(Prediction,x, title="Precipitation MNT, all site in range, all taxa", ylab ='Reconstructed precipitation [mm]'){
  plot(x,Prediction$fit[,1],'l', col='black',
       ylim =c(min(apply(Prediction$fit,2,range))-1,max(apply(Prediction$fit,2,range))+1),
       xlim= c(10,100),
       main = title,
       xaxt='n', xlab = 'ka',ylab=ylab)
  axis(1, at=c(10,20,30,40,50,60,70,80,90,100))
  lines(x,Prediction$fit[,2],'l', col=alpha('chocolate4',0.5))
  lines(x,Prediction$fit[,3],'l', col=alpha('blue',0.5))
  lines(x,Prediction$fit[,4],'l', col=alpha('red',0.5))
  lines(x,Prediction$fit[,5],'l', col=alpha('yellow',0.5))
  abline(h = range(Prediction$fit[,1]), col = alpha('black',0.8))
  abline(h = range(Prediction$fit[,2]), col = alpha('chocolate4',0.5))
  abline(h = range(Prediction$fit[,3]), col = alpha('blue',0.5))
  abline(h = range(Prediction$fit[,4]), col = alpha('red',0.5))
  abline(h = range(Prediction$fit[,5]), col = alpha('yellow',0.5))
  legend('bottomright', legend=c("1st comp",'2nd comp','3rd comp','4th comp','5th comp'),
         col=c("black",'chocolate4', "blue",'red','yellow'), lty=1, cex=0.8)
  return()
}

plot_components(predselP,x, title= "Precipitation MNT, selected sites, all taxa" )
plot_components(predP,x, title= "Precipitation MNT, all sites, all taxa" )


screeplot(modP) #mod has less RMSE than sel
screeplot(selP)

screeplot(modT) #However for temperature selT has less RMSE
screeplot(selT)

for (i in c(1:5)){print(range(predP$fit[,i]))}
for (i in c(1:5)){print(range(predP$fit[,i]))}


#####################
### Do the plots of errors
#Pollen <- EMPD_prc
#Climate <- EMPD_climate_meta

### ordering per occurrences
do_model_increasing_variables <- function(Pollen,Climate,climvar = 't_ann'){
  listofresiduals <- list()
  listofresiduals[[1]] <- 'not avaliable'
  for (n in c(2:length(Pollen))){
    pollsub <- Pollen[,c(1:n)]
    index <- which(rowSums(pollsub) != 0)
    climsub <- Climate[rownames(Pollen)[index],]
    pollsub <- pollsub[index,]
    print(n)
    model<- rioja::crossval(WAPLS(sqrt(pollsub), climsub[,climvar]), nboot = 100)
    listofresiduals[[n]] <- model$residuals.cv
  }
  return(listofresiduals)
}

## giving the Pollen ordered as abbundances
listres_sortedvariables <- do_model_increasing_variables(EMPD_prc[,sort(colSums(EMPD_prc), index.return = TRUE, decreasing = TRUE)$ix],EMPD_climate_meta)

save(listres_sortedvariables, file=paste0(basedrive, '/sirius/temp/listres_sortedvariables.Rdata'))

first_comp <- rep(NA,length(listres_sortedvariables)) #from N=2
second_comp <- rep(NA,length(listres_sortedvariables)) #from N=3
third_comp <- rep(NA,length(listres_sortedvariables)) #from N=4
fourth_comp <- rep(NA,length(listres_sortedvariables)) #from N=5
fifth_comp <- rep(NA,length(listres_sortedvariables)) #from N=6


for (i in c(2:length(listres_sortedvariables))){
  first_comp[i] <- sqrt(mean((listres_sortedvariables[[i]][,1])**2))
  if (i > 2){  second_comp[i] <- sqrt(mean((listres_sortedvariables[[i]][,2])**2))}
  if (i >3){ third_comp[i] <-  sqrt(mean((listres_sortedvariables[[i]][,3])**2))}
  if (i >4){ fourth_comp[i] <- sqrt(mean((listres_sortedvariables[[i]][,4])**2))}
  if (i > 5){fifth_comp[i] <- sqrt(mean((listres_sortedvariables[[i]][,5])**2))}
}

RMSE <- data.frame(first_comp = first_comp,second_comp=second_comp, third_comp=third_comp, fourth_comp=fourth_comp, fifth_comp=fifth_comp)

pdf(paste0(basedrive,"/sirius/temp/plots/RMSEscalingperN.pdf"),width = 9, height  = 7) 
plot(c(1:313), RMSE$first_comp, 'l', ylim = c(2,5.5), main = 'RMSE scaling ~ no. of componend sorted decreasing per abbundances', xlab='N taxa', ylab='xval RMSE')
lines(c(1:313), RMSE$second_comp,'l', col='chocolate4')
lines(c(1:313), RMSE$third_comp,'l', col='blue')
lines(c(1:313), RMSE$fourth_comp,'l', col='red')
lines(c(1:313), RMSE$fifth_comp,'l', col='yellow')
legend('topright', legend=c("1st comp",'2nd comp','3rd comp','4th comp','5th comp'),
       col=c("black",'chocolate4', "blue",'red','yellow'), lty=1, cex=1)
dev.off()
save(RMSE, file=paste0(basedrive,"/sirius/temp/plots/RMSEscalingperN.Rdata"))

###################### I want to do the same but with random selection of variables
Pollen <- EMPD_prc
Climate <- EMPD_climate_meta

random_sort_taxa_mean_RMSE <- function(Pollen,Climate,climvar = 't_ann'){
  
  RMSEs_df <- matrix(nrow = 5,ncol=(length(Pollen)-5))
  rownames(RMSEs_df) <- c('1st','2nd','3rd','4th','5th')
  colnames(RMSEs_df) <- c(6:length(Pollen))
  
    for (size in c(10:length(Pollen))){
      print(size)
      RMSEsize <- matrix(nrow = 5, ncol=10)
      for (repet in c(1:10)){
        pollsub <- Pollen[,sample.int(length(Pollen),size=size)]
        index <- which(rowSums(pollsub) != 0)
        climsub <- Climate[rownames(Pollen)[index],]
        pollsub <- pollsub[index,]
        model<- rioja::crossval(WAPLS(sqrt(pollsub), climsub[,climvar]), nboot = 100)
        rmse <- sqrt(colMeans(model$residuals.cv**2))
        RMSEsize[,repet] <- rmse
      }
    RMSEs_df[,as.character(size)]<- rowMeans(RMSEsize, na.rm = TRUE)
    }
  return(RMSEs_df)
}
#!!!
rmses_random <- random_sort_taxa_mean_RMSE(EMPD_prc_original,EMPD_climate_meta)

save(rmses_random,file = paste0(basedrive, '/sirius/temp/random_RMSE.Rdata'))

cols <- c('black','chocolate4','blue','red','yellow')

pdf(paste0(basedrive,"/sirius/temp/plots/RMSErandomN.pdf"),width = 9, height  = 7) 
plot(c(6:313),rmses_random[1,c(1:308)],'l', ylim = c(2,4.8),
     main= 'xval RMSE ~ random N taxa', xlim = c(20,313),
     xlab = 'N taxa', ylab = 'xval RMSE')
for (i in c(2:5)){
  lines(c(6:313),rmses_random[i,c(1:308)],'l',col=cols[i])
}
legend('bottomleft', legend=c("1st comp",'2nd comp','3rd comp','4th comp','5th comp'),
       col=c("black",'chocolate4', "blue",'red','yellow'), lty=1, cex=1)
dev.off()

##############
############# do reconstructions of all climate variables:
# !!!!!!!
#EMPD_prc_original <- EMPD_prc
# EMPD_prc<- EMPD_prc_original[,c(1:200)] #taking subset for being faster, the error is the same more or less!
# #Do reconstruction of all the interesting climate variable for comparison
# variables_to_model <- colnames(EMPD_climate_meta)[2:35]
# reconstructions <- list()
# for (i in c(1:length(variables_to_model))){
#   print(variables_to_model[i])
#   reconstructions[[i]] <- rioja::crossval(WAPLS(sqrt(EMPD_prc), EMPD_climate_meta[,variables_to_model[i]]), nboot = 100)
# }
# View(reconstructions)
# names(reconstructions) <- variables_to_model
# save(reconstructions, file=paste0(basedrive,'/sirius/temp/fullclimvariables_reconstrucions_all_sites_first200taxa.Rdata'))
load(paste0(basedrive,'/sirius/temp/fullclimvariables_reconstrucions_all_sites_first200taxa.Rdata'))
