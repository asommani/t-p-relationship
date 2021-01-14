### Error Evaluations script (part copied from start2monticchio)


basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'

library(rioja)


load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))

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
