### Scrip for doing models of Precipitation reconstruction in logarithmic scale to dumbledore as R script
## using the terminal comand
##  R CMD BATCH --no-restore --no-save scripname.R &

# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"

# Loading data
load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))

# Loadin Library
library(rioja)

# Adding epsilon to zero precipitaion values
EMPD_prec <- EMPD_climate_meta[,c(19:35)]
EMPD_prec[EMPD_prec==0] <- 1
## Log values!
EMPD_prec <- log(EMPD_prec)

variables_to_model <- colnames(EMPD_climate_meta)[c(19:35)]
models <- list()

for (i in c(1:length(variables_to_model))){
  models[[i]] <- rioja::crossval(WAPLS(sqrt(EMPD_prc[,c(1:200)]), EMPD_prec[,variables_to_model[i]]), nboot = 100)
}
names(models) <- variables_to_model
save(models, file=paste0(basedrive,'/sirius/temp/logP_models_EMPD.Rdata'))

#predicted_paug <- predict(models[[8]], MNT_prc)
#predicted_paug$log <- predicted_paug$fit
#predicted_paug$fit <- exp(predicted_paug$log)
#plot(rownames(MNT_prc),predicted_paug$fit[,2],'l',xlim = c(100000,0))