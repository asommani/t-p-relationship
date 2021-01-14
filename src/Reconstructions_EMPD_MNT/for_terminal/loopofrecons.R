#### Automathic reconstruct MNT relevant climvars
## using the terminal comand
##  R CMD BATCH --no-restore --no-save scripname.R &

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.

# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"

# Define_functions
Do_WAPLS_recs <-function(poll_sub,clim_sub, saving_name, basedrive, linear_rec = TRUE,
                         variables_to_model = c("Tann", "Tdjf", "Tmam", "Tjja", "Tson", "MTWA" ,"MTCO","Pann" ,"Pdjf", "Pmam", "Pjja", "Pson"),
                         logP = TRUE, logvar_to_model = c("Pann" ,"Pdjf", "Pmam", "Pjja", "Pson")
                         ){
   require(rioja)
   
   poll_sub <- poll_sub[,which(colSums(poll_sub)!=0)]
   
   print(paste0(saving_name,', ',dim(clim_sub)[1],' sites'))
   
   names_models = c()
   index = 0
   modelsWAPLS <- list()
   
   if (linear_rec){
   for (i in c(1:length(variables_to_model))){
      print(paste0('WAPLS ',variables_to_model[i]))
      modelsWAPLS[[i]] <- rioja::crossval(WAPLS(sqrt(poll_sub), clim_sub[,variables_to_model[i]]), nboot = 100)
   }
   names_models = c(variables_to_model)
   index = length(variables_to_model)
   }
   
   if (logP){
   # Restrict climate meta for log reconstruction of P
   prec_sub <- clim_sub[,logvar_to_model]
   prec_sub[prec_sub==0] <- 1
   ## Log values!
   prec_sub <- log(prec_sub)
   
      if (length(logvar_to_model) == 1){
         print(paste0('WAPLS log', logvar_to_model))
         modelsWAPLS[[(index + 1)]] <- rioja::crossval(WAPLS(sqrt(poll_sub), prec_sub), nboot = 100)
      } else {
         for (i in c(1:length(logvar_to_model))){
            print(paste0('WAPLS log',logvar_to_model[i]))
            modelsWAPLS[[(index + i)]] <- rioja::crossval(WAPLS(sqrt(poll_sub), prec_sub[,logvar_to_model[i]]), nboot = 100)
         }
      }
   names_models = c(names_models, paste0('log',logvar_to_model))
   }

   names(modelsWAPLS) <- names_models
   
   save(modelsWAPLS, file=paste0(basedrive,'/sirius/temp/',saving_name,'.Rdata'))
}


### Loading data

load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))
EMPD_prc <- EMPD_prc[,c(1:200)] #the other taxa doesn't really matter!

clim_sub <- (EMPD_climate_meta[EMPD_selected_subsets$maskmediterraneo,])
poll_sub <- EMPD_prc[EMPD_selected_subsets$maskmediterraneo,]
Do_WAPLS_recs(poll_sub,clim_sub, basedrive = basedrive,saving_name = 'MNT_Mediterranean_restricted')


clim_sub <- (EMPD_climate_meta[EMPD_selected_subsets$bettermask,])
poll_sub <- EMPD_prc[EMPD_selected_subsets$bettermask,]
Do_WAPLS_recs(poll_sub,clim_sub, basedrive = basedrive,saving_name = 'MNT_Bettermask_restricted')

clim_sub <- (EMPD_climate_meta[EMPD_selected_subsets$maskdist1500,])
poll_sub <- EMPD_prc[EMPD_selected_subsets$maskdist1500,]
Do_WAPLS_recs(poll_sub,clim_sub, basedrive = basedrive,saving_name = 'MNT_Within1500km_restricted')


clim_sub <- (EMPD_climate_meta[EMPD_selected_subsets$maskdist2000,])
poll_sub <- EMPD_prc[EMPD_selected_subsets$maskdist2000,]
Do_WAPLS_recs(poll_sub,clim_sub, basedrive = basedrive,saving_name = 'MNT_Within2000km_restricted')

clim_sub <- EMPD_climate_meta[EMPD_selected_subsets$distances_to_MNT <= 2500000,]
poll_sub <- EMPD_prc[EMPD_selected_subsets$distances_to_MNT <= 2500000,]
Do_WAPLS_recs(poll_sub,clim_sub, basedrive = basedrive,saving_name = 'MNT_Within2500km_restricted')


clim_sub <- EMPD_climate_meta[EMPD_selected_subsets$distances_to_MNT <= 3000000,]
poll_sub <- EMPD_prc[EMPD_selected_subsets$distances_to_MNT <= 3000000,]
Do_WAPLS_recs(poll_sub,clim_sub, basedrive = basedrive,saving_name = 'MNT_Within3000km_restricted')


clim_sub <- EMPD_climate_meta[EMPD_climate_meta$Latitude >= 45 ,]
poll_sub <- EMPD_prc[EMPD_climate_meta$Latitude >= 45,]
Do_WAPLS_recs(poll_sub,clim_sub, basedrive = basedrive,saving_name = 'MNT_above_45lat')

