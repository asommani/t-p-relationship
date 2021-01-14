### Analyzing first reconstructions
### Monticchio : 40.931N 15.605E
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'

load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))

library(rioja)

plot_components <- function(Prediction,x, title="Precipitation MNT, all site in range, all taxa", ylab ='Reconstructed precipitation [mm]'){
  require(scales)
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

##################### Do initial recons
# # Training model with all sites in range and all pollen
# modT <- rioja::crossval(WAPLS(sqrt(EMPD_prc), EMPD_climate_meta$t_ann), nboot = 100)
# modP <- rioja::crossval(WAPLS(sqrt(EMPD_prc), EMPD_climate_meta$p_ann), nboot = 100)
# modTjja <- rioja::crossval(WAPLS(sqrt(EMPD_prc), EMPD_climate_meta$t_jja), nboot = 100)
# predT <- predict(modT, MNT_prc)
# predP <- predict(modP, MNT_prc)
# predTjja <- predict(modTjja , MNT_prc)
# ##### selected 
# EMPD_climate_meta_selected  <- EMPD_climate_meta[as.vector(EMPD_selected_subsets$selected_for_MNT),]
# EMPD_climate_meta_selected <- droplevels(EMPD_climate_meta_selected)
# EMPD_prc_selected <- EMPD_prc[as.vector(EMPD_selected_subsets$selected_for_MNT),]
# EMPD_prc_selected <- EMPD_prc_selected[,which(colSums(EMPD_prc_selected) != 0)]
# EMPD_prc_selected <- droplevels(EMPD_prc_selected)
# # Training model with selected sites and all pollen
# selT <- rioja::crossval(WAPLS(sqrt(EMPD_prc_selected), EMPD_climate_meta_selected$t_ann), nboot = 100)
# selP <- rioja::crossval(WAPLS(sqrt(EMPD_prc_selected), EMPD_climate_meta_selected$p_ann), nboot = 100)
# selTjja <- rioja::crossval(WAPLS(sqrt(EMPD_prc_selected), EMPD_climate_meta_selected$t_jja), nboot = 100)
# predselT <- predict(selT, MNT_prc)
# predselP <- predict(selP, MNT_prc)
# predselTjja <- predict(selTjja , MNT_prc)
# save(modP,modT,modTjja, predP,predT,predTjja,selT,selP,selTjja,predselT,predselP,predselTjja, file = paste0(basedrive,'/sirius/temp/MNTrecons.Rdata'))
load(paste0(basedrive,'/sirius/temp/MNTrecons.Rdata'))
#######################
########## Save plots
##################
x = as.numeric(rownames(MNT_prc))*0.001

pdf(paste0(basedrive,"/sirius/temp/plots/recT_MNT_allsite_alltax_with_screeplot.pdf"),width = 10, height  = 5.2) 
plot_components(predT,x,title="Tann MNT, all sites in range, all taxa",ylab= 'Temperature [C]')
screeplot(modT)

dev.off()
pdf(paste0(basedrive,"/sirius/temp/plots/recT_MNT_selectedsite_alltax_with_screeplot.pdf"),width = 10, height  = 5.2) 
plot_components(predselT,x,title="Tann MNT, selected sited, all taxa",ylab= 'Temperature [C]')
screeplot(selT)
dev.off()
pdf(paste0(basedrive,"/sirius/temp/plots/recP_MNT_allsite_alltax_with_screeplot.pdf"),width = 10, height  = 5.2) 
plot_components(predP,x)
screeplot(modP)
dev.off()
pdf(paste0(basedrive,"/sirius/temp/plots/recP_MNT_selectedsite_alltax_with_screeplot.pdf"),width = 10, height  = 5.2) 
plot_components(predselP,x,title="Precipitation MNT, selected sites, all taxa")
screeplot(selP)
dev.off()
pdf(paste0(basedrive,"/sirius/temp/plots/recTjja_MNT_allsite_alltax_with_screeplot.pdf"),width = 10, height  = 5.2) 
plot_components(predTjja,x,title="Tjja MNT, all sites in range, all taxa",ylab= 'Temperature [C]')
screeplot(modTjja)
dev.off()
pdf(paste0(basedrive,"/sirius/temp/plots/recTjja_MNT_selectedsite_alltax_with_screeplot.pdf"),width = 10, height  = 5.2) 
plot_components(predselTjja,x,title="Tjja MNT, selected sited, all taxa",ylab= 'Temperature [C]')
screeplot(selTjja)
dev.off()
###################################

plot_components(predP,x)
plot_components(predselP,x,title="Precipitation MNT, selected sites, all taxa")
plot_components(predT,x,title="Tann MNT, all sites in range, all taxa",ylab= 'Temperature [C]')
plot_components(predselT,x,title="Tann MNT, selected sited, all taxa",ylab= 'Temperature [C]')
plot_components(predTjja,x,title="Tjja MNT, all sites in range, all taxa",ylab= 'Temperature [C]')
plot_components(predselTjja,x,title="Tjja MNT, selected sited, all taxa",ylab= 'Temperature [C]')

screeplot(modP)
screeplot(selP)
screeplot(modT)
screeplot(selT)
screeplot(modTjja)
screeplot(selTjja)
