## Semi-auto-script for reconstructions

# Basedrvie 
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
options(scipen = 999)

library(scales)
library(rioja)
library(latex2exp)
library(nest)
library(corrplot)
################

load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))
load(paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_modernclimate.Rdata'))
load(paste0(basedrive, "/sirius/datasets/Events/EVENTS.RData"))

source(file=paste0(basedrive,'/sirius/scr/functions/plot_mont_rec_components.R'))
source(file=paste0(basedrive,'/sirius/scr/functions/prediction_of_models_and_anlysis.R'))


### Choise of subset:
name <- 'MNT_Within3000km_restricted'
clim_meta <- EMPD_climate_meta[EMPD_selected_subsets$distances_to_MNT <=3000000,]

name = 'MNT_Within2500km_restricted'
clim_meta <- EMPD_climate_meta[EMPD_selected_subsets$distances_to_MNT <=2500000,]

name = 'MNT_Within2000km_restricted'
clim_meta <- EMPD_climate_meta[EMPD_selected_subsets$distances_to_MNT <=2000000,]

name = 'MNT_Within1500km_restricted'
clim_meta <- EMPD_climate_meta[EMPD_selected_subsets$distances_to_MNT <=1500000,]

name = 'MNT_Bettermask_restricted'
clim_meta <- EMPD_climate_meta[EMPD_selected_subsets$bettermask,]

name = 'MNT_Mediterranean_restricted'
clim_meta <- EMPD_climate_meta[EMPD_selected_subsets$maskmediterraneo,]

name = 'MNT_above_45lat'
clim_meta <- EMPD_climate_meta[EMPD_climate_meta$Latitude>45,]

name = 'MNT_all_sites'
clim_meta <- EMPD_climate_meta
#####################

plotsave <- TRUE
## WAPLS models to analyze 
load(paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/saved_WAPLS_models/',name,'.Rdata'))
#load(paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/saved_WAPLS_models/without_Alnus/',name,'.Rdata'))

####
# More or less automathic for EMPD
fp <- MNT_prc
ft <- as.numeric(rownames(MNT_prc))
empdname <- paste0('EMPD',substr(name,4,nchar(name)))
xlim <- c(100000,10000)
reltax <- colSums(MNT_prc) > length(rownames(MNT_prc))*0.08

print(paste0('Relevant taxa no.',sum(reltax)))

plotsdir <- paste0(basedrive,"/sirius/temp/",name)

if (!file.exists(plotsdir)){
  dir.create(file.path(plotsdir))
} 

###########
predictions <- predict_Rioja_models_as_list_and_array(modelsWAPLS,fp[,reltax])
array_components <- predictions$array_components
reconstructions <- predictions$reconstructions

Ttests <- Ttests_loops_ans_skill_table(modelsWAPLS)
tests_list <- Ttests$tests_list
table_of_skills <- Ttests$table_of_skills
rm(Ttests)
View(table_of_skills) # logP has a better prediction power! #BUT when kept under the logarithm


################################

##### Plots

# P and T difference between season and year
Pdifferences_seasons_year(array_components,name = name,plotsave = plotsave,
                          compare_log = TRUE,xlim = xlim, until.comp = 3,plotsdir = plotsdir)
Tcomparison_seasons_year(array_components,name = name,plotsave = plosave, xlim=xlim, until.comp = 3,plotsdir = plotsdir)

## Timeseries of reconstructions
######
 nrighe = 3
 ncolonne = 6
if (plotsave){pdf(paste0(plotsdir,"/recons_ts",name,".pdf"),width = 7*ncolonne, height  = 3*nrighe)
  par(mfrow = c(nrighe,ncolonne))}

for (i in c("Tann","Tdjf","Tmam","Tjja","Tson","MTWA","Pann","Pdjf" ,"Pmam","Pjja","Pson","MTCO",
                "logPann","logPdjf","logPmam","logPjja","logPson")){
  tests <- tests_list[[i]]
  string <- paste('             1st, 2nd, 3rd, 4th, 5th \n','RMSEP   ',
  paste(round(tests[,'RMSE'],2),collapse =' '),'\nSkill',paste(round(tests[,'Skill'],0),collapse =' '),'\n p', paste(tests[,'p'],collapse =' '))

  #print((tests[,c('RMSE','Skill','p')]))
  clim_var <- i
  plot_components(reconstructions[[i]],type=clim_var,title = NULL, add_mod_clim = TRUE,until.comp = 3)
    title(main=string, cex.main =0.6 )
  
  if (substr(i,1,3)=='log'){
    string2 <- 'True transfomed values    \n        1st,   2nd,   3rd,   4th,   5th \n  RMSEP  '
    for (comp in c(1:5)){ 
      rmsep <- format(round(return_true_rmsep(i, modelsWAPLS, comp=comp),1),nsmall = 1)
      string2 <- paste0(string2,' ',rmsep)
    }
    string2 <- paste0(string2,'\n Skill    ')
    for (comp in c(1:5)){ 
      skill <- format(100*round(return_true_R2(i, modelsWAPLS, comp=comp),2),nsmall = 0)
      string2 <- paste0(string2,skill,'  ')
    }
  title(main=string2, cex.main =0.6, adj=1 )
  }

  title(main = clim_var, cex.main = 1, adj=0)
}
if (plotsave){dev.off()}
######
 
 
## Kira suggestion: Do qqplot for analyzing the log-transtormation
# Exploring qqplot:
# qqplot(x= array_components[,"Pmam",1],y=array_components[,"logPmam",1])
# abline(0,1)
# 
# ## qqplot function, is the same as doing: 
# plot(sort(array_components[,"Pmam",1]),sort(array_components[,"logPmam",1]))

 ### Qq plot of predicted monticchio Precipitaion linear vs log
#########
# doing one for all the components
Pvars = c("Pann","Pdjf" ,"Pmam","Pjja","Pson")
cols = c('black',"blue",'red','yellow','chocolate4')
alphav = c(1,0.3,0.3,0.3,0.3)
legendlab=c("1st comp",'2nd comp','3rd comp','4th comp','5th comp')

## Plot of reconstructed P in scaterplots and qqplots
if (plotsave){
pdf(paste0(plotsdir,"/qqplots_log_vs_linearPrec_in_reconstruction",name,".pdf"),width = 4*2, height  = 4*5) 
par(mfrow = c(5,2))
}
for (var in Pvars){
plot(sort(array_components[,var,1]),sort(array_components[,paste0('log',var),1]), xlab = var, ylab = paste0('log',var), main = paste0('log',var,' ~ ',var,' qqplot'))
for (i in c(2:5)){
  points(sort(array_components[,var,i]),sort(array_components[,paste0('log',var),i]), col = alpha(cols[i],alphav[i]))
}
abline(0,1,col='gray',lwd=2)
legend('topleft', legend=legendlab,
       col=cols,pch=1, cex=0.7,bg ='white',box.col = alpha('black',0.2))

plot(array_components[,var,1],array_components[,paste0('log',var),1], xlab = var, ylab = paste0('log',var), main = paste0('log',var,' ~ ',var,' scatterplot'))
for (i in c(2:3)){
  points(array_components[,var,i],array_components[,paste0('log',var),i], col = alpha(cols[i],0.5))
}
abline(0,1,col='gray',lwd=2)
legend('topleft', legend=legendlab[1:3],
       col=cols[1:3],pch=1, cex=0.7,bg ='white',box.col = alpha('black',0.2))
}
if (plotsave){dev.off()}
#########



#########################################################
########### EMPD_ restriction caratterization. ######## 
###########################################################
cols = c('white','red',"blue",'purple','deepskyblue','gold') #smooth spline colors
alphav = c(1,0.9,0.9,0.7,0.7)
legendlab=c("Smoothing Spline","1st comp",'2nd comp','3rd comp','4th comp','5th comp')

var= "Tann"
tests_list[["Pann"]][,"R2"]

## scatterplots predicted vs obseved in EMPD of temperatures
###########
if(plotsave){pdf(paste0(plotsdir,"/",empdname,"_predicted-observed_temperatures.pdf"),width = 5*3, height  = 5*3)
par(mfrow = c(3,3))}
for (var in c("Tann","Tdjf","Tmam","Tjja","Tson","MTWA","MTCO")){
y <- modelsWAPLS[[var]]$predicted[,1]
x <- clim_meta[,var]
smoothingSpline = smooth.spline(x, y, spar=1)
plot(x,y, xlab = paste0("EMPD Observed ", var,' (°C)'), ylab = paste0("WAPLS predicted ", var, " (°C)"), main= paste0(var))
for (i in c(5,4,3,2)){
smoothingSpline2 = smooth.spline(clim_meta[,var], modelsWAPLS[[var]]$predicted[,i], spar=1)
lines(smoothingSpline2, col= alpha(cols[i+1],alphav[i]))
}
lines(smoothingSpline, col= 'red')
abline(0,1,col='gray')
legend('bottomright', legend=legendlab,
       col=cols,lty =c(0,1,1,1,1,1), cex=0.7,bg ='white',box.col = alpha('black',0.2))

#rmse_model_error! <- format(round(sqrt(mean((modelsWAPLS[[var]]$x - modelsWAPLS[[var]]$fitted.values[,1])**2))), nsmall = 1)

#rmsep_first <- format(round(sqrt(mean((modelsWAPLS[[var]]$x - modelsWAPLS[[var]]$predicted[,1])**2))), nsmall = 2)
#or the same:
rmsep_first <- format(round(sqrt(mean(modelsWAPLS[[var]]$residuals.cv[,1]**2)),1),nsmall = 1)
r2_first <- format(round(tests_list[[var]][1,"R2"],2),nsmall = 2)
legend("topleft",c(TeX(paste0("$R^2$ = ",r2_first)),paste0("RMSEP = ", rmsep_first,' °C')), bty="n") #first comp

}
if(plotsave){ dev.off()}
#############

## Not sure if the predicted - obseved qq plot has sense: the numers are shuffled withing predicted-observed...
# However plot:
#####
if (plotsave){
pdf(paste0(plotsdir,"/",empdname,"_qqplots_predicted-observed_temperatures.pdf"),width = 5*3, height  = 5*3)
par(mfrow = c(3,3))
}
for (var in c("Tann","Tdjf","Tmam","Tjja","Tson","MTWA","MTCO")){
  y <- sort(modelsWAPLS[[var]]$predicted[,1])
  x <- sort(clim_meta[,var])
  plot(x,y, xlab = paste0("EMPD Observed ", var,' (°C)'), ylab = paste0("WAPLS predicted ", var, " (°C)"), main= paste0('sorted (qqplot) ',var))
  points(sort(clim_meta[,var]), sort(modelsWAPLS[[var]]$predicted[,2]),col=alpha('blue',0.5))
  #lines(smoothingSpline, col= 'red')
  abline(0,1,col='gray')
  legend('topleft', legend=c('1st comp','2nd comp'),
         col=c('black','blue'),pch=16, cex=0.7,bg ='white',box.col = alpha('black',0.2))
}
if (plotsave){dev.off()}
#####

############## Precipitations!

## Scatterplots
#####
Pvars <- c("Pann","Pdjf" ,"Pmam","Pjja","Pson", paste0('log',c("Pann","Pdjf" ,"Pmam","Pjja","Pson")))
cols = c('white','red',"blue",'purple','deepskyblue','gold') #smooth spline colors
alphav = c(1,0.9,0.9,0.7,0.7)
legendlab=c("Smoothing Spline","1st comp",'2nd comp','3rd comp','4th comp','5th comp')
#####

if (plotsave){
pdf(paste0(plotsdir,"/",empdname,"_Precipitation_scatterplots.pdf"),width = 5*2, height  = 5*5)
par(mfcol = c(5,2))}
for (var in Pvars){
if (substr(var,1,3) == 'log'){
  x <- clim_meta[,substr(var,4,7)]
  y <- exp(modelsWAPLS[[var]]$predicted[,1])
} else {x <- clim_meta[,var]
        y <- modelsWAPLS[[var]]$predicted[,1]
        }

smoothingSpline = smooth.spline(x, y, spar=1)
plot(x,y, xlab = paste0("EMPD Observed ", var,' (mm)'), ylab = paste0("WAPLS predicted ", var, " (mm)"), main= paste0(var))
for (i in c(5,4,3,2)){
  if (substr(var,1,3) == 'log'){
    smoothingSpline2 = smooth.spline(x, exp(modelsWAPLS[[var]]$predicted[,i]), spar=1)
    } else {smoothingSpline2 = smooth.spline(x, modelsWAPLS[[var]]$predicted[,i], spar=1)}
  lines(smoothingSpline2, col= alpha(cols[i+1],alphav[i]))
}
lines(smoothingSpline, col= 'red')
abline(0,1,col='gray')
legend('topleft', legend=legendlab,
       col=cols,lty =c(0,1,1,1,1,1), cex=0.7,bg ='white',box.col = alpha('black',0.2))
rmsep <- format(round(return_true_rmsep(i, modelsWAPLS, comp=1),1),nsmall = 1)
r2 <- format(round(return_true_R2(i, modelsWAPLS, comp=1),2),nsmall = 2)
legend("topright",c(TeX(paste0("$R^2$ = ",r2)),paste0("RMSEP = ", rmsep,' mm')), bty="n") #first comp

}
if (plotsave){dev.off()}
### qq plots
#####
if (plotsave){
pdf(paste0(plotsdir,"/",empdname,"qqplots_log_vs_linearPrecip.pdf"),width = 5*3, height  = 5*5) 
par(mfrow = c(5,3))
}
for (var in paste0('log',c("Pann","Pdjf" ,"Pmam","Pjja","Pson"))){
x <- clim_meta[,substr(var,4,7)]
y <- exp(modelsWAPLS[[var]]$predicted[,1])
smoothingSpline = smooth.spline(x, y, spar=1)
var2 <- substr(var,4,7)
summ <- c(summary(clim_meta[,var2]))
y2 <- modelsWAPLS[[var2]]$predicted[,1]
smoothingSpline2 = smooth.spline(x, y2, spar=1)
plot(x,y, xlab = paste0("EMPD Observed ", var2,' (mm)'), ylab = paste0("WAPLS Predicted ", var2 , " (mm)"),pch=1, main= paste0(var,' - ', var2,' obs vs. pred'),ylim=c(min(min(y),min(y2)),max(max(y),max(y2))))
points(x,y2,col=alpha('darkred',0.5),pch=1)
lines(smoothingSpline,col = 'darkblue')
lines(smoothingSpline2,col = 'red')
points(summ[2],summ[2],col="darkolivegreen3", pch= 3,lwd=2,cex =2)
points(summ[5],summ[5],col="darkolivegreen3", pch= 3,lwd=2,cex =2)
abline(0,1,col='gray')
legend('topleft', legend = c('1st and 3rd quartile in modern climate',var,var2), col = c('darkolivegreen3','black','darkred'), pch=c(3,16,16), bty = "n")


plot(sort(x),sort(y),col='blue',xlab = paste0("EMPD Observed ", var2,' (mm)'), ylab = paste0("WAPLS Predicted ", var2 , " (mm)"),main= paste0(empdname, ' qqplots of P prediction'))
points(sort(x),sort(y2))
points(summ[2],summ[2],col="darkolivegreen3", pch= 3,lwd=2,cex =2)
points(summ[5],summ[5],col="darkolivegreen3", pch= 3,lwd=2,cex =2)
abline(0,1,col='gray')
legend('topleft', legend = c('1st and 3rd quartile in modern climate',var,var2), col = c('darkolivegreen3','blue','black'), pch=c(3,16,16),bty="n")


plot(sort(y2),sort(y), xlab = paste0(var2,' (mm)'), ylab = paste0('log',var2,' (mm)'), main = paste0('log',var2,' ~ ',var2,' qqplot'))
abline(0,1,col='gray')
points(summ[2],summ[2],col="darkolivegreen3", pch= 3,lwd=2,cex =2)
points(summ[5],summ[5],col="darkolivegreen3", pch= 3,lwd=2,cex =2)
legend('topleft', legend = c('1st and 3rd quartile in modern climate'), col = c('darkolivegreen3'), pch=3,bty="n")
}
if (plotsave){dev.off()}

if (plotsave){
  pdf(paste0(plotsdir,"/precip_qqplot_comparison_with_modernprediction",name,".pdf"),width = 5*2, height  = 5*3) 
  par(mfrow = c(3,2))
}
for (var in c("Pann","Pdjf" ,"Pmam","Pjja","Pson")){
plot(sort(array_components[,var,1]),sort(array_components[,paste0('log',var),1]), xlab = var, ylab = paste0('log',var), 
     main = paste0('Comparison EMPD - MNT precip'))
y <- sort(exp(modelsWAPLS[[paste0('log',var)]]$predicted[,1]))
x <- sort(modelsWAPLS[[var]]$predicted[,1])
#points(sort(modelsWAPLS[[var]]$predicted[,1]),sort(modelsWAPLS[[var]]$x),col=alpha('darkolivegreen3',0.5))
points(x,y,col="gray")
points(sort(array_components[,var,1]),sort(array_components[,paste0('log',var),1])) #repeat, otherwise I see nothing...
abline(0,1,col=alpha('red',0.5))
legend('topleft', legend = c('WAPLS predicions on EMPD', 'WAPLS pretiction on MNT'), col = c('gray','black'), pch=16,bty="n")
}
if (plotsave){dev.off()}
#########

#### scat plots as usual, with comparison with training set
#########
x_var = 'Pann'
y_var = 'Tann'
scatt_plot_MP_vs_rec(x_var,y_var,clim_meta,reconstructions,name_fp = name, comp.to.plot = c(1:2),legendbool = TRUE)
clim_vars <- c("Tann","Tdjf","Tmam","Tjja","Tson","MTCO","MTWA","Pann","Pdjf" ,"Pmam","Pjja","Pson")
#("logPann","logPdjf","logPmam","logPjja","logPson")

if (plotsave){
  pdf(paste0(plotsdir,"/scattplots_T_P",name,".pdf"),width = 5*12, height  = 5*12) 
  par(mfrow = c(12,12))
}
for (x_var in clim_vars) {
  for (y_var in clim_vars) {
    scatt_plot_MP_vs_rec(x_var,y_var,clim_meta,reconstructions,name_fp = name, comp.to.plot = c(1:2),legendbool = TRUE)
  }
  
}
if (plotsave){dev.off()}
##########


# corrplot(cor(array_components[,c(1:17),1],array_components[,c(1:17),1]),mar=c(1,0,2,0),
#          title=paste0(name,' recon. ts ALL vari'),col= corrcol)
# corrplot(cor(array_components[,c(1:17),3],array_components[,c(1:17),3]),mar=c(1,0,2,0),
#          title=paste0(name,' recon. ts ALL vari'),col= corrcol)
# 
# corrplot(cor(array_components[,1:12,1],array_components[,1:12,1]),mar=c(1,0,2,0),
#          title=paste0(name,' recon. ts Ps'),col= corrcol)
# corrplot(cor(array_components[,c(1:7,13:17),1],array_components[,c(1:7,13:17),1]),mar=c(1,0,2,0),
#          title=paste0(name,' recon. ts logPs'),col= corrcol)
# 
# corrplot(cor(clim_meta[,clim_vars],clim_meta[,clim_vars]),mar=c(1,0,2,0),
#          title=paste0(empdname,' recon. ts'),col= corrcol)

########################################################

#### Correlations in the reconstructed variables!
clim_vars <- c("Tann","Tdjf","Tmam","Tjja","Tson","MTWA","MTCO","Pann","Pdjf" ,"Pmam","Pjja","Pson")

if (plotsave){
  pdf(paste0(plotsdir,"/corrplots_ts_",name,".pdf"),width = 5*3, height  = 5*2) 
  par(mfrow= c(2,3))
}

for (i in c(1:3)){
  corrplot(cor(array_components[,1:12,i],array_components[,1:12,i]),mar=c(1,0,2,0),
           title=paste0(name,' recon. ts Ps ',i,'comp'),col= corrcol)
}
for (i in c(1:3)){
  corrplot(cor(array_components[,c(1:7,13:17),i],array_components[,c(1:7,13:17),i]),mar=c(1,0,2,0),
           title=paste0(name,' recon. ts logPs ',i,' comp'),col= corrcol)

}
if (plotsave){dev.off()}

if (plotsave){
  pdf(paste0(plotsdir,"/",empdname,"_corrplot.pdf"),width = 5, height  = 5) 
  par(mfrow= c(1,1))
}
corrplot(cor(clim_meta[,clim_vars],clim_meta[,clim_vars]),mar=c(1,0,2,0),
         title=paste0(empdname,' recon. ts'),col= corrcol)
if (plotsave){dev.off()}

####### nest filtered corr plots
minfreq <- 2000
maxfreq <- 10000
clim_vars_extended <- c("Tann","Tdjf","Tmam","Tjja","Tson","MTCO","MTWA","Pann","Pdjf" ,"Pmam","Pjja","Pson","logPann","logPdjf","logPmam","logPjja","logPson")

array_filters <- array(dim = c(dim(array_components),5))
dimnames(array_filters) <- dimnames(array_components)
dimnames(array_filters)[[4]]<- c('unfiltered','filtered','trend','smoothed','detrended') 
# filter: between maxfreq and min freq
# trend: above maxfreq
# smooth: above minfreq
# detrend: below minfreq
array_filters[,,,1] <- array_components

for (var in clim_vars_extended) {
  for (comp in c(1:5)){
  tszoo <- zoo(array_components[,var,comp],order.by = as.numeric(rownames(MNT_prc)))
  array_filters[,var,comp,'filtered'] <-  gaussbandpass(tszoo,minfreq,maxfreq)$filt #filtered signal, between maxfreq and min freq
  array_filters[,var,comp,'trend'] <-  gaussbandpass(tszoo,minfreq,maxfreq)$trend #trend: above maxfreq
  array_filters[,var,comp,'smoothed'] <-  gaussbandpass(tszoo,minfreq,maxfreq)$smoothed #smoothed: above minfeq
  array_filters[,var,comp,'detrended'] <- gaussdetr(tszoo,minfreq)$detr #detrended: below minfreq
  }
}


# corrplot(cor(array_components[,1:12,1],array_components[,1:12,1]),mar=c(1,0,2,0),
#          title=paste0(name,' recon. ts Ps ',i,'comp'),col= corrcol)
# 
# type = 2
# corrplot(cor(array_filters[,1:12,1,type],array_filters[,1:12,1,type]),mar=c(1,0,2,0),
#          title=paste0(name,' recon. ts Ps ',i,'comp ',dimnames(array_filters)[[4]][type] ),col= corrcol)
# 
# corrplot(cor(array_filters[,1:12,1,3],array_filters[,1:12,1,3]),mar=c(1,0,2,0),
#          title=paste0(name,' recon. ts Ps ',i,'comp ',dimnames(array_filters)[[4]][type]),col= corrcol)
# 
# corrplot(cor(array_filters[,1:12,1,4],array_filters[,1:12,1,4]),mar=c(1,0,2,0),
#          title=paste0(name,' recon. ts Ps ',i,'comp'),col= corrcol)
# corrplot(cor(array_filters[,1:12,1,5],array_filters[,1:12,1,5]),mar=c(1,0,2,0),
#          title=paste0(name,' recon. ts Ps ',i,'comp'),col= corrcol)
# 

if (plotsave){
  pdf(paste0(plotsdir,"/filtered_corrplots_logPs_2000-10000",name,".pdf"),width = 5*5, height  = 5*2) 
  par(mfrow= c(2,5))
}
for (comp in c(1:2)){
for (type in c(1:5)){
corrplot(cor(array_filters[,c(1:7,13:17),comp,type],array_filters[,c(1:7,13:17),comp,type]),mar=c(1,0,2,0),
         title=paste0(dimnames(array_filters)[[4]][type],' ',name,' ',comp,'comp '),col= corrcol)
}
}
if (plotsave){dev.off()}

if (plotsave){
  pdf(paste0(plotsdir,"/filtered_corrplots_Ps_2000-10000",name,".pdf"),width = 5*5, height  = 5*2) 
  par(mfrow= c(2,5))
}
for (comp in c(1:2)){
  for (type in c(1:5)){
    corrplot(cor(array_filters[,c(1:12),comp,type],array_filters[,c(1:12),comp,type]),mar=c(1,0,2,0),
             title=paste0(dimnames(array_filters)[[4]][type],' ',comp,'comp '),col= corrcol)
  }
}
if (plotsave){dev.off()}


######## With next results:
# Do corrplots for only MIS2-3-4
# With and without gauss band pass


# resticting to mis2-3-4
mis_mask <- as.numeric(dimnames(array_filters)[[1]]) > mis_transitions[2] & as.numeric(dimnames(array_filters)[[1]]) < mis_transitions[4]
if (plotsave){
  pdf(paste0(plotsdir,"/filtered_corrplots_Ps_2000-10000_mis234",name,".pdf"),width = 5*5, height  = 5*2) 
  par(mfrow= c(2,5))
}
for (comp in c(1:2)){
  for (type in c(1:5)){
    corrplot(cor(array_filters[mis_mask,c(1:12),comp,type],array_filters[mis_mask,c(1:12),comp,type]),mar=c(1,0,2,0),
             title=paste0(dimnames(array_filters)[[4]][type],' ',comp,'comp - mis234'),col= corrcol)
  }
}
if (plotsave){dev.off()}

if (plotsave){
  pdf(paste0(plotsdir,"/filtered_corrplots_mis-mask_comparison",name,".pdf"),width = 5*5, height  = 5*2) 
  par(mfrow= c(2,5))
}
for (comp in c(1:2)){
for (type in c(1:5)){
  corrplot(cor(array_filters[,c(1,2,4,8,9,11),comp,type],array_filters[,c(1,2,4,8,9,11),comp,type]),mar=c(1,0,2,0),
           title=paste0(dimnames(array_filters)[[4]][type],' ',comp,'comp '),col= corrcol)
}
for (type in c(1:5)){
  corrplot(cor(array_filters[mis_mask,c(1,2,4,8,9,11),comp,type],array_filters[mis_mask,c(1,2,4,8,9,11),comp,type]),mar=c(1,0,2,0),
           title=paste0('mis2-3-4 ',dimnames(array_filters)[[4]][type],' ',comp,'comp'),col= corrcol)
}
}
if (plotsave){dev.off()}


# corrplot(cor(array_filters[,c(1,2,4,8,9,11),1,"unfiltered"],array_filters[,c(1,2,4,8,9,11),1,"unfiltered"]),mar=c(1,0,2,0),
#          title=paste0("unfiltered",' ',1,'comp '),col= corrcol)
# corrplot(cor(array_filters[,c(1,2,4,8,9,11),1,"filtered"],array_filters[,c(1,2,4,8,9,11),1,"filtered"]),mar=c(1,0,2,0),
#          title=paste0("filtered",' ',1,'comp '),col= corrcol)
# corrplot(cor(array_filters[,c(1,2,4,8,9,11),1,"trend"],array_filters[,c(1,2,4,8,9,11),1,"trend"]),mar=c(1,0,2,0),
#          title=paste0("trend",' ',1,'comp '),col= corrcol)
# corrplot(cor(array_filters[,c(1,2,4,8,9,11),1,"smoothed"],array_filters[,c(1,2,4,8,9,11),1,"smoothed"]),mar=c(1,0,2,0),
#          title=paste0("smoothed",' ',1,'comp '),col= corrcol)
# corrplot(cor(array_filters[,c(1,2,4,8,9,11),1,"detrended" ],array_filters[,c(1,2,4,8,9,11),1,"detrended" ]),mar=c(1,0,2,0),
#          title=paste0("detrended" ,' ',1,'comp '),col= corrcol)
# 
# corrplot(cor(array_filters[mis_mask,c(1,2,4,8,9,11),1,"unfiltered"],array_filters[mis_mask,c(1,2,4,8,9,11),1,"unfiltered"]),mar=c(1,0,2,0),
#          title=paste0("mis2-3-4 unfiltered",' ',1,'comp '),col= corrcol)
# corrplot(cor(array_filters[mis_mask,c(1,2,4,8,9,11),1,"filtered"],array_filters[mis_mask,c(1,2,4,8,9,11),1,"filtered"]),mar=c(1,0,2,0),
#          title=paste0("mis2-3-4 filtered",' ',1,'comp '),col= corrcol)
# corrplot(cor(array_filters[mis_mask,c(1,2,4,8,9,11),1,"trend"],array_filters[mis_mask,c(1,2,4,8,9,11),1,"trend"]),mar=c(1,0,2,0),
#          title=paste0("mis2-3-4 trend",' ',1,'comp '),col= corrcol)
# corrplot(cor(array_filters[mis_mask,c(1,2,4,8,9,11),1,"smoothed"],array_filters[mis_mask,c(1,2,4,8,9,11),1,"smoothed"]),mar=c(1,0,2,0),
#          title=paste0("mis2-3-4 smoothed",' ',1,'comp '),col= corrcol)
# corrplot(cor(array_filters[mis_mask,c(1,2,4,8,9,11),1,"detrended" ],array_filters[mis_mask,c(1,2,4,8,9,11),1,"detrended" ]),mar=c(1,0,2,0),
#          title=paste0("mis2-3-4 detrended" ,' ',1,'comp '),col= corrcol)


if (plotsave){
  pdf(paste0(plotsdir,"/",empdname,"_corrplot_intersting_vars.pdf"),width = 5, height  = 5) 
}
corrplot(cor(clim_meta[,c("Tann","Tdjf","Tjja",'Pann','Pdjf','Pjja')],clim_meta[,c("Tann","Tdjf","Tjja",'Pann','Pdjf','Pjja')]),mar=c(1,0,2,0),
         title=paste0(empdname,' recon. ts'),col= corrcol)
if (plotsave){dev.off()}


# various filters
interesitng_vars <-c("Tann","Tdjf","Tjja",'Pann','Pdjf','Pjja')

# minfreq <- 100
# maxfreq <- 1000
# centennial <- array(dim = c(dim(array_components)[1],6,5))
# dimnames(centennial)[[2]] <- interesitng_vars
# for (comp in c(1:5)){
# for (var in interesitng_vars){
# tszoo <- zoo(array_components[,var,comp],order.by = as.numeric(rownames(MNT_prc)))
# centennial[,var,comp] <- gaussbandpass(tszoo,minfreq,maxfreq)$filt
# }
# }
# 
# minfreq <- 1000
# maxfreq <- 10000
# millennial <- array(dim = c(dim(array_components)[1],6,5))
# dimnames(millennial)[[2]] <- interesitng_vars
# for (comp in c(1:5)){
# for (var in interesitng_vars){
#   tszoo <- zoo(array_components[,var,comp],order.by = as.numeric(rownames(MNT_prc)))
#   millennial[,var,comp] <-gaussbandpass(tszoo,minfreq,maxfreq)$filt
# }
# }
# 
# minfreq <- 10000
# maxfreq <- 100000
# decimile <- array(dim = c(dim(array_components)[1],6,5))
# dimnames(decimile)[[2]] <- interesitng_vars
# for (comp in c(1:5)){
# for (var in interesitng_vars){
#   tszoo <- zoo(array_components[,var,comp],order.by = as.numeric(rownames(MNT_prc)))
#   decimile[,var,comp] <-gaussbandpass(tszoo,minfreq,maxfreq)$filt
# }
# }
# 
# if (plotsave){
#   pdf(paste0(plotsdir,"/filtered_corrplots_varioustimescales",name,".pdf"),width = 5*3, height  = 5*3) 
# }
# par(mfrow=c(3,3))
# comp = 1
# corrplot(cor(centennial[,,comp],centennial[,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('centennial comp',comp))
# corrplot(cor(millennial[,,comp],millennial[,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('millennial comp',comp))
# corrplot(cor(decimile[,,comp],decimile[,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('decimile comp',comp))
# comp = 2
# corrplot(cor(centennial[,,comp],centennial[,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('centennial comp',comp))
# corrplot(cor(millennial[,,comp],millennial[,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('millennial comp',comp))
# corrplot(cor(decimile[,,comp],decimile[,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('decimile comp',comp))
# comp = 3
# corrplot(cor(centennial[,,comp],centennial[,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('centennial comp',comp))
# corrplot(cor(millennial[,,comp],millennial[,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('millennial comp',comp))
# corrplot(cor(decimile[,,comp],decimile[,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('decimile comp',comp))
# 
# comp = 1
# corrplot(cor(centennial[mis_mask,,comp],centennial[mis_mask,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('mis2-3-4 centennial comp',comp))
# corrplot(cor(millennial[mis_mask,,comp],millennial[mis_mask,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('mis2-3-4 millennial comp',comp))
# corrplot(cor(decimile[mis_mask,,comp],decimile[mis_mask,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('mis2-3-4 decimile comp',comp))
# comp = 2
# corrplot(cor(centennial[mis_mask,,comp],centennial[mis_mask,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('mis2-3-4 centennial comp',comp))
# corrplot(cor(millennial[mis_mask,,comp],millennial[mis_mask,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('mis2-3-4 millennial comp',comp))
# corrplot(cor(decimile[mis_mask,,comp],decimile[mis_mask,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('mis2-3-4 decimile comp',comp))
# comp = 3
# corrplot(cor(centennial[mis_mask,,comp],centennial[mis_mask,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('mis2-3-4 centennial comp',comp))
# corrplot(cor(millennial[mis_mask,,comp],millennial[mis_mask,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('mis2-3-4 millennial comp',comp))
# corrplot(cor(decimile[mis_mask,,comp],decimile[mis_mask,,comp]),mar=c(1,0,2,0),col= corrcol, title = paste0('mis2-3-4 decimile comp',comp))
# if (plotsave){dev.off()}



corempd <- cor(clim_meta[,c("Tann","Tdjf","Tjja",'Pann','Pdjf','Pjja')],clim_meta[,c("Tann","Tdjf","Tjja",'Pann','Pdjf','Pjja')])
comp = 3
type = 'unfiltered'

corrplot(cor(corempd,correc),mar=c(1,0,2,0),col= corrcol, main = paste0(type,' comp.',comp))

correlation_between_Variables_and_training_set <- array(dim=c(6,5,8))
dimnames(correlation_between_Variables_and_training_set)[[1]] <- interesitng_vars
dimnames(correlation_between_Variables_and_training_set)[[2]] <- dimnames(array_filters)[[3]] #components
dimnames(correlation_between_Variables_and_training_set)[[3]] <- c(dimnames(array_filters)[[4]],'centennial','millennial','decimile') #filters

for (type in dimnames(array_filters)[[4]]){
for (comp in dimnames(array_filters)[[3]]){
correc <- cor(array_filters[,c(1,2,4,8,9,11),comp,type],array_filters[,c(1,2,4,8,9,11),comp,type])
for (i in c(1:length(interesitng_vars))){
  correlation_between_Variables_and_training_set[i,comp,type] <- cor(corempd[,interesitng_vars[i]],correc[,interesitng_vars[i]])
}
}
}
correlation_between_Variables_and_training_set[,2,]

for (comp in c(1:3)){
  correc <- cor(centennial[,,comp],centennial[,,comp])
  for (i in c(1:length(interesitng_vars))){
  correlation_between_Variables_and_training_set[i,comp,'centennial'] <- cor(corempd[,interesitng_vars[i]],correc[,interesitng_vars[i]])
  }
  correc <- cor(millennial[,,comp],millennial[,,comp])
  for (i in c(1:length(interesitng_vars))){
    correlation_between_Variables_and_training_set[i,comp,'millennial'] <- cor(corempd[,interesitng_vars[i]],correc[,interesitng_vars[i]])
  }
  correc <- cor(decimile[,,comp],decimile[,,comp])
  for (i in c(1:length(interesitng_vars))){
    correlation_between_Variables_and_training_set[i,comp,'decimile'] <- cor(corempd[,interesitng_vars[i]],correc[,interesitng_vars[i]])
  }
}

correlation_between_Variables_and_training_set[,2,]

if (plotsave){
  pdf(paste0(plotsdir,"/correlation_with_trainingset",name,".pdf"),width = 5*3, height  = 5) 
  par(mfrow=c(1,3))
}
for (comp in c(1:3)){
corrplot(correlation_between_Variables_and_training_set[,1,],col= corrcol, main = paste0('correlation with training set comp',comp),mar=c(1,0,2,0))
}
if(plotsave){dev.off()}
