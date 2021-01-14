##### Analyze all reconstructed climate variable for all sited of EMPD, taxa up to 200
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'


library(rioja)

########### Code content file desctiption:
# Various plots for the WAPLS model fitted for all variables
# functions:
# cool function for doing scatteplot constructed with EMPD, scatt_plot_MP_vs_rec()
# and aldo function for translating, names rename_clim_var()
# plots:
# time series plots with modern climate data
# correlation plots
# scatteplot with EMPD data and using pairs





#################### load data 
###MNT_moderndata, with all neded data for reconstruction:
load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))

###File with first reconstructions (Tann, Tjja, Pann) for all taxa, with all sites and with only selected sites:
# load(paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/saved_WAPLS_models/MNTrecons_Tann_Tjja_Pann_all_taxa_all_sites_and_selected.Rdata'))

###File with data about Monticchio's modern climate
load(paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_modernclimate.Rdata'))

# colnames(Monticchio$Temp_ClimExpl)[17]<-"Tdec"
# colnames(Monticchio$Prec_ClimExpl)[17]<-"Pdec"
# names(Monticchio$Temp_CRU)[17]<-"Tdec"
# colnames(Monticchio$Prec_CRU)[17]<-"Pdec"
# save(Monticchio, file = paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_modernclimate.Rdata'))

###WAPLSmodels with models of all climate variables for all sites with only firt 200 taxa (EMPD_prc[,1:200])
#load(paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/saved_WAPLS_models/fullclimvariables_reconstrucions_all_sites_first200taxa.Rdata'))
#rm(WAPLSmodels)
####################################
####### load functions ##########
source(file=paste0(basedrive,'/sirius/scr/functions/plot_mont_rec_components.R'))
# contains 
# add_Modern_climate()
# plot_components()
##########################

######### create useful list and array of data ===> created file where I saved all of those!
# reconstructions <- list()
# for (i in c(1:length(WAPLSmodels))){
#   reconstructions[[i]] <- predict(WAPLSmodels[[i]],MNT_prc)
# }
# names(reconstructions) <- names(WAPLSmodels)
# 
# ## Do list of tests...
# tests_list <- list()
# for (i in c(1:length(WAPLSmodels))){
#   print(names(WAPLSmodels)[i])
#   tests_list[[i]] <- rand.t.test(WAPLSmodels[[i]])
#   print((tests_list[[i]][,c('RMSE','Skill','p')]))
# }
# 
# ########## smarter way to list reconstructions:
# array_components <- array(dim = c(dim(MNT_prc)[1], length(reconstructions), 5))
# for (i in c(1:length(reconstructions))){
#   for (j in c(1:5)){
#     array_components[,i,j] <- reconstructions[[i]]$fit[,j]
#   }
# }
# dimnames(array_components)<-list(rownames(MNT_prc),names(reconstructions),c('1st','2nd','3rd','4th','5th'))


######### Write down table regarding the skills of the WAPLS model!
# table_of_skills <- matrix(nrow = length(reconstructions), ncol = 5, dimnames = list(names(reconstructions),names(tests_list[[1]][,'Skill']) ))
# for (i in c(1:length(reconstructions))){
#   table_of_skills[i,] <- round(tests_list[[i]][,'Skill'],1)
# }
# write.table(table_of_skills,file = paste0(basedrive,"/sirius/temp/plots/table_of_skills.txt"),sep='\t')
# table_of_skills
# 
# 
# table_of_R2 <- matrix(nrow = length(reconstructions), ncol = 5, dimnames = list(names(reconstructions),names(tests_list[[1]][,'R2']) ))
# for (i in c(1:length(reconstructions))){
#   table_of_R2[i,] <- round(tests_list[[i]][,'R2'],2)
# }
# write.table(table_of_R2,file = paste0(basedrive,"/sirius/temp/plots/table_of_R2.txt"),sep='\t')
# table_of_R2
#########


############ Save tests_lists, reconstructions, array_of_reconstructions
#
#save(tests_list,reconstructions,array_components, file = paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/saved_WAPLS_models/fullclimvariables_reconstrucions_all_sites_first200taxa_Related.Rdata'))
load(paste0(basedrive,'/sirius/datasets/MNT-EMPD_data_for_reconstructions/saved_WAPLS_models/fullclimvariables_reconstrucions_all_sites_first200taxa_Related.Rdata'))




# rename_clim_var1 <- function(names_vector){
#   renamed_vector <- names_vector
#  for (i in c(1:length(names_vector))){
#    names <- names_vector[i]
#    if (substr(names,1,1)=="p"){
#     renamed_vector[i] <- paste0('P',substr(names,3,5))
#    } else if (substr(names,1,1) =='t'){
#      renamed_vector[i] <- paste0('T',substr(names,3,5))
#     }
#  }
#   return(renamed_vector)
# }
#names(reconstructions) <- rename_clim_var(names(reconstructions))


################# Rename mod clim variables
rename_clim_var <- function(names){
  if (substr(names,1,1)=="p"){
    renamed <- paste0('P',substr(names,3,5))
  } else if (substr(names,1,1) =='t'){
    renamed <- paste0('T',substr(names,3,5))
  }
  return(renamed)
}


#### Plots of reconstructions... 
quartz()
#x = as.numeric(rownames(MNT_prc))*0.001
par(mfrow=c(1,1))
#pdf(paste0(basedrive,"/sirius/temp/plots/lists_of_all_clim_var_reconstructions.pdf"),width = 9, height  = 5.2) 
for (i in c(1:length(reconstructions))){
#pdf(paste0(basedrive,"/sirius/temp/plots/timeseries_of_reconstructions/",rename_clim_var(names(reconstructions)[i]),'.pdf'),width = 9, height  = 5.2) 
tests <- tests_list[[i]]
#print((tests[,c('RMSE','Skill','p')]))
clim_var <- rename_clim_var(names(reconstructions)[i])
plot_components(reconstructions[[i]],type= clim_var,title = NULL, NA_for_time_in_ka = 2,comp.ranges = TRUE)
string <- paste('             1st, 2nd, 3rd, 4th, 5th \n','RMSE   ',
                paste(round(tests[,'RMSE'],2),collapse =' '),'\nSkill',paste(round(tests[,'Skill'],0),collapse =' '),'\n p', paste(tests[,'p'],collapse =' '))
title(main=string, cex.main =0.6 )
title(main = clim_var, cex.main = 1, adj=0)
#dev.off()
}
#dev.off()

########### 
######### Do mega plots all togehter
# pdf(paste0(basedrive,"/sirius/temp/plots/timeseries_of_reconstructions/alltoghether_Temperature.pdf"),width = 9*1.8, height  = 5.2*3.6)
# par(mfrow=c(6,3))
# for (i in c(1:17)){
#   tests <- tests_list[[i]]
#   clim_var <- rename_clim_var(names(reconstructions)[i])
#   plot_components(reconstructions[[i]],type=clim_var,title = NULL)
#   string <- paste('             1st, 2nd, 3rd, 4th, 5th \n','RMSE   ',
#                   paste(round(tests[,'RMSE'],2),collapse =' '),'\nSkill',
#                   paste(round(tests[,'Skill'],0),collapse =' '),'\n p', paste(tests[,'p'],collapse =' '))
#   title(main=string, cex.main =0.6 )
#   title(main = clim_var, cex.main = 1, adj=0)
# }
# dev.off()
# 
# pdf(paste0(basedrive,"/sirius/temp/plots/timeseries_of_reconstructions/alltoghether_Precip.pdf"),width = 9*1.8, height  = 5.2*3.6)
# par(mfrow=c(6,3))
# for (i in c(18:34)){
#   tests <- tests_list[[i]]
#   clim_var <- rename_clim_var(names(reconstructions)[i])
#   plot_components(reconstructions[[i]],type=clim_var,title = NULL)
#   string <- paste('             1st, 2nd, 3rd, 4th, 5th \n','RMSE   ',
#                   paste(round(tests[,'RMSE'],2),collapse =' '),'\nSkill',
#                   paste(round(tests[,'Skill'],0),collapse =' '),'\n p', paste(tests[,'p'],collapse =' '))
#   title(main=string, cex.main =0.6 )
#   title(main = clim_var, cex.main = 1, adj=0)
# }
# dev.off()
###########


################################ Corrplots
library(corrplot)
library(RColorBrewer)
col2 <- colorRampPalette(c("#67001F", "#B2182B", "#D6604D", "#F4A582",
                           "#FDDBC7", "#FFFFFF", "#D1E5F0", "#92C5DE",
                           "#4393C3", "#2166AC", "#053061"))
corrcol <- (col2)(200)

comp = 1
quartz()

## All together:
#pdf(paste0(basedrive,"/sirius/temp/plots/Corrplots_first_component_MNT_clim_vars.pdf"),width = 6, height  = 6)
par(mfrow = c(1,1))
comp = 1
corrplot(cor(array_components[,,comp]),mar=c(1,0,2,0),title="Reconstructed climvar MNT",col= rev(corrcol), tl.col = c(rep('black',12),rep('firebrick4',4),'tomato3',rep('darkblue',12),rep('dodgerblue3',4),'darkslateblue'))
## Only monthly:
corrplot(cor(array_components[,c(1:12,18:29),comp]),mar=c(1,0,2,0),title="Monthly climvar MNT",col= rev(corrcol), tl.col = c(rep('black',12),rep('darkblue',12)))
## All together reordered:
corrplot(cor(array_components[,c(17,34,13:16,30:33,1:12,18:29),comp]),mar=c(1,0,2,0),title="Reconstructed climvar MNT",col= rev(corrcol), tl.col = c('tomato3','darkslateblue',rep('firebrick4',4),rep('dodgerblue3',4),rep('black',12),rep('darkblue',12)))
### Only seasonal and annual with number:
corrplot.mixed(cor(array_components[,c(17,34,13:16,30:33),comp]),mar=c(1,0,2,0),title="Sasonal/annual climvar MNT",lower.col= rev(corrcol),upper.col =rev(corrcol) , tl.col = 'black',tl.pos = 'lt',diag='l')
#dev.off()

#pdf(paste0(basedrive,"/sirius/temp/plots/Corrplots_component_comparison_MNT_clim_vars.pdf"),width = 6, height  = 6)
par(mfrow = c(2,2))
for (comp in c(1:4)){
  corrplot(cor(array_components[,c(17,34,13:16,30:33),comp]),mar=c(1,0,2,0),title=paste0('Comp0',comp),col= rev(corrcol), tl.col = c('tomato3','darkslateblue',rep('firebrick4',4),rep('dodgerblue3',4)))
}
#dev.off()


################################################
###################### Do Scatterplots between variables

y_var = 'p_ann'
x_var = 't_ann'

y_lim = c(min(apply(reconstructions[[y_var]]$fit,2,range))-1,max(apply(reconstructions[[y_var]]$fit,2,range))+1)
x_lim =c(min(apply(reconstructions[[x_var]]$fit,2,range))-1,max(apply(reconstructions[[x_var]]$fit,2,range))+1)
for (comp in c(1:5)){
  plot(reconstructions[[x_var]]$fit[,comp],reconstructions[[y_var]]$fit[,comp],
       pch=20, main=paste0('comp0',comp), ylim=y_lim, xlim = x_lim )
}

plot(EMPD_climate_meta[,x_var],EMPD_climate_meta[,y_var],pch=20,
     main=paste0(y_var,' ~ ', x_var, ' EMPD and MNT recon.'),col=alpha('darkgray',0.5),
     xlab = x_var,ylab=y_var)
points(reconstructions[[x_var]]$fit[,1],reconstructions[[y_var]]$fit[,1],
     pch=20,col = alpha('black',0.5))
points(reconstructions[[x_var]]$fit[,2],reconstructions[[y_var]]$fit[,2],
       pch=20,col = alpha('chocolate4',0.5))
points(reconstructions[[x_var]]$fit[,3],reconstructions[[y_var]]$fit[,3],
       pch=20,col = alpha('dodgerblue3',0.3))
points(reconstructions[[x_var]]$fit[,4],reconstructions[[y_var]]$fit[,4],
       pch=20,col = alpha('red',0.3))
points(reconstructions[[x_var]]$fit[,5],reconstructions[[y_var]]$fit[,5],
       pch=20,col = alpha('yellow',0.3))
legend('topright', legend=c("EMPD","1st comp",'2nd comp','3rd comp','4th comp','5th comp'),
       col=c('darkgray',"black",'chocolate4', "dodgerblue3",'red','yellow'), pch=20, cex=0.7,bg ='white',box.col = alpha('black',0.2))

###################
###### Cool function for plotting scatterplots
## Saved in plot_mont_rec_components
# scatt_plot_MP_vs_rec <- function(x_var,y_var,EMPD_climate_meta,reconstructions, comp.to.plot = c(1:5),
#                                  cols= c('darkgray',"black",'darkgoldenrod4', "dodgerblue3",'red','khaki2'),legendbool=TRUE,legend.pos = 'topright',alphav = c(0.5,0.5,0.5,0.3,0.3,0.3)){
#   require(scales)
#   plot(EMPD_climate_meta[,x_var],EMPD_climate_meta[,y_var],pch=20,
#        main=paste0(y_var,' ~ ', x_var, ' EMPD and MNT recon.'),col=alpha(cols[1],alphav[1]),
#        xlab = x_var,ylab=y_var,ylim = range(range(EMPD_climate_meta[,y_var]),range(reconstructions[[y_var]]$fit)),
#        xlim =range(range(EMPD_climate_meta[,x_var]),range(reconstructions[[x_var]]$fit)))
#   for (i in comp.to.plot){
#     points(reconstructions[[x_var]]$fit[,i],reconstructions[[y_var]]$fit[,i],
#            pch=20,col = alpha(cols[i+1],alphav[i+1]))
#   }
#   if (legendbool==TRUE){
#   legendlab <- c("EMPD","1st comp",'2nd comp','3rd comp','4th comp','5th comp')
#   cols_legend <- c(alpha(cols[1],alphav[1]),alpha(cols[2],alphav[2]),alpha(cols[3],alphav[3]),alpha(cols[4],alphav[4]),alpha(cols[5],alphav[5]),alpha(cols[6],alphav[6]))
#   
#   legend(legend.pos, legend=legendlab[c(1,comp.to.plot+1)], col=cols_legend[c(1,comp.to.plot+1)], pch=20, cex=0.7,bg ='white',box.col = alpha('black',0.2))
#   }
# }
######################


scatt_plot_MP_vs_rec(x_var,y_var,EMPD_climate_meta,reconstructions, comp.to.plot = c(1:3),legendbool = FALSE)

climvars <- names(reconstructions)[c(17,34,13:16,30:33)]
#pdf(paste0(basedrive,"/sirius/temp/plots/scattplots_all_list.pdf"),width = 7, height  = 6 )
skip <- 2
for (xvar in climvars[-10]){
  #print(skip)
  for (yvar in climvars[c(skip:10)]){
   #print(paste(yvar,xvar))
  scatt_plot_MP_vs_rec(xvar,yvar,EMPD_climate_meta,reconstructions,legendbool=TRUE)
  }
  skip <- skip + 1
}
for (yvar in climvars){
  scatt_plot_MP_vs_rec(yvar,yvar,EMPD_climate_meta,reconstructions,legendbool=TRUE)
}  
#dev.off()


#pdf(paste0(basedrive,"/sirius/temp/plots/scattplots.pdf"),width = 30, height  = 30 )
# svg 394MB!!!
#svg(paste0(basedrive,"/sirius/temp/plots/scattplots.svg"),width = 30, height  = 30 )
#png(paste0(basedrive,"/sirius/temp/plots/scattplots.png"),width = 3060, height  = 3060)
par(mfrow = c(10,10))
for (xvar in climvars){
  for (yvar in climvars){
    scatt_plot_MP_vs_rec(xvar,yvar,EMPD_climate_meta,reconstructions,legendbool=FALSE)
  }
}
#dev.off()

############### Scattplots using Pairs
# do same plots but using pairs
#pdf(paste0(basedrive,"/sirius/temp/plots/pairsplot_MNT.pdf"),width = 10, height  = 10 )
for (i in c(1:3)){
pdf(paste0(basedrive,"/sirius/temp/plots/pairsplot_comp",i,".pdf"),width = 10, height  = 10 )
pairs(array_components[,c(17,34,13:16,30:33),i], pch = 20, main = paste0('comp',i))
dev.off()
}
###########
##############

# CORR PLOTS AFTER GAUSS PASS
library(nest)
options(scipen=999)
xmnt = as.numeric(rownames(MNT_prc))
ISR <- xmnt[-1] - xmnt[-length(xmnt)]
index_NA <- which( ISR > 2000) #188

xlims <- c(100*1000,10*1000)
x <- append(xmnt, NA, index_NA)
y <- append(array_components[,'Tann',1],NA,index_NA)
plot(x,y,'l', xlim = xlims)

tszoo <- zoo(array_components[,'Tann',1],order.by = xmnt)
tsdetr <- gaussdetr(tszoo,2000) 
# tsdetr$Xsmooth 
# $Xsmooth time series above filtered freq: the trend
# $detr time series below filtered freq: the noise? 
lines(tsdetr$Xsmooth,col='red')
plot(x,y,'l', xlim = c(100*1000,10*1000))
lines(x = x ,append(tsdetr$Xsmooth, NA, index_NA),col='red')


### function: gausstrend()
### Smothed one:  above frequency ~ trend
plot(gaussdetr(tszoo,2000)$Xsmooth,xlim = xlims)
### Detrended one: below frequency
plot(gaussdetr(tszoo,2000)$detr,xlim = xlims)


gbp <- gaussbandpass(tszoo,2000,10000)
## Trend: above highpass (10000)
plot(gbp$trend, xlim = xlims)
## Smooth: above lowpass (2000)
plot(gbp$smoothed, xlim = xlims)

## filt: filtered: between highpass and lowpass 
plot(gbp$filt, xlim = xlims)



plot(x,y,'l', xlim = c(100*1000,10*1000))
lines(x = x ,append(tsdetr$Xsmooth, NA, index_NA),col='red')
lines(x = x ,append(gbp$trend, NA, index_NA),col='darkred')
lines(x = x ,append(gbp$smoothed, NA, index_NA),col='orange') #Xsmooth and smoothed are the same! (both is the signal above 2000)


######## With next results:
# Do corrplots for only MIS2-3-4
# With and without gauss band pass


