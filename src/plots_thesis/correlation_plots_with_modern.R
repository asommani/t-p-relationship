## Correlation plots between variables and modern pollen db
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.

basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
library(RColorBrewer)
library(nest)
library(corrplot)
library('plot.matrix')
library(fields)
library(rioja)
defaultpar <- par()
options(warn=-1)

#### import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
load(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/Equidistant_and_Spectrum.Rdata'))
lfiltar<- readRDS(file= paste0(basedrive,'/sirius/data/Processed_data/Analysis/lfiltar.rds'))

load(file= paste0(basedrive, "/sirius/datasets/Events/EVENTS.Rdata"))
Ps <-  c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")
Ts=c("Tann","Tdjf","Tjja","Tmam","Tson","MTWA","MTCO","MTWT","MTDR")
climate_variables <-  c("MI","Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")
var_cor_anal  <- climate_variables[1:11]
gbfilters =  c('allts','<1000','<2000','>100','>500','>1000','>2000','>5000','>10000','100-1000',
               '500-1000','1000-10000','2000-10000','3000-10000','5000-10000',
               '7000-10000','10000-500000')
models <- c('WA','WAPLS','MAT')
# sites
# fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
# fcoord <- foss.meta[[s]]$coord
# mp <- modern.poll.db[[s]]
# mc <- modern.clim.db[[s]]
# dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=50)
#all_recons[[s]][[m]][[v]][['rec']]['pred',]
#MI_corrections[[s]][[m]][[v]][['rec']]['pred',]
#### import functions
source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))
source(paste0(basedrive,'/sirius/src/functions/plot_fun_for_reconstructions_thesis.R'))


#### modern correlations
if (file.exists(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/mod_cors_per_site_and_model.rds')))
{mod_cors_per_site_and_model<- readRDS(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/mod_cors_per_site_and_model.rds'))
  } else{
mod_cors_per_site_and_model <-list()
for (s in sites){
fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
fcoord <- foss.meta[[s]]$coord
mp <- modern.poll.db[[s]]
mc <- modern.clim.db[[s]]
dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=50)
vars <- varstoreconstr_list[[s]]
for (m in c('WA','WAPLS','MAT')){
cors_per_dist <- array(dim=c(length(vars),length(vars),length(dists)))
if (m %in% c('WAPLS','WA')){
cors_per_dist<-  array(dim=c(length(vars),length(vars),length(dists)),
                       dimnames = list(vars,vars,dists))
for(d in as.character(dists)){
mdata <- space_restriction_on_mp_and_mc(mp,mc,fcoord =foss.meta[[s]]$coord ,dist=as.numeric(d))
cors_per_dist[,,d] <- cor(mdata$mc[,vars],mdata$mc[,vars])
}
modern_cors <- apply(cors_per_dist,c(1,2),mean)
} else {
  mdata <- space_restriction_on_mp_and_mc(mp,mc,fcoord =foss.meta[[s]]$coord ,dist=training_ranges[[s]][2])
  modern_cors <- cor(mdata$mc[,vars],mdata$mc[,vars])
  dimnames(modern_cors) <- list(vars,vars)
}
mod_cors_per_site_and_model[[s]][[m]]<- modern_cors
} #loop on m
} #loop on s
saveRDS(mod_cors_per_site_and_model,file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/mod_cors_per_site_and_model.rds'))
  }

### correlation in modern analogue: taking the weighted correlation by squared chord distance of the sites used
if (file.exists(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/mod_cors_per_site_for_MAT.rds'))){
  lmatmoderncors<- readRDS(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/mod_cors_per_site_for_MAT.rds'))
}else{
lmatmoderncors <-list()

for (s in sites){
  print(s)
  fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
  ft <- as.numeric(rownames(fp))
  fcoord <- foss.meta[[s]]$coord
  mp <- modern.poll.db[[s]]
  mc <- modern.clim.db[[s]]
  dists <- seq(training_ranges[[s]][1],training_ranges[[s]][2], by=50)
  #mdata <- space_restriction_on_mp_and_mc(mp=modern.poll.db[[s]],mc=modern.clim.db[[s]],fcoord =foss.meta[[s]]$coord, abovelat = 25, dist = training_ranges[[s]][2])
  
  #v <- varstoreconstr_list[[s]][1]
  matpreds <- list()
  for (v in varstoreconstr_list[[s]]){
    print(v)
    ### read the MAT model, MAT models big, remove afterward!
    MATmod <- readRDS(file = paste0(basedrive,"/sirius/datasets/Models_CV/",s,"/",v,"_",s,"_CV_MAT.rds"))
    matpred <- predict(MATmod$lgo,fp , k=10, sse=FALSE, lean=F) # prediction indipendent from cv type
    matpreds[[v]] <- matpred
    #matpred$x.n[i,] #same as mdata$mc[matpred$match.name[1,],v]
    #weighted.mean(matpred$x.n[i,], 1/matpred$dist.n[1,]) #same as matpred$fit[,2]
  }
  rm(matpred, MATmod)
  
  mat_moderncors <- array(dim = c(length(varstoreconstr_list[[s]]),length(varstoreconstr_list[[s]])),dimnames = list(varstoreconstr_list[[s]],varstoreconstr_list[[s]]))
  for (v in varstoreconstr_list[[s]]){
    for (w in varstoreconstr_list[[s]]){
      mat_moderncors[v,w]<-  wtd.cor(c(matpreds[[v]]$x.n), c(matpreds[[w]]$x.n),weight = c(1/matpreds[[v]]$dist.n))[1]
    }
  }
  lmatmoderncors[[s]]<-mat_moderncors
  # c<-rep(NA, dim(Tt$x.n)[[1]])
  # for (i in c(1:dim(Tt$x.n)[1])){
  # c[i]<-wtd.cor(c(Tt$x.n[i,]),c(P$x.n[i,]),weight = c(1/Tt$dist.n[i,]))[1]
  # }
  # mean(c)
}
saveRDS(lmatmoderncors,file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/mod_cors_per_site_for_MAT.rds'))
}

#############



# Plot modern & reconstructions correlation for each site: models and bandpasses.
#####
# for half page:
# widthp = 8
# razi = 0.9
# cex.site.names=1.1
# cex.text<-1.5
# cex.lab <- 2.2
#for landscape
widthp = 9
razi = 0.79
cex.site.names=1.1
cex.text<-1.4
cex.lab <- 2.2
plotsingle<-F
if(!plotsingle){
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/corr_of_vars_allsites.pdf"),bg= "transparent", width = widthp, height = (widthp*razi))
}
for(s in sites){
if(plotsingle){
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/corr_of_vars",s,".pdf"),bg= "transparent", width = widthp, height = (widthp*razi))
}
vars <- varstoreconstr_list[[s]]
p<-'allts'
periods <- c('allts','1000-10000','10000-500000')
textlegend <- c('All TS','Millennial','Orbital')
par(mfrow=c(3,3), mar=c(2.5,2.5,0,0), oma = c(0,2,2,0.1))
for (pi in c(1:length(periods))){
  print(periods[pi])
for (m in models){
modern_cors <- mod_cors_per_site_and_model[[s]][[m]]
modern_cors<- rbind(modern_cors[1,],modern_cors)
modern_cors<- cbind(modern_cors[,1],modern_cors)
rownames(modern_cors)[1] <- 'MI';colnames(modern_cors)[1]<-'MI'

vorder <- c(vars[1],"MI_unc",vars[2:length(vars)])
foss_cors<-cor(t(lfiltar[[s]][m,vorder,,periods[pi]]),t(lfiltar[[s]][m,vorder,,periods[pi] ]))
dimnames(foss_cors) <- list(c("MI_corr",vars),c("MI_corr",vars))

combined.cors <- array(NA,dim=dim(foss_cors),dimnames = list(dimnames(modern_cors)[[1]],dimnames(foss_cors)[[2]]))
combined.cors[lower.tri(combined.cors)] <- foss_cors[lower.tri(foss_cors)]
# up tri modern
combined.cors[upper.tri(combined.cors)] <- modern_cors[upper.tri(modern_cors)]
combined.cors <- combined.cors[-1,]
plot(combined.cors, key=NULL,digits = 2,
     col=corrcol(20),breaks = seq(-1,1,by=0.1), main='',xaxt='n', cex.axis=cex.site.names,na.print = F,
     ylab='', cex.lab=cex.lab,xlab='')
}
}
p3 <- c(0.18,0.5,0.9)
for (i in c(1:length(models))){
  mtext(models[i],line=0,outer = T,adj=p3[i],cex=cex.text)
}
for (i in c(1:length(periods))){
  mtext(textlegend[i],side=2,line=0,outer = T,adj=rev(p3)[i],cex=cex.text)
}
mtext(s,line=0,outer = T,adj=0,cex=cex.text*1.3)
if(plotsingle){
dev.off()
}
}
if(!plotsingle){
dev.off()
}
#####




#### Same with MAT modern adjustement:

# for half page:
# widthp = 8
# razi = 0.9
# cex.site.names=1.1
# cex.text<-1.5
# cex.lab <- 2.2
#for landscape
widthp = 9
razi = 0.79
cex.site.names=1.1
cex.text<-1.4
cex.lab <- 2.2
plotsingle<-T
if (!plotsingle){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/corr_of_vars_MAT_adjusted_allsites.pdf"),bg= "transparent", width = widthp, height = (widthp*razi))
}
for(s in sites){
  if (plotsingle){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/corr_of_vars_MAT_adjusted",s,".pdf"),bg= "transparent", width = widthp, height = (widthp*razi))
  }
  vars <- varstoreconstr_list[[s]]
  p<-'allts'
  periods <- c('allts','1000-10000','10000-500000')
  textlegend <- c('All TS','Millennial','Orbital')
  par(mfrow=c(3,3), mar=c(2.5,2.5,0,0), oma = c(0,2,2,0.1))
  for (pi in c(1:length(periods))){
    print(periods[pi])
    for (m in models){
      if (m == "MAT"){
        modern_cors<- lmatmoderncors[[s]]
      } else{
      modern_cors <- mod_cors_per_site_and_model[[s]][[m]]
      }
      modern_cors<- rbind(modern_cors[1,],modern_cors)
      modern_cors<- cbind(modern_cors[,1],modern_cors)
      rownames(modern_cors)[1] <- 'MI';colnames(modern_cors)[1]<-'MI'
      
      vorder <- c(vars[1],"MI_unc",vars[2:length(vars)])
      foss_cors<-cor(t(lfiltar[[s]][m,vorder,,periods[pi]]),t(lfiltar[[s]][m,vorder,,periods[pi] ]))
      dimnames(foss_cors) <- list(c("MI_corr",vars),c("MI_corr",vars))
      
      combined.cors <- array(NA,dim=dim(foss_cors),dimnames = list(dimnames(modern_cors)[[1]],dimnames(foss_cors)[[2]]))
      combined.cors[lower.tri(combined.cors)] <- foss_cors[lower.tri(foss_cors)]
      # up tri modern
      combined.cors[upper.tri(combined.cors)] <- modern_cors[upper.tri(modern_cors)]
      combined.cors <- combined.cors[-1,]
      plot(combined.cors, key=NULL,digits = 2,
           col=corrcol(20),breaks = seq(-1,1,by=0.1), main='',xaxt='n', cex.axis=cex.site.names,na.print = F,
           ylab='', cex.lab=cex.lab,xlab='')
    }
  }
  p3 <- c(0.18,0.5,0.9)
  for (i in c(1:length(models))){
    mtext(models[i],line=0,outer = T,adj=p3[i],cex=cex.text)
  }
  for (i in c(1:length(periods))){
    mtext(textlegend[i],side=2,line=0,outer = T,adj=rev(p3)[i],cex=cex.text)
  }
  mtext(s,line=0,outer = T,adj=0,cex=cex.text*1.3)
  if(plotsingle){
    dev.off()
  }
}
if(!plotsingle){
  dev.off()
}
  
  

#####









########### Absurd MNT experiment
s<-'MNT'
vars<-varstoreconstr_list[[s]]

fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
ft <- as.numeric(rownames(fp))
fcoord <- foss.meta[[s]]$coord
mdata <- space_restriction_on_mp_and_mc(mp=modern.poll.db[[s]],mc=modern.clim.db[[s]],fcoord =foss.meta[[s]]$coord, abovelat = 55, abovelon = +20 )
plot(cor(mdata$mc[,vars],mdata$mc[,vars]),col=corrcol(20))
# plot(NULL,xlim=c(-20,100),ylim=c(20,85))
# map(add = T)
# points(mdata$mc$Longitude, mdata$mc$Latitude)
cor(mdata$mc[,vars],mdata$mc[,vars])['Pann','Tann']
#0.56
cor(mdata$mc[,vars],mdata$mc[,vars],method='spearman')['Pann','Tann']
#0.57
cor(mdata$mc[,vars],mdata$mc[,vars])['Pjja','Tmam']
#0.63
cor(mdata$mc[,vars],mdata$mc[,vars],method='spearman')['Pjja','Tmam']
#0.60

abs_mods <- list()  # absurd model  
for (v in vars){
abs_mods[['WA']][[v]] <- WA(sqrt(mdata$mp),mdata$mc[,v],mono=T)
abs_mods[['WAPLS']][[v]] <- WAPLS(sqrt(mdata$mp),mdata$mc[,v])
print(paste(v,'MAT'))
abs_mods[['MAT']][[v]] <- MAT(mdata$mp,mdata$mc[,v],k=10)
}

periods <- c('allts','1000-10000','10000-500000')
matpreds<-list()

abs_recs <- array(dim=c(3,6,length(ft),length(periods)),dimnames = list(models,c('MI_unc',vars),ft,periods))
for (v in vars){
  if (v=='MI'){
    abs_recs['WA','MI_unc',,'allts']  <- predict(abs_mods[['WA']][[v]],fp)$fit[,3]
    abs_recs['WAPLS','MI_unc',,'allts']<- predict(abs_mods[['WAPLS']][[v]],fp, npls=5)$fit[,2]
    matpreds[[v]]<-predict(abs_mods[['MAT']][[v]],fp, k=10)
    abs_recs['MAT','MI_unc',,'allts']<-  matpreds[[v]]$fit[,2]
    
  } else{
  abs_recs['WA',v,,'allts']  <- predict(abs_mods[['WA']][[v]],fp)$fit[,3]
  abs_recs['WAPLS',v,,'allts']<- predict(abs_mods[['WAPLS']][[v]],fp, npls=5)$fit[,2]
  matpreds[[v]]<-predict(abs_mods[['MAT']][[v]],fp, k=10)
  abs_recs['MAT',v,,'allts']<- matpreds[[v]]$fit[,2]
  }
}  
library(weights)
mat_moderncors <- array(dim = c(length(varstoreconstr_list[[s]]),length(varstoreconstr_list[[s]])),dimnames = list(varstoreconstr_list[[s]],varstoreconstr_list[[s]]))
for (v in varstoreconstr_list[[s]]){
  for (w in varstoreconstr_list[[s]]){
    mat_moderncors[v,w]<-  wtd.cor(c(matpreds[[v]]$x.n), c(matpreds[[w]]$x.n),weight = c(1/matpreds[[v]]$dist.n))[1]
  }
}

# MI corr
#####
CO2_data <- read.table(paste0(basedrive,'/sirius/data/Raw_data/Koehler-etal_2017/CO2_stack_156K_spline_V2.tab') , skip = 13)
colnames(CO2_data) <-c('Age [ka BP]',	'CO2 [µmol/mol]','CO2 std dev [±]','dR_[CO2] [W/m**2]','dR_[CO2] std dev [±]')
cotimemask <- (CO2_data$`Age [ka BP]` > floor(miny*0.001) & CO2_data$`Age [ka BP]` < ceiling(maxy*0.001))
CO2_data_res <- CO2_data[cotimemask,]
CO2 <- zoo(CO2_data_res$`CO2 [µmol/mol]`,order.by = CO2_data_res$`Age [ka BP]`)
rm(CO2_data,CO2_data_res,cotimemask)
# functions for CO2 correction
source(paste0(basedrive,'/sirius/src/Sandy_CO2_code/Mine_co2_correction_commented.R'))
#import data fossil modern pollen
T_ref <- foss.meta[[s]]$modern.clim.var.at.fossil.site['Tann',1]
for (m in models){
  print(m)
  MI_recs<-  abs_recs[m,'MI_unc',,'allts']
  CO2_eq <- zoo(PaleoSpec::MakeEquidistant(index(CO2),CO2,time.target = ft*0.001),order.by=ft*0.001)
  c_ratio <- CO2_eq/340
  T_rec <- abs_recs[m,'Tann',,'allts']
  T_diff <- T_ref - T_rec
  for (i in c(1:length(T_diff))){
    abs_recs[m,'MI',i,'allts'] <- unlist(mi_correction(m_rec=MI_recs[i],T_diff[i],T_ref=T_ref,c_ratio=c_ratio[i]))[1]
  } # i loop, MI correction
}
rm(T_diff,T_rec,T_ref,CO2_eq,CO2,c_ratio)
#####
#periods filtering
time_core <- as.numeric(dimnames(abs_recs)[[3]])
for (m in dimnames(abs_recs)[[1]]){
for (v in dimnames(abs_recs)[[2]]){
tszoo <- zoo(abs_recs[m,v,,1],order.by = time_core)
abs_recs[m,v,,'1000-10000'] <- gaussbandpass(tszoo,1000,10000)$filt
abs_recs[m,v,,'10000-500000'] <- gaussbandpass(tszoo,10000,500000)$filt
}
}
# library(palaeoSig)
# library(vegan)
# rands <- list()
# rands[['WA']]<-randomTF(sqrt(mdata$mp), mdata$mc[,vars], sqrt(fp), n = 200, WA, mono=T, ord = cca)
# rands[['WAPLS']]<-randomTF(sqrt(mdata$mp), mdata$mc[,vars], sqrt(fp), n = 200, WAPLS, ord = cca)
# rands[['MAT']]<-randomTF(mdata$mp, mdata$mc[,vars], fp, n = 200, MAT, ord = cca)
# sigs <- array(dim=c(3,5))
# for(i in c(1:3)){
# sigs[i,]<-rands[[i]]$sig
# }
# ## still almos significant, not doing conditionings cause is a SBORO


#### Doing corrplots



widthp = 9
razi = 0.79
cex.site.names=1.1
cex.text<-1.4
cex.lab <- 2.2
if(T){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/corr_of_varsMNT_absurd_experiment_all_models.pdf"),bg= "transparent", width = widthp, height = (widthp*razi))
  p<-'allts'
  periods <- c('allts','1000-10000','10000-500000')
  textlegend <- c('All TS','Millennial','Orbital')
  par(mfrow=c(3,3), mar=c(2.5,2.5,0,0), oma = c(0,2,2,0.1))
  for (pi in c(1:length(periods))){
    print(periods[pi])
    
    modern_cors <- cor(mdata$mc[,vars],mdata$mc[,vars])
    modern_cors<- rbind(modern_cors[1,],modern_cors)
    modern_cors<- cbind(modern_cors[,1],modern_cors)
    rownames(modern_cors)[1] <- 'MI';colnames(modern_cors)[1]<-'MI'
    for (m in models){
      
      vorder <- c(vars[1],"MI_unc",vars[2:length(vars)])
      foss_cors<-cor(t(abs_recs[m,vorder,,periods[pi]]),t(abs_recs[m,vorder,,periods[pi] ]))
      dimnames(foss_cors) <- list(c("MI_corr",vars),c("MI_corr",vars))
      
      combined.cors <- array(NA,dim=dim(foss_cors),dimnames = list(dimnames(modern_cors)[[1]],dimnames(foss_cors)[[2]]))
      combined.cors[lower.tri(combined.cors)] <- foss_cors[lower.tri(foss_cors)]
      # up tri modern
      combined.cors[upper.tri(combined.cors)] <- modern_cors[upper.tri(modern_cors)]
      combined.cors <- combined.cors[-1,]
      plot(combined.cors, key=NULL,digits = 2,
           col=corrcol(20),breaks = seq(-1,1,by=0.1), main='',xaxt='n', cex.axis=cex.site.names,na.print = F,
           ylab='', cex.lab=cex.lab,xlab='')
    }
  }
  p3 <- c(0.18,0.5,0.9)
  for (i in c(1:length(models))){
    mtext(models[i],line=0,outer = T,adj=p3[i],cex=cex.text)
  }
  for (i in c(1:length(periods))){
    mtext(textlegend[i],side=2,line=0,outer = T,adj=rev(p3)[i],cex=cex.text)
  }
  mtext(s,line=0,outer = T,adj=0,cex=cex.text*1.3)
  dev.off()
  
} #if T
#####




#### with mat correction
widthp = 9
razi = 0.79
cex.site.names=1.1
cex.text<-1.4
cex.lab <- 2.2
if(T){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/corr_of_varsMNT_absurd_experiment_all_models_MAT_adjusted.pdf"),bg= "transparent", width = widthp, height = (widthp*razi))
  p<-'allts'
  periods <- c('allts','1000-10000','10000-500000')
  textlegend <- c('All TS','Millennial','Orbital')
  par(mfrow=c(3,3), mar=c(2.5,2.5,0,0), oma = c(0,2,2,0.1))
  for (pi in c(1:length(periods))){
    print(periods[pi])
    

    for (m in models){
        
      if (m == 'MAT'){
        modern_cors<- mat_moderncors
      } else {    modern_cors <- cor(mdata$mc[,vars],mdata$mc[,vars])
      }
      modern_cors<- rbind(modern_cors[1,],modern_cors)
      modern_cors<- cbind(modern_cors[,1],modern_cors)
      rownames(modern_cors)[1] <- 'MI';colnames(modern_cors)[1]<-'MI'
      
      vorder <- c(vars[1],"MI_unc",vars[2:length(vars)])
      foss_cors<-cor(t(abs_recs[m,vorder,,periods[pi]]),t(abs_recs[m,vorder,,periods[pi] ]))
      dimnames(foss_cors) <- list(c("MI_corr",vars),c("MI_corr",vars))
      
      combined.cors <- array(NA,dim=dim(foss_cors),dimnames = list(dimnames(modern_cors)[[1]],dimnames(foss_cors)[[2]]))
      combined.cors[lower.tri(combined.cors)] <- foss_cors[lower.tri(foss_cors)]
      # up tri modern
      combined.cors[upper.tri(combined.cors)] <- modern_cors[upper.tri(modern_cors)]
      combined.cors <- combined.cors[-1,]
      plot(combined.cors, key=NULL,digits = 2,
           col=corrcol(20),breaks = seq(-1,1,by=0.1), main='',xaxt='n', cex.axis=cex.site.names,na.print = F,
           ylab='', cex.lab=cex.lab,xlab='')
    }
  }
  p3 <- c(0.18,0.5,0.9)
  for (i in c(1:length(models))){
    mtext(models[i],line=0,outer = T,adj=p3[i],cex=cex.text)
  }
  for (i in c(1:length(periods))){
    mtext(textlegend[i],side=2,line=0,outer = T,adj=rev(p3)[i],cex=cex.text)
  }
  mtext('Contr.MNT',line=0,outer = T,adj=-0.02,cex=cex.text*1.3)
  dev.off()
  
} #if T
#####









#### only WAPLS

  widthp = 10
  razi = 3.5
  cex.site.names=1.1
  cex.text<-1.6
  cex.lab <- 2.2
  adj.site.lab <- -0.02
if(T){
  pdf(paste0(basedrive,"/sirius/plots/plot_thesis/corr_of_varsMNT_absurd_experiment.pdf"),bg= "transparent", width = widthp, height = (widthp/razi))
  p3 <- c(0.27,0.6,0.99)
  periods <- c('allts','1000-10000','10000-500000')
  textlegend <- c('All TS','Millennial','Orbital')
  par(mfrow=c(1,3), mar=c(2.3,2.5,0,0), oma = c(0,2,2.6,0.1))
  for (pi in c(1:length(periods))){
    print(periods[pi])
    
    modern_cors <- cor(mdata$mc[,vars],mdata$mc[,vars])
    modern_cors<- rbind(modern_cors[1,],modern_cors)
    modern_cors<- cbind(modern_cors[,1],modern_cors)
    rownames(modern_cors)[1] <- 'MI';colnames(modern_cors)[1]<-'MI'
    for (m in models[2]){
      
      vorder <- c(vars[1],"MI_unc",vars[2:length(vars)])
      foss_cors<-cor(t(abs_recs[m,vorder,,periods[pi]]),t(abs_recs[m,vorder,,periods[pi] ]))
      dimnames(foss_cors) <- list(c("MI_corr",vars),c("MI_corr",vars))

      combined.cors <- array(NA,dim=dim(foss_cors),dimnames = list(dimnames(modern_cors)[[1]],dimnames(foss_cors)[[2]]))
      combined.cors[lower.tri(combined.cors)] <- foss_cors[lower.tri(foss_cors)]
      # up tri modern
      combined.cors[upper.tri(combined.cors)] <- modern_cors[upper.tri(modern_cors)]
      combined.cors <- combined.cors[-1,]
      plot(combined.cors, key=NULL,digits = 2,
           col=corrcol(20),breaks = seq(-1,1,by=0.1), main='',xaxt='n', cex.axis=cex.site.names,na.print = F,
           ylab='', cex.lab=cex.lab,xlab='')
    }
  }
  mtext('WAPLS',side=2,line=0,outer = T,adj=0.5,cex=cex.text)
  for (i in c(1:length(periods))){
    mtext(textlegend[i],side=3,line=0,outer = T,adj=p3[i],cex=cex.text)
  }
  mtext('Contr.MNT',line=0.5,outer = T,adj=adj.site.lab,cex=cex.text*1.2)
  dev.off()
}  
  #####
  



  
  
  
