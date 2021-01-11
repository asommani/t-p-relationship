##### Correlations
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.

basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
library(RColorBrewer)
library(nest)
library(corrplot)
library('plot.matrix')
library(fields)
defaultpar <- par()
options(warn=-1)

#### import data
source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))
load(file=paste0(basedrive,'/sirius/data/Processed_data/Analysis/Equidistant_and_Spectrum.Rdata'))
load(file= paste0(basedrive, "/sirius/datasets/Events/EVENTS.Rdata"))
Ps <-  c("MI","Pann","Pdjf","Pjja","Pmam","Pson","MPWA","MPCO","MPWT","MPDR")
Ts=c("Tann","Tdjf","Tjja","Tmam","Tson","MTWA","MTCO","MTWT","MTDR")
climate_variables <-  c("MI","Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")
var_cor_anal  <- climate_variables[1:11]
gbfilters =  c('allts','<1000','<2000','>100','>500','>1000','>2000','>5000','>10000','100-1000',
               '500-1000','1000-10000','2000-10000','3000-10000','5000-10000',
               '7000-10000','10000-500000')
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
# plot mtrix example: 
# par(mar=c(3,3,0.5,4))
# a<-matrix(seq(-1,1,length.out = 20),nrow=5)
# rownames(a)<- rep('a',5)
# colnames(a)<- rep('b',4)
# plot(a, col=corrcol(10), main='',xaxt='n', cex.axis=1.3) # remove colorbar with key=NULL
#############################################################################################################
## START

# create array with filtered frequencies
#####
MI_corrections[[s]] -> MI_corr_site
all_recons[[s]] -> all_recons_site
low_filters <- c(100,500,1000,2000,3000,5000,7000,10000)
high_filters <- c(rep(1000,2),rep(10000,5),500000)
if (file.exists(file= paste0(basedrive,'/sirius/data/Processed_data/Analysis/lfiltar.rds'))){
  lfiltar<- readRDS(file= paste0(basedrive,'/sirius/data/Processed_data/Analysis/lfiltar.rds'))
  } else {
  lfiltar<-list()
  for (s in sites){
  lfiltar[[s]] <- filter_array(all_recons[[s]],MI_corrections[[s]])
  }
  saveRDS(lfiltar, file= paste0(basedrive,'/sirius/data/Processed_data/Analysis/lfiltar.rds'))
  }

# millennial_ts_osc. plot
#####
cexi=1.5
widthp = 8
razi = 1.414
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/millennial_ts_oscillations.pdf"),bg= "transparent", width = widthp, height = (widthp*razi))
millennial <- T
autoplace <- T
bp <- '1000-10000'
par(mfrow=c(7,3), mar=c(0.1,0.1,0.1,0.1), cex.axis=cexi,oma=c(2.8,0,1.5,0))
r <- 1
#for (v in  varstoreconstr_list[[s]]){
for (v in  c('MI','Tann','Pann')){
for (s in sites){
  ylabel <- get_unit_of_measure(v)
  print(ylabel)
source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
r <- r+1
# plot extra vars
if ((v == 'Tann') & (s %in% c('MNT','LIT'))){
  if (s=='MNT'){
  v <- 'Tmam'
  ylabel <- get_unit_of_measure(v)
  print(ylabel)
  source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
  r <- r+1
  v<-'Tann'
  } else if (s=='LIT'){
    v <- 'Tdjf'
    ylabel <- get_unit_of_measure(v)
    print(ylabel)
    source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
    r <- r+1
  v<-'Tann'
  }
} 
if ((v=='Pann') & (s %in% c('SHL','MNT','FAR'))){
  if (s=='SHL'){
    v <- 'Pson'
    ylabel <- get_unit_of_measure(v)
    print(ylabel)
    source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
    r <- r+1
    v<-'Pann'
  } else if (s=='MNT'){
    v <- 'Pjja'
    ylabel <- get_unit_of_measure(v)
    print(ylabel)
    source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
    r <- r+1
    v<-'Pann'
    
  } else if (s=='FAR'){
    v <- 'Pdjf'
    ylabel <- get_unit_of_measure(v)
    print(ylabel)
    source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
    r <- r+1
    v<-'Pann'
    
  }

}
} #variables
}# sites
dev.off()
#####

# orbital ts osc. plot
#####
cexi=1.5
widthp = 8
razi = 1.414
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/orbital_ts_oscillations.pdf"),bg= "transparent", width = widthp, height = (widthp*razi))
r <- 1
millennial <- F
autoplace <- T

bp <- '10000-500000'
par(mfrow=c(7,3), mar=c(0.1,0.1,0.1,0.1), cex.axis=cexi,oma=c(2.8,0,1.5,0))

#for (v in  varstoreconstr_list[[s]]){
for (v in  c('MI','Tann','Pann')){
  for (s in sites){
    ylabel <- get_unit_of_measure(v)
    print(ylabel)
    source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
    r <- r+1
    # plot extra vars
    if ((v == 'Tann') & (s %in% c('MNT','LIT'))){
      if (s=='MNT'){
        v <- 'Tmam'
        ylabel <- get_unit_of_measure(v)
        print(ylabel)
        source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
        r <- r+1
        v<-'Tann'
      } else if (s=='LIT'){
        v <- 'Tdjf'
        ylabel <- get_unit_of_measure(v)
        print(ylabel)
        source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
        r <- r+1
        v<-'Tann'
      }
    } 
    if ((v=='Pann') & (s %in% c('SHL','MNT','FAR'))){
      if (s=='SHL'){
        v <- 'Pson'
        ylabel <- get_unit_of_measure(v)
        print(ylabel)
        source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
        r <- r+1
        v<-'Pann'
      } else if (s=='MNT'){
        v <- 'Pjja'
        ylabel <- get_unit_of_measure(v)
        print(ylabel)
        source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
        r <- r+1
        v<-'Pann'
        
      } else if (s=='FAR'){
        v <- 'Pdjf'
        ylabel <- get_unit_of_measure(v)
        print(ylabel)
        source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
        r <- r+1
        v<-'Pann'
        
      }
      
    }
  } #variables
}# sites
dev.off()
#####

cexi=1.5
widthp = 8
razi = 1.414
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/orbital_SHL_MNT.pdf"),bg= "transparent", width = widthp, height = (widthp*razi))
millennial <- F
autoplace <- F
r <- 1
bp <- '10000-500000'
par(mfrow=c(9,3), mar=c(0.1,0.1,0.1,0.1), cex.axis=cexi,oma=c(2.8,0,1.5,0))
#for (v in  varstoreconstr_list[[s]]){
for (v in  c('MI','Tann','Pann')){
  for (s in sites[1:2]){
    ylabel <- get_unit_of_measure(v)
    print(ylabel)
    source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
    if (r %in% c(1)){
        mtext(m, side=3, outer = F, line=0.1, adj = 0)
      }
   
    r <- r+1
    # plot extra vars
    if ((v == 'Tann') & (s %in% c('MNT','LIT'))){
      if (s=='MNT'){
        v <- 'Tmam'
        ylabel <- get_unit_of_measure(v)
        print(ylabel)
        source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
        r <- r+1
        v<-'Tann'
      } else if (s=='LIT'){
        v <- 'Tdjf'
        ylabel <- get_unit_of_measure(v)
        print(ylabel)
        source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
        r <- r+1
        v<-'Tann'
      }
    } 
    if ((v=='Pann') & (s %in% c('SHL','MNT','FAR'))){
      if (s=='SHL'){
        v <- 'Pson'
        ylabel <- get_unit_of_measure(v)
        print(ylabel)
        source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
        r <- r+1
        v<-'Pann'
      } else if (s=='MNT'){
        v <- 'Pjja'
        ylabel <- get_unit_of_measure(v)
        print(ylabel)
        source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
        r <- r+1
        v<-'Pann'

        
      } else if (s=='FAR'){
        v <- 'Pdjf'
        ylabel <- get_unit_of_measure(v)
        print(ylabel)
        source(file = paste0(basedrive,'/sirius/src/plots_thesis/sourced_plt/models_ts.R'))
        r <- r+1
        v<-'Pann'
        
      }

    } # models
  } #variables
}# sites
dev.off()

i <- 1 
v <- 'MI'
m <- 'WA'
period <- 'allts'
all(MI_corrections[[ sites[i] ]][[m]][[v]][['rec']]['pred',]==lfiltar[[sites[i]]][m,v,,period])

nexcf(MI_corrections[[ sites[1] ]][[m]][[v]][['rec']]['pred',],
      MI_corrections[[ sites[2] ]][[m]][[v]][['rec']]['pred',])

nexcf(lfiltar[[sites[1]]][m,v,,period],
      lfiltar[[sites[2]]][m,v,,period])

# create correlation matrix (initial version)
# lcorrmat_initial <- list()
# for  (m in c('MAT','WA','WAPLS')){
#   for  (v in c('MI','Tann','Pann')){
#     corrmat<- matrix(nrow = 5,ncol = 5, dimnames = list(sites,sites))
#     for (i in 1:5){
#       for (j in 1:5){
#         if (v == 'MI'){
#           corrmat[i,j] <-nexcf(MI_corrections[[ sites[i] ]][[m]][[v]][['rec']]['pred',],
#                                MI_corrections[[ sites[j] ]][[m]][[v]][['rec']]['pred',])
#         } else {
#           corrmat[i,j] <- nexcf(all_recons[[ sites[i] ]][[m]][[v]][['rec']]['pred',],
#                                 all_recons[[ sites[j] ]][[m]][[v]][['rec']]['pred',])
#         }
#       }
#     }
#     for (i in c(1:5)){
#       corrmat[i,i] <- 1
#     }
#     lcorrmat_initial[[m]][[v]] <- corrmat
#   }
# }

# create correlation matrix
list_corr <- function(lfiltar,period='allts'){
lcorrmat <- list()
for  (m in c('MAT','WA','WAPLS')){
  for  (v in c('MI','Tann','Pann')){
    corrmat<- matrix(nrow = 5,ncol = 5, dimnames = list(sites,sites))
    for (i in 1:5){
      for (j in 1:5){
          corrmat[i,j] <- nexcf(lfiltar[[sites[i]]][m,v,,period],
                                lfiltar[[sites[j]]][m,v,,period])
        
      }
    }
    for (i in c(1:5)){
      corrmat[i,i] <- 1 
    }
    lcorrmat[[m]][[v]] <- corrmat
  }
}
return(lcorrmat)
}

# test <- list_corr(lfiltar)
# all(test$MAT$MI == lcorrmat_initial$MAT$MI)
# all(corrs_between_sites_periods$allts$MAT$MI ==test$MAT$MI)

corrs_between_sites_periods <- list()
for (p in gbfilters){
corrs_between_sites_periods[[p]] <- list_corr(lfiltar,period = p)
}
#####
# plot correlation in sites, all ts
#####
widthp <- 10.5
razi <- 1.7
cex.site.names <- 1
cex.text <-1.2
for (p in gbfilters){
pdf(paste0(basedrive,"/sirius/plots/plot_thesis/gbfiltr_cors/corrplot_sites_",p,".pdf"), width = widthp, height = (widthp/razi))
par(mar=c(2,2,0.5,0.5), mfrow=c(3,4),xpd=F,oma=c(0,5,2,0))
for (v in c('MI','Tann','Pann')){
  cex.text =1.2
  plot(corrs_between_sites_periods[[p]][['WA']][[v]], key=NULL,digits = 2,
       col=corrcol(20),breaks = seq(-1,1,by=0.1), main='',xaxt='n', cex.axis=cex.site.names)
  if (v=='MI'){
    mtext(v,line=-1,outer = F,adj=-0.32,cex=cex.text*1.1)
  }else{
    mtext(v,line=-1,outer = F,adj=-0.52,cex=cex.text*1.1)
  }
  plot(corrs_between_sites_periods[[p]][['WAPLS']][[v]], key=NULL,digits = 2,
       col=corrcol(20),breaks = seq(-1,1,by=0.1), main='',xaxt='n', cex.axis=cex.site.names)
  plot(corrs_between_sites_periods[[p]][['MAT']][[v]], key=NULL,digits = 2,
       col=corrcol(20),breaks = seq(-1,1,by=0.1), main='',xaxt='n', cex.axis=cex.site.names)
  
  plot(NULL, xlim=c(0,1), ylim=c(0,1),axes = FALSE)
  image.plot(legend.only=T, zlim=c(-1,1), col=corrcol(100),legend.width=2,
             legend.shrink=1,legend.mar=c(60,0,0,0),cex=3, legend.cex=3)
  mtext('WA',line=0,outer = T,adj=0.13,cex=cex.text)
  mtext('WAPLS',line=0,outer = T,adj=0.4,cex=cex.text)
  mtext('MAT',line=0,outer = T,adj=0.65,cex=cex.text)
}
dev.off()
}
##### 

