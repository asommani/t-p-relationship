### DO similar stuff to Monticchio fossil pollen as Kira did for SHL

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"

library(ggplot2)
library(rioja)
library(vegan)
library(scales)
library(ggfortify)


options(scipen=999)

load(paste0(basedrive, "/sirius/datasets/MT_fossil_data/SHL_fossil.RData"))
load(paste0(basedrive, "/sirius/datasets/SHL_Cao_reconstructions/SHL_moderndata.RData"))


load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))
rm(EMPD_climate_meta,EMPD_prc,EMPD_selected_subsets)
load(paste0(basedrive, "/sirius/datasets/MT_fossil_data/LIT_fossil.RData"))
rm(LIT_foss.poll.cnt)
load(paste0(basedrive, "/sirius/datasets/MT_fossil_data/TUL_fossil.RData"))
rm(TUL_foss.poll.cnt)
load(paste0(basedrive, "/sirius/datasets/MT_fossil_data/FAR_fossil.RData"))
rm(FAR_foss.poll.cnt)

assign_MIS <- function(years_vector){
  age = c()
  for (x in years_vector){
    if(x > 11500 & x <= 12800){age<-c(age,"MIS1 Younger Dyras")}
    else if(x <= 14500){ age<-c(age,"MIS1")}
    else if(x > 14500 & x <= 19000){age<- c(age, "MIS2")}
    else if(x >19000& x<=26500){age<-c(age,"MIS2 Last Glacial Maximum")}
    else if(x > 26500 & x <= 29000){age<- c(age, "MIS2")}
    else if(x > 29000 & x <= 57000){age<- c(age, "MIS3")}
    else if(x > 57000 & x <= 73500){age<- c(age, "MIS4")}
    else if(x > 73500){age<- c(age, "MIS5")}
    #else if(x > 71000 & x<= 84740){age<- c(age, "MIS5a")}
    #else if(x > 84740 & x<= 92840){age<- c(age, "MIS5b")}
    #else if(x > 92840 & x<= 105920){age<- c(age, "MIS5c")}
  }
  return(age)
}

# fp <- FAR_foss.poll.prc
# name <- 'FAR'
# plots <- TRUE
# ########### 
# # 
# ft <- as.numeric(rownames(fp))
# relp <- which(colSums(fp) > 0.08*length(ft)) #% 32 relevant taxa
# 

######## Already done
# if (plots){pdf(paste0(basedrive,'/sirius/temp/plots/stratplot_',name,'.pdf'),height=7,width=10)}
# strat.plot(
#   fp[, relp],
#   yvar = ft,
#   scale.percent = FALSE,
#   y.rev = TRUE
# )
# if (plots){dev.off()}
# 
# if (plots){png(filename = paste0(basedrive,'/sirius/temp/plots/decorana_',name,'.png'),height=700,width=700)}
# plot(decorana(sqrt(fp[,relp])))
# if (plots){dev.off()}
# #%Detrended Correspondence Analysis And Basic Reciprocal Averaging; from vegan package
# #% DCA is a multivariate statistical technique widely used by ecologists
# #% to find the main factors or gradients in large, species-rich but usually sparse data matrices
# #% that typify ecological community data. DCA is frequently used to suppress artifacts inherent
# #% in most other multivariate analyses when applied to gradient data.
# 
# pcafp <- prcomp(x = sqrt(fp[, relp]), scale = TRUE) # base
# #% why square root? ==> Anscombe transform & regularize data (get around the overabbundant taxas)
# rdafp <- rda(sqrt(fp))  # pca with all taxa
# ccafp <- cca(sqrt(fp)) # correspondence analysis
# ##% The functions rda & cca, from the vegan package, performs respectively
# ##% Canonical Correspondence Analysis (CCA) and Redundancy Analysis (RDA).
# ##% CCA & RDA are canonical analyses: canonical analysis combines the concepts of ordination and regression,
# ##% and involve a response matrix Y and a explanatory matrix X. (also called constrained ordination)
# ##% However in the vegan package there it is the possibility to just feed to
# ##% the functions rda & cca only one data matrix: in this case only the ordination
# ##% will be performed.
# ##% This means that, feeded with only one data matrix,
# ##% rda(x) will only perform the pca of the matrix (rda is based on Eucledian distance)
# ##% and cca(x) will only perform the correspondence analysis (cca is based on chi squared distance)
# if (plots){png(filename = paste0(basedrive,'/sirius/temp/plots/CCA_',name,'.png'),height=700,width=700)}
# plot(ccafp)
# text(ccafp, display = "species", select = colSums(fp)>100,col=alpha("blue",0.4))
# title(paste0('CCA, ',name,' species colSums > 100'))
# if (plots){dev.off()}
# 
# if (plots){png(filename = paste0(basedrive,'/sirius/temp/plots/RDA_screeplot_',name,'.png'),height=700,width=700)}
# screeplot(rdafp,bstick=TRUE)
# if (plots){dev.off()}
# if (plots){png(filename = paste0(basedrive,'/sirius/temp/plots/PCA_screeplot_',name,'.png'),height=700,width=700)}
# screeplot(pcafp,bstick=TRUE)
# if (plots){dev.off()}
# if (plots){png(filename = paste0(basedrive,'/sirius/temp/plots/PCA_biplot_',name,'.png'),height=700,width=700)}
# biplot(pcafp)
# if (plots){dev.off()}
# 
# #summary(ccafp)
# #summary(rdafp)
# #summary(pcafp)
# 
# if (plots){pdf(paste0(basedrive,'/sirius/temp/plots/PCA_components_',name,'.pdf'),height=9,width=9)}
# par(mfrow = c(3, 1))
# plot(ft, pcafp$x[, 1], type = "l",main = paste0('PCA 1st comp sdev=',round(pcafp$sdev[1],2)),xlim = c(100000,0))
# plot(ft, pcafp$x[, 2], type = "l",xlim = c(100000,0),main = paste0('PCA 2nd comp sdev=',round(pcafp$sdev[2],2)))
# plot(ft, pcafp$x[, 3], type = "l",xlim = c(100000,0),main = paste0('PCA 3rd comp sdev=',round(pcafp$sdev[3],2)))
# if (plots){dev.off()}

###########

load(paste0(basedrive, "/sirius/datasets/MT_fossil_data/MNT_fossil.RData"))


fp <- SHL_foss.poll
name <- 'SHL'
plots <- TRUE
########### 
# 
ft <- as.numeric(rownames(fp))
relp <- which(colSums(fp) > 0.05*length(ft)) #% 32 relevant taxa




pcafp <- prcomp(x = sqrt(fp[, relp]), scale = TRUE) # base
pcafpt <- prcomp(x= t(fp[,relp]), scale=FALSE)

df.relp <- data.frame(Taxas = names(relp))

if (plots){pdf(paste0(basedrive,'/sirius/temp/plots/trans_PCA_trees_',name,'.pdf'),height=7,width=9)}
autoplot(pcafpt, data = df.relp,  colour = 'Taxas', label= TRUE, label.size=3, shape=3)
if (plots){dev.off()}

df.fp <- data.frame(fp[,relp])
df.ft <- data.frame(years_ago = ft)
df.ft$ages <- assign_MIS(df.ft$years_ago)

if (plots){pdf(paste0(basedrive,'/sirius/temp/plots/PCA_ages_relev_taxa',name,'.pdf'),height=7,width=9)}
autoplot(prcomp(sqrt(fp[,relp]), scale=FALSE), data = df.ft, colour="ages", label=TRUE,shape=FALSE)
if (plots){dev.off()}

if (plots){pdf(paste0(basedrive,'/sirius/temp/plots/PCA_ages_all_taxa',name,'.pdf'),height=7,width=9)}
autoplot(prcomp(sqrt(fp), scale = FALSE), data = df.ft, colour="ages", label=TRUE,shape=FALSE)
if (plots){dev.off()}


df.ft$PC1 <- pcafp$x[,1]
df.ft$PC2 <- pcafp$x[,2]
PC1_variance_explained <- round(100*pcafp$sdev[1]^2/sum(pcafp$sdev^2), digits = 2)
PC2_variance_explained <- round(100*pcafp$sdev[2]^2/sum(pcafp$sdev^2), digits = 2)

if (plots){pdf(paste0(basedrive,'/sirius/temp/plots/PCA_ages_relev_taxa_fixed_ratio',name,'.pdf'),height=7,width=9)}
ggplot(df.ft, aes(x=PC1, y=PC2, color = ages)) +
  geom_point()  + ggtitle(paste0("PCA fixed axis ratio, restrited up to ",round(0.08*length(ft),0))) + xlab(paste("PC1",PC1_variance_explained,"%")) +
  ylab(paste("PC2",PC2_variance_explained,"%")) + coord_fixed(ratio = PC2_variance_explained/PC1_variance_explained)
if (plots){dev.off()}


ggplot(df.ft, aes(x=PC1, y=PC2, color = ages)) +
  geom_text(label=round(df.ft$years_ago*0.001,0))  + ggtitle(paste0("PCA fixed axis ratio, restrited up to ",round(0.08*length(ft),0))) + xlab(paste("PC1",PC1_variance_explained,"%")) +
  ylab(paste("PC2",PC2_variance_explained,"%")) + coord_fixed(ratio = PC2_variance_explained/PC1_variance_explained)

