# initial SHL inspection from fossil_pollen_characterization_v2.R
load(paste0(basedrive, "/sirius/datasets/SHL_Cao_reconstructions/SHL_moderndata.RData"))
CAO_climate <- mod.clim
CAO_prc <- mod.poll
SHL_prc <- foss.poll
rm(mod.poll.meta,mod.poll,foss.time,mod.clim)

SHL_prc <- foss.poll

dopca_fossil_and_modern<-function(mp,mc,fp,fcoord,legenda = T, titolo='',FMclassif = F, dist=20000,abovelat =0, min.year=NA, max.year=NA,removepercentagebelow95 =F)
{ 
  if(is.na(min.year)){min.year <- min(as.numeric(rownames(fp)))}
  if(is.na(max.year)){max.year <- max(as.numeric(rownames(fp)))}
  
  mask_mis <- as.numeric(rownames(fp)) >= min.year & as.numeric(rownames(fp)) <= max.year
  fp <- fp[mask_mis,]
  mask_distance <- distGeo(fcoord[-3],cbind(mc$Longitude,mc$Latitude)) < (dist*1e+3)
  only_above <- mc$Latitude >abovelat
  mask_sites <- mask_distance & only_above
  
  mp <- mp[mask_sites, colnames(fp)[which(colnames(fp) %in% colnames(mp))]]
  fp <- fp[, colnames(fp)[which(colnames(fp) %in% colnames(mp))]]
  all(colnames(mp) == colnames(fp))
  lats <- latclass(mc$Latitude[mask_sites])
  ## maybe the very two different clustering are due to the precentages which are no more summing up to 100
  
  if (removepercentagebelow95){
    lats <- lats[rowSums(mp)>95]
    mp<-mp[rowSums(mp)>95,]
  }
  allp <- rbind(mp,fp)
  allp <- allp[,which(colSums(allp)!=0)]
  
  pcafp <- prcomp(x = sqrt(allp), scale = TRUE) # base
  
  df.ft <- data.frame(space_time =  c(lats , assign_MIS(rownames(fp))))
  df.ft$PC1 <- pcafp$x[,1]
  df.ft$PC2 <- pcafp$x[,2]
  samples <- c(rep("Modern",dim(mp)[1]), rep("Fossil",dim(fp)[1])) #for FMclassif=T
  PC1_variance_explained <- round(100*pcafp$sdev[1]^2/sum(pcafp$sdev^2), digits = 2)
  PC2_variance_explained <- round(100*pcafp$sdev[2]^2/sum(pcafp$sdev^2), digits = 2)
  
  if(FMclassif){
    ggplot(df.ft, aes(x=PC1, y=PC2, color = samples)) +geom_point(show.legend=legenda) + xlab(paste("PC1",PC1_variance_explained,"%")) +
      ylab(paste("PC2",PC2_variance_explained,"%")) + coord_fixed(ratio = PC2_variance_explained/PC1_variance_explained) + ggtitle(titolo)
  } else {    ggplot(df.ft, aes(x=PC1, y=PC2, color = space_time)) +geom_point(show.legend=legenda) + xlab(paste("PC1",PC1_variance_explained,"%")) +
      ylab(paste("PC2",PC2_variance_explained,"%")) + coord_fixed(ratio = PC2_variance_explained/PC1_variance_explained)+ ggtitle(titolo)
  }
}

mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
Holo <- 11500

coord_MNT <- c(15.605,40.931,656)
coord_SHL <- c(126.6,42.2833,797)
pdf(paste0(basedrive,'/sirius/plots/pollen_characterization/SHL_pollen_clustering_with_modern_all_sites.pdf'),height=6.29,width=13.1)
grid.arrange(
  dopca_fossil_and_modern(titolo='SHL all core, all CAO points', FMclassif = T,mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL)
  ,
  dopca_fossil_and_modern(titolo='removed modern with rowsum <95', FMclassif = T,mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, removepercentagebelow95 = T)
  ,
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, legenda = F),
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL,removepercentagebelow95 = T)
  ,
  ncol=2,nrow=2
)
dev.off()
# SHL Holocene, various restrict

pdf(paste0(basedrive,'/sirius/plots/pollen_characterization/SHL_pollen_clustering_with_modern_HOLOCENE.pdf'),height=6.29,width=26.2)
grid.arrange(
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                          min.year = 0,max.year = Holo, dist = 800,
                          titolo='SHL Holocene, 800km modern sites',legenda=T)
  , 
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                          min.year = 0,max.year = Holo, dist = 1150,
                          titolo='SHL Holocene, 1150km modern sites',legenda=T)
  , 
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                          min.year = 0,max.year = Holo, dist = 1500,
                          titolo='SHL Holocene, 1500km modern sites',legenda=T)
  , 
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                          min.year = 0,max.year = Holo,
                          titolo='SHL Holocene, all modern sites',legenda=T)
  
  
  ,dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                           min.year = 0,max.year = Holo, dist = 800,
                           titolo='removed <95%',removepercentagebelow95 = T,legenda=T)
  ,
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                          min.year = 0,max.year = Holo, dist = 1150,
                          titolo='removed <95%',removepercentagebelow95 = T,legenda=T)
  , 
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                          min.year = 0,max.year = Holo, dist = 1500,
                          titolo='removed <95%',removepercentagebelow95 = T,legenda=T)
  , 
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                          min.year = 0,max.year = Holo,
                          titolo='removed <95%',removepercentagebelow95 = T,legenda=T)
  ,ncol=4,nrow=2)
dev.off()

### Probably the very different cluster is due to batch effects!! 

pdf(paste0(basedrive,'/sirius/plots/pollen_characterization/SHL_pollen_clustering_with_modern_LGP.pdf'),height=6.29,width=26.2)
grid.arrange(
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                          min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 1000,
                          titolo='SHL MIS2-5, 1000km modern sites',legenda=T,removepercentagebelow95 = F),
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                          min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 2000,
                          titolo='SHL MIS2-5, 2000km modern sites',legenda=T,removepercentagebelow95 = F),
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                          min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 3000,
                          titolo='SHL MIS2-5, 3000km modern sites',legenda=T,removepercentagebelow95 = F),
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                          min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 4000,
                          titolo='SHL MIS2-5, 4000km modern sites',legenda=T,removepercentagebelow95 = F),
  
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                          min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 1000,
                          titolo='removed <95%',legenda=T, removepercentagebelow95 = T),
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                          min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 2000,
                          titolo='removed <95%',legenda=T, removepercentagebelow95 = T),
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                          min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 3000,
                          titolo='removed <95%',legenda=T, removepercentagebelow95 = T),
  dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                          min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 4000,
                          titolo='removed <95%',legenda=T, removepercentagebelow95 = T),
  ncol=4,nrow=2)
dev.off()


#### Batch corrections!

# dopca_fossil_and_modern(mp=CAO_prc,mc=CAO_climate,fp=fpshllgp[40,],fcoord=coord_SHL, 
#                         min.year = mis_transitions[2],max.year = mis_transitions[5],
#                         titolo=as.numeric(rownames(fpshllgp[i,])),legenda=F, removepercentagebelow95 = F, FMclassif = T)

#inspect fot batch effect? 

allplist <- createfossilandmodern_pollen_dataset(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                                                 min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 6000, abovelat=0,
                                                 removepercentagebelow95 = F)
pca_of_allp(allplist[[1]],allplist[[2]],allplist[[3]],FMclassif = T,sqrt = T) 


allpbatched <- removeBatchEffect(log(t(allplist[[1]])+1),allplist[[3]]) # 2 batches one fossil one modern

hist(rowSums(log(allplist[[1]]+1)))
hist(colSums(allpbatched))

pca_of_allp(t(allpbatched),allplist[[2]],allplist[[3]],FMclassif = F,sqrt = F) 

# with batches for each modern point is not really working... 
# ismodern <- (allplist[[3]] == "Modern")
# nmod <- sum(ismodern)
# nfos <- sum(allplist[[3]]=="Fossil")
# length(allplist[[3]])==nfos+nmod
# library(stringi)
# modbatches <- stri_rand_strings(nmod, 30, pattern = "[A-Za-z0-9]")
# length(levels(factor(modbatches))) == nmod
# batchs <- c(rep("Fossil",sum(allplist[[3]]=="Fossil")),modbatches) # 1 batch for fossil many different batchs for the others
# allpbatched2 <- removeBatchEffect(log(t(allplist[[1]])+1),batchs)
# pca_of_allp(t(allpbatched2),allplist[[2]],allplist[[3]],FMclassif = T,sqrt = F) 
# 
# View(allplist[[3]])
# 
# pcafp <- prcomp(x = t(allpbatched2), scale = TRUE)
# 
# df.ft <- data.frame(space_time =  allplist[[2]])
# df.ft$PC1 <- pcafp$x[,1]
# df.ft$PC2 <- pcafp$x[,2]
# PC1_variance_explained <- round(100*pcafp$sdev[1]^2/sum(pcafp$sdev^2), digits = 2)
# PC2_variance_explained <- round(100*pcafp$sdev[2]^2/sum(pcafp$sdev^2), digits = 2)
# 
# ggplot(df.ft, aes(x=PC1, y=PC2, color = allplist[[3]])) +geom_point() 
# + xlab(paste("PC1",PC1_variance_explained,"%")) +
#   ylab(paste("PC2",PC2_variance_explained,"%")) + coord_fixed(ratio = PC2_variance_explained/PC1_variance_explained) + ggtitle(titolo)
# cols=c(rep("black",nmod),rep("red",nfos))
# 
# plot(df.ft$PC1,df.ft$PC2, col = cols)

pdf(paste0(basedrive,'/sirius/plots/pollen_characterization/SHL_pollen_clustering_with_modern_HOLOCENE_Batch_corr.pdf'),height=6.29,width=26.2)
allplistH8 <- createfossilandmodern_pollen_dataset(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                                                   min.year = 0,max.year = Holo, dist = 800)
allpbatchedH8 <- removeBatchEffect(log(t(allplistH8[[1]])+1),allplistH8[[3]]) # 2 batches one fossil one modern
allplistH11 <- createfossilandmodern_pollen_dataset(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                                                    min.year = 0,max.year = Holo, dist = 1150)
allpbatchedH11 <- removeBatchEffect(log(t(allplistH11[[1]])+1),allplistH11[[3]]) # 2 batches one fossil one modern
allplistH15 <- createfossilandmodern_pollen_dataset(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                                                    min.year = 0,max.year = Holo, dist = 1500)
allplistHall <- createfossilandmodern_pollen_dataset(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                                                     min.year = 0,max.year = Holo)
allpbatchedH15 <- removeBatchEffect(log(t(allplistH15[[1]])+1),allplistH15[[3]]) 
allpbatchedHall <- removeBatchEffect(log(t(allplistHall[[1]])+1),allplistHall[[3]])
grid.arrange(  
  pca_of_allp(allplistH8[[1]],allplistH8[[2]],allplistH8[[3]],FMclassif = F,sqrt = T, titolo='SHL Holocene, 800km modern sites') 
  ,pca_of_allp(allplistH11[[1]],allplistH11[[2]],allplistH11[[3]],FMclassif = F,sqrt = T, titolo='SHL Holocene, 1150km modern sites') 
  ,pca_of_allp(allplistH15[[1]],allplistH15[[2]],allplistH15[[3]],FMclassif = F,sqrt = T, titolo='SHL Holocene, 1500km modern sites') 
  ,pca_of_allp(allplistHall[[1]],allplistHall[[2]],allplistHall[[3]],FMclassif = F,sqrt = T, titolo='SHL Holocene, all modern sites') 
  
  
  ,pca_of_allp(t(allpbatchedH8),allplistH8[[2]],allplistH8[[3]],FMclassif = F,sqrt = F, titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH11),allplistH11[[2]],allplistH11[[3]],FMclassif = F,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH15),allplistH15[[2]],allplistH15[[3]],FMclassif = F,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedHall),allplistHall[[2]],allplistHall[[3]],FMclassif = F,sqrt = F,titolo = 'batch corr') 
  ,ncol=4,nrow=2)
dev.off()

pdf(paste0(basedrive,'/sirius/plots/pollen_characterization/SHL_pollen_clustering_with_modern_LGP_Batch_corr.pdf'),height=6.29*3/2,width=26.2)
allplistH8 <- createfossilandmodern_pollen_dataset(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                                                   min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 1000)
allpbatchedH8 <- removeBatchEffect(log(t(allplistH8[[1]])+1),allplistH8[[3]]) # 2 batches one fossil one modern
allplistH11 <- createfossilandmodern_pollen_dataset(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                                                    min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 2000)
allpbatchedH11 <- removeBatchEffect(log(t(allplistH11[[1]])+1),allplistH11[[3]]) # 2 batches one fossil one modern
allplistH15 <- createfossilandmodern_pollen_dataset(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                                                    min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 3000)
allplistHall <- createfossilandmodern_pollen_dataset(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL, 
                                                     min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 4000)
allpbatchedH15 <- removeBatchEffect(log(t(allplistH15[[1]])+1),allplistH15[[3]]) 
allpbatchedHall <- removeBatchEffect(log(t(allplistHall[[1]])+1),allplistHall[[3]])
grid.arrange(  
  pca_of_allp(allplistH8[[1]],allplistH8[[2]],allplistH8[[3]],FMclassif = F,sqrt = T, titolo='SHL Holocene, 1000km modern sites') 
  ,pca_of_allp(allplistH11[[1]],allplistH11[[2]],allplistH11[[3]],FMclassif = F,sqrt = T, titolo='SHL Holocene, 2000km modern sites') 
  ,pca_of_allp(allplistH15[[1]],allplistH15[[2]],allplistH15[[3]],FMclassif = F,sqrt = T, titolo='SHL Holocene, 3000km modern sites') 
  ,pca_of_allp(allplistHall[[1]],allplistHall[[2]],allplistHall[[3]],FMclassif = F,sqrt = T, titolo='SHL Holocene, 4000km modern sites') 
  
  
  ,pca_of_allp(t(allpbatchedH8),allplistH8[[2]],allplistH8[[3]],FMclassif = F,sqrt = F, titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH11),allplistH11[[2]],allplistH11[[3]],FMclassif = F,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH15),allplistH15[[2]],allplistH15[[3]],FMclassif = F,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedHall),allplistHall[[2]],allplistHall[[3]],FMclassif = F,sqrt = F,titolo = 'batch corr') 
  
  ,pca_of_allp(t(allpbatchedH8),allplistH8[[2]],allplistH8[[3]],FMclassif = T,sqrt = F, titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH11),allplistH11[[2]],allplistH11[[3]],FMclassif = T,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH15),allplistH15[[2]],allplistH15[[3]],FMclassif = T,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedHall),allplistHall[[2]],allplistHall[[3]],FMclassif = T,sqrt = F,titolo = 'batch corr') 
  
  
  ,ncol=4,nrow=3)
dev.off()

pdf(paste0(basedrive,'/sirius/plots/pollen_characterization/SHL_pollen_clustering_with_modern_all_sites_Batch_corr.pdf'),height=6.29*3/2,width=13.1)
allplist <- createfossilandmodern_pollen_dataset(mp=CAO_prc,mc=CAO_climate,fp=foss.poll,fcoord=coord_SHL)
allpbatched <- removeBatchEffect(log(t(allplist[[1]])+1),allplist[[3]]) # 2 batches one fossil one modern
grid.arrange(
  pca_of_allp(allplist[[1]],allplist[[2]],allplist[[3]],FMclassif = F,sqrt = T, titolo='SHL all, all sites') 
  ,pca_of_allp(t(allpbatched),allplist[[2]],allplist[[3]],FMclassif = F,sqrt = F, titolo = 'batch corr',legenda = F) 
  ,pca_of_allp(t(allpbatched),allplist[[2]],allplist[[3]],FMclassif = T,sqrt = F, titolo = 'batch corr') 
  ,
  ncol=1, nrow=3
)
dev.off()
