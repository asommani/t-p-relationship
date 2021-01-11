# plotholocene(boelian)
# modern_pollen
# modern_climate
# fossil_pollen
# site_coord
# site_code (string)
# save_name
# plotLGP <- T
# plotall <- T
# above_latitude
#remove_the_artic_cycle 

### Probably the very different cluster is due to batch effects!! 


#### Batch corrections!
if (plotholocene){
pdf(paste0(basedrive,'/sirius/plots/pollen_characterization/',save_name,'_pollen_clustering_with_modern_HOLOCENE_Batch_corr.pdf'),height=6.29,width=26.2)
allplistH8 <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, 
                                                   min.year = 0,max.year = Holo, dist = 800 )
allpbatchedH8 <- removeBatchEffect(log(t(allplistH8[[1]])+1),allplistH8[[3]]) # 2 batches one fossil one modern
allplistH11 <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, 
                                                    min.year = 0,max.year = Holo, dist = 1150 )
allpbatchedH11 <- removeBatchEffect(log(t(allplistH11[[1]])+1),allplistH11[[3]]) # 2 batches one fossil one modern
allplistH15 <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, 
                                                    min.year = 0,max.year = Holo, dist = 1500 )
allplistHall <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, 
                                                     min.year = 0,max.year = Holo )
allpbatchedH15 <- removeBatchEffect(log(t(allplistH15[[1]])+1),allplistH15[[3]]) 
allpbatchedHall <- removeBatchEffect(log(t(allplistHall[[1]])+1),allplistHall[[3]])
grid.arrange(  
  pca_of_allp(allplistH8[[1]],allplistH8[[2]],allplistH8[[3]],FMclassif = F,sqrt = T, titolo=paste0(site_code,' Holocene, 800km modern sites')) 
  ,pca_of_allp(allplistH11[[1]],allplistH11[[2]],allplistH11[[3]],FMclassif = F,sqrt = T, titolo=paste0(site_code,' Holocene, 1150km modern sites')) 
  ,pca_of_allp(allplistH15[[1]],allplistH15[[2]],allplistH15[[3]],FMclassif = F,sqrt = T, titolo=paste0(site_code,' Holocene, 1500km modern sites')) 
  ,pca_of_allp(allplistHall[[1]],allplistHall[[2]],allplistHall[[3]],FMclassif = F,sqrt = T, titolo=paste0(site_code,' Holocene, all modern sites')) 
  
  ,pca_of_allp(t(allpbatchedH8),allplistH8[[2]],allplistH8[[3]],FMclassif = F,sqrt = F, titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH11),allplistH11[[2]],allplistH11[[3]],FMclassif = F,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH15),allplistH15[[2]],allplistH15[[3]],FMclassif = F,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedHall),allplistHall[[2]],allplistHall[[3]],FMclassif = F,sqrt = F,titolo = 'batch corr') 
  ,ncol=4,nrow=2)
dev.off()
}

# LGP
if (plotLGP){
pdf(paste0(basedrive,'/sirius/plots/pollen_characterization/',save_name,'_pollen_clustering_with_modern_LGP_Batch_corr.pdf'),height=6.29*4/2,width=26.2*6/4)
allplistH8 <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, 
                                                   min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 1000,above_latitude ,remove_artic_cicle = remove_the_artic_cycle )
allplistH11 <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, 
                                                    min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 2000 ,above_latitude,remove_artic_cicle = remove_the_artic_cycle )
allplistH15 <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, 
                                                    min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 3000 ,above_latitude,remove_artic_cicle = remove_the_artic_cycle )
allplistHall <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, 
                                                     min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 4000,above_latitude ,remove_artic_cicle = remove_the_artic_cycle )
allplistH500 <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, 
                                                    min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 5000 ,above_latitude,remove_artic_cicle = remove_the_artic_cycle )
allplistH600 <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, 
                                                    min.year = mis_transitions[2],max.year = mis_transitions[5], dist = 6000,above_latitude ,remove_artic_cicle = remove_the_artic_cycle )


allpbatchedH8 <- removeBatchEffect(log(t(allplistH8[[1]])+1),allplistH8[[3]]) # 2 batches one fossil one modern
allpbatchedH11 <- removeBatchEffect(log(t(allplistH11[[1]])+1),allplistH11[[3]]) # 2 batches one fossil one modern
allpbatchedH15 <- removeBatchEffect(log(t(allplistH15[[1]])+1),allplistH15[[3]]) 
allpbatchedHall <- removeBatchEffect(log(t(allplistHall[[1]])+1),allplistHall[[3]])
allpbatchedH500 <- removeBatchEffect(log(t(allplistH500[[1]])+1),allplistH500[[3]])
allpbatchedH600 <- removeBatchEffect(log(t(allplistH600[[1]])+1),allplistH600[[3]])
grid.arrange(  
  
  pca_of_allp(allplistH8[[1]],allplistH8[[2]],allplistH8[[3]],FMclassif = F,sqrt = T, titolo=paste0(site_code,', 1000km modern sites')) 
  ,pca_of_allp(allplistH11[[1]],allplistH11[[2]],allplistH11[[3]],FMclassif = F,sqrt = T, titolo=paste0(site_code,' , 2000km modern sites') )
  ,pca_of_allp(allplistH15[[1]],allplistH15[[2]],allplistH15[[3]],FMclassif = F,sqrt = T, titolo=paste0(site_code,', 3000km modern sites') )
  ,pca_of_allp(allplistHall[[1]],allplistHall[[2]],allplistHall[[3]],FMclassif = F,sqrt = T, titolo=paste0(site_code,', 4000km modern sites') )
  ,pca_of_allp(allplistH500[[1]],allplistH500[[2]],allplistH500[[3]],FMclassif = F,sqrt = T, titolo=paste0(site_code,', 5000km modern sites') )
  ,pca_of_allp(allplistH600[[1]],allplistH600[[2]],allplistH600[[3]],FMclassif = F,sqrt = T, titolo=paste0(site_code,', 6000km modern sites') )
  
  ,pca_of_allp(allplistH8[[1]],allplistH8[[2]],allplistH8[[3]],FMclassif = T,sqrt = T, titolo=paste0(site_code,', 1000km modern sites')) 
  ,pca_of_allp(allplistH11[[1]],allplistH11[[2]],allplistH11[[3]],FMclassif = T,sqrt = T, titolo=paste0(site_code,', 2000km modern sites') )
  ,pca_of_allp(allplistH15[[1]],allplistH15[[2]],allplistH15[[3]],FMclassif = T,sqrt = T, titolo=paste0(site_code,', 3000km modern sites') )
  ,pca_of_allp(allplistHall[[1]],allplistHall[[2]],allplistHall[[3]],FMclassif = T,sqrt = T, titolo=paste0(site_code,', 4000km modern sites') )
  ,pca_of_allp(allplistH500[[1]],allplistH500[[2]],allplistH500[[3]],FMclassif = T,sqrt = T, titolo=paste0(site_code,', 5000km modern sites') )
  ,pca_of_allp(allplistH600[[1]],allplistH600[[2]],allplistH600[[3]],FMclassif = T,sqrt = T, titolo=paste0(site_code,', 6000km modern sites') )
  
  ,pca_of_allp(t(allpbatchedH8),allplistH8[[2]],allplistH8[[3]],FMclassif = F,sqrt = F, titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH11),allplistH11[[2]],allplistH11[[3]],FMclassif = F,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH15),allplistH15[[2]],allplistH15[[3]],FMclassif = F,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedHall),allplistHall[[2]],allplistHall[[3]],FMclassif = F,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH500),allplistH500[[2]],allplistH500[[3]],FMclassif = F,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH600),allplistH600[[2]],allplistH600[[3]],FMclassif = F,sqrt = F,titolo = 'batch corr') 
  
  ,pca_of_allp(t(allpbatchedH8),allplistH8[[2]],allplistH8[[3]],FMclassif = T,sqrt = F, titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH11),allplistH11[[2]],allplistH11[[3]],FMclassif = T,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH15),allplistH15[[2]],allplistH15[[3]],FMclassif = T,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedHall),allplistHall[[2]],allplistHall[[3]],FMclassif = T,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH500),allplistH500[[2]],allplistH500[[3]],FMclassif = T,sqrt = F,titolo = 'batch corr') 
  ,pca_of_allp(t(allpbatchedH600),allplistH600[[2]],allplistH600[[3]],FMclassif = T,sqrt = F,titolo = 'batch corr') 
  ,ncol=6,nrow=4)
dev.off()
}
# all
if (plotall){
pdf(paste0(basedrive,'/sirius/plots/pollen_characterization/',save_name,'_pollen_clustering_with_modern_all_sites_Batch_corr.pdf'),height=6.29,width=13.1)
allplist <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, remove_artic_cicle = remove_the_artic_cycle , abovelat = above_latitude )
allpbatched <- removeBatchEffect(log(t(allplist[[1]])+1),allplist[[3]]) # 2 batches one fossil one modern
grid.arrange(
  pca_of_allp(allplist[[1]],allplist[[2]],allplist[[3]],FMclassif = F,sqrt = T, titolo=paste0(site_code,' all, all sites')) 
  ,pca_of_allp(allplist[[1]],allplist[[2]],allplist[[3]],FMclassif = T,sqrt = T, titolo=paste0(site_code,' all, all sites')) 
  
  ,pca_of_allp(t(allpbatched),allplist[[2]],allplist[[3]],FMclassif = F,sqrt = F, titolo = 'batch corr',legenda = F) 
  ,pca_of_allp(t(allpbatched),allplist[[2]],allplist[[3]],FMclassif = T,sqrt = F, titolo = 'batch corr') 
  ,
  ncol=2, nrow=2
)
dev.off()
}