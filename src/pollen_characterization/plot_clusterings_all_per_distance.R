
  pdf(paste0(basedrive,'/sirius/plots/pollen_characterization/',save_name,'_all_fossil_samples_per_distance.pdf'),height=6.29*4/2,width=26.2*6/4)
  allplistH8 <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, dist = 1000,above_latitude ,remove_artic_cicle = remove_the_artic_cycle )
  allplistH11 <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, 
                                                       dist = 2000 ,above_latitude,remove_artic_cicle = remove_the_artic_cycle )
  allplistH15 <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, 
                                                       dist = 3000 ,above_latitude,remove_artic_cicle = remove_the_artic_cycle )
  allplistHall <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, 
                                                        dist = 4000,above_latitude ,remove_artic_cicle = remove_the_artic_cycle )
  allplistH500 <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, 
                                                        dist = 5000 ,above_latitude,remove_artic_cicle = remove_the_artic_cycle )
  allplistH600 <- createfossilandmodern_pollen_dataset(mp=modern_pollen,mc=modern_climate,fp=fossil_pollen,fcoord=site_coord, 
                                                        dist = 6000,above_latitude ,remove_artic_cicle = remove_the_artic_cycle )
  
  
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
