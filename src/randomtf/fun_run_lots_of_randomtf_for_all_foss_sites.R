create_big_list_of_randomTF_for_all_five_sites <- function(distance_to_site,
  timerestrictions, nrand, fplist, mplist, mclimlist, coord_list,
 envs = c("Tann","Pann","MTWT","MPWT","MTDR","MPDR","MTWA","MPWA","MTCO","MPCO", "Tjja","Pjja","Tdjf","Pdjf","Tmam","Pmam","Tson","Pson")
 , sites = c("SHL","MNT","TUL","LIT", "FAR")){
require(rioja)
require(palaeoSig)
require(geosphere)
  
list_mask_distances <- list(distGeo(coord_list[[1]][-3],cbind(mclimlist[[1]]$Longitude,mclimlist[[1]]$Latitude)) < distance_to_site
                              ,distGeo(coord_list[[2]][-3],cbind(mclimlist[[2]]$Longitude,mclimlist[[2]]$Latitude)) < distance_to_site #MNT
                              ,distGeo(coord_list[[3]][-3],cbind(mclimlist[[3]]$Longitude,mclimlist[[3]]$Latitude)) < distance_to_site #TUL
                              ,distGeo(coord_list[[4]][-3],cbind(mclimlist[[4]]$Longitude,mclimlist[[4]]$Latitude)) < distance_to_site #LIT
                              ,distGeo(coord_list[[5]][-3],cbind(mclimlist[[5]]$Longitude,mclimlist[[5]]$Latitude)) < distance_to_site) #FAR

  
  
 # list_mask_distances <- list(distGeo(c(126.6,42.2833),cbind(mclimlist[[1]]$Longitude,mclimlist[[1]]$Latitude)) < distance_to_site
 #                             ,distGeo(c(15.605, 40.931),cbind(mclimlist[[2]]$Longitude,mclimlist[[2]]$Latitude)) < distance_to_site #MNT
 #                             ,distGeo(c(-81.504, 27.586),cbind(mclimlist[[3]]$Longitude,mclimlist[[3]]$Latitude)) < distance_to_site #TUL
 #                             ,distGeo(c(-123.584, 44.168),cbind(mclimlist[[4]]$Longitude,mclimlist[[4]]$Latitude)) #LIT
 #                             ,distGeo(c(-122.519, 45.886),cbind(mclimlist[[5]]$Longitude,mclimlist[[5]]$Latitude))) #FAR
 # 
 names(list_mask_distances) <- paste0(sites,"_mask_distance")
 list_mask_nonzeropollen <- list(colSums(mplist[[1]][list_mask_distances[[1]],]) != 0
                                 ,colSums(mplist[[2]][list_mask_distances[[2]],]) != 0
                                 ,colSums(mplist[[3]][list_mask_distances[[3]],]) != 0
                                 ,colSums(mplist[[4]][list_mask_distances[[4]],]) != 0
                                 ,colSums(mplist[[5]][list_mask_distances[[5]],]) != 0)
 names(list_mask_nonzeropollen) <- paste0(sites,"_mask_nonzeropollen")
 
 
 
 mplist_masked <- list()
 mclimlist_masked <- list()
 for (i in c(1:5)){
   mclimlist_masked[[i]] <- mclimlist[[i]][list_mask_distances[[i]],envs]
   mplist_masked[[i]] <- mplist[[i]][list_mask_distances[[i]],list_mask_nonzeropollen[[i]]]
 }
 
ptm <- proc.time()

All_randomTF <- list()
for (i in c(1:5)){
  singlesite <- list()
  print(paste0("site: ",sites[i]))
  if (sites[i] == "SHL" | sites[i] == "TUL"){
    for (timeranges in c(1:3)){
      timelimits <- timerestrictions[[timeranges]]
      print(paste0("timerange: ",timeranges))
      modelslist <- list()
      time_mask <- as.numeric(rownames(fplist[[i]])) > timelimits[1] & as.numeric(rownames(fplist[[i]])) < timelimits[2]
      
      for (comp in c(1:3)){
        print(paste0("WAPLScomp: ",comp))
        
        modelslist[[comp]] <- randomTF(
          sqrt(mplist_masked[[i]]), #modern pollen
          mclimlist_masked[[i]], #modern climate
          sqrt(fplist[[i]][time_mask,]), #fossil pollen
          fun = WAPLS,
          col = comp,
          n = nrand, ord = cca)
      }
      print("MAT")
      modelslist[[4]] <- randomTF(
        sqrt(mplist_masked[[i]]), #modern pollen
        mclimlist_masked[[i]], #modern climate
        sqrt(fplist[[i]][time_mask,]), #fossil pollen
        fun = MAT,
        n = nrand, ord = cca)
      names(modelslist) <- c("WA","WAPLS2","WAPLS3","MAT")
      singlesite[[timeranges]] <- modelslist
    }
    
    names(singlesite) <- c("All_ts","LGP","Holo")
    
  } else{
    for (timeranges in c(1:2)){
      print(paste0("timerange: ",timeranges))
      modelslist <- list()
      timelimits <- timerestrictions[[timeranges]]
      time_mask <- as.numeric(rownames(fplist[[i]])) > timelimits[1] & as.numeric(rownames(fplist[[i]])) < timelimits[2]
      
      for (comp in c(1:3)){
        print(paste0("WAPLScomp: ",comp))
        modelslist[[comp]] <- randomTF(
          sqrt(mplist_masked[[i]]), #modern pollen
          mclimlist_masked[[i]], #modern climate
          sqrt(fplist[[i]][time_mask,]), #fossil pollen
          fun = WAPLS,
          col = comp,
          n = nrand, ord= cca)
      }
      print("MAT")
      
      modelslist[[4]] <- randomTF(
        sqrt(mplist_masked[[i]]), #modern pollen
        mclimlist_masked[[i]], #modern climate
        sqrt(fplist[[i]][time_mask,]), #fossil pollen
        fun = MAT,
        n = nrand, ord=cca)
      names(modelslist) <- c("WA","WAPLS2","WAPLS3","MAT")
      singlesite[[timeranges]] <- modelslist
    }
    
    names(singlesite) <- c("All_ts","LGP")
  }
  All_randomTF[[i]] <- singlesite
}

names(All_randomTF) <- sites

print(proc.time() - ptm)

return(All_randomTF)
}


gettimeranges <- function(result_randomTF){
  return(c(round(min(as.numeric(names(result_randomTF$preds[[1]]))*0.001),1),round(max(as.numeric(names(result_randomTF$preds[[1]]))*0.001),1)))
}

do_randomtf_grid_plots_per_sites <- function(All_randomTF, envs, diststring, plotsdir,i){
  plist <- list()
  for (t in seq(length(All_randomTF[[i]]))){ #time periods
    indexp <- t
    for (m in seq(length(All_randomTF[[i]][[t]]))){#models
      plist[[indexp]] <-  autoplot(All_randomTF[[i]][[t]][[m]],envs) +
        ggtitle(paste0(names(All_randomTF)[i],", ", gettimeranges(All_randomTF[[i]][[t]][[1]])[1],"-",gettimeranges(All_randomTF[[i]][[t]][[1]])[2],"ka, ",names(All_randomTF[[i]][[t]])[m],", dist. modern sampl: ",diststring , ", n random: ",length(All_randomTF[[i]][[t]][[m]]$sim.ex)))
      indexp <- indexp + length(All_randomTF[[i]])
    }
  }
  
  nooftrasnfun <- length(All_randomTF[[i]][[1]])
  pdf(paste0(plotsdir,"/",names(All_randomTF)[i],"_randTFsummary_",diststring,".pdf"),bg= "transparent", width = 6.66667*length(plist)/nooftrasnfun, height = 12, onefile = TRUE)
  do.call(grid.arrange, c(plist,ncol=length(plist)/nooftrasnfun, top="Time interval",left="Transfer function"))  
  dev.off()
}
