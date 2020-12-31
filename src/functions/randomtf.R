#### Function random tf of sites

rantf_on_single_site <- function(fp,mp,mclim,coords,timelimits = c(14700,73500),datadir,site,extranames='',
                                 distances, 
                                 envs=c("MI","Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")
){
  require(vegan)
  require(rioja)
  library(scales)
  library(ggfortify)
  library(gridExtra)
  
  nrand <- 999
  listofrandtfperdistances <- list()
  for (d in seq(length(distances))){
    modelslist <- list()
    mask_dist <- distGeo(coords[-3],cbind(mclim$Longitude,mclim$Latitude)) < distances[d] & mclim$Latitude >25
    mask_nonzeropoll <- colSums(mp[mask_dist,]) != 0
    time_mask <- as.numeric(rownames(fp)) > timelimits[1] & as.numeric(rownames(fp)) < timelimits[2]
    print(paste0(distances[d],'m ,', sum(mask_dist),' samples'))
    
    print("WA")
    modelslist[["WA"]] <- randomTF(
      sqrt(mp[mask_dist,mask_nonzeropoll]), #modern pollen
      mclim[mask_dist,envs], #modern climate
      sqrt(fp[time_mask,]), #fossil pollen
      fun = WA, mono=T,ord = cca,
      n = nrand)
    gc()
    
    print(paste0("WAPLScomp 2"))
    modelslist[["WAPLS"]] <- randomTF(
      sqrt(mp[mask_dist,mask_nonzeropoll]), #modern pollen
      mclim[mask_dist,envs], #modern climate
      sqrt(fp[time_mask,]), #fossil pollen
      fun = WAPLS,
      col = 2,ord = cca,
      n = nrand)
    gc()
    
    
    print("MAT")
    modelslist[["MAT"]]<- randomTF(
      mp[mask_dist,mask_nonzeropoll], #modern pollen
      mclim[mask_dist,envs], #modern climate
      fp[time_mask,], #fossil pollen
      fun = MAT,ord = cca,
      n = nrand)
    
    listofrandtfperdistances[[as.character(round(distances[d]*0.001,0))]] <- modelslist
  }
  
    # distmat <- max(distances)
    # mask_dist <- distGeo(coords[-3],cbind(mclim$Longitude,mclim$Latitude)) < distmat & mclim$Latitude >25
    # mask_nonzeropoll <- colSums(mp[mask_dist,]) != 0
    # time_mask <- as.numeric(rownames(fp)) > timelimits[1] & as.numeric(rownames(fp)) < timelimits[2]
    # print(paste0(distmat,'m ,', sum(mask_dist),' samples'))
    # 
    # print("MAT")
    # listofrandtfperdistances[[as.character(round(distmat*0.001,0))]][["MAT"]] <- randomTF(
    #   mp[mask_dist,mask_nonzeropoll], #modern pollen
    #   mclim[mask_dist,envs], #modern climate
    #   fp[time_mask,], #fossil pollen
    #   fun = MAT,ord = cca,
    #   n = nrand)
    # gc()
    
  return(listofrandtfperdistances)
}


plot_rantf_on_single_site <- function(listofrandtfperdistances,plotname,timelimits = c(14700,73500),envs=c("MI","Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")){
  
  plist <- list()
  indexp <-1
  for (t in seq(length(listofrandtfperdistances))){ #sizes 
    for (m in seq(length(listofrandtfperdistances[[t]]))){#models
      print(indexp)
      plist[[indexp]] <-  autoplot(listofrandtfperdistances[[t]][[m]],variable_names	=envs) +
        ggtitle(paste0(names(listofrandtfperdistances)[t],"km, ",names(listofrandtfperdistances[[t]])[m],", ", timelimits[1]*0.001,"-",timelimits[2]*0.001,"ka, n random: ",length(listofrandtfperdistances[[t]][[m]]$sim.ex)))
      indexp <- indexp +1
      
      }
  }
  #plotorder <- c(c(1:length(listofrandtfperdistances)*2-1),c(1:length(listofrandtfperdistances))*2,length(plist))
  pdf(plotname,bg= "transparent", width = 6.66667*length(listofrandtfperdistances), height = 12, onefile = TRUE)
  #do.call(grid.arrange, c(plist[plotorder],ncol=length(listofrandtfperdistances), top="Modern sample size",left="Transfer function"))  
  do.call(grid.arrange, c(plist,ncol=length(listofrandtfperdistances),as.table=F, top="Modern sample size",left="Transfer function"))  
  
  dev.off()
}





# rantf_conditioning <- function(fp,mp,mclim,coords,timelimits = c(14700,73500),site,
#                                distances, 
#                                firstvar, envs=c("Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")){
#   require(vegan)
#   require(rioja)
#   library(scales)
#   library(ggfortify)
#   library(gridExtra)
#   require(palaeoSig)
#   
#   nrand <- 999
#   
#   listofrandtfperdistances <- list()
#   for (d in seq(length(distances))){
#     
#     modelslist <- list()
#     mask_dist <- distGeo(coords[-3],cbind(mclim$Longitude,mclim$Latitude)) < distances[d] & mclim$Latitude >25
#     mask_nonzeropoll <- colSums(mp[mask_dist,]) != 0
#     time_mask <- as.numeric(rownames(fp)) > timelimits[1] & as.numeric(rownames(fp)) < timelimits[2]
#     print(paste0(distances[d],'m ,', sum(mask_dist),' samples'))
#     
#     print("WA")
#     modfirst <- WA(sqrt(mp[mask_dist,mask_nonzeropoll]), mclim[mask_dist,firstvar],mono=T)
#     rec1 <- predict(modfirst, sqrt(fp[time_mask,]))
#     
#     modelslist[[1]] <- randomTF(
#       sqrt(mp[mask_dist,mask_nonzeropoll]), #modern pollen
#       mclim[mask_dist,envs], #modern climate
#       sqrt(fp[time_mask,]), #fossil pollen
#       fun = WA, mono=T,ord = cca,
#       n = nrand,   condition = data.frame(rec1))
#     
#     print(paste0("WAPLScomp 2"))
#     gc()
#     modfirst <- WAPLS(sqrt(mp[mask_dist,mask_nonzeropoll]), mclim[mask_dist,firstvar])
#     rec1 <- predict(modfirst, sqrt(fp[time_mask,]))
#     
#     modelslist[[2]] <- randomTF(
#       sqrt(mp[mask_dist,mask_nonzeropoll]), #modern pollen
#       mclim[mask_dist,envs], #modern climate
#       sqrt(fp[time_mask,]), #fossil pollen
#       fun = WAPLS,
#       col = 2,ord = cca,
#       n = nrand,  condition = data.frame(rec1))
#     gc()
#     
#     print("MAT")
#     modfirst <- MAT(mp[mask_dist,mask_nonzeropoll], mclim[mask_dist,firstvar])
#     rec1 <- predict(modfirst, sqrt(fp[time_mask,]))
#     
#     
#     modelslist[[3]] <- randomTF(
#       mp[mask_dist,mask_nonzeropoll], #modern pollen
#       mclim[mask_dist,envs], #modern climate
#       sqrt(fp[time_mask,]), #fossil pollen
#       fun = MAT,ord = cca,
#       n = nrand,   condition = data.frame(rec1))
#     gc()
#     
#     names(modelslist) <- c("WA","WAPLS2","MAT")
#     listofrandtfperdistances[[d]] <- modelslist
#   }
#   
#   names(listofrandtfperdistances) <- as.character(distances*0.001)
#   
#   return(listofrandtfperdistances)
# }
# 

