#### Function random tf of sites

rantf_on_single_site <- function(fp,mp,mclim,coords,timelimits = c(14700,73500),datadir,site,extranames='',
                                 distances, 
                                 envs=c("Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")
                                 , return.out=F){
  nrand <- 999
  
  listofrandtfperdistances <- list()
  for (d in seq(length(distances))){
    
    modelslist <- list()
    mask_dist <- distGeo(coords[-3],cbind(mclim$Longitude,mclim$Latitude)) < distances[d] & mclim$Latitude >25
    mask_nonzeropoll <- colSums(mp[mask_dist,]) != 0
    time_mask <- as.numeric(rownames(fp)) > timelimits[1] & as.numeric(rownames(fp)) < timelimits[2]
    print(paste0(distances[d],'km ,', sum(mask_dist),' samples'))
    
    print("WA")
    modelslist[[1]] <- randomTF(
      sqrt(mp[mask_dist,mask_nonzeropoll]), #modern pollen
      mclim[mask_dist,envs], #modern climate
      sqrt(fp[time_mask,]), #fossil pollen
      fun = WA, mono=T,ord = cca,
      n = nrand)
    
    for (comp in c(2:3)){
      print(paste0("WAPLScomp: ",comp))
      modelslist[[comp]] <- randomTF(
        sqrt(mp[mask_dist,mask_nonzeropoll]), #modern pollen
        mclim[mask_dist,envs], #modern climate
        sqrt(fp[time_mask,]), #fossil pollen
        fun = WAPLS,
        col = comp,ord = cca,
        n = nrand)
    }
    print("MAT")
    modelslist[[4]] <- randomTF(
      sqrt(mp[mask_dist,mask_nonzeropoll]), #modern pollen
      mclim[mask_dist,envs], #modern climate
      sqrt(fp[time_mask,]), #fossil pollen
      fun = MAT,ord = cca,
      n = nrand)
    
    names(modelslist) <- c("WA","WAPLS2","WAPLS3","MAT")
    listofrandtfperdistances[[d]] <- modelslist
  }
  
  names(listofrandtfperdistances) <- as.character(distances*0.001)
  save(listofrandtfperdistances,file = paste0(datadir,"/", site,extranames,"_randomTF_MIS2-4.Rdata"))
  if (return.out){
  return(listofrandtfperdistances)}
}





plot_rantf_on_single_site <- function(listofrandtfperdistances,plotsdir,nameofplot,envs=c("Tann","Pann","Tdjf","Pdjf","Tjja","Pjja","Tmam","Pmam","Tson","Pson","MTWA","MPWA","MTCO","MPCO","MTWT","MPWT","MTDR","MPDR")){

plist <- list()
for (t in seq(length(listofrandtfperdistances))){ #time periods
  indexp <- t
  for (m in seq(length(listofrandtfperdistances[[t]]))){#models
    plist[[indexp]] <-  autoplot(listofrandtfperdistances[[t]][[m]],envs) +
      ggtitle(paste0(names(listofrandtfperdistances)[t],"km, ",names(listofrandtfperdistances[[t]])[m],", ", timelimits[1]*0.001,"-",timelimits[2]*0.001,"ka, n random: ",length(listofrandtfperdistances[[t]][[m]]$sim.ex)))
    indexp <- indexp + length(listofrandtfperdistances)
  }
}
nooftrasnfun <- length(listofrandtfperdistances[[1]])

pdf(paste0(plotsdir,"/",nameofplot,'.pdf'),bg= "transparent", width = 6.66667*length(plist)/nooftrasnfun, height = 12, onefile = TRUE)
do.call(grid.arrange, c(plist,ncol=length(plist)/nooftrasnfun, top="Modern sample size",left="Transfer function"))  
dev.off()
}
