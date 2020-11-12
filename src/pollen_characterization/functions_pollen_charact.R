#functions used in pollen characterization
restrict_to_last_glacial <- function(fp, mis_min=2,mis_max=5){
  mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
  mask_mis <- as.numeric(rownames(fp)) > mis_transitions[mis_min] & as.numeric(rownames(fp)) < mis_transitions[mis_max]
  return(fp[mask_mis,])}
latclass <- function(lats){
  age = c()
  for (x in lats){
    x <- abs(x)
    if(x > 0 & x <= 10){age<-c(age,"0-10 lat")}
    else if(x <= 20){ age<-c(age,"10-20 lat")}
    else if(x <= 30){ age<-c(age,"20-30 lat")}
    else if(x <= 40){age<- c(age, "30-40 lat")}
    else if(x<=50){age<-c(age,"40-50 lat")}
    else if(x <= 60){age<- c(age, "50-60 lat")}
    else if(x <= 70){age<- c(age, "60-70 lat")}
    else if(x <= 80){age<- c(age, "70-80 lat")}
    else if(x > 80){age<- c(age, "80-90 lat")}
  }
  return(age)
}


assign_MIS <- function(years_vector){
  years_vector<- as.numeric(years_vector)
  age = c()
  for (x in years_vector){
    if(x <= 11500){age <- c(age,"Holocene")}
    else if(x > 11500 & x <= 12800){age<-c(age,"MIS1 Younger Dyras")}
    else if(x <= 14700){ age<-c(age,"MIS1")}
    else if(x > 14700 & x <= 19000){age<- c(age, "MIS2")}
    else if(x >19000& x<=26500){age<-c(age,"MIS2 Last Glacial Maximum")}
    else if(x > 26500 & x <= 27800){age<- c(age, "MIS2")}
    else if(x > 27800 & x <= 59400){age<- c(age, "MIS3")}
    else if(x > 59400 & x <= 73500){age<- c(age, "MIS4")}
    else if(x > 73500){age<- c(age, "MIS5")}
    #else if(x > 71000 & x<= 84740){age<- c(age, "MIS5a")}
    #else if(x > 84740 & x<= 92840){age<- c(age, "MIS5b")}
    #else if(x > 92840 & x<= 105920){age<- c(age, "MIS5c")}
  }
  return(age)
}

pca_plot_variance_expl_with_ages <- function(fp, title=''){
  ft <- as.numeric(rownames(fp))
  relp <- which(colSums(fp) > 0.05*length(ft)) #% 32 relevant taxa
  
  pcafp <- prcomp(x = sqrt(fp[, relp]), scale = TRUE) # base
  pcafpt <- prcomp(x= t(fp[,relp]), scale=TRUE)
  df.relp <- data.frame(Taxas = names(relp)) #relevant taxas
  
  df.fp <- data.frame(fp[,relp])
  df.ft <- data.frame(years_ago = ft)
  df.ft$ages <- assign_MIS(df.ft$years_ago)
  
  df.ft$PC1 <- pcafp$x[,1]
  df.ft$PC2 <- pcafp$x[,2]
  PC1_variance_explained <- round(100*pcafp$sdev[1]^2/sum(pcafp$sdev^2), digits = 2)
  PC2_variance_explained <- round(100*pcafp$sdev[2]^2/sum(pcafp$sdev^2), digits = 2)
  
  ggplot(df.ft, aes(x=PC1, y=PC2, color = ages)) +
    geom_text(label=round(df.ft$years_ago*0.001,0))  + ggtitle(paste0(title," ",min(round(as.numeric(rownames(fp))*0.001 ,1)),"-",max(round(as.numeric(rownames(fp))*0.001 ,1)), "ka. - PCA fixed axis ratio ")) + xlab(paste("PC1",PC1_variance_explained,"%")) +
    ylab(paste("PC2",PC2_variance_explained,"%")) + coord_fixed(ratio = PC2_variance_explained/PC1_variance_explained)
  
}


# createfossilandmodern_pollen_dataset_first_approach <-  function(mp,mc,fp,fcoord, dist=20000,abovelat =0, min.year=NA, max.year=NA,removepercentagebelow95 =F)
# { #nope, not the best one!
#   
#   if(is.na(min.year)){min.year <- min(as.numeric(rownames(fp)))}
#   if(is.na(max.year)){max.year <- max(as.numeric(rownames(fp)))}
#   
#   mask_mis <- as.numeric(rownames(fp)) >= min.year & as.numeric(rownames(fp)) <= max.year
#   fp <- fp[mask_mis,]
#   mask_distance <- distGeo(fcoord[-3],cbind(mc$Longitude,mc$Latitude)) < (dist*1e+3)
#   only_above <- mc$Latitude >abovelat
#   mask_sites <- mask_distance & only_above
#   
#   mp <- mp[mask_sites, colnames(fp)[which(colnames(fp) %in% colnames(mp))]]
#   fp <- fp[, colnames(fp)[which(colnames(fp) %in% colnames(mp))]]
#   all(colnames(mp) == colnames(fp))
#   lats <- latclass(mc$Latitude[mask_sites])
#   
#   if (removepercentagebelow95){
#     lats <- lats[rowSums(mp)>95]
#     mp<-mp[rowSums(mp)>95,]
#   }
#   allp <- rbind(mp,fp)
#   allp <- allp[,which(colSums(allp)!=0)]
#   
#   details <- c(lats , assign_MIS(rownames(fp)))
#   samples <- c(rep("Modern",dim(mp)[1]), rep("Fossil",dim(fp)[1])) #for FMclassif=T
#   lreturn <- list(allp,details,samples)
#   names(lreturn) <- c("pollen","details","samples")
#   return(lreturn)
# }

createfossilandmodern_pollen_dataset <-  function(mp,mc,fp,fcoord, dist=20000,abovelat =0, min.year=NA, max.year=NA, remove_artic_cicle = F)
{# second approach where I create a big matrix of pollen column names
  # wahy better
  if(is.na(min.year)){min.year <- min(as.numeric(rownames(fp)))}
  if(is.na(max.year)){max.year <- max(as.numeric(rownames(fp)))}
  
  mask_mis <- as.numeric(rownames(fp)) >= min.year & as.numeric(rownames(fp)) <= max.year
  fp <- fp[mask_mis,]
  mask_distance <- distGeo(fcoord[-3],cbind(mc$Longitude,mc$Latitude)) < (dist*1e+3)
  only_above <- mc$Latitude >abovelat
  if (remove_artic_cicle){   only_above <- mc$Latitude >abovelat & mc$Latitude < 70
  } else {  only_above <- mc$Latitude >abovelat}
  mask_sites <- mask_distance & only_above
  
  mp <- mp[mask_sites,]
  dim(mp)-  dim(fp)
  dim(fp)
  
  namestoadd <- colnames(mp)[!(colnames(mp) %in% colnames(fp))]
  extendfp <- matrix(0, ncol = length(namestoadd), nrow = dim(fp)[1])
  colnames(extendfp) <- namestoadd
  fp <- cbind(fp,extendfp)
  fp <- fp[, colnames(fp)[which(colnames(fp) %in% colnames(mp))]]
  
  all(colnames(mp) %in% colnames(fp))
  fp <- fp[,colnames(mp)]
  all(colnames(mp) == colnames(fp))
  
  lats <- latclass(mc$Latitude[mask_sites])
  
  allp <- rbind(mp,fp)
  allp <- allp[,which(colSums(allp)!=0)]
  
  details <- c(lats , assign_MIS(rownames(fp)))
  samples <- c(rep("Modern",dim(mp)[1]), rep("Fossil",dim(fp)[1])) #for FMclassif=T
  lreturn <- list(allp,details,samples)
  names(lreturn) <- c("pollen","details","samples")
  return(lreturn)
}

pca_of_allp<-function(allp, details,samples,legenda = T, titolo='',FMclassif = F, sqrt=T)
{ 
  if(sqrt){
    pcafp <- prcomp(x = sqrt(allp), scale = TRUE) # base #SQRT!
  } else {pcafp <- prcomp(x = allp, scale = TRUE)}
  
  df.ft <- data.frame(space_time =  details)
  df.ft$PC1 <- pcafp$x[,1]
  df.ft$PC2 <- pcafp$x[,2]
  PC1_variance_explained <- round(100*pcafp$sdev[1]^2/sum(pcafp$sdev^2), digits = 2)
  PC2_variance_explained <- round(100*pcafp$sdev[2]^2/sum(pcafp$sdev^2), digits = 2)
  
  if(FMclassif){
    ggplot(df.ft, aes(x=PC1, y=PC2, color = samples)) +geom_point(show.legend=legenda) + xlab(paste("PC1",PC1_variance_explained,"%")) +
      ylab(paste("PC2",PC2_variance_explained,"%")) + coord_fixed(ratio = PC2_variance_explained/PC1_variance_explained) + ggtitle(titolo)
  } else {    ggplot(df.ft, aes(x=PC1, y=PC2, color = space_time)) +geom_point(show.legend=legenda) + xlab(paste("PC1",PC1_variance_explained,"%")) +
      ylab(paste("PC2",PC2_variance_explained,"%")) + coord_fixed(ratio = PC2_variance_explained/PC1_variance_explained)+ ggtitle(titolo)
  }
}
