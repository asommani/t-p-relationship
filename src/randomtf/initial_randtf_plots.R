if (!onlyglacial){
  timelimits <- c(0,100500)
  plotextramain <- "all_timeseries"
} else {
  timelimits <-c(mis_transitions[2],mis_transitions[5])
  plotextramain <-"onlyglacial"
}


#% Proportion of variance in the fossil data explained by an environmental reconstruction
mask_distance <- distGeo(coord_SHL[-3],cbind(CAO_climate$Longitude,CAO_climate$Latitude)) < distance_to_site
mask_nonzeropollen <- colSums(CAO_prc[mask_distance,]) != 0
time_mask <- as.numeric(rownames(SHL_prc)) > timelimits[1] & as.numeric(rownames(SHL_prc)) < timelimits[2]
SHL_prc_masked <- SHL_prc[time_mask,]

print("SHL")
SHLrandtf <- randomTF(
  sqrt(CAO_prc[mask_distance,mask_nonzeropollen]),
  CAO_climate[mask_distance, envs],
  sqrt(SHL_prc_masked),
  fun = WAPLS,
  col = comp,
  n = nrand )

print("MNT")
mask_distance <- EMPD_selected_subsets$distances_to_MNT < distance_to_site
mask_nonzeropollen <- colSums(EMPD_prc[mask_distance,]) != 0
time_mask <- as.numeric(rownames(MNT_prc)) > timelimits[1] & as.numeric(rownames(MNT_prc)) < timelimits[2]
MNT_prc_masked <- MNT_prc[time_mask,]
MNTrandtf <- randomTF(
  sqrt(EMPD_prc[mask_distance,mask_nonzeropollen]),
  EMPD_climate_meta[mask_distance,envs],
  sqrt(MNT_prc_masked),
  fun = WAPLS,
  col = comp,
  n = nrand )

# Tulane
print("TUL")
mask_distance <- TUL_meta$`distances from NAMPD sites` < distance_to_site
mask_nonzeropollen <- colSums(NAMPD_prc[mask_distance,]) != 0
time_mask <- as.numeric(rownames(TUL_prc)) > timelimits[1] & as.numeric(rownames(TUL_prc)) < timelimits[2]
TUL_prc_masked <- TUL_prc[time_mask,]

TULrandtf <- randomTF(
  sqrt(NAMPD_prc[mask_distance,mask_nonzeropollen]),
  NAMPD_climate[mask_distance, c(envs,"gdd0")],
  sqrt(TUL_prc_masked),
  fun = WAPLS,
  col = comp,
  n = nrand )

print("LIT")
mask_distance <- LIT_meta$`distances from NAMPD sites` < distance_to_site
mask_nonzeropollen <- colSums(NAMPD_prc[mask_distance,]) != 0
time_mask <- as.numeric(rownames(LIT_prc)) > timelimits[1] & as.numeric(rownames(LIT_prc)) < timelimits[2]
LIT_prc_masked <- LIT_prc[time_mask,]
LITrandtf <- randomTF(
  sqrt(NAMPD_prc[mask_distance,mask_nonzeropollen]),
  NAMPD_climate[mask_distance, c(envs,"gdd0")],
  sqrt(LIT_prc_masked),
  fun = WAPLS,
  col = comp,
  n = nrand)

print("FAR")
mask_distance <- FAR_meta$`distances from NAMPD sites` < distance_to_site
mask_nonzeropollen <- colSums(NAMPD_prc[mask_distance,]) != 0
time_mask <- as.numeric(rownames(FAR_prc)) > timelimits[1] & as.numeric(rownames(FAR_prc)) < timelimits[2]
FAR_prc_masked <- FAR_prc[time_mask,]
FARrandtf <- randomTF(
  sqrt(NAMPD_prc[mask_distance,mask_nonzeropollen]),
  NAMPD_climate[mask_distance, c(envs,"gdd0")],
  sqrt(FAR_prc_masked),
  fun = WAPLS,
  col = comp,
  n = nrand )

print("do_plots")
pSHL <- autoplot(SHLrandtf,envs) +
  ggtitle(paste0("SHL, ",round(range(as.numeric(rownames(SHL_prc_masked)))*0.001,1)[1],"-",round(range(as.numeric(rownames(SHL_prc_masked)))*0.001,1)[2],"ka, WAPLS component: ",comp,", number of random training set: ",nrand))
pMNT <- autoplot(MNTrandtf,envs) + ggtitle(paste0("MNT, ",round(range(as.numeric(rownames(MNT_prc_masked)))*0.001,1)[1],"-",round(range(as.numeric(rownames(MNT_prc_masked)))*0.001,1)[2],"ka, WAPLS component: ",comp,", number of random training set: ",nrand))
pTUL <- autoplot(TULrandtf,c(envs,"gdd0")) + ggtitle(paste0("TUL, ",round(range(as.numeric(rownames(TUL_prc_masked)))*0.001,1)[1],"-",round(range(as.numeric(rownames(TUL_prc_masked)))*0.001,1)[2],"ka, WAPLS component: ",comp,", number of random training set: ",nrand))
pLIT <- autoplot(LITrandtf,c(envs,"gdd0")) + ggtitle(paste0("LIT, ",round(range(as.numeric(rownames(LIT_prc_masked)))*0.001,1)[1],"-",round(range(as.numeric(rownames(LIT_prc_masked)))*0.001,1)[2],"ka, WAPLS component: ",comp,", number of random training set: ",nrand))
pFAR <- autoplot(FARrandtf,c(envs,"gdd0")) + ggtitle(paste0("FAR, ",round(range(as.numeric(rownames(FAR_prc_masked)))*0.001,1)[1],"-",round(range(as.numeric(rownames(FAR_prc_masked)))*0.001,1)[2],"ka, WAPLS component: ",comp,", number of random training set: ",nrand))

pdf(paste0(plotsdir,"/randomtfs_WAPLS_",comp,"comp_",nrand,"_",plotextramain,".pdf"),bg= "transparent", width = 14, height = 5.8)
print(pSHL)
print(pMNT)
print(pTUL)
print(pLIT)
print(pFAR)
dev.off()

#round(range(as.numeric(rownames(TUL_prc)))*0.001,1)

