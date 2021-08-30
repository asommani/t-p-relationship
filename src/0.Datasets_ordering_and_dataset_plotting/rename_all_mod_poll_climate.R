##########
# Harmonize all climate variables names in NAMPD EMPD and CAO!


#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'

# Harmonizing_to:
# "Tann" "Tdjf" "Tmam" "Tjja" "Tson" "Tjan" "Tfeb" "Tmar" "Tapr" "Tmay" "Tjun" "Tjul" "Taug" "Tsep" "Toct" "Tnov" "Tdec"
# "Pann" "Pdjf" "Pmam" "Pjja" "Pson" "Pjan" "Pfeb" "Pmar" "Papr" "Pmay" "Pjun" "Pjul" "Paug" "Psep" "Poct" "Pnov" "Pdec"


# EMPD

load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))

library(arm)


rename_clim_var <- function(names){
  if (substr(names,1,1)=="p"){
    renamed <- paste0('P',substr(names,3,5))
  } else if (substr(names,1,1) =='t'){
    renamed <- paste0('T',substr(names,3,5))
  }
  return(renamed)
}

var_info <- function(var){
  require(arm)
  print(summary(factor(var)))
  discrete.hist(var, xlab = deparse(substitute(var)))
}

subset_element <- function(var.indx, modernpollen_df){
  if (length(var.indx) != dim(modernpollen_df)[1]){return("Error, variables dimentions differ")}
  
  var <- rep(NA,length(var.indx))
  for (i in c(1:length(var))){
    var[i] <- modernpollen_df[i,var.indx[i]]
  }
  return(var)
}
###########

to_rename <- colnames(EMPD_climate_meta)[2:35]
new_names<- rep('',length(to_rename))
for (i in c(1:length(to_rename))){
  new_names[i] <- rename_clim_var(to_rename[i])
}

colnames(EMPD_climate_meta)[2:35] <- new_names

save(MNT_prc,MNT_foss.time,EMPD_prc,EMPD_climate_meta,EMPD_selected_subsets,file = paste0(basedrive, "/sirius/temp/MNT_moderndata.RData"))
########################

# SHL

load(paste0(basedrive, "/sirius/datasets/SHL_data/moderndata.RData"))
colnames(mod.clim)[16:28] <- c("Pjan", "Pfeb", "Pmar" ,"Papr" ,"Pmay", "Pjun", "Pjul" ,"Paug" ,"Psep", "Poct", "Pnov", "Pdec","Pann")
colnames(mod.clim)[29:43] <- c("Tjan", "Tfeb", "Tmar", "Tapr" ,"Tmay", "Tjun", "Tjul", "Taug", "Tsep" ,"Toct", "Tnov", "Tdec","Tann","MTCO","MTWA")

# "Tdjf" "Tmam" "Tjja" "Tson"
mod.clim$Tdjf <- rowMeans(mod.clim[,c("Tjan","Tfeb","Tdec")])
mod.clim$Tmam <- rowMeans(mod.clim[,c("Tmar","Tapr","Tmay")])
mod.clim$Tjja <- rowMeans(mod.clim[,c("Tjun","Tjul","Taug")])
mod.clim$Tson <- rowMeans(mod.clim[,c("Tsep","Toct","Tnov")])

# "Pdjf" "Pmam" "Pjja" "Pson"
mod.clim$Pdjf <- rowSums(mod.clim[,c("Pjan","Pfeb","Pdec")])
mod.clim$Pmam <- rowSums(mod.clim[,c("Pmar","Papr","Pmay")])
mod.clim$Pjja <- rowSums(mod.clim[,c("Pjun","Pjul","Paug")])
mod.clim$Pson <- rowSums(mod.clim[,c("Psep","Poct","Pnov")])

# MTWA MTCO MPWT MPDR MPWA MPCO MTWT MTDR

P_cols <- c(16:27)
T_cols <- c(29:40)
#pdf(paste0(basedrive,"/sirius/temp/plots/CAO_hist_extremonths.pdf"),width = 9, height  = 6)
par(mfrow = c(2,2), mar=c(1, 1, 1, 1))
MTCO.month <- apply(mod.clim[,T_cols], 1, which.min) # find minimum Temp index
var_info(MTCO.month)
MTWA.month <- apply(mod.clim[,T_cols], 1, which.max) #find maximum Temp index
var_info(MTWA.month)
MPDR.month <- apply(mod.clim[,P_cols], 1, which.min) #find minimum Prec index
var_info(MPDR.month)
MPWT.month <- apply(mod.clim[,P_cols], 1, which.max) #find maximum Prec index
var_info(MPWT.month)
#dev.off()
##########
#Add extremes months
MTCO.indx <- MTCO.month + min(T_cols) -1
MTWA.indx <- MTWA.month + min(T_cols) -1
MTDR.indx <- MPDR.month + min(T_cols) -1
MTWT.indx <- MPWT.month + min(T_cols) -1
MPDR.indx <- MPDR.month + min(P_cols) -1
MPWT.indx <- MPWT.month + min(P_cols) -1
MPCO.indx <- MTCO.month + min(P_cols) -1 
MPWA.indx <- MTWA.month + min(P_cols) -1
# MTWA & MTCO already dere 
#mod.clim$MTWA <- subset_element(MTWA.indx,mod.clim)
#mod.clim$MTCO <- subset_element(MTCO.indx,mod.clim)
mod.clim$MTDR <- subset_element(MTDR.indx,mod.clim)
mod.clim$MTWT <- subset_element(MTWT.indx,mod.clim)
mod.clim$MPDR <- subset_element(MPDR.indx,mod.clim)
mod.clim$MPWT <- subset_element(MPWT.indx,mod.clim)
mod.clim$MPWA <- subset_element(MPWA.indx,mod.clim)
mod.clim$MPCO <- subset_element(MPCO.indx,mod.clim)
#####

#save(foss.poll,foss.time,mod.clim,mod.poll,mod.poll.meta,file = paste0(basedrive, "/sirius/temp/SHL_moderndata.RData"))

#######

# NAMPD
library(analogue)
data("Climate")
colnames(Climate)
P_cols <- c(14:25)
T_cols <- c(2:13)
colnames(Climate)[P_cols] <- c("Pjan", "Pfeb", "Pmar" ,"Papr" ,"Pmay", "Pjun", "Pjul" ,"Paug" ,"Psep", "Poct", "Pnov", "Pdec")
colnames(Climate)[T_cols] <- c("Tjan", "Tfeb", "Tmar", "Tapr" ,"Tmay", "Tjun", "Tjul", "Taug", "Tsep" ,"Toct", "Tnov", "Tdec")
colnames(Climate)[26] <- "Tann"
colnames(Climate)[33] <- "Pann"
colnames(Climate)[31] <- "MTCO"
colnames(Climate)[32] <- "MTWA"
# "Tdjf" "Tmam" "Tjja" "Tson"
Climate$Tdjf <- rowMeans(Climate[,c("Tjan","Tfeb","Tdec")])
Climate$Tmam <- rowMeans(Climate[,c("Tmar","Tapr","Tmay")])
Climate$Tjja <- rowMeans(Climate[,c("Tjun","Tjul","Taug")])
Climate$Tson <- rowMeans(Climate[,c("Tsep","Toct","Tnov")])

# "Pdjf" "Pmam" "Pjja" "Pson"
Climate$Pdjf <- rowSums(Climate[,c("Pjan","Pfeb","Pdec")])
Climate$Pmam <- rowSums(Climate[,c("Pmar","Papr","Pmay")])
Climate$Pjja <- rowSums(Climate[,c("Pjun","Pjul","Paug")])
Climate$Pson <- rowSums(Climate[,c("Psep","Poct","Pnov")])

# MTWA MTCO MPWT MPDR MPWA MPCO MTWT MTDR

#pdf(paste0(basedrive,"/sirius/temp/plots/NAMPD_hist_extremonths.pdf"),width = 9, height  = 6)
#par(mfrow = c(2,2), mar=c(1, 1, 1, 1))
MTCO.month <- apply(Climate[,T_cols], 1, which.min) # find minimum Temp index
var_info(MTCO.month)
MTWA.month <- apply(Climate[,T_cols], 1, which.max) #find maximum Temp index
var_info(MTWA.month)
MPDR.month <- apply(Climate[,P_cols], 1, which.min) #find minimum Prec index
var_info(MPDR.month)
MPWT.month <- apply(Climate[,P_cols], 1, which.max) #find maximum Prec index
var_info(MPWT.month)
#dev.off()

#Add extremes months
MTCO.indx <- MTCO.month + min(T_cols) -1
MTWA.indx <- MTWA.month + min(T_cols) -1
MTDR.indx <- MPDR.month + min(T_cols) -1
MTWT.indx <- MPWT.month + min(T_cols) -1
MPDR.indx <- MPDR.month + min(P_cols) -1
MPWT.indx <- MPWT.month + min(P_cols) -1
MPCO.indx <- MTCO.month + min(P_cols) -1 
MPWA.indx <- MTWA.month + min(P_cols) -1
# MTWA & MTCO already dere 
#Climate$MTWA <- subset_element(MTWA.indx,Climate)
#Climate$MTCO <- subset_element(MTCO.indx,Climate)
Climate$MTDR <- subset_element(MTDR.indx,Climate)
Climate$MTWT <- subset_element(MTWT.indx,Climate)
Climate$MPDR <- subset_element(MPDR.indx,Climate)
Climate$MPWT <- subset_element(MPWT.indx,Climate)
Climate$MPWA <- subset_element(MPWA.indx,Climate)
Climate$MPCO <- subset_element(MPCO.indx,Climate)
#####
data("Location")
all(Climate$ID2 == Location$ID2)
Climate <- cbind(Climate, Location[,c(2,3)])
save(Climate,file = paste0(basedrive, "/sirius/temp/NAMPD_Climate.RData"))


