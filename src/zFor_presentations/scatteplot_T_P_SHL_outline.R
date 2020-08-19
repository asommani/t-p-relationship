
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive="/Users/annarella/OneDrive/STACY_Tesi"
plotdrive_temp = paste0(basedrive,"/sirius/temp")

library(analogue)
data(Climate)

library("readxl")
EMPD_climate<- read_excel(paste0(basedrive,"/sirius/datasets/EMPD_data/EMPDv1/EMPD_Climate_v1.xlsx"))

load(paste0(basedrive,"/sirius/datasets/SHL_data/moderndata.RData"))
load(paste0(basedrive,"/sirius/datasets/SHL_data/stationdata/jingyudata.RData"))


plot(Climate$annp, Climate$tave) #america
print("north america")
cor(Climate$annp, Climate$tave)
cov(Climate$annp, Climate$tave)

plot(EMPD_climate$pann, EMPD_climate$tann) #europe
print("europe")
cor(EMPD_climate$pann, EMPD_climate$tann) #europe
cov(EMPD_climate$pann, EMPD_climate$tann) #europe



plot(mod.clim$Pann, mod.clim$Tann) #asia
print("asia")
cor(mod.clim$Pann, mod.clim$Tann) #asia
cov(mod.clim$Pann, mod.clim$Tann) #asia


#plot(JingyuClim$T.ann$tims, JingyuClim$P.ann$tims) #station data china
#print("station local data")
#cor(JingyuClim$T.ann$tims, JingyuClim$P.ann$tims) #station data china
#cov(JingyuClim$T.ann$tims, JingyuClim$P.ann$tims) #station data china



hist(mod.clim$Pann)
hist(mod.clim$Tann)

Tem <- sample(mod.clim$Tann,length(mod.clim$Tann))
P <- sample(mod.clim$Pann, length(mod.clim$Pann))
plot(mod.clim$Tann, mod.clim$Pann) #asia
plot(Tem,P)
hist(Tem)
hist(P)




svg(filename=paste0(basedrive, "/sirius/temp/Asian_modern_T-P.svg"),width=4,height = 8)
par(mfrow = c(2,1))
plot(mod.clim$Mtwa, mod.clim$Pann, xlim =c(10,25),ylim=c(125,1050), main="Spacial modern asian Pann & Mtwa \n in same x,y ranges of reconstuction") #asia
plot(mod.clim$Mtwa, mod.clim$Pann, main ="Spacial modern asian Pann & Mtwa \n all trainig set")
dev.off()



svg(filename=paste0(basedrive, "/sirius/temp/Asian_modern_Tann-P.svg"),width=4,height = 8)
par(mfrow = c(2,1))
plot(mod.clim$Tann, mod.clim$Pann, xlim =c(-17,10),ylim=c(125,1050), main="Spacial modern asian Pann & Tann \n in same x,y ranges of reconstuction") #asia
plot(mod.clim$Tann, mod.clim$Pann, main ="Spacial modern asian Pann & Tann \n all trainig set")
dev.off()
