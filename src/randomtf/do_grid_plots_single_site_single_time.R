### Do plots for single sites single times
library(ggplot2)
library(gridExtra)
library(palaeoSig)

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
projectdir <- paste0(basedrive,"/sirius/temp")
plotsdir <- paste0(projectdir,"/plots_randomtf")
if (!file.exists(plotsdir)){
  
  dir.create(file.path(plotsdir))
}
load(paste0(projectdir,"/SHL_holocene_without_deglaciation.RData"))
envs <- c("Tann","Pann","MTWT","MPWT","MTDR","MPDR","MTWA","MPWA","MTCO","MPCO", "Tjja","Pjja","Tdjf","Pdjf","Tmam","Pmam","Tson","Pson")
#distances <- c(3500000,300000,2500000,2000000,1500000,1000000)
timelimits <- c(0,10000)
plotname <- "SHL_Holocene_without_deglaciation.pdf"

# timelimits, envs, listofdistances, plotname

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

pdf(paste0(plotsdir,"/",plotname),bg= "transparent", width = 6.66667*length(plist)/nooftrasnfun, height = 12, onefile = TRUE)
do.call(grid.arrange, c(plist,ncol=length(plist)/nooftrasnfun, top="Modern sample size",left="Transfer function"))  
dev.off()



# for (i in seq(length(plist))){
# print(i)
# print(autoplot(plist[[i]]))
#  }
