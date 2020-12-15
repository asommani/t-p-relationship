## Script for plotting as grid per site the randomtf_lists.RData data file

# library(ggplot2)
# library(gridExtra)
# 
# #rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
# #gc() #free up memrory and report the memory usage.
# #basedrive="/stacywork"
# #basedrive="/mnt/ssh/dumbledore/stacywork"
# basedrive = '/Users/annarella/Dropbox'
# projectdir <- paste0(basedrive,"/sirius/temp")
# plotsdir <- paste0(projectdir,"/plots_randomtf")
# if (!file.exists(plotsdir)){
#   
#   dir.create(file.path(plotsdir))
# }
# load(paste0(projectdir,"/randomtf_lists.RData"))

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


envs <- c("Tann","Pann","MTWT","MPWT","MTDR","MPDR","MTWA","MPWA","MTCO","MPCO", "Tjja","Pjja","Tdjf","Pdjf","Tmam","Pmam","Tson","Pson")


for (i in c(1:5)){
  do_randomtf_grid_plots_per_sites(All_randomTF_3500000,i=i, envs = envs,"3500km",plotsdir = plotsdir)
  do_randomtf_grid_plots_per_sites(All_randomTF_3000000,i=i, envs = envs,"3000km",plotsdir = plotsdir)
  do_randomtf_grid_plots_per_sites(All_randomTF_2500000,i=i, envs = envs,"2500km",plotsdir = plotsdir)
  do_randomtf_grid_plots_per_sites(All_randomTF_2000000,i=i, envs = envs,"2000km",plotsdir = plotsdir)
  do_randomtf_grid_plots_per_sites(All_randomTF_1500000,i=i, envs = envs,"1500km",plotsdir = plotsdir)
  do_randomtf_grid_plots_per_sites(All_randomTF_1000000,i=i, envs = envs,"1000km",plotsdir = plotsdir)
}


for (i in c(1:5)){
do_randomtf_grid_plots_per_sites(All_randomTF_3000000,i=i, envs = envs,"3000km",plotsdir = plotsdir)
}

for (i in c(1:5)){
  do_randomtf_grid_plots_per_sites(All_randomTF_2000000,i=i, envs = envs,"2000km",plotsdir = plotsdir)
}

for (i in c(1:5)){
  do_randomtf_grid_plots_per_sites(All_randomTF_1500000,i=i, envs = envs,"1500km",plotsdir = plotsdir)
}

