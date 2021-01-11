# Do spectra of pc1 for all of the fossil sites

# To DO: restrict to LGP

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
library(factoextra)
library(zoo)
library(PaleoSpec)
library(RColorBrewer)
plotdrive <- paste0('/Users/annarella/Dropbox/sirius/plots/spectral_analysis/pc1_signal_fossil_sites')

# Load fossil datasets
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/FAR_data_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/LIT_data_for_reconstruciton.RData"))
load(paste0(basedrive, "/sirius/datasets/ACER_NAMPD_reconstructions/TUL_data_for_reconstruciton.RData"))
rm(FAR_foss.time, FAR_meta, TUL_foss.time, TUL_meta, LIT_foss.time, LIT_meta)
load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))
rm(MNT_foss.time, EMPD_climate_meta,EMPD_prc, EMPD_selected_subsets)
load(paste0(basedrive, "/sirius/datasets/SHL_Cao_reconstructions/SHL_moderndata_betuladiff.RData"))
rm(foss.time, mod.clim,mod.poll,mod.poll.meta)
load(paste0(basedrive, "/sirius/datasets/Events/EVENTS.RData"))


#### Parameters to change 

#timeseries <- "all_ts"
timeseries <- "lgp"

#nw = 4
nw = 2
#### other parameters 
res = 5
k = nw*2-1
sites <- c("SHL","MNT","TUL","LIT", "FAR")

return_lgp_df <- function(fp){
  xlimi = c(mis_transitions[5],mis_transitions[2])
  ft <- as.numeric(row.names(fp))
  mask <- ft < max(xlimi) & ft > min(xlimi)
  return(fp[mask,])
}


if(timeseries == "all_ts"){
print("considering all ts")
fplist <- list(foss.poll,MNT_prc,TUL_prc,LIT_prc,FAR_prc)
} else if (timeseries == "lgp"){
  print("restricting for lgm")
  fplist <- list(return_lgp_df(foss.poll),return_lgp_df(MNT_prc),return_lgp_df(TUL_prc),return_lgp_df(LIT_prc),return_lgp_df(FAR_prc))
}

rm(foss.poll,MNT_prc,TUL_prc,LIT_prc,FAR_prc)
names(fplist) <- sites
list_pc1 <- list()

### PC1 timeseries
pdf(paste0(plotdrive,"/PC1_",timeseries,".pdf"),bg= "transparent", width = 8, height = 12)
par(mfrow = c(5,2))
for (s in sites){
  fp <- fplist[[s]]
  print(dim(fp))
  ft <- as.numeric(rownames(fp))
  relp <- which(colSums(fp) > 0.05*length(ft)) 
  pca <- prcomp(x = sqrt(fp[, relp]), scale = TRUE) # base
  
  # plot the percentage of explained variance
  # that is: apply(pca[["x"]], 2, var)*100/sum(apply(pca[["x"]], 2, var))
  PC1 <- pca[["x"]][,1]
  zooPC1 <- zoo(PC1, order.by = as.numeric(names(PC1)))
  plot(index(zooPC1)*0.001,coredata(zooPC1),"l", xlim=rev(range(index(zooPC1)*0.001)), main = paste0(s," PC1"), xlab = "ka", ylab = "PC1")
  list_pc1[[s]] <- zooPC1
  
  explvar <- apply(pca[["x"]], 2, var)*100/sum(apply(pca[["x"]], 2, var))
  bar <- barplot(explvar[1:10], ylab = "Percentage of explained variance", main = s)
  lines(x = bar, y = explvar[1:10])
  points(x = bar, y = explvar[1:10])
  
  }
dev.off()
rm(zooPC1,fp,ft,relp,pca,PC1,explvar,bar,s)
#st=format(Sys.time(), "%Y-%m-%d_%Hh%Mm")

vector_of_string_ranges <- rep("a",5)
for (i in seq(sites)){
  range <- rev(round(range(index(list_pc1[[sites[i]]]))*0.001,1))
  vector_of_string_ranges[i] <- paste0(sites[i]," ",range[1],"-",range[2],"ka")
}


mycolorblindfriendlypal <- palette(c(rgb(68,119,170, maxColorValue=255), #blue
                                     rgb(34,136,51, maxColorValue=255), #green
                                     rgb(170,51,119, maxColorValue=255), #purple
                                     rgb(204,187,68, maxColorValue=255), #yellow
                                     rgb(102,204,238, maxColorValue=255), #cyan
                                     rgb(238,102,119, maxColorValue=255), #red
                                     rgb(187,187,187, maxColorValue=255))) # gray


equilist <- list()
spectrumlist <- list()
for (s in sites){
  PC1<- list_pc1[[s]]
  eqPC1 <- MakeEquidistant(index(PC1), coredata(PC1)-mean(coredata(PC1)),dt = res)
  equilist[[s]] <- eqPC1
  spectrum <- SpecMTM(eqPC1, plot=FALSE, main= paste0("PC1, ",s,", Multitaper Spectal Estimate"), nw=nw, k=k)
  spectrumlist[[s]] <- spectrum
}
rm(s,spectrum,eqPC1,PC1)

par(mfrow = c(1,1))
pdf(paste0(plotdrive,"/spectrum_of_sites_PC1_",timeseries,"_nw",nw,".pdf"),bg= "transparent", width = 8, height = 7)
plot(NULL,log="xy",xlim=c(1e+05,10),
     xlab = "y", ylab= "spectrum", main = paste0("PC1 spectrum fossil sites"), ylim = c(1e-09,1e+05))
for (i in seq(sites)){
  spectrum <- spectrumlist[[i]]
  lines(1/spectrum$freq, spectrum$spec, col = adjustcolor(mycolorblindfriendlypal[i], 1))
  legend("bottomleft", legend = vector_of_string_ranges,lty =1, col = mycolorblindfriendlypal[1:5], bty = "n", text.col = adjustcolor("black",0.5))
}
dev.off()


pdf(paste0(plotdrive,"/mtm_spectrae_PC1_",timeseries,"_nw",nw,".pdf"),bg= "transparent", width = 8, height = 12)
par(mfrow = c(5,2))
for (s in sites){
  spectrum <- spectrumlist[[s]]
  plot(spectrum, main= paste0("PC1, ",s,", Multitaper Spectal Estimate"))
  plot(1/spectrum$freq, spectrum$spec, type="l", col="black",log="xy",xlim=c(1e+05,10),
       xlab = "y", ylab= "spectrum", main = paste0("PC1, ",s))
}
dev.off()


#### Let's try to smooth the spectrum via loess
span = 0.01
alphahigh = 0.5
alphalow = 0.8
par(mfrow = c(1,1))
pdf(paste0(plotdrive,"/loess_spectrae_PC1_",timeseries,"_nw",nw,".pdf"),bg= "transparent", width = 8, height = 6)
plot(NULL,log="xy",xlim=c(1e+05,10),
     xlab = "y", ylab= "spectrum", main = paste0("PC1 spectrum fossil sites"), ylim = c(1e-09,1e+05))
for (i in seq(sites)){
  spectrum <- spectrumlist[[i]]
  spectloess <- loess(spectrum$spec~spectrum$freq, span=span)
  mask <- 1/spectloess$x < 1e+03
  lines(1/spectrum$freq[!mask], spectrum$spec[!mask], col = adjustcolor(mycolorblindfriendlypal[i],alphalow))
  lines(1/spectrum$freq[mask], spectrum$spec[mask], col = adjustcolor(mycolorblindfriendlypal[i], alphahigh))
  lines(1/spectloess$x[mask], spectloess$fitted[mask],col= mycolorblindfriendlypal[i], lty = 5)
  legend("bottomleft", legend = vector_of_string_ranges,lty =1, col = mycolorblindfriendlypal[1:5], bty = "n", text.col = adjustcolor("black",0.4))
}
dev.off()


