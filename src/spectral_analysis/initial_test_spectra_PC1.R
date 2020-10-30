# GET power spectra of first PCA axis

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
library(factoextra)
library(zoo)
library(PaleoSpec)

load(paste0(basedrive, "/sirius/datasets/MT_fossil_data/SHL_fossil.RData"))
rm(SHL_foss.time)


fp <- SHL_foss.poll
sitename <- "SHL"

ft <- as.numeric(rownames(fp))
relp <- which(colSums(fp) > 0.05*length(ft)) 

res.pca <- prcomp(x = sqrt(fp[, relp]), scale = TRUE) # base
plot(res.pca, main = paste0(sitename,"_PCA"))

fviz_eig(res.pca, main = paste0(sitename))
# it plots the percentage of explained variance
# that is: apply(res.pca[["x"]], 2, var)*100/37

PC1 <- res.pca[["x"]][,1]
plot(names(PC1),PC1,"l")

zooPC1 <- zoo(PC1, order.by = as.numeric(names(PC1)))
plot(zooPC1, xlim=rev(range(ft)))

# Power spectrum analysis ? 
# autocorrelation analysis ? 

res = 1
zooeq <- MakeEquidistant(index(zooPC1), coredata(zooPC1)-mean(coredata(zooPC1)),dt = res) #dt is the years resolution
spectrum <- SpecMTM(zooeq, plot=FALSE)
#spec.mtm(zooeq, plot=TRUE)
# spec.pgram(zooeq)

# f = 1/T
plot(1/spectrum$freq, spectrum$spec, type="l", col="black",log="xy",xlim=c(1e+05,2e+00))
res = 20
zooeq <- MakeEquidistant(index(zooPC1), coredata(zooPC1)-mean(coredata(zooPC1)),dt = res) #dt is the years resolution
spectrum <- SpecMTM(zooeq, plot=FALSE)
lines(1/spectrum$freq, spectrum$spec, type="l", col="blue")
res = 50
zooeq <- MakeEquidistant(index(zooPC1), coredata(zooPC1)-mean(coredata(zooPC1)),dt = res) #dt is the years resolution
spectrum <- SpecMTM(zooeq, plot=FALSE)
lines(1/spectrum$freq, spectrum$spec, type="l", col="red")
res = 100
zooeq <- MakeEquidistant(index(zooPC1), coredata(zooPC1)-mean(coredata(zooPC1)),dt = res) #dt is the years resolution
spectrum <- SpecMTM(zooeq, plot=FALSE)
lines(1/spectrum$freq, spectrum$spec, type="l", col="purple")
grid(nx = 20)


# let's use as default resolution 10 years
res = 5
zooeq <- MakeEquidistant(index(zooPC1), coredata(zooPC1)-mean(coredata(zooPC1)),dt = res) #dt is the years resolution
spectrum <- SpecMTM(zooeq, plot=FALSE)
plot(1/spectrum$freq, spectrum$spec, type="l", col="black",log="xy",xlim=c(1e+05,10))


