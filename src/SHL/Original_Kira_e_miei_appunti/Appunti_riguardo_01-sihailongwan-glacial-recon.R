## Appunti miei extra riguardo allo script 01-Sihailongwan-Glacial-Recon.R
# one should run the other script as well for having the variables defined

library(ggplot2)
library(ggfortify)

# con questo: plot dei records nel core vs il tempo a cui corrispondono
plot(foss.time, y, xlab = "years ago", ylab = "record_no.", pch=".", ylim= rev(range(y)))

#con questo, I siti in cui è stata fatta la modern calibration, il punto rosso è il lago sihailongwan
plot(mod.clim$Latitude,mod.clim$Longitude, main="Sihailongwan calibration datasets, red dot SHL") #,pch="+")
points(42.283,126.6,col="red", pch=19)
#ancora devo capire come infilarci la mappa dei bordi della cina
quartz()
strat.plot(
  foss.poll[, relevTaxa],
  yvar = foss.time,
  scale.percent = FALSE, 
  y.rev = TRUE, 
  yTop = 0.7, xLeft = 0.08, xRight = 0.96
)
title(main = "Stratigraphic diagram of SHL core, relevant taxas", adj=0,line=3,font.main = 1)
title(ylab="years ago", line=3)


#################################### 2 Characterizing the fossil data
pca.shl <- prcomp(x = sqrt(foss.poll[, relevTaxa]), scale = TRUE)
# square root
#====> https://en.wikipedia.org/wiki/Anscombe_transform !!
# probably for transforming poisson distributed data a to gaussian one
# because pca assumes gaussian data

pca.shl.unsquared <- prcomp(x= foss.poll[,relevTaxa], scale=TRUE)
pca.shl.transpose <- prcomp(x= t(foss.poll[,relevTaxa]), scale=TRUE)
df.relevTaxa <- data.frame(Taxas = names(relevTaxa))
autoplot(pca.shl.transpose, data = df.relevTaxa,  colour = 'Taxas', label= TRUE, label.size=3, shape=3)
df.foss.poll <- data.frame(foss.poll[,relevTaxa])
df.ages <- data.frame(years_ago = as.numeric(rownames(df.foss.poll)))

assign_MIS <- function(years_vector){
  age = c()
  for (x in years_vector){
    if(x > 11500 & x <= 12800){age<-c(age,"MIS1 Younger Dyras")}
    else if(x <= 14500){ age<-c(age,"MIS1")}
    else if(x > 14500 & x <= 19000){age<- c(age, "MIS2")}
    else if(x >19000& x<=26500){age<-c(age,"MIS2 Last Glacial Maximum")}
    else if(x > 26500 & x <= 29000){age<- c(age, "MIS2")}
    else if(x > 29000 & x <= 57000){age<- c(age, "MIS3")}
    else if(x > 57000 & x <= 73500){age<- c(age, "MIS4")}
    else if(x > 73500){age<- c(age, "MIS5")}
    #else if(x > 71000 & x<= 84740){age<- c(age, "MIS5a")}
    #else if(x > 84740 & x<= 92840){age<- c(age, "MIS5b")}
    #else if(x > 92840 & x<= 105920){age<- c(age, "MIS5c")}
  }
  return(age)
}

# assign_events <- function(years_vector){
#   events = c()
#   for (x in years_vector){
#     if(x > 11500 & x <= 12800){age<-c(age,"Younger Dryas (MIS2)")}
#     else if(x > 16800 & x <= 17600){age<- c(age, "H1")}
#     else if(x >22600 & x<=23200){age<-c(age,"DO2")}
#   }
#   return(events)
# }

df.ages$ages <- assign_MIS(df.ages$years_ago)

autoplot(prcomp(t(df.foss.poll), scale=TRUE), data =df.relevTaxa, colour = 'Taxas', label= TRUE, label.size=4, shape=3)
autoplot(pca.shl.unsquared, data = df.ages, colour="ages", label=TRUE,shape=FALSE)
autoplot(pca.shl.unsquared, data = df.ages, colour="ages")

autoplot(prcomp(sqrt(foss.poll[,relevTaxa]), scale=TRUE), data = df.ages, colour="ages", label=TRUE,shape=FALSE)

autoplot(prcomp(sqrt(foss.poll)), data = df.ages, colour="ages", label=TRUE,shape=FALSE)



df.ages$PC1 <- pca.shl.unsquared$x[,1]
df.ages$PC2 <- pca.shl.unsquared$x[,2]
PC1_variance_explained <- round(100*pca.shl.unsquared$sdev[1]^2/sum(pca.shl.unsquared$sdev^2), digits = 2)
PC2_variance_explained <- round(100*pca.shl.unsquared$sdev[2]^2/sum(pca.shl.unsquared$sdev^2), digits = 2)
gg <- ggplot(df.ages, aes(x=PC1, y=PC2, color = years_ago)) +
    geom_point() +
    ggtitle("PCA of SHL vegetation") + xlab(paste("PC1",PC1_variance_explained,"%")) +
    ylab(paste("PC2",PC2_variance_explained,"%")) + coord_fixed(ratio = PC2_variance_explained/PC1_variance_explained)

gg +scale_color_gradient(low="blue", high="red")  
gg + scale_color_gradientn(colours = rainbow(10))

#redo the PCA ages plot with fixed ratios foor coordinate, by the variance explained
ggplot(df.ages, aes(x=PC1, y=PC2, color = ages)) +
  geom_point()  + ggtitle("PCA of SHL vegetation") + xlab(paste("PC1",PC1_variance_explained,"%")) +
  ylab(paste("PC2",PC2_variance_explained,"%")) + coord_fixed(ratio = PC2_variance_explained/PC1_variance_explained)

#PC2 looks like it is related to the mean temperature (MIS1 & MIS 3,)

#I am courious about the erouption of mount Toba (~ 74 kyago)
#[...]

#====>I want to do also the ICA of the fossil pollen:
# I have found that there are two main packages for ICA
# e1071 package that contains the function ICA
#and
# fastICA package
library(fastICA)
ica.shl <- fastICA(foss.poll[,relevTaxa], 2, row.norm=TRUE)
a<-ica.shl
pca_components <- a$X %*% a$K
par(mfrow = c(1, 2))
#plot(a$X, main = "Pre-processed data")
plot(pca_components[,1],pca_components[,2], main = "PCA components", xlab = "PC1",ylab="PC2")
plot(a$S[,1],a$S[,2], main = "ICA components", xlab = "IC2",ylab="IC1", xlim = rev(range(a$S[,1])))
  #gnah it looks very similar, and I don't undertand why, when I do it with n components it doesn't work



#=================> 3 Characterizing & testing transfer functions
library(corrplot)
corrplot(round(cor(mod.clim[, c(28, 41:43)]),2), method="number")
#the climatic variable are very hightly correlated between one another

######=> Part that is all commented is studied in the file "Appunti_riguardo_01_SHLglacialrecon_3_transfer_functions"
