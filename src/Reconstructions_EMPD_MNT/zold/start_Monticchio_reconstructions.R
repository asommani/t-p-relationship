#### First Reconstructions with EMPD
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'

load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))

library(rioja)


### Questions:
## 1)Does the result of reconstructions changes if I train all or a subset of taxa?
## i.e. How different are the results when considering only the relevant taxae?

## How different are the results when considering only the selected sites?


# Training model with all sites in range and all pollen
modT <- rioja::crossval(WAPLS(sqrt(EMPD_prc), EMPD_climate_meta$t_ann), nboot = 100)
modP <- rioja::crossval(WAPLS(sqrt(EMPD_prc), EMPD_climate_meta$p_ann), nboot = 100)
modTjja <- rioja::crossval(WAPLS(sqrt(EMPD_prc), EMPD_climate_meta$t_jja), nboot = 100)

predT <- predict(modT, MNT_prc)
predP <- predict(modP, MNT_prc)
predTjja <- predict(modTjja , MNT_prc)
# Training model with all sites in range and only pollen in MNT
monticchio.taxa <- colnames(EMPD_prc)[which(colnames(EMPD_prc) %in% colnames(MNT_prc))]

modT_montax <- rioja::crossval(WAPLS(sqrt(EMPD_prc[,monticchio.taxa]), EMPD_climate_meta$t_ann), nboot = 100)
modP_montax <- rioja::crossval(WAPLS(sqrt(EMPD_prc[,monticchio.taxa]), EMPD_climate_meta$p_ann), nboot = 100)
modTjja_montax <- rioja::crossval(WAPLS(sqrt(EMPD_prc[,monticchio.taxa]), EMPD_climate_meta$t_jja), nboot = 100)

predT_montax <- predict(modT_montax, MNT_prc)
predP_montax <- predict(modP_montax, MNT_prc)
predTjja_montax <- predict(modTjja_montax , MNT_prc)

# Training model with all sites in range and only relevant pollen in MNT
relevTaxa <- which(colSums(MNT_prc) > 50) # 41 relevant taxa
mask <- rowSums(EMPD_prc[,relevTaxa]) != 0
modT_reltax <- rioja::crossval(WAPLS(sqrt(EMPD_prc[mask,relevTaxa]), EMPD_climate_meta$t_ann[mask]), nboot = 100)
modP_reltax <- rioja::crossval(WAPLS(sqrt(EMPD_prc[mask,relevTaxa]), EMPD_climate_meta$p_ann[mask]), nboot = 100)
modTjja_reltax <- rioja::crossval(WAPLS(sqrt(EMPD_prc[mask,relevTaxa]), EMPD_climate_meta$t_jja[mask]), nboot = 100)

predT_reltax <- predict(modT_reltax, MNT_prc[,relevTaxa])
predP_reltax <- predict(modP_reltax, MNT_prc[,relevTaxa])
predTjja_reltax <- predict(modTjja_reltax , MNT_prc[,relevTaxa])

##### selected 
EMPD_climate_meta_selected  <- EMPD_climate_meta[as.vector(EMPD_selected_subsets$selected_for_MNT),]
EMPD_climate_meta_selected <- droplevels(EMPD_climate_meta_selected)
EMPD_prc_selected <- EMPD_prc[as.vector(EMPD_selected_subsets$selected_for_MNT),]
EMPD_prc_selected <- EMPD_prc_selected[,which(colSums(EMPD_prc_selected) != 0)]
EMPD_prc_selected <- droplevels(EMPD_prc_selected)

# Training model with selected sites and all pollen
selT <- rioja::crossval(WAPLS(sqrt(EMPD_prc_selected), EMPD_climate_meta_selected$t_ann), nboot = 100)
selP <- rioja::crossval(WAPLS(sqrt(EMPD_prc_selected), EMPD_climate_meta_selected$p_ann), nboot = 100)
selTjja <- rioja::crossval(WAPLS(sqrt(EMPD_prc_selected), EMPD_climate_meta_selected$t_jja), nboot = 100)


predselT <- predict(selT, MNT_prc)
predselP <- predict(selP, MNT_prc)
predselTjja <- predict(selTjja , MNT_prc)

# Training model with selected sites and only pollen in MNT
monticchio.taxa <- colnames(EMPD_prc_selected)[which(colnames(EMPD_prc_selected) %in% colnames(MNT_prc))]

selT_montax <- rioja::crossval(WAPLS(sqrt(EMPD_prc_selected[,monticchio.taxa]), EMPD_climate_meta_selected$t_ann), nboot = 100)
selP_montax <- rioja::crossval(WAPLS(sqrt(EMPD_prc_selected[,monticchio.taxa]), EMPD_climate_meta_selected$p_ann), nboot = 100)
selTjja_montax <- rioja::crossval(WAPLS(sqrt(EMPD_prc_selected[,monticchio.taxa]), EMPD_climate_meta_selected$t_jja), nboot = 100)

predselT_montax <- predict(selT_montax, MNT_prc)
predselP_montax <- predict(selP_montax, MNT_prc)
predselTjja_montax <- predict(selTjja_montax , MNT_prc)

# Training model with selected sites and only relevant pollen in MNT
relevTaxa <- which(colSums(MNT_prc) > 50) # 41 relevant taxa
mask2 <- rowSums(EMPD_prc_selected[,relevTaxa]) != 0

selT_reltax <- rioja::crossval(WAPLS(sqrt(EMPD_prc_selected[mask2,relevTaxa]), EMPD_climate_meta_selected$t_ann[mask2]), nboot = 100)
selP_reltax <- rioja::crossval(WAPLS(sqrt(EMPD_prc_selected[mask2,relevTaxa]), EMPD_climate_meta_selected$p_ann[mask2]), nboot = 100)
selTjja_reltax <- rioja::crossval(WAPLS(sqrt(EMPD_prc_selected[mask2,relevTaxa]), EMPD_climate_meta_selected$t_jja[mask2]), nboot = 100)


predselT_reltax <- predict(selT_reltax, MNT_prc[,relevTaxa])
predselP_reltax <- predict(selP_reltax, MNT_prc[,relevTaxa])
predselTjja_reltax <- predict(selTjja_reltax , MNT_prc[,relevTaxa])




options(scipen = 999)
plot(rownames(MNT_prc),predT$fit[,2],'l')
plot(rownames(MNT_prc),predTjja$fit[,2],'l')
plot(rownames(MNT_prc),predP$fit[,2],'l')

# test <- MNT_prc[,c(40:80,1:20,81:88,21:39)]
# colnames(test)[1:2] <- c("gatto","cane")
# predT_montax <- predict(modT_montax, test)
# plot(rownames(MNT_prc),predT_montax$fit[,2],'l')
# 
# predT_montax <- predict(modT_montax, MNT_prc)
# plot(rownames(MNT_prc),predT_montax$fit[,2],'l')

#OPS ok apparently it doesn't care for the name of the variables

#generate random strings
# randomstring <- function(n = 5000) {
#   a <- do.call(paste0, replicate(5, sample(LETTERS, n, TRUE), FALSE))
#   paste0(a, sprintf("%04d", sample(9999, n, TRUE)), sample(LETTERS, n, TRUE))
# }
# colnames(test) <- randomstring(length(colnames(test)))
# predtest <-  predict(modT_montax, test)
# #Error in .predict(object = object, newdata = newdata, sse = sse, nboot = nboot,  : 
# #No species in common between model and newdata
# 
# # all right, it means that it does the prediction only with the same species he finds.
# test <- MNT_prc
# 
# colnames(test)[c(11:length(colnames(test)))] <- randomstring(length(colnames(test))-10)
# test <- test[,c(11:88,1:10)]
# predtest <-  predict(modT_montax, test)
# plot(rownames(test),predtest$fit[,2],'l')

# all right it means it actually care for the names.
# ALL GOOD.


screeplot(modT_montax)
screeplot(modT_reltax)
# to train the model only on 41 variables (relevant taxa, seems to add more noise)


rand.t.test(modT_montax)
rand.t.test(modT_reltax)

screeplot(modT)
rand.t.test(modT)

plot(rownames(MNT_prc),predT$fit[,3],'l')
plot(rownames(MNT_prc),predT$fit[,4],'l')
plot(rownames(MNT_prc),(predT$fit[,3]+predT$fit[,4])/2,'l')

screeplot(modP)
rand.t.test(modP)
plot(rownames(MNT_prc),predP$fit[,3],'o', col='red')
screeplot(selT)


screeplot(modT_montax)


par(mar = c(4, 4, 2, 4)) #mar gives the margine sizes!
plot(rownames(MNT_prc), predT$fit[, 2], type = "l",ylab="",xlab="", main="Reconstructed Tann and Pann", font.main = 2)
par(new = TRUE) #add another plot
plot(rownames(MNT_prc),predP$fit[,2],'l', col='red',ylab='',xlab='',axes=FALSE)
axis(4, col.axis = "red", col = "red")
mtext("Precip [mm]",  side = 4, col = "red",  line = 2)
mtext("Tann [°C]",side=2,col="black",line=2)
mtext("Years ago",side=1,col="black",line=2)
par(new=FALSE)


par(mar = c(4, 4, 2, 4)) #mar gives the margine sizes!
plot(rownames(MNT_prc), predselT$fit[, 2], type = "l",ylab="",xlab="", main="Reconstructed Tann and Pann", font.main = 2)
par(new = TRUE) #add another plot
plot(rownames(MNT_prc),predselP$fit[,1],'l', col='red',ylab='',xlab='',axes=FALSE)
axis(4, col.axis = "red", col = "red")
mtext("Precip [mm]",  side = 4, col = "red",  line = 2)
mtext("Tann [°C]",side=2,col="black",line=2)
mtext("Years ago",side=1,col="black",line=2)
par(new=FALSE)


par(mar = c(4, 4, 2, 4)) #mar gives the margine sizes!
plot(rownames(MNT_prc), predT$fit[, 2], type = "l",ylab="",xlab="", main="Reconstructed Tann(black) and Tannsel(blue)", font.main = 2)
par(new = TRUE) #add another plot
plot(rownames(MNT_prc),predselT$fit[,2],'l', col='blue',ylab='',xlab='',axes=FALSE)
#axis(4, col.axis = "red", col = "red")
#mtext("Precip [mm]",  side = 4, col = "red",  line = 2)
mtext("Tann [°C]",side=2,col="black",line=2)
mtext("Ya",side=1,col="black",line=2)
par(new=FALSE)


par(mar = c(4, 4, 2, 4)) #mar gives the margine sizes!
plot(rownames(MNT_prc), predP$fit[, 2], type = "l",ylab="",xlab="", main="Reconstructed Pann(black) and Pannsel(blue)", font.main = 2)
par(new = TRUE) #add another plot
plot(rownames(MNT_prc),predselP$fit[,2],'l', col='blue',ylab='',xlab='',axes=FALSE)
#axis(4, col.axis = "red", col = "red")
#mtext("Precip [mm]",  side = 4, col = "red",  line = 2)
mtext("Precip [mm]",side=2,col="black",line=2)
mtext("Ya",side=1,col="black",line=2)
par(new=FALSE)




par(mar = c(4, 4, 2, 4)) #mar gives the margine sizes!
plot(rownames(MNT_prc), predTjja$fit[, 3], type = "l",ylab="",xlab="", main="Reconstructed Tjja and Pann", font.main = 2)
par(new = TRUE) #add another plot
plot(rownames(MNT_prc),predP$fit[,4],'l', col='red',ylab='',xlab='',axes=FALSE)
axis(4, col.axis = "red", col = "red")
mtext("Precip [mm]",  side = 4, col = "red",  line = 2)
mtext("Tann [°C]",side=2,col="black",line=2)
mtext("Years ago",side=1,col="black",line=2)
par(new=FALSE)

# to me Tjja and Pann looks anticorrelated
cor(predTjja$fit[, 3],predP$fit[, 3])

cor(predT$fit[, 3],predP$fit[, 3]) #no correlation between Tann & Pann

cor(predT$fit[, 3],predTjja$fit[, 3]) #good

cor(predT$fit[, 3],predselT$fit[, 3])
cor(predP$fit[, 3],predselP$fit[, 3])


#######################
#### Now I want to check this:
### Questions:
## Does the result of reconstructions changes if I train all or a subset of taxa?
## i.e. it changes when I consider only the taxa of monticchio or the relevant taxa ?

screeplot(modT)
screeplot(modT_montax)
screeplot(modT_reltax)
screeplot(modP)
screeplot(modP_montax)
screeplot(modP_reltax)
screeplot(modTjja)
screeplot(modTjja_montax)
screeplot(modTjja_reltax)
screeplot(selT)
screeplot(selT_montax)
screeplot(selT_reltax)
screeplot(selP)
screeplot(selP_montax)
screeplot(selP_reltax)
screeplot(selTjja)
screeplot(selTjja_montax)
screeplot(selTjja_reltax)

#Screeplots were the taxa were only the relvant one for monticchio look very werid,
# probably because with only that few variables, the model is not able to describe properly the sites
plot(rownames(MNT_prc), predT_montax$fit[, 3], type = "l", col="blue", main="Reconstructed Tann, various models", font.main = 2)
lines(rownames(MNT_prc), predT$fit[, 3], type = "l",col = 'red')
lines(rownames(MNT_prc), predT_reltax$fit[, 3], type = "l", col="green")

#results with the super small subset totaly wrong
# the other one may be good, it only looks more extreme
plot(rownames(MNT_prc), predTjja_montax$fit[, 3], type = "l", col="blue", main="Reconstructed Tjja, various models", font.main = 2)
lines(rownames(MNT_prc), predTjja$fit[, 3], type = "l",col = 'red')
lines(rownames(MNT_prc), predTjja_reltax$fit[, 3], type = "l", col="green")

plot(rownames(MNT_prc), predP$fit[, 3], type = "l",col = 'red', main="Reconstructed Pann, various models", font.main = 2)
lines(rownames(MNT_prc), predP_montax$fit[, 3], type = "l", col="blue")
lines(rownames(MNT_prc), predP_reltax$fit[, 3], type = "l", col="green")



##2) How different are the results when considering only the selected sites?


plot(rownames(MNT_prc), predselT$fit[, 3], type = "l",col = 'blue', main='Tann, blue=selected sited, black=site in range')
lines(rownames(MNT_prc), predT$fit[, 3], type = "l",col = 'black')

plot(rownames(MNT_prc), predselTjja$fit[, 3], type = "l",col = 'blue', main='Tann, blue=selected sited, black=site in range')
lines(rownames(MNT_prc), predTjja$fit[, 3], type = "l",col = 'black')


plot(rownames(MNT_prc), predselT_montax$fit[, 3], type = "l",col = 'blue', main='Tann, blue=selected sited, black=site in range')
lines(rownames(MNT_prc), predT_montax$fit[, 3], type = "l",col = 'black')
