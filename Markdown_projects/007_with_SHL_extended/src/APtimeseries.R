#pdf(paste0(plotsdir,"/AP_perc.pdf"),bg= "transparent", width = 5.5, height = 9)
#pdf(paste0(plotsdir,"/AP_perc.pdf"),bg= "transparent", width = 4.5, height = 9)

par(mfrow=c(5,1))
par(mar= c(5.1, 5.1, 3.1, 2.1), cex.axis=1.7)


par(bg=NA)
maincex = 2
labcex = 1.6
xlimi <- c(mis_transitions[5], mis_transitions[2])*0.001
mis_transitions[2]
mis_transitions[5]
#xlimi = c(mis_transitions[5]*0.001,mis_transitions[2]*0.001)
ft <- append(AP_corrected[["FAR"]]$foss.time, NA, after=which(FAR_meta$ISR>1500))*0.001
ap <- append(AP_corrected[["FAR"]]$pcnt_arb_pollen, NA, after=which(FAR_meta$ISR>1500))
#plot(ft, ap, "l", col="darkolivegreen4", main = paste0("FAR Fargher lake, arboreal pollen, (",FAR_meta[[1]][1]," lon, ",FAR_meta[[1]][2]," lat), ", FAR_meta[[1]][3]," m elevation"), xlab = "ka BP", ylab = "AP %",xlim=xlimi, xaxt='n')

mask <- ft > mis_transitions[2]*0.001 & ft < mis_transitions[5]*0.001

plot(ft[mask], ap[mask], "l", col="darkolivegreen4", main = paste0("Fargher lake, arboreal pollen"), xlab = "ka BP", ylab = "AP %",xlim=xlimi, xaxt='n', cex.main = maincex, cex.lab= labcex)
xtick<-seq(0,100, by=10)
axis(1, at=xtick, labels = T)
xtick<-seq(0,100, by=5)
axis(1, at=xtick, labels = F)


ft <- AP_corrected[["LIT"]]$foss.time*0.001
ap <-AP_corrected[["LIT"]]$pcnt_arb_pollen
#plot(ft, ap, "l", col="darkolivegreen4", main = paste0("LIT Little lake, arboreal pollen, (",LIT_meta[[1]][1]," lon, ",LIT_meta[[1]][2]," lat), ", LIT_meta[[1]][3]," m elevation"), xlab = "ka BP", ylab = "AP %",xlim=xlimi, xaxt='n')
mask <- ft > mis_transitions[2]*0.001 & ft < mis_transitions[5]*0.001

plot(ft[mask], ap[mask],  "l", col="darkolivegreen4", main = paste0("Little lake, arboreal pollen"), xlab = "ka BP", ylab = "AP %",xlim=xlimi, xaxt='n', cex.main = maincex, cex.lab= labcex)
xtick<-seq(0,100, by=10)
axis(1, at=xtick, labels = T)
xtick<-seq(0,100, by=5)
axis(1, at=xtick, labels = F)

ft <- append(AP_corrected[["TUL"]]$foss.time, NA, after=which(TUL_meta$ISR>1500))*0.001
ap <- append(AP_corrected[["TUL"]]$pcnt_arb_pollen, NA, after=which(TUL_meta$ISR>1500))  
#plot(ft, ap, "l", col="darkolivegreen4", main = paste0("TUL lake Tulane, arboreal pollen, (",TUL_meta[[1]][1]," lon, ",TUL_meta[[1]][2]," lat), ", TUL_meta[[1]][3]," m elevation"), xlab = "ka BP", ylab = "AP %",xlim=xlimi, xaxt='n')
mask <- ft > mis_transitions[2]*0.001 & ft < mis_transitions[5]*0.001

plot(ft[mask], ap[mask],  "l", col="darkolivegreen4", main = paste0("Lake Tulane, arboreal pollen"), xlab = "ka BP", ylab = "AP %",xlim=xlimi, xaxt='n', cex.main = maincex, cex.lab= labcex)
xtick<-seq(0,100, by=10)
axis(1, at=xtick, labels = T)
xtick<-seq(0,100, by=5)
axis(1, at=xtick, labels = F)

ft <- append(AP_corrected[["MNT"]]$foss.time, NA, after=188)*0.001
ap <- append(AP_corrected[["MNT"]]$pcnt_arb_pollen, NA, after=188)   
#plot(ft, ap, "l", col="darkolivegreen4", main = paste0("MNT Lago G. di Monticchio, arboreal pollen, (",coord_MNT[1]," lon, ",coord_MNT[2]," lat), ", coord_MNT[3]," m elev."), xlab = "ka BP", ylab = "AP %",xlim=xlimi, xaxt='n',yaxs="i")
mask <- ft > mis_transitions[2]*0.001 & ft < mis_transitions[5]*0.001

plot(ft[mask], ap[mask],  "l", col="darkolivegreen4", main = paste0("Lago Grande di Monticchio, arboreal pollen"), xlab = "ka BP", ylab = "AP %",xlim=xlimi, xaxt='n',yaxs="i", cex.main = maincex, cex.lab= labcex)
xtick<-seq(0,100, by=10)
axis(1, at=xtick, labels = T)
xtick<-seq(0,100, by=5)
axis(1, at=xtick, labels = F)

ft <- AP_corrected[["SHL"]]$foss.time*0.001
ap <-AP_corrected[["SHL"]]$pcnt_arb_pollen
#plot(ft, ap, "l", col="darkolivegreen4", main = paste0("LIT Little lake, arboreal pollen, (",LIT_meta[[1]][1]," lon, ",LIT_meta[[1]][2]," lat), ", LIT_meta[[1]][3]," m elevation"), xlab = "ka BP", ylab = "AP %",xlim=xlimi, xaxt='n')
mask <- ft > mis_transitions[2]*0.001 & ft < mis_transitions[5]*0.001

plot(ft[mask], ap[mask],  "l", col="darkolivegreen4", main = paste0("Sihailongwan, arboreal pollen"), xlab = "ka BP", ylab = "AP %",xlim=xlimi, xaxt='n', cex.main = maincex, cex.lab= labcex)
xtick<-seq(0,100, by=10)
axis(1, at=xtick, labels = T)
xtick<-seq(0,100, by=5)
axis(1, at=xtick, labels = F)

#par(mfrow=c(1,1))

