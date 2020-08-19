extent <- c(-168,180,20,83)
plotRGB(mondo,ext = extent(extent), interpolate= TRUE, axes=F, xlab="Longitude",ylab="Latitude")

points(EMPD_climate_meta$Longitude,EMPD_climate_meta$Latitude, col=alpha("gray10",0.5))
points(NAMPD_climate$Longitude,NAMPD_climate$Latitude, col=alpha("gray10",0.5), pch=5)
points(CAO_climate$Longitude,CAO_climate$Latitude, col=alpha("gray10",0.5), pch=2)

points(coord_MNT[1],coord_MNT[2],col="khaki1", pch=3, lwd = 2, cex=2)
points(LIT_meta[[1]][1],LIT_meta[[1]][2], col="magenta", pch=4, lwd = 2, cex=2)
points(FAR_meta[[1]][1],FAR_meta[[1]][2], col="maroon", pch=9, lwd = 2, cex=2)
points(TUL_meta[[1]][1],TUL_meta[[1]][2], col="orange", pch=7, lwd = 2, cex=2)
points(coord_SHL[1],coord_SHL[2],col="red", pch=12, lwd = 2, cex=2)

lines(mycirc(c(coord_MNT[1],coord_MNT[2]),3000*1000),col="khaki1")
lines(mycirc(c(FAR_meta[[1]][1],FAR_meta[[1]][2]),3000*1000),col="maroon")
lines(mycirc(c(LIT_meta[[1]][1],LIT_meta[[1]][2]),3000*1000),col="magenta")
lines(mycirc(c(TUL_meta[[1]][1],TUL_meta[[1]][2]),3000*1000),col="orange")
lines(mycirc(c(coord_SHL[1],coord_SHL[2]),3000*1000),col="red")

#x <- c(-90:-10)
#lines(x, -x+8,col="forestgreen")

legend("topleft", legend = c("Fargher Lake","Little Lake","Lake Tulane","Lago Grande di Monticchio","Sihailongwan"), col = c("maroon","magenta","orange","yellow","red"), pch  = c(9,4,7,3,12), bty='n')


legend("top", legend = c("3000km from Fargher Lake","3000km from Little Lake","3000km from Lake Tulane","3000km from Lago Grande di Monticchio","3000km from Sihailongwan"), col = c("maroon","magenta","orange","yellow","red"), lty  = 1, bty='n')


#legend("top", legend = c("Fargher Lake","Little Lake","Lake Tulane","Lago Grande di Monticchio","NAMPD samples (North American Modern Pollen Database)","EMPD samples (European Modern Pollen Database"), col = c("maroon","magenta","orange","yellow","gray10","gray10"), pch  = c(9,4,7,3,5,1), bty='n')
legend("topright", legend = c("NAMPD samples (North American Modern Pollen Database)","EMPD samples (European Modern Pollen Database)","Cao + Siberia unpubblished"), col = c("gray10","gray10","gray10"), pch  = c(5,1,2), bty='n')