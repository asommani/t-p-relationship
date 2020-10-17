#Clausius-Clapeyon is simply:
#dP/dT = (L/Tdv) dT       # P Pressure, L specific Latent heat, dv specific volume change
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive="/Users/annarella/OneDrive/STACY_Tesi"
plotdrive_temp = paste0(basedrive,"/sirius/temp")
library(grDevices)
library(latex2exp)
x <- c(-40:50)
#-40 to 50 $^\circ$C (maximum relative error of less than 0.384\%)

#August- Roche - Magnus - Formula 
#from wikipedia
es <- function(Temp){ 
  es = 6.1094*exp(17.625*Temp/(Temp +243.04))
  return(es)}

##### setting fonts

########################
#6.1094 hPa


#from Carla slides:
es_carla = function(Temp){
  A = 6.11 #hPa
  beta = 0.068 #Celsius^-1
  return(A*exp(beta*Temp))
}


plot(x[-1],es(x)[-1]/es(x)[-length(x)]-1, ylab = "saturation vapour pressure % change", xlab="Temperature [Celsius]")
points(x[-1],es_carla(x)[-1]/es_carla(x)[-length(x)]-1,col="red")

plot(x,es_carla(x),col="red")
points(x,es(x), ylab = "saturation vapour pressure [hPA]", xlab="Temperature [Celsius]")


plot(x,es(x), "l", col="blue")
plot(x[-1],es(x)[-1]/es(x)[-length(x)]-1, ylab = expression(e[s]), xlab="Temperature [Celsius]")
plot(x[-1],es(x)[-1]/es(x)[-length(x)]-1, ylab = TeX('$e_s$ % change per 1°C increase'), xlab="Temperature [Celsius]", pch=20, col="purple")

svg(paste0(plotdrive_temp,"/e_s.svg"), width = 5, height = 6, bg=NA)
#png(paste0(plotdrive_temp,"/e_s.png"), width = 500, height = 600, bg=NA)
#quartz()
par(mar = c(5,5,2,5))
par(bg=NA)
plot(x,es(x), "l", col="blue", xlab = "Temperature [Celsius]",ylab=expression(e[s] ~ '[hPa]'), main=expression('Saturation water vapour pressure' ~ e[s])) #TeX("Saturation water vapour pressure $e_s$"),lwd=1.2)
par(new = T)
#plot(x[-1],es(x)[-1]/es(x)[-length(x)]-1, ylab = TeX('$e_s$ % change per 1°C increase'), xlab="Temperature [Celsius]", pch=20, col="purple")
plot(x[-1],(es(x)[-1]/es(x)[-length(x)]-1)*100, ylab = NA, xlab=NA, pch=20, col="purple", axes=F, cex=0.5)
axis(side = 4,col="purple")
#mtext(side = 4, line = 3, TeX('$\frac{\\delta e_{s}}{e}$ % change per 1°C increase'))
mtext(side = 4, line = 3, expression(frac(delta * e[s],e[s]) ~'% change per 1°C increase'))
#legend("top",  legend=c(expression(e[s](italic(T))), expression(frac(delta * e[s],e[s])(italic(1°C)))),lty=c(1,0), pch=c(NA, 20), col=c("blue","purple"))
legend("top",
       legend=c(expression(e[s](italic(T))), expression(frac(delta * e[s],e[s])(italic(+1*degree*C)))),
       lty=c(1,0), pch=c(NA, 20), col=c("blue", "purple"), bty = "n")
dev.off()

### For Thesis!!!

#quartzFonts(palatino = c("Palatino Regular","Palatino Italic", "Palatino Bold","Palatino Bold Italic"))
#quartzFonts(avenir = c("Avenir Book", "Avenir Black", "Avenir Book Oblique", "Avenir Black Oblique"))
cexi=1.45

pdf(paste0(plotdrive_temp,"/e_s_serif.pdf"), width = 6, height = 4.375, bg=NA)
par(family = 'serif')
par(mar = c(5,5,2,5))
par(bg=NA)
plot(x,es(x),"l", ylab = NA, xlab=NA, col="blue", axes=F, lwd=2) 
box(col="grey90")
axis(side = 4,col="blue",col.axis="blue")
mtext(side = 4, line = 3, expression(e[s] ~ '[hPa]'), col="blue", cex=cexi)
axis(side = 1,col="black", at = seq(-40,50,10), labels = F)
axis(side = 1,col="black")
mtext(side = 1, line = 3, "Temperature [Celsius]", cex=cexi)
#lines(x, es_carla(x), col="purple")
grid()
par(new = T)
plot(x[-1],(es(x)[-1]/es(x)[-length(x)]-1)*100, ylab = NA, xlab=NA, pch=20, col="maroon", axes=F, cex=0.5)
axis(side = 2,col="maroon", col.axis="maroon")
mtext(side = 2, line = 3, expression(e[s] ~'% change per 1°C increase'),cex=cexi, col="maroon")

#mtext(side = 2, line = 3, expression(frac(Delta * e[s],e[s]) ~'% change per 1°C increase'))
legend("top", legend=c(expression(e[s](italic(T))), 
       expression(frac(e[s](italic(T+1*degree*C)),e[s](italic(T))) - 1)),
       lty=c(1,0), pch=c(NA, 20), col=c("blue", "maroon"), bty = "n")
par(new = F)
#expression(frac(Delta * e[s],e[s])(italic(+1*degree*C))~'%'))
#plot(x,es(x), "l", col="blue", xlab ="Temperature [Celsius]" ,ylab=expression(e[s] ~ '[hPa]'), main=expression('Saturation water vapour pressure' ~ e[s])) #TeX("Saturation water vapour pressure $e_s$"),lwd=1.2)
#lines(x,es(x)*(1+0.00384))
dev.off()

pdf(paste0(plotdrive_temp,"/e_s_percentage_error_in_using_simplified_version.pdf"), width = 6, height = 4.375, bg=NA)
x <- c(-40:50)
plot(x,(es_simplified(x)-es(x))*100/es(x),'l', xlab="[°C]",ylab="% error in e_s",
     main="% Error in simplified CC: es=6.11*exp(0.067T)", cex.lab=cexi, cex.axis=cexi, cex.main=cexi*0.9)
dev.off()
