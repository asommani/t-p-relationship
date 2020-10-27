#CC func


es <- function(Temp){ 
  es = 6.1094*exp(17.625*Temp/(Temp +243.04))
  return(es)}


#D(expression(6.1094*exp(17.625*Temp/(Temp +243.04))), "Temp")
#D(expression(A*exp(B*T/(T +C))), "T")

desdt <- function(Temp){ 
desdt <- 6.1094*(exp(17.625 * Temp/(Temp + 243.04))*
                   (17.625/(Temp + 243.04) - 17.625 * Temp/(Temp + 243.04)^2))
return(desdt)
}

#plot(c(-40:50), desdt(-40:50)/(desdt(-40:50)+gamma))

### the eq enfatizza the energy constrain on evaporation!
eq_evap <- function(Temp,NetRadiation=1,latentheat.return=T){ # Net radiation in W/m^2
  gamma <- 0.67 #hPa/C
  latentheat <- 2.45*10^6 #J/kg
  lambdaeqE <- (NetRadiation)*desdt(Temp)/(desdt(Temp)+gamma)
  #eqE in kg/(m^2 s)
  if (latentheat.return){return(lambdaeqE)} else {return(lambdaeqE/latentheat)}
}

# pdf(paste0(basedrive,'/sirius/plots/Precipitation_T-P_CC/CC/CC_equivalent_evap.pdf'),width = 5, height = 5)
# x <- c(-40:50)
# es_sensitivity <- (es(x)[-1]/es(x)[-length(x)]-1)*100
# eq_sensitivity <- (eq_evap(x,1)[-1]/eq_evap(x,1)[-length(x)]-1)*100
# 
# plot(x[-1],es_sensitivity, ylim=c(0,12),'l', lty =5, ylab='Sensitivity [%/C]', xlab = '[°C]')
# lines(x[-1],eq_sensitivity)
# legend('topright', legend = c("CC","Eq.Ev"),lty = c(5,1),bty='n')
 # dev.off()
# 
# es_sensitivity <- (es(x)[-1]/es(x)[-length(x)]-1)*100
# eq_sensitivity <- (eq_evap(x,1)[-1]/eq_evap(x,1)[-length(x)]-1)*100
# 
# plot(x,es(x), 'l', lty =5, ylab='Sensitivity [%/C]', xlab = '[°C]')
# plot(x,eq_evap(x,1),'l')
# legend('topright', legend = c("CC","Eq.Ev"),lty = c(5,1),bty='n')
# #eqE <- equilibrium_evapotranspiration(28,120) # kg/(m^2s)
# #eqE <- 86400*eqE # mm/day


#   pdf(paste0(basedrive,'/sirius/plots/Precipitation_T-P_CC/CC/CC_and_equivalent_evap_plots.pdf'),width = 11, height = 4)
#   par(mfrow=c(1,2))
#   cexi=1.58
#   x <- c(-40:50)
#   par(new = F)
#   par(family = 'serif')
#   par(mar = c(5,5,0.2,5))
#   par(bg=NA)
#   plot(x,es(x),"l", ylab = NA, xlab=NA, col="darkblue", axes=F, lwd=2) 
#   box(col="grey90")
#   axis(side = 4,col="darkblue",cex.axis=cexi*0.9,col.axis="darkblue",seq(0,140,by=20),cex=cexi)
#   mtext(side = 4, line = 3, expression(e[s] ~ '[hPa]'), col="darkblue", cex=cexi)
#   axis(side = 1,col="black", at = seq(-40,50,10), labels = F)
#   axis(side = 1,col="black",cex.axis=cexi*0.9)
#   mtext(side = 1, line = 3, "Temperature [°C]", cex=cexi)
#   par(new = T)
#   plot(x[-1],(es(x)[-1]/es(x)[-length(x)]-1)*100, ylab = NA, xlab=NA, pch=20,type="l",lwd=2, lty=2, col="maroon", axes=F, cex=0.5, ylim = c(0,11))
#   axis(side = 2,col="maroon", col.axis="maroon",at = seq(0,12,by=2),cex.axis=cexi*0.9)
#   mtext(side = 2, line = 3, 'Sensitivity [%/C]',cex=cexi, col="maroon")
#   grid()
#   #mtext(side = 2, line = 3, expression(frac(Delta * e[s],e[s]) ~'% change per 1°C increase'))
#   legend(-20,12, legend=c(expression(e[s]), 'Sensitivity'),
#          lty=c(1,2),lwd=c(1,2), col=c("darkblue", "maroon"), bty = "n",cex = cexi*0.9)
#   #expression(frac(e[s](italic(T+1*degree*C)),e[s](italic(T))) - 1)
#   par(new = F)
#   plot(x,eq_evap(x,1),"l", ylab = NA, xlab=NA, col="forestgreen", axes=F, lwd=2) 
#   box(col="grey90")
#   axis(side = 4,col="forestgreen",at = seq(0,1,by=0.2),col.axis="forestgreen",cex.axis=cexi*0.9)
#   mtext(side = 4, line = 3, expression(italic(f)[italic(E)[italic(eq)]]), col="forestgreen", cex=cexi)
#   axis(side = 1,col="black", at = seq(-40,50,10), labels = F)
#   axis(side = 1,col="black",cex.axis=cexi*0.9)
#   mtext(side = 1, line = 3, "Temperature [°C]", cex=cexi)
#   #lines(x, es_carla(x), col="purple")
#   par(new = T)
#   eq_sensitivity <- (eq_evap(x,1)[-1]/eq_evap(x,1)[-length(x)]-1)*100
#   plot(x[-1],eq_sensitivity, ylab = NA, xlab=NA, pch=20,type="l",lwd=2, lty=2, col="maroon", axes=F, cex=0.5,ylim=c(0,11))
#   axis(side = 2,col="maroon", at = seq(0,12,by=2), cex.axis=cexi*0.9,col.axis="maroon")
#   mtext(side = 2, line = 3, 'Sensitivity [%/°C]',cex=cexi, col="maroon")
#   grid()
#   #mtext(side = 2, line = 3, expression(frac(Delta * e[s],e[s]) ~'% change per 1°C increase'))
#   legend(-38,12, legend=c(expression(italic(f)[italic(E)[italic(eq)]]), 
#                          'Sensitivity'),lwd=c(1,2),  lty=c(1,2),cex=cexi*0.9, col=c("forestgreen", "maroon"), bty = "n")
#   par(new = F)
#   dev.off()
# #TeX('Sensitivity $\\[%$/°C$\\]$')