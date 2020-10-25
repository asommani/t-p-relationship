#CC func


es <- function(Temp){ 
  es = 6.1094*exp(17.625*Temp/(Temp +243.04))
  return(es)}


#D(expression(6.1094*exp(17.625*Temp/(Temp +243.04))), "Temp")

desdt <- function(Temp){ 
desdt <- 6.1094*(exp(17.625 * Temp/(Temp + 243.04))*
                   (17.625/(Temp + 243.04) - 17.625 * Temp/(Temp + 243.04)^2))
return(desdt)
}

#plot(c(-40:50), desdt(-40:50)/(desdt(-40:50)+gamma))

### the eq enfatizza the energy constrain on evaporation!
eq_evap <- function(Temp,NetRadiation=1){ # Net radiation in W/m^2
  gamma <- 0.67 #hPa/C
  latentheat <- 2.45*10^6 #J/kg
  eqE <- NetRadiation* desdt(Temp)/(desdt(Temp)+gamma)
  #eqE in kg/(m^2 s)
  return(eqE)
}

# pdf(paste0(basedrive,'/sirius/plots/Precipitation_T-P_CC/CC/CC_equivalent_evap.pdf'),width = 5, height = 5)
# x <- c(-10:40)
# es_sensitivity <- (es(x)[-1]/es(x)[-length(x)]-1)*100
# eq_sensitivity <- (eq_evap(x,1)[-1]/eq_evap(x,1)[-length(x)]-1)*100
# 
# plot(x[-1],es_sensitivity, ylim=c(0,9), 'l', lty =5, ylab='Sensitivity [%/C]', xlab = '[°C]')
# lines(x[-1],eq_sensitivity)
# legend('topright', legend = c("CC","Eq.Ev"),lty = c(5,1),bty='n')
# dev.off()


#eqE <- equilibrium_evapotranspiration(28,120) # kg/(m^2s)
#eqE <- 86400*eqE # mm/day
