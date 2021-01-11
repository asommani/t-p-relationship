# ------------ CONSTANTS -----------------
# omega = 3 # Exponent in Fu-Zhang form of Budyko curve to compare alpha and MI [Zhang et al. 2004]
# lambda = 2.45 # Latent heat of vaporisation (MJ kg^-1)
# gamma = 0.067 # psychrometer constant (kPa K^-1)
# magnus_roche_a = 0.6108 # 1. constant  in del e_s / del T, derivative of Roche-Magnus formula for saturated vapor pressure of water (Allen et al. 1998)
# magnus_roche_b = 17.27 # 2. constant  in del e_s / del T, derivative of Roche-Magnus formula for saturated vapor pressure of water (Allen et al. 1998)
# magnus_roche_c = 237.3 # 3. constant  in del e_s / del T, derivative of Roche-Magnus formula for saturated vapor pressure of water (Allen et al. 1998)
# magnus_roche_abc = 2503.1628468 # a*b*c; product of constants in del e_s / del T, derivative of Roche-Magnus formula for saturated vapor pressure of water (Allen et al. 1998)
# dark_scale = 0.025 # Parameter for contribution of dark respiration to CO2 compensation point [Prentice et al. 2014]
# visc_offset = 138 # 183 = constant in formula for eta? (approx. 273.15 - 137.546) [http://ddbonline.ddbst.de/VogelCalculation/VogelCalculationCGI.exe?component=Water, Prentice et al. 2017]
# R_o = 400 # Incoming radiation --> Sounds very rough...
# R = 8.314 # Universal gas constant (J mol^-1 K^-1)
# dHc = 79430 # Carbon activation energy (J mol^-1) [Bernacchi et al. 2001]
# dHo = 36380 # Oxygen activation energy (J mol^-1) [Bernacchi et al. 2001]
# dHcp = 37830 # Compensation point activation energy (J mol^-1)
# O = 210 # Atmospheric concentration of oxygen (permil)
# C = 14.76 # Empirical constant to estimate \chi when delta_E is in mm [Wang et al. 2014, Prentice et al. 2014]
# modern_CO2 = 340 # Modern CO2 concentration in ppm
# root_factor = 4 # Root factor in empirical estimate of \chi [Wang et al. 2014, Prentice et al. 2014]

# ------- HELP FUNCTIONS ---------------
# Effective Michaelis-Menten coefficient for carboxylation (mu_mol mol^-1) [Farquhar 1980, Bernacchi et al. 2001]
# CHECKED --> OK
K <- function(Temperature, dHc=79430, dHo=36380, R=8.314, O=210) {
  pre_calc <- 1/R*(1/298 - 1/(Temperature + 273.15))
  K_c <- 404.9 * exp(dHc * pre_calc)
  K_o <- 278.4 * exp(dHo * pre_calc)
  return (K_c * ( 1 + O/(K_o)))
}

# Viscosity of water, following [Vogel 1921, http://ddbonline.ddbst.de/VogelCalculation/VogelCalculationCGI.exe?component=Water, Prentice et al. 2014 / Wang et al. 2014, Roderick and Berry 2001]
# Temperature in Celsius
# Constants in Prentice et al. 2017: visc_a=0.024258,visc_b=580,visc_c=135.15
# CHECKED --> OK (Constants can vary slightly, but shouldn't change results substantially)
eta <- function(Temperature, visc_a=0.024258, visc_b=580, visc_c=135.15) {
  return( visc_a * exp(visc_b/(Temperature + 273.15 - visc_c)) )
}

# Balance of net incoming shortwave and net outgoing longwave radiation [Linacre 1968]
# Gives the value for R_n in MJ kg^(-1) a^(-1) mm
# Based on insolation, sunshine fraction (S_f ~ 1 - cloud_cover) and Temperature
# Sunshine fraction is function of Moisture Index
# R_o = incoming radiation
# SHOULD BE LATITUDE DEPENDENT, BUT ISN'T YET
# I cannot find the exact constants in Linacre 1968
# CHECKED --> OK FOR PRENTICE ET AL. 2017 (NEEDS TO BE ADAPTED FOR OTHER AREAS)
R_n <- function(Temperature, mi, lat, R_o=400) {
  scale_factor <- 365.24*24*60*60*1e-06 # [s/yr] * 1e-06 (ICheck where 1e-06 comes from)
  return( scale_factor * ( 0.83 * R_o * (0.25 + 0.5 * S_f(mi)) - (107 - Temperature) * (0.2 + 0.8 * S_f(mi)) ) )
}

# Fraction of sunshine hours [Prentice et al. 2017]
# Empirical estimate as function of MI
# CHECKED --> OK FOR PRENTICE ET AL. 2017 (ESTIMATED FOR AUSTRALIA, UNCLEAR IF IT HOLDS FOR OTHER AREAS)
S_f <- function(mi) {
  return(0.6611 * exp(-0.74*mi) + 0.2175)
}

# Compute temperature dependent part of equilibrium evapotranspiration (evaporation over well-watered vegetation surface) [Huntingford and Monteith 1998]
# Constants from Huntingford and Monteith 1998, Allen et al. 1998
# CHECKED --> OK
pre_calc_E_q <- function(Temperature, magnus_roche_a=0.6108, magnus_roche_b=17.27, magnus_roche_c=237.3, magnus_roche_abc=2503.1628468, lambda=2.45, gamma=0.067) {
  return( (1 + gamma * (magnus_roche_c + Temperature)^2/(magnus_roche_abc) * exp(-magnus_roche_b*Temperature/(magnus_roche_c + Temperature)))^(-1)/lambda )
}

# Compute equilibrium evapotranspiration (evaporation over well-watered vegetation surface) [Huntingford and Monteith 1998]
# Product of radiation and temperature only dependent part of Huntingford and Monteith 1998
# CHECKED --> OK
E_q <- function(Temperature, mi, R_o=400, magnus_roche_a=0.6108, magnus_roche_b=17.27, magnus_roche_c=237.3, magnus_roche_abc=2503.1628468, lambda=2.45, gamma=0.067) {
  pre_calc <- pre_calc_E_q(Temperature,magnus_roche_a,magnus_roche_b,magnus_roche_c,magnus_roche_abc,lambda,gamma)
  radiation <- R_n(Temperature,mi,R_o)
  return( radiation * pre_calc )
}

# Compute E_q - E_a
# E_a = Area-averaged actual evapotransporation (E_a) based on Fu_Zhang form of 'Budyko curve' [Zhang et al. 2004]
# CHECKED --> OK
delta_e <- function(E_q, mi, omega = 3) {
  return( E_q * ( abs(1 + (mi^omega))^(1/omega) - mi ) )
}

# Compute inverse of chi = c_i/c_a
# Empirical formula for chi from [Wang et al. 2014, Prentice et al. 2014]
chi_inverse <- function(Temperature, mi, C=14.76, root_factor=4, R_o=400, magnus_roche_a=0.6108, magnus_roche_b=17.27, magnus_roche_c=237.3, magnus_roche_abc=2503.1628468, lambda=2.45, gamma=0.067, visc_a=0.024258, visc_b=580, visc_c=135.15, dHc=79430, dHo=36380, R=8.314, O=210) {
  delta_e <- delta_e(E_q(Temperature,mi,R_o,magnus_roche_a,magnus_roche_b,magnus_roche_c,magnus_roche_abc,lambda,gamma), mi)
  return( 1 + C * (eta(Temperature,visc_a,visc_b,visc_c)/K(Temperature,dHc,dHo,R,O))^(1/2) * delta_e^(1/root_factor) )
}

# Calculates c_i
# Based on ambient CO2 concentration (c_a) and ratio of chi = c_i/c_a
# Compute chi as function of temperature and MI
c_i <- function(Temperature, mi, c_a, C=14.76, root_factor=4, R_o=400, magnus_roche_a=0.6108, magnus_roche_b=17.27, magnus_roche_c=237.3, magnus_roche_abc=2503.1628468, lambda=2.45, gamma=0.067, visc_a=0.024258, visc_b=580, visc_c=135.15, dHc=79430, dHo=36380, R=8.314, O=210) {
  return( c_a / chi_inverse(Temperature, mi, C, root_factor, R_o, magnus_roche_a, magnus_roche_b, magnus_roche_c, magnus_roche_abc, lambda, gamma, visc_a, visc_b, visc_c, dHc, dHo, R, O) )
}

# Compute e for given temperature, mi, and co2 concentration
# Version of e without unnecessary constants
# Using pre-computed K, eta, temperature-only-dependent part of E_q
# HERE I CHANGED THE FORMULA FROM delta_E * chi^{-1} TO delta_E / (1 - chi^{-1}) AFTER TRYING TO REPRODUCE THE RESPECTIVE COMPUTATIONS
# ADDITIONALLY, THIS FUNCTION IS LESS EFFICIENT AS BEFORE BECAUSE I TRIED TO FUNCTIONALIZE ALL PARTS OF THE CODE TO IMPROVE READIBILITY
useable_e <- function(Temperature, mi, pre_K, pre_eta, pre_sec_E_q, R_o=400, magnus_roche_a=0.6108, magnus_roche_b=17.27, magnus_roche_c=237.3, magnus_roche_abc=2503.1628468, lambda=2.45, gamma=0.067, omega=3, C=14.76, root_factor=4, visc_a=0.024258, visc_b=580, visc_c=135.15, dHc=79430, dHo=36380, R=8.314, O=210) {
  # Original version:
  #pre_E_q <- pre_calc_E_q(Temperature,mi, pre_sec_E_q) # E_q
  #cur_eqm <- abs(delta_e(pre_E_q, mi)) # delta_E
  #return(cur_eqm * (C * (pre_eta/pre_K)^(1/2) * (cur_eqm)^(1/D_root_factor) + 1)^(-1))
  # New version:
  E_q <- E_q(Temperature, mi, R_o, magnus_roche_a, magnus_roche_b, magnus_roche_c, magnus_roche_abc, lambda, gamma)
  delta_E <- delta_e(E_q, mi, omega)
  return(delta_E / (1 - chi_inverse(Temperature,mi, C, root_factor, R_o, magnus_roche_a, magnus_roche_b, magnus_roche_c, magnus_roche_abc, lambda, gamma, visc_a, visc_b, visc_c, dHc, dHo, R, O)^(-1)))
}

# Compute difference of e(T_rec,m_true,c_a) and e(T_ref,m_rec,c_am)
# Version with pre-computed K, eta, temperature-only-dependent part of E_q
e_difference <- function(m_true, T_rec, K_rec, eta_rec, E_q_sec_rec, use_e_pre) {
  m_true = abs(m_true)
  return(abs(useable_e(T_rec, m_true, K_rec, eta_rec, E_q_sec_rec) - use_e_pre))
}


# ------- COMPENSATION POINT -----------
# Photorespiratory compensation point (leaf internal CO2 at which CO2 uptake would be zero) [Bernacchi et al. 2001]
# CHECKED --> OK
compensation_point <- function(Temperature, dHcp = 37830, R = 8.314) {
  pre_calc <- 1/R*(1/298 - 1/(Temperature + 273.15))
  return( 42.75 * exp(dHcp * pre_calc) )
}

# Compensation point = photorespiratory compensation points + dark respiration [Prentice et al. 2014]
# CHECKED --> OK
true_compensation_point <- function(Temperature, dHcp = 37830, R = 8.314, dark_scale = 0.025, dHc=79430, dHo=36380, O=210) {
  return( compensation_point(Temperature, dHcp, R) + dark_scale * K(Temperature,dHc,dHo,R,O) )
}

# Determines if the compensation point 'law' is upheld
# Check if internal c_i for given temperature, MI, and c_a is above the compensation point
# CHECKED --> OK
compensation_point_held <- function(Temperature, mi, c_a, C=14.76, root_factor=4, R_o=400, magnus_roche_a=0.6108, magnus_roche_b=17.27, magnus_roche_c=237.3, magnus_roche_abc=2503.1628468, lambda=2.45, gamma=0.067, visc_a=0.024258, visc_b=580, visc_c=135.15, dHc=79430, dHo=36380, R=8.314, O=210) {
  return( ( c_i(Temperature, mi, c_a, C, root_factor, R_o, magnus_roche_a, magnus_roche_b, magnus_roche_c, magnus_roche_abc, lambda, gamma) > true_compensation_point(Temperature) ) )
}


# ------- SOLVER -----------------------
# Find the optimal MI given the set variables
# Uses multiroot function from rootSolve package. I'm not sure if it solves the non-linear equation as well as fsolve in fortran
solve_for_delta_m <- function(m_rec, T_rec, T_ref, c_ratio, dHc=79430, dHo=36380, R=8.314, O=210, visc_a=0.024258, visc_b=580, visc_c=135.15, magnus_roche_a=0.6108, magnus_roche_b=17.27, magnus_roche_c=237.3, magnus_roche_abc=2503.1628468, lambda=2.45, gamma=0.067) {
  library(rootSolve)
  # Precalculate some variables that don't change for changing true MI
  K_rec = K(T_rec, dHc, dHo, R, O) # Michaelis-Menten coefficient for reconstructed temperature
  K_ref = K(T_ref, dHc, dHo, R, O) # Michaelis-Menten coefficient for reference temperature
  eta_rec = eta(T_rec, visc_a, visc_b, visc_c) # Viscosity of water for reconstructed temperature
  eta_ref = eta(T_ref, visc_a, visc_b, visc_c) # Viscosity of water for reference temperature
  E_q_sec_rec = pre_calc_E_q(T_rec, magnus_roche_a, magnus_roche_b, magnus_roche_c, magnus_roche_abc, lambda, gamma) # Temperature-only-dependent part of E_q for reconstructed temperature
  E_q_sec_ref = pre_calc_E_q(T_ref, magnus_roche_a, magnus_roche_b, magnus_roche_c, magnus_roche_abc, lambda, gamma) # Temperature-only-dependent part of E_q for reference temperature
  
  use_e_pre = c_ratio * useable_e(T_ref, m_rec, K_ref, eta_ref, E_q_sec_ref)
  e_difference_short <- function(m_true) {e_difference(m_true,T_rec,K_rec,eta_rec,E_q_sec_rec,use_e_pre)}
  return( abs(multiroot(e_difference_short, 1,rtol=1e-60,atol=1e-60,ctol=1e-60)$root) - m_rec )
}

# ------- WRAPPER FUNCTION -------------
mi_correction <- function(m_rec,T_diff,T_ref,c_ratio,lat=NULL,modern_CO2=340) {
  ### --- Inputs --- ####
  # m_rec: reconstructed moisture index (unitless)
  # T_ref: Modern day (or top core) temperature in Celsius
  # T_diff: T_ref - T_rec (difference between modern day temperature and temperature in the reconstruction)
  # c_ratio: c_past / c_modern (ratio of past and modern CO2 concentration)
  # lat: latitude irrelevant, it is still uncorrected for the latitude
  # modern_CO2: modern CO2 value
  T_rec = T_ref - T_diff # Reconstructed temperature
  
  # ------------ CONSTANTS -----------------
  # Define various constants
  # omega = 3 # Exponent in Fu-Zhang form of Budyko curve to compare alpha and MI [Zhang et al. 2004]
  # lambda = 2.45 # Latent heat of vaporisation (MJ kg^-1)
  # gamma = 0.067 # psychrometer constant (kPa K^-1)
  # magnus_roche_a = 0.6108 # 1. constant  in del e_s / del T, derivative of Roche-Magnus formula for saturated vapor pressure of water (Allen et al. 1998)
  # magnus_roche_b = 17.27 # 2. constant  in del e_s / del T, derivative of Roche-Magnus formula for saturated vapor pressure of water (Allen et al. 1998)
  # magnus_roche_c = 237.3 # 3. constant  in del e_s / del T, derivative of Roche-Magnus formula for saturated vapor pressure of water (Allen et al. 1998)
  # magnus_roche_abc = 2503.1628468 # a*b*c; product of constants in del e_s / del T, derivative of Roche-Magnus formula for saturated vapor pressure of water (Allen et al. 1998)
  # dark_scale = 0.025 # Parameter for contribution of dark respiration to CO2 compensation point [Prentice et al. 2014]
  # visc_offset = 138 # 183 = constant in formula for eta? (approx. 273.15 - 137.546) [http://ddbonline.ddbst.de/VogelCalculation/VogelCalculationCGI.exe?component=Water, Prentice et al. 2017]
  # R_o = 400 # Incoming radiation --> Sounds very rough...
  # R = 8.314 # Universal gas constant (J mol^-1 K^-1)
  # dHc = 79430 # Carbon activation energy (J mol^-1) [Bernacchi et al. 2001]
  # dHo = 36380 # Oxygen activation energy (J mol^-1) [Bernacchi et al. 2001]
  # dHcp = 37830 # Compensation point activation energy (J mol^-1)
  # O = 210 # Atmospheric concentration of oxygen (permil)
  # C = 14.76 # Empirical constant to estimate \chi when delta_E is in mm [Wang et al. 2014, Prentice et al. 2014]
  # modern_CO2 = 340 # Modern CO2 concentration in ppm
  # root_factor = 4 # Root factor in empirical estimate of \chi [Wang et al. 2014, Prentice et al. 2014]
  
  # Check if above compensation curve
  comp_point_held <- compensation_point_held(T_rec, m_rec, c_ratio * modern_CO2)
  
  # Add correction if above compensation curve
  output <- m_rec
  delta_m <- NA
  if (comp_point_held) {
    # Compute correction
    delta_m <- solve_for_delta_m(m_rec, T_rec, T_ref, c_ratio)
    output <- output + delta_m
  }
  return(list(m_true=output, m_delta=delta_m, comp_point=comp_point_held))
}
# comp_ponit=1 all good
# comp_point=0 too dry, failed
# m_delta: difference between the reconstructed and true value
# m_true 

# # ------- Fig. 2 from Prentice et al. 2017 ------------
# library(fields)
# lat = -20 # Latitude
# T_ref = 20 # Modern temperature / reference temperature
# T_diff <- 5
# c_ratio <- seq(0.5,1,by=0.01)
# m_rec <- seq(0,3,by=0.025)
# delta_m_field <- sapply(m_rec,function(y) sapply(c_ratio,function(x) mi_correction(y,T_diff,T_ref,x,lat,modern_CO2=340)$m_delta))
# 
# #pdf("Prentice_fig2_reproduction.pdf",width=14,height=10)
# image.plot(c_ratio,m_rec,delta_m_field,main="Fig. 2 from Prentice et al. 2017 (delta_m)",zlim=c(-1,1),xlab="c_a ratio",ylab="m_rec")
# axis(side=3,at=seq(0.5,1,by=0.1),labels=rep("",times=6))
# axis(side=4,at=seq(0,3,by=0.5),labels=rep("",times=7))
# #dev.off()
# 
# # Notes:
# # It looks fairly similar, but is not equal
# # Compensation points look correct (maybe some very small deviations)
# # Some numerical issues for very small values of m_rec
# 
# # ------- Fig. 4 from Prentice et al. 2017 ------------
# #pdf("Prentice_fig2_reproduction.pdf",width=14,height=10)
# plot(0:45,true_compensation_point(0:45),type="l", main="Fig. 4 from Prentice et al. 2017",xlab="Temp [°C]",ylab="CO2 concentration (ppm)")
# lines(0:100,c_i(0:100,0.5,180),type="l",col="red",lty=3)
# lines(0:100,c_i(0:100,2,180),type="l",col="darkgreen",lty=3)
# lines(0:100,c_i(0:100,0.5,340),type="l",col="red")
# lines(0:100,c_i(0:100,2,340),type="l",col="darkgreen")
# legend(x="topleft",legend=c("m=0.5, c_a=180","m=0.5, c_a=340","m=2, c_a=180","m=2, c_a=340","Compensation point"),col=c("red","red","darkgreen","darkgreen","black"),lwd=2,lty=c(3,1,3,1,1))
# #dev.off()
# 
# # Compensation points look correct (maybe some very small deviations)
# # However, the computed CO2 values (for c_i and \Gamma*) are scaling very differently than in the paper
# 


#### Add by me:
### Nils function for interpolating data
paleodata_interpolation <- function(data,interpolation_dates, interpolation_type='spectral') {
  #### function for interpolating the CO2 such that is on the same time steps of the fossil time
  ## data: data to interpolate, as zoo object
  ## interpolation_type:  'spectral' or 'spline', spectral uses MakeEquidistant from paleaospec, spline a pline
  ## interpolation_dates: date to have (e.g. fossil time) 
  
  require(zoo)
  if (interpolation_type=="spectral") {
    if (class(coredata(data)) != "matrix") {
      require(PaleoSpec)
      return(zoo(PaleoSpec::MakeEquidistant(index(data),data,time.target = interpolation_dates),order.by=interpolation_dates))
    } else {
      return(apply_zoo(data,function(x) PaleoSpec::MakeEquidistant(index(data),x,time.target = interpolation_dates),out_dates = interpolation_dates))
    }
  }
  if (interpolation_type=="spline") {
    if (class(coredata(data)) != "matrix") {
      return(zoo(spline(index(data),data,xout=interpolation_dates)$y,order.by=interpolation_dates))
    } else {
      return(apply_zoo(data,function(x) spline(index(data),x,xout=interpolation_dates)$y,out_dates = interpolation_dates))
    }
  }
}