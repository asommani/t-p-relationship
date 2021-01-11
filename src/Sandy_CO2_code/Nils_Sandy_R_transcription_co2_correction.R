# Initalise given the reference variables
initialisation <- function(object, T_diff, T_ref, m_rec, c_ratio, lat=-30,args=c()) {
  # Set given values
  object$solver_args = args
  object$lat = lat
  object$T_rec = T_diff + T_ref
  object$T_ref = T_ref
  object$m_rec = m_rec
  object$c_ratio = c_ratio
  # Precalculate some variables that don't change for changing true MI
  object$K_rec = K(object$T_rec)
  object$K_ref = K(object$T_ref)
  object$eta_rec = eta(object$T_rec)
  object$eta_ref = eta(object$T_ref)
  object$E_q_sec_rec = pre_section_E_q(object$T_rec)
  object$E_q_sec_ref = pre_section_E_q(object$T_ref)
  object$use_e_pre = object$c_ratio * useable_e(object,object$T_ref,object$m_rec, object$K_ref, object$eta_ref, object$E_q_sec_ref)
  return(object)
}

# Find the optimal MI given the set variables
solve_for_delta_m <- function(object) {
  e_difference_short <- function(m_true) {e_difference(object, m_true)}
  return( abs(multiroot(e_difference_short, 1,rtol=1e-60,atol=1e-60,ctol=1e-60)$root) - object$m_rec )
}
### HOW DOES FSOLVE WORK HERE? WHAT DOES IT SOLVE FOR (e_difference with 1 as starting value?)

e_difference <- function(object, m_true) {
  m_true = abs(m_true)
  return(abs(useable_e(object,object$T_rec, m_true, object$K_rec, object$eta_rec, object$E_q_sec_rec) - object$use_e_pre))
}

# The version of E without unnecessary constants
useable_e <- function(object, T, m, pre_K, pre_eta, pre_sec_E_q) {
  pre_E_q <- pre_calc_E_q(T,m, pre_sec_E_q)
  cur_eqm <- abs(eqm(pre_E_q, m))
  return(cur_eqm * (object$C * (pre_eta/pre_K)^(1/2) * (cur_eqm)^(1/p_model_inverter$D_root_factor) + 1)^(-1))
}
  
# Internal c_i for the plant
get_c_i <- function(object) {
  return(c_i(object$T_rec, object$c_ratio * object$modern_CO2, object$m_rec))
}

# Determines if the compensation point 'law' is upheld
compensation_point_held <- function(object, m) {
  return( ( c_i(object$T_rec, object$c_ratio * object$modern_CO2, m) > true_compensation_point(object$T_rec) ) )
}

eqm <- function(pre_E_q, m) {
  return( pre_E_q * ( abs(1 + (m^p_model_inverter$omega))^(1/p_model_inverter$omega) - m ) )
}

E_q <- function(T, m) {
  return( R_n(T,m)/p_model_inverter$lam * (1 + p_model_inverter$gamma * (p_model_inverter$c+T)^2)/(p_model_inverter$abc) * exp(-p_model_inverter$b*T/(p_model_inverter$c + T))^(-1) )
}

pre_calc_E_q <- function(T, m, pre) {
 return(R_n(T, m)*pre)
}

pre_section_E_q <- function(T) {
  return( (1 + p_model_inverter$gamma * (p_model_inverter$c+T)^2/(p_model_inverter$abc) * exp(-p_model_inverter$b*T/(p_model_inverter$c + T)))^(-1)/p_model_inverter$lam )
}

# Gives the value for R_n in MJ kg^(-1) a^(-1) mm
R_n <- function(T, m, lat=-30) {
  scale_factor = (365.24*24*60*60*10)^(-6)
  return( scale_factor*(0.83*p_model_inverter$R_o*(0.25 + 0.5*S_f(m)) - (107 - T)*(0.2 + 0.8*S_f(m))) )
}

# Fraction of sunshine hours
S_f <- function(m) {
  return(0.6611 * exp(-0.74*m) + 0.2175)
}

K <- function(T) {
  pre_calc = 1/p_model_inverter$R*(1/298 - 1/(T + 273.15))
  return (404.9 * exp(p_model_inverter$dHc * pre_calc) * ( 1 + p_model_inverter$O/(278.4 * exp(p_model_inverter$dHo * pre_calc))))
}

eta <- function(T) {
  return( 0.024258 * exp(580/(T+p_model_inverter$visc_offset)) )
}

# Calculates c_i, could be sped up
c_i <- function(T, c_a, m) {
  return( c_a/c_a_c_i_ratio(T, m) )
}

c_a_c_i_ratio <- function(T, m) {
  delta_e <- eqm(E_q(T,m), m)
  return( 1 + p_model_inverter$C * (eta(T)/K(T))^(1/2) * delta_e^(1/p_model_inverter$D_root_factor) )
}

compensation_point <- function(T) {
  return( 42.75 * exp((p_model_inverter$delta_H/p_model_inverter$R)*(1/298 - 1/(273.15 + T))) )
}

true_compensation_point <- function(T) {
  return( compensation_point(T) + p_model_inverter$dark_scale*K(T) )
}

# Budyko relationship to give alpha from mi
alpha_from_mi_om3 <- function(mi) {
  return( 1 + mi - (1+mi^3)^(1/3) )
}

#calculate_m_true <- function(T_diff, T_ref, m_rec, c_a_diff) {
calculate_m_true <- function(T_diff, T_ref, m_rec, c_ratio) {
  p_model_inverter <- list()
  # Define various constants
  p_model_inverter$omega = 3
  p_model_inverter$lam = 2.45 # Latent heat of vaporisation (MJ kg^-1)
  p_model_inverter$gamma = 0.067 # psychrometer constant (kPa K^-1)
  p_model_inverter$a = 0.6108
  p_model_inverter$b = 17.27
  p_model_inverter$c = 237.3
  p_model_inverter$abc = 2503.1628468 # a*b*c
  p_model_inverter$dark_scale = 0.025
  p_model_inverter$visc_offset = 138
  p_model_inverter$R_o = 400
  p_model_inverter$R = 8.314 # Universal gas constant (J mol^-1 K^-1)
  p_model_inverter$dHc = 79430 # Carbon activation energy (J mol^-1)
  p_model_inverter$dHo = 36380 # Oxygen activation energy (J mol^-1)
  p_model_inverter$delta_H = 37830 # Compensation point activation energy (J mol^-1)
  p_model_inverter$O = 210 # Atsmopheric concentration of oxygen
  p_model_inverter$C = 14.76
  p_model_inverter$modern_CO2 = 340 # Modern CO2 concentration in ppm
  p_model_inverter$D_root_factor = 4
  p_model_inverter$solver_args = c()
  p_model_inverter <- initialisation(p_model_inverter,T_diff, T_ref, m_rec, c_ratio)
  #object <- initialisation(p_model_inverter,T_diff, T_ref, m_rec, c_a_diff)
  delta_m <- solve_for_delta_m(p_model_inverter)
  comp_point_held <- compensation_point_held(p_model_inverter,m_rec)
  output <- m_rec
  if (comp_point_held) {
    output <- output + delta_m
  }
  return( list(output=output, comp_point_held=comp_point_held, c_i=get_c_i(p_model_inverter)) )
  # WHAT DOES THIS MEAN???
  if ("main") {
    present_temp = 20
    past_temp = 15
    reconstructed_mi = 1.2
    modern_c_a = p_model_inverter$modern_CO2
    past_c_a = 250.0
  }
}



