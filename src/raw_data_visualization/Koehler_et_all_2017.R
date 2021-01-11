# Check CO2 from  Köhler et al. 2017

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'

CO2_v2 <- read.table(paste0(basedrive,'/sirius/data/Raw_data/Koehler-etal_2017/CO2_stack_156K_spline_V2.tab') , skip = 13)
colnames(CO2_v2) <-c('Age [ka BP]',	'CO2 [µmol/mol]','CO2 std dev [±]','dR_[CO2] [W/m**2]','dR_[CO2] std dev [±]')
CO2_v1 <- read.table(paste0(basedrive,'/sirius/data/Raw_data/Koehler-etal_2017/CO2_stack_156K_spline_V1.tab')
                     , skip = 13)
colnames(CO2_v1) <- c('Age [ka BP]',	'CO2 [µmol/mol]', 'dR_[CO2] [W/m**2]') # dR radiative focing!
plot(CO2_v1$`Age [ka BP]`,CO2_v1$`CO2 [µmol/mol]`,'l')
lines(CO2_v2$`Age [ka BP]`,CO2_v2$`CO2 [µmol/mol]`,'l', col='blue')
# they are the same:
all(CO2_v1$`CO2 [µmol/mol]`==CO2_v2$`CO2 [µmol/mol]`)
# CO2_v2 has also standard deviation

plot(CO2_v1$`Age [ka BP]`,CO2_v1$`dR_[CO2] [W/m**2]`,'l', main='CO2 radiative forcing')
