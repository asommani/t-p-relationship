### HS correction
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
#basedrive="/stacywork"
load(file= paste0(basedrive, "/sirius/datasets/Events/EVENTS_from_nils.Rdata"))


hs_events[1,] <- c(15.8,19.2) # from DO paper (Kindler2014)
hs_events[2,] <- c(23.1,26.2) 
hs_events[3,] <- c(29.6,31.7)
hs_events[4,] <- c(38.4,39.9) 
hs_events[5,] <- c(47.8,49) 
hs_events[6,] <- c(60.9,63.2) 

description[3] <- " hs_events, Heinrich stadial events, from (Kindler2014) based on NGRIP (modified from Nils)" 

save(description,do_event_onsets,gis_duration_new,gis_onsets,h_events,hs_events,hs_mid_points,mis_transitions,ngrip_do_temp_diff,
     file= paste0(basedrive, "/sirius/datasets/Events/EVENTS.Rdata"))