# SHL autocorrelation

#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"

library(rioja)
library(geosphere)


load(paste0(basedrive, "/sirius/datasets/SHL_Cao_reconstructions/SHL_moderndata.RData"))
coord_SHL <- c(126.6,42.2833,797)


mp <- mod.poll
mc <- mod.clim
fp <- foss.poll
fcoord <- coord_SHL
site_code <- 'SHL'

modern.pollen.distances <- as.matrix(paldist(mp/100,dist.method="sq.chord"))/2

mclatlon <- as.matrix(mc[,c("Longitude","Latitude")])
expanded_mclatlon <- array(mclatlon, c(dim(mclatlon), dim(mclatlon)[1]))
  
dists <- distGeo(mclatlon, expanded_mclatlon) #nope... too stupid.


# following 
#https://rpubs.com/quarcs-lab/spatial-autocorrelation

knitr::opts_chunk$set(echo = TRUE)

library(tidyverse)  # Modern data science workflow
library(sf)
library(sp)
library(spdep)
library(rgdal)
library(rgeos)
library(tmap)
library(tmaptools)
library(spgwr)
library(grid)
library(gridExtra)


# Change the presentation of decimal numbers to 4 and avoid scientific notation
options(prompt="R> ", digits=4, scipen=999)

