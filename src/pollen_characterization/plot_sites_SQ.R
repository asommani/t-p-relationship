# plot sites SQ 
cexi = 1.5

mp <- CAO_prc
mc <- CAO_climate
fp <- SHL_prc
fcoord <- coord_SHL
site_code <- 'SHL'
for (dist in seq(400,4800, by=400)){
  print(dist)
  plot_sq_distances(dist=dist,mp=mp,mc=mc,fp=fp,fcoord=fcoord, site_code=site_code,cexi=cexi,min_year = miny,max_year = maxy)
}

mp <- EMPD_prc
mc <- EMPD_climate_meta
fp <- MNT_prc
fcoord <- coord_MNT
site_code <- 'MNT'
for (dist in seq(400,4800, by=400)){
  print(dist)
  plot_sq_distances(dist=dist,mp=mp,mc=mc,fp=fp,fcoord=fcoord, site_code=site_code,cexi=cexi, min_year = miny,max_year = maxy)
}

mp <- NAMPD_prc
mc <- NAMPD_climate
fp <- TUL_prc
fcoord <- TUL_meta$coordinate
site_code <- 'TUL'
for (dist in seq(400,4800, by=400)){
  print(dist)
  plot_sq_distances(dist=dist,mp=mp,mc=mc,fp=fp,fcoord=fcoord, site_code=site_code,cexi=cexi, min_year = miny,max_year = maxy)
}

mp <- NAMPD_prc
mc <- NAMPD_climate
fp <- LIT_prc
fcoord <- LIT_meta$coordinate
site_code <- 'LIT'
for (dist in seq(400,4800, by=400)){
  print(dist)
  plot_sq_distances(dist=dist,mp=mp,mc=mc,fp=fp,fcoord=fcoord, site_code=site_code,cexi=cexi, min_year = miny,max_year = maxy)
}


mp <- NAMPD_prc
mc <- NAMPD_climate
fp <- FAR_prc
fcoord <- FAR_meta$coordinate
site_code <- 'FAR'
for (dist in seq(400,4800, by=400)){
  print(dist)
  plot_sq_distances(dist=dist,mp=mp,mc=mc,fp=fp,fcoord=fcoord, site_code=site_code,cexi=cexi, min_year = miny,max_year = maxy)
}


# # all 
# pdf(paste0(basedrive,'/sirius/plots/pollen_characterization/SQ_distances_in_proxy_sites.pdf'),height=7.4,width=13)
# par(mfrow=c(3,4))
# par(mar = c(4.1, 5.1, 0.3, 0.3))
# mp <- CAO_prc
# mc <- CAO_climate
# fp <- SHL_prc
# fcoord <- coord_SHL
# site_code <- 'SHL'
# for (dist in seq(400,4800, by=400)){
#   print(dist)
#   plot_sq_distances(dist=dist,mp=mp,mc=mc,fp=fp,fcoord=fcoord, site_code=site_code,cexi=1.5)
# }
# 
# mp <- EMPD_prc
# mc <- EMPD_climate_meta
# fp <- MNT_prc
# fcoord <- coord_MNT
# site_code <- 'MNT'
# for (dist in seq(400,4800, by=400)){
#   print(dist)
#   plot_sq_distances(dist=dist,mp=mp,mc=mc,fp=fp,fcoord=fcoord, site_code=site_code,cexi=1.5)
# }
# 
# mp <- NAMPD_prc
# mc <- NAMPD_climate
# fp <- TUL_prc
# fcoord <- TUL_meta$coordinate
# site_code <- 'TUL'
# for (dist in seq(400,4800, by=400)){
#   print(dist)
#   plot_sq_distances(dist=dist,mp=mp,mc=mc,fp=fp,fcoord=fcoord, site_code=site_code,cexi=1.5)
# }
# 
# mp <- NAMPD_prc
# mc <- NAMPD_climate
# fp <- LIT_prc
# fcoord <- LIT_meta$coordinate
# site_code <- 'LIT'
# for (dist in seq(400,4800, by=400)){
#   print(dist)
#   plot_sq_distances(dist=dist,mp=mp,mc=mc,fp=fp,fcoord=fcoord, site_code=site_code,cexi=1.5)
# }
# 
# 
# mp <- NAMPD_prc
# mc <- NAMPD_climate
# fp <- FAR_prc
# fcoord <- FAR_meta$coordinate
# site_code <- 'FAR'
# for (dist in seq(400,4800, by=400)){
#   print(dist)
#   plot_sq_distances(dist=dist,mp=mp,mc=mc,fp=fp,fcoord=fcoord, site_code=site_code,cexi=1.5)
# }