# helpscript3-Sihailongwan-ModAnalogLocs.R, run BMA & WAPLS and plot the analog
# locations for 10k slices in 3x3 plot (basically, reformatting the code for helpscript2)

# fos <- foss.poll  #foss.poll
# age <- foss.time  #foss.poll$age
# spp.orig <- mod.poll  #mod.poll
df.rec <- list()  #<-------------- output data frame list for the reconstruction
lats = mod.clim$Latitude
lons = mod.clim$Longitude
lonrec = 126.6
latrec = 42.283
# # july temp: 20.7C Pann 775 nboot <- 100
preds.out <- list(BMA = list(), WAPLS = list())
for (i in 1:length(indrec)) {
  # assign modern climate variable
  env <- mod.clim[, indrec[i]]  #mod.clim$Mtwa
  ind.na <- which(is.na(env))
  if (length(ind.na) > 0) {
    spp <- spp.orig[-ind.na, ]
    env <- env[-ind.na]
  } else {
    spp <- spp.orig
  }
  climnam <- colnames(mod.clim[, indrec])[i]
  # colnames(env)#<----------------------- check if the column name can be
  # extracted afterwards
  
  # perform WA/MAT modWA<-WA(spp, env) #doesn't work?
  modWAPLS <- WAPLS(sqrt(spp[,colSums(spp)>1]), env, npls = 3)  #doesn't work if NA in env
  modMAT <- MAT(spp[,colSums(spp)>1], env, k = 5, lean = FALSE)
  
  # reconstruct --> here I can get the modern analog locations and the bootstrap
  # errors predWA<-predict(modWA, newdata=fos, sse=TRUE, nboot=1000)
  predMAT <- predict(modMAT, newdata = fos, sse = FALSE, nboot = 0)
  # sse=> # sample-specific errors
  predWAPLS <- predict(modWAPLS, newdata = fos, sse = FALSE, nboot = 0)
  

  # now check where the modern analog locations are --> go from names to indices
  # and then to lat/lon-> plot on map rownames(mod.poll) <- names of the sites
  # predMAT$match.name <- modern analog names for each site <--------------- find
  # the locations of the best modern analogs
  funIND <- function(BestModAnalognames, sitenames) {
    inds <- sitenames %in% BestModAnalognames
    return(inds)
  }
  indin <- apply(predMAT$match.name, 1, funIND, rownames(mod.poll))
  
  # <---------------- make a data frame for plotting in the video
  df.plotts <- data.frame(age, predWAPLS$fit[, 1], predMAT$fit[,1])
  names(df.plotts) <- c("years BP", paste("WAPLS", climnam, sep = ""), paste("MAT", climnam))
  # tx<- fossil age x<- reconstruction o.ä.  xdissim<- some quality measure
  # lats/lons - location vectors for the modern sample sites posid: N_depth x
  # numAnalogs matrix containing the ids for the modern analogs at this fossil
  # depth
  overview_matlocs(getwd(), lats, lons, latrec, lonrec, numAnalogs = 5, posid = indin, mod.clim = mod.clim,
            datfr = df.plotts, outputdir = outputdir, vidnam = climnam)
  
}  # end of i for loop
