# helpscript2-Sihailongwan-RecAll-Video.R Running BMA and WAPLS on all

# fos <- foss.poll  #foss.poll
# age <- foss.time  #foss.poll$age
# spp.orig <- mod.poll  #mod.poll
df.rec <- list()  #<-------------- output data frame list for the reconstruction
lats = mc.orig$Latitude
lons = mc.orig$Longitude
lonrec = 126.6
latrec = 42.283
# # july temp: 20.7C Pann 775 nboot <- 100
preds.out <- list(BMA = list(), WAPLS = list())
for (i in 1:length(indrec)) {
    # assign modern climate variable
    env <- mc.orig[, indrec[i]]  #mc.orig$Mtwa
    ind.na <- which(is.na(env))
    if (length(ind.na) > 0) {
        spp <- spp.orig[-ind.na, ]
        env <- env[-ind.na]
    } else {
        spp <- spp.orig
    }
    
    D<-paldist(spp)
    DM<-as.matrix(D)
    diag(DM)<-NA
    ind.zerod<-which(DM==0,arr.ind=TRUE)
    if (length(ind.zerod)>0){
      print("removing zero distances from modern dataset")
      spp<-spp[-ind.zerod[,1],]
      env<-env[-ind.zerod[,1]]
    }
    
    if (any(colSums(spp.orig)==0)){
      spp<-spp[,colSums(spp.orig)>0]
    }
    
    climnam <- colnames(mc.orig[, indrec])[i]
    # colnames(env)#<----------------------- check if the column name can be
    # extracted afterwards
    
    # perform WA/MAT modWA<-WA(spp, env) #doesn't work?
    modWAPLS <- WAPLS(sqrt(spp), env, npls = 2)  #doesn't work if NA in env
    modMAT <- MAT(spp, env, k = 5, lean = FALSE)
    
    # reconstruct --> here I can get the modern analog locations and the bootstrap
    # errors predWA<-predict(modWA, newdata=fos, sse=TRUE, nboot=1000)
    predMAT <- predict(modMAT, newdata = fos, sse = TRUE, nboot = nboot)
    # sse=> # sample-specific errors
    predWAPLS <- predict(modWAPLS, newdata = fos, sse = TRUE, nboot = nboot)
    
    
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
    df.plotts <- data.frame(age, predWAPLS$fit[, 1], predWAPLS$v1.boot[, 2])
    names(df.plotts) <- c("years BP", paste("WAPLS", climnam, sep = ""), paste(climnam, 
        "Standard Error"))
    # tx<- fossil age x<- reconstruction o.ä.  xdissim<- some quality measure
    # lats/lons - location vectors for the modern sample sites posid: N_depth x
    # numAnalogs matrix containing the ids for the modern analogs at this fossil
    # depth
    video.MAT(outputdir, lats, lons, latrec, lonrec, numAnalogs = 5, posid = indin, 
        datfr = df.plotts)
    
    # plot bootstrap error for the reconstructions x11(height=5,4.5);
    # par(mfrow=c(2,1), mar=c(3,3,1,1), mgp=c(1.5,.5,0),title='bootstrap sd')
    png(file = paste(outputdir, "/", recname, "_reconstruction_", climnam, ".png", sep = ""), width = 800, 
        height = 400)
    par(mfcol = c(2, 1))
    plot(age, predWAPLS$fit[, 2] + 2 * predWAPLS$v1.boot[, 2], ylab = paste("bootstr. std", 
        climnam), main = "uncertainty", type = "l", lty = 2, col = "red")
    lines(age, predWAPLS$fit[, 2], ylab = climnam, main = paste("WAPLS2-reconstructed", 
        climnam), type = "l")
    # plot(age,predWAPLS$fit[,2]-predWAPLS$fit.boot[,2],col='red')
    lines(age, predWAPLS$fit[, 2] - 2 * predWAPLS$v1.boot[, 2], ylab = paste("bootstr. std", 
        climnam), main = "uncertainty", type = "l", lty = 2, col = "red")
    plot(age, predMAT$fit[,2], ylab = climnam, col = 2, pch = 2, main = "MAT")
    lines(age, predMAT$fit[,2]+2*predMAT$v1.boot[, 1], ylab = "bootstrap sd", col = 2, pch = 2, main = "MAT")
    lines(age, predMAT$fit[,2]-2*predMAT$v1.boot[, 1], ylab = "bootstrap sd", col = 2, pch = 2, main = "MAT")
    
    dev.off()
    
    
    # run quality diagnostics
    rlghres <- all_diagnostics(spp, env, fos, nboot = nboot)
    summary(rlghres)
    
    
    # plot diagnostics against depth
    png(file = paste(outputdir, "/", recname, "stratplot", climnam, ".png", sep = ""), width = 1200, 
        height = 500)
    strat.plot(rlghres, yvar = age, ylabel = "years BP", title = paste("Diagnostics", 
        climnam, recname), cex.yaxis = 0.8)
    dev.off()
    # problematic, but this is only part of the error
    
    preds.out[["BMA"]][[i]] <- predMAT
    preds.out[["WAPLS"]][[i]] <- predWAPLS
df.MAT<-data.frame(predMAT$fit,predMAT$fit.boot,predMAT$SEP.boot)
names(df.MAT) <- c(paste("MAT",climnam, c("est", "est wm","fit.boot.MAT","fit.boot.MAT.wm","SEP.boot.MAT","SEP.boot.MAT.wm")))

df.WAPLS<-data.frame(predWAPLS$fit[, 2], predWAPLS$v1.boot[, 2])
names(df.WAPLS)<-c(paste("WAPLS",climnam, c("est", "se")))

    df.rec[[i]] <- data.frame(age,df.WAPLS,df.MAT,rlghres)
    #names(df.rec[[i]]) <- c("age", , colnames(rlghres))
    # writnam.df <- paste(outputdir, "/", recname,"_" ,climnam, "_WAPLS2.csv", sep = "")
    # write.table(x = df.rec[[i]], file = writnam.df)
    
}  # end of i for loop

WriteXLS(df.rec,SheetNames=colnames(mc.orig[, indrec]),ExcelFileName=paste(outputdir,"/",recname,"_reconstructions_",Sys.Date(),".xls",sep=""))

############ Now is there hope for precip (or anything besides Temperature?)

rec.table <- sapply(df.rec, function(x) {
    (x[, 2])
})
# rec.table$age<-df.rec[[1]][,1]; rec.table[,5]
colnames(rec.table) <- colnames(mc.orig[, indrec])
# pairs(rec.table)
