overview_matlocs <- function(basedrive, lats, lons, latrec, lonrec, numAnalogs, posid, datfr, mod.clim, 
    vidnam = colnames(datfr)[2],outputdir=getwd()){
    # Make plot of the locations selected as best modern analogs for a given reconstruction (datfr)
    # basedrive - main folder where animation output is to be stored
    # lats, lons - locations of the modern assemblages
    # latrec, lonrec - location of the fossil site
    # numAnalogs - number of modern analogs selected (is equal to 
    # posid
    # datfr data frame with reconstructions. time, wapls, mat - or time, wapls, wapls.seupper, wapls selower
    # overview_matlocs(getwd(), lats, lons, latrec, lonrec, numAnalogs = 5, posid = indin, 
                   # datfr = df.plotts, outputdir = outputdir)
  
    tx = datfr[, 1]
    x = datfr[, 2]
    if (dim(datfr)[2]>2){nadd=dim(datfr)[2]-2} else {nadd=NULL} 
    xdissim = datfr[, 3]
    mapeps = 2
    data(world2MapEnv)
    colval = "forestgreen"
    
    require(maps)
    require(mapdata)
    require(animation)
    require(nest)

    WBT.ind<-window_by_time(zoo(seq(1,length(tx)),order.by=tx),T0=0,T1=max(tx),shift=1)
    Ps<-WBT.ind$tsplit
    Tmids<-WBT.ind$tmid
    ModLocs<-apply(posid,2,which) #NmodAnalogs by N_tx
        for (pinds in length(Ps):1) {
            p<-coredata(Ps[[pinds]])
            fnam<-sprintf("%s/pngs/ModAnalogLocs_tslices_%s_%g.png",outputdir, vidnam,pinds)
            png(file=fnam,width=900,height=600)
            layout(matrix(c(1, 1, 2, 3), 2, 2, byrow = FALSE))
            par(mar = rep(1, 4))
            map("world", xlim = c(min(lons) - mapeps, max(lons) + mapeps), ylim = c(min(lats) - 
                mapeps, max(lats) + mapeps))
            map.axes()
            title(sprintf("%5.0f %s", Tmids[pinds], colnames(datfr)[1]))
            
            # get modern analog locations for this time period
            tb<-as.data.frame(table(ModLocs[,p]))
            tb$Freq<-tb$Freq/length(p)

            col.pts<-cut(tb$Freq,breaks=seq(0,1,by=0.25),labels=FALSE,include.lowest=TRUE)
            cols<-sapply(seq(0.25,1,length.out=4),function(x){adjustcolor("darkblue",x)})
            lvls<- levels(cut(tb$Freq,breaks=seq(0,1,by=0.25),labels=NULL,include.lowest=FALSE))
            
            
            lonp = lons[tb$Var1]  #lon location of analogs for no 1
            latp = lats[tb$Var1]

            
            points(lons, lats, col = 8, pch = 1, cex = 0.5)  # all modern analog sites
            points(lonp, latp, col = cols[col.pts], pch = 15, lwd = 5, cex = 1)  # selected modern analog sites
            points(x = lonrec, y = latrec, col = 2, pch = 17, cex = 2)  # proxy site
            
            legend("bottomright",paste(lvls,"% of timepts"),col=cols[seq(1:length(lvls))],pch=15, title=sprintf("%s analog sites, %s timepts.",length(tb$Var1),length(p)))

            # second plot - time series
            
            par(mar = c(4, 4, 4, 4))
            plot(c(min(tx), max(tx)), c(min(x), max(x)), type = "n", xlab = "Age@Depth", 
                ylab = colnames(datfr)[2], main = "Reconstruction")
            lines(tx, x)
            points(tx[p], x[p], col = colval, pch = 15, cex= 0.5 )
            
            if (!is.null(nadd)) {# plot the additional columns in datfr
              for (n in 1:nadd)
                par(new=TRUE)
                plot(tx,datfr[,2+n],col=n+1,axes=FALSE,type="l")
                axis(4)
              }
            
            
            # third plot - analog quality
            par(mar = c(4, 4, 4, 4))
            plot(mod.clim$Pann[tb$Var1], mod.clim$Mtwa[tb$Var1], col = cols[col.pts], pch = 15, lwd = 5, cex = 1, xlab="",ylab="")  # selected modern analog sites
            mtext(side=1,line=1.5,"Pann")
            mtext(side=2,line=1.5,"MTWA")
          dev.off()  
        }  # p

     # }, movie.name = ,clean=FALSE)  #saveGIF
    
    
     # )}    
}
