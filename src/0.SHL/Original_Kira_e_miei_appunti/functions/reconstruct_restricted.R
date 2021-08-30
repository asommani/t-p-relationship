# Function to build & evaluate transfer functions for sensitivity studies on the subsetted dataset
#% I have added plot.name for the plot saving functionality.
reconstruct_restricted<-function(mopo, mocli, fosspo, foss.time, plot.name, climvars=c("Mtwa","Pann"), nboot=100,nam.out="crossvalidation"){
#% mopo: modern pollen
#% mocli: modern climate
#% fosspo: fossil pollen

######################## 3 Characterizing & testing transfer functions #########
# colnames(mocli)

  
ind.rm<-which(colSums(mopo)<1) #% removes low abbundance pollend data (in my case of Cao dataset I have no such low abbundance)
if (length(ind.rm)>0) { mopo<-mopo[,-ind.rm]}
  
  methodnam<-c("WAPLS","BMA") #% BMA is best matching analogue teqnique
mod.V<-vector(mode="list",length=2); names(mod.V)<-methodnam; mod.V[[1]]<-mod.V[[2]]<-list(); #% created list for WAPLS and BMA reconstructions
mod.V[[methodnam[1]]][[climvars[1]]] <- rioja::crossval(WAPLS(sqrt(mopo), mocli[[climvars[1]]]), nboot = nboot)
mod.V[[methodnam[2]]][[climvars[1]]] <- rioja::crossval(MAT((mopo), mocli[[climvars[1]]], k=10, lean = FALSE), ngroups = 10, nboot = nboot)
mod.V[[methodnam[1]]][[climvars[2]]] <- rioja::crossval(WAPLS(sqrt(mopo), mocli[[climvars[2]]]), nboot = nboot)
mod.V[[methodnam[2]]][[climvars[2]]] <- rioja::crossval(MAT((mopo), mocli[[climvars[2]]], k=10, lean = FALSE), ngroups = 10, nboot = nboot)

# leave-one-out-crossvalidation - important for WAPLS
# leave-group-out-crossvalidation for BMA

# screeplot(mod.V[[1]][[2]])
# rioja::performance(mod.V[[1]][[1]])
# diagnostics -> RMSE (variable space of climate variable, for modern analog no
# 1-N)/R2 (0-1),Skill (percentages!)

##
#modP <- rioja::crossval(WAPLS(sqrt(mopo), mocli$Pann), nboot = 100)  #
# leave-one-out-crossvalidation - important for WAPLS
#screeplot(modP)
#rioja::performance(modP)
#mod.BMA<-rioja::crossval(MAT(mopo,mocli$Pann,k=5,lean=FALSE),ngroups=10)


###############% questo è inserito da me per salvare i plots:
plotdir <- file.path(outputdir,"reconstruct_restricted")
if(!dir.exists(plotdir)){dir.create(plotdir, recursive = TRUE)}


#%x11(width=10,height=8)
quartz(paste0("reconstruct_restricted ", "Quartz %d"), width = 9,height = 6.8)
par(mfcol=c(2,2)) #% plots of RMSE all the 4 reconstruction (WAPLS & BAM) for (Mtwa & Pann)
for (i in 1:2){
  for (j in 1:2){
    # plot(mod, k=5, wMean=TRUE) # modeled via MAT vs. predicted variable
    screeplot(mod.V[[methodnam[i]]][[climvars[j]]])
    # if (mod.V[[i]][[j]]$iswap)
    title(paste(methodnam[i],climvars[j]))
  }
}
quartz.save(file.path(plotdir,paste0("screeplots_",plot.name,".pdf")),type = "pdf")
#quartz.save(paste0("screeplot_WAPLS_BAM_Mtwa_Pann_",format(Sys.time(), format="%Y-%m-%d_%H:%M:%S")))

#%x11()
par(mfcol=c(2,2))
for (j in 1:2){
  # for (j in 1:2){
# plot(mod, k=5, wMean=TRUE) # modeled via MAT vs. predicted variable
  plot(mod.V[[1]][[j]], npls = 3, xval = TRUE, xlab = "true", ylab = "est", resid = TRUE)
    title(paste(c("WAPLS3","BMA")[1],climvars[j]))
    plot(mod.V[[i]][[2]], k = 5, xval = TRUE, xlab = "true", ylab = "est", resid = TRUE)
    title(paste(c("WAPLS(3)","BMA(5)")[2],climvars[j]))
}
mtext("Cross-validation estimates vs obseved measurements",side = 3,outer=TRUE,line= -1.2,font=2, adj=0.1,cex = 1.2)
quartz.save(file.path(plotdir,paste0("CV_estimates_",plot.name,".pdf")),type = "pdf")



# residuals of true vs. est. (modern) -- underestimates high/overestimates low

pred<-list() #list of predictions for all methods
for (i in 1:2){
  pred[[i]]<-list()
  for (j in 1:2){
    if (i==1){colmn=3} else {colmn=1}
      pred.tmp<-c()   
      pred.tmp<-predict(mod.V[[i]][[j]],fosspo)$fit
      pred[[i]][[j]]<-pred.tmp[,colmn]
  }
}
################333 CHECK THAT I GOT THE ORDERING RIGHT (i=BMA/WAPLS, j= variable?)
preds.var<-list()
#%x11()
par(mfcol=c(2,1),mar=c(4,4,0,1),oma=c(0,0,0,0)) #oma=outer margins
for (j in 1:2){
  preds.var[[j]]<-cbind(c(pred[[1]][[j]]),c(pred[[2]][[j]]));
  colnames(preds.var[[j]])<-paste(climvars[j],methodnam) 
  rownames(preds.var[[j]])<-foss.time
 matplot(foss.time,preds.var[[j]],type="l",ylab=climvars[j],xlab="",axes=FALSE); #plots the column of one matrix against the columns of another
 axis(2);axis(1)
}
axis(1)
legend("top",col=c(1,2),methodnam,lty=seq(1,2))
quartz.save(file.path(plotdir,paste0("Predicted_climate_variables_",plot.name,".pdf")),type = "pdf")

names(preds.var)<-climvars

foss.clim <- preds.var #as.data.frame(foss.clim)
results<-list(preds.var=preds.var,mods=mod.V,pred=pred,foss.clim=foss.clim)

return(results)

}



####whith this I can name list elements:
# eg
# names(pred) <- methodnam
# names(pred$WAPLS) <- climvars
# names(pred$BMA) <-climvars



plotrestrictedrecons<-function(out.restr,out.all,foss.time,JingyuClim,xlimz=c(0,9000)){
  par(mar=c(4,4,1,1),mfrow=c(2,2))
  plot(foss.time,out.restr$preds.var$Mtwa[,1],type="l",main="out.restr",xlim=xlimz,ylim=c(10,25))
  lines(foss.time,out.restr$preds.var$Mtwa[,2],lty=2,col=2)
  points(0,20.7,col="skyblue",pch=18,cex=3)
  arrows(0,JingyuClim$T.mtwa$quant[1],0,JingyuClim$T.mtwa$quant[3],col="skyblue",lwd=2,code = 3,angle=90)
  
  #' full dataset results
  plot(foss.time, out.all$preds.var$Mtwa[,1],type="l",main="out.all",xlim=xlimz,ylim=c(10,25))
  lines(foss.time, out.all$preds.var$Mtwa[,2],lty=2,col=2)
  points(0,20.7,col="skyblue",pch=18,cex=3)
  arrows(0,JingyuClim$T.mtwa$quant[1],0,JingyuClim$T.mtwa$quant[3],col="skyblue",lwd=2,code = 3,angle=90)
  
  
  plot(foss.time,out.restr$preds.var$Pann[,1],type="l",main="out.restr",xlim=xlimz,ylim=c(300,1200))
  lines(foss.time,out.restr$preds.var$Pann[,2],lty=2,col=2)
  points(0,775,col="skyblue",pch=18,cex=3)
  arrows(0,JingyuClim$P.ann$avg[2],0,JingyuClim$P.ann$avg[4],col="skyblue",lwd=2,code = 3,angle=90)
  
  plot(foss.time, out.all$preds.var$Pann[,1],type="l",main="out.all",xlim=xlimz,ylim=c(300,1200))
  lines(foss.time, out.all$preds.var$Pann[,2],lty=2,col=2)
  points(0,775,col="skyblue",pch=18,cex=3)
  arrows(0,JingyuClim$P.ann$avg[2],0,JingyuClim$P.ann$avg[4],col="skyblue",lwd=2,code = 3,angle=90)
  legend("topright",c("WAPLS3","BMA5"),col=c(1,2),lty=c(1,2))
}


