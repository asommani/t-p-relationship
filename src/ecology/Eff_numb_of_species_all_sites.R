# Effective number of species per sites

sites <- c("SHL","MNT","TUL","LIT", "FAR")
fplist <- list(SHL_prc,MNT_prc,TUL_prc,LIT_prc,FAR_prc)
names(fplist) <- paste0(sites,"_prc")
timelimits <- c(mis_transitions[2],mis_transitions[5])

pdf(paste0(basedrive,"/sirius/temp/tplots/effective_number_of_species.pdf"),bg= "transparent", width = 7, height = 12)
par(mfrow=c(5,1))
for (i in c(1:5)){
  plot(as.numeric(rownames(fplist[[i]]))*0.001, exp(diversity(fplist[[i]])),'l', xlab = "ka",ylab = "Effective number of species",
       main = paste0(sites[i]," - Effective number of species (exp(Shannon diversity index))"), xlim = round(rev(range(as.numeric(rownames(fplist[[i]]))*0.001)),0))
  axis(side = 4)
  
  abline(h = mean(exp(diversity(fplist[[i]]))), lty = 3)
  timelimits <- c(mis_transitions[2],mis_transitions[5])
  time_mask <- as.numeric(rownames(fplist[[i]])) > timelimits[1] & as.numeric(rownames(fplist[[i]])) < timelimits[2]
  ablineclip(h = mean(exp(diversity(fplist[[i]][time_mask,]))),x1 = timelimits[1]*0.001,x2=timelimits[2]*0.001, lty = 4, col = 'blue')
  if (i == 1 | i == 3){
  timelimits <- c(0,mis_transitions[2]) # holo with deglaciation
 time_mask <- as.numeric(rownames(fplist[[i]])) > timelimits[1] & as.numeric(rownames(fplist[[i]])) < timelimits[2]
ablineclip(h = mean(exp(diversity(fplist[[i]][time_mask,]))),x1 = timelimits[1]*0.001,x2=timelimits[2]*0.001, lty = 4, col = 'orange')
timelimits <- c(0,10000) # holo without deglaciation
 time_mask <- as.numeric(rownames(fplist[[i]])) > timelimits[1] & as.numeric(rownames(fplist[[i]])) < timelimits[2]
ablineclip(h = mean(exp(diversity(fplist[[i]][time_mask,]))),x1 = timelimits[1]*0.001,x2=timelimits[2]*0.001, lty = 4, col = 'red')
  }
}
dev.off()

for (i in c(1:5)){
print(sites[i])
time_mask <- as.numeric(rownames(fplist[[i]])) > timelimits[1] & as.numeric(rownames(fplist[[i]])) < timelimits[2]
print(paste0("las_gl: ",mean(exp(diversity(fplist[[i]][time_mask,])))))
print(paste0("all_ts: ",mean(exp(diversity(fplist[[i]])))))
}