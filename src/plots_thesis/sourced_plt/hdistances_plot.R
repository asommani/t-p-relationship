leftmar <- 2
bottomar <- 1
pv <- list(c(0.5),c(0.25,0.75), c(0.125,0.5,0.9),c(0.1,0.35,0.75,0.9),c(0.08,0.3,0.52,0.75,0.93))


par(mfcol=c(nvars,length(sitestoplot)),mar = c(bottomar,leftmar,0,0.2),cex.axis=cexi, oma = c(3,1.2,2,2))
for (s in sitestoplot){
  for (i in c(1:nvars)){
    if (is.na(varstoreconstr_list[[s]][i]))
    {plot.new()} else {
      v <- varstoreconstr_list[[s]][i]
      h_dists <- readRDS(paste0(basedrive,"/sirius/datasets/Models_CV/",s,"/",v,"_h-estim_",s,".rds"))
      reh <- realhs[[s]][[v]]
      if (actualinterval){
        dactuallyused <- as.character(seq(training_ranges[[s]][1],training_ranges[[s]][2],50))
        reh <- reh[dactuallyused]
        h_dists <- h_dists[dactuallyused]
      }
      ylims <- c(0,max(1000,max(reh)))
      plot(names(h_dists),h_dists, ylim=ylims, xaxt='n',yaxt='n') #plot of var/h
      points(names(reh[reh!= h_dists]), reh[reh!= h_dists], col='red') #add real values if different
      r <- as.numeric(range(names(h_dists)))
      text(r[1] + (r[2]-r[1])*0.16,ylims[2]-(ylims[2]-ylims[1])*0.07, labels=paste0(v),cex=cexi)
      grid()
      axis(1,tcl=0.5, padj =1.2, labels = F)
      axis(2, padj =0.5, labels = T)
      if (!actualinterval){
        abline(v = training_ranges[[s]], col=adjustcolor('maroon',0.8),lty=5)
      }
      
    } # if there is variable
    if (!is.na(varstoreconstr_list[[s]][i])){
    if (v==varstoreconstr_list[[s]][min(length(varstoreconstr_list[[s]]),nvars)]){
      axis(1, padj =-0.2, labels = T)
    }
    }
  } # i loop on vars
  # if (!is.na(varstoreconstr_list[[s]][i])){
  # axis(1, padj =-0.2, labels = T)
  # }
} #loop on sites

for(p in pv[[length(sitestoplot)]]){
  mtext("range [km]", side = 1, outer = TRUE, line = 1, adj=p)
}
for (p in pv[[nvars]]){
  mtext("h [km]", side = 2, outer = TRUE, line = 0, adj=p)
}
for (i in c(1:length(sitestoplot))){
  mtext(sitestoplot[i], side = 3, outer = TRUE, line = 0.2, adj=pv[[length(sitestoplot)]][i])
}
