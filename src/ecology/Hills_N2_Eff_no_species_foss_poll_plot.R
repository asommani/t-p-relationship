#Effective number of species, Hills N2
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
# Basedrive folder definition
#basedrive="/mnt/ssh/dumbledore/stacywork"
#basedrive = '/Users/annarella/Dropbox'
basedrive="/stacywork"
source(paste0(basedrive,'/sirius/src/functions/fp_mc_mf_subset_all_sq_dist.R'))

source(paste0(basedrive,'/sirius/src/utils/read_recons_dbs.R'))

mis_transitions <- c(0  ,14700 , 27800,  59400,  73500, 130000)
miny = mis_transitions[2];maxy = mis_transitions[5]


##### Eff no of spec in modern training set... 
no.eff.sp.per.mdata <- list()
for (s in sites){
  fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
  fcoord <- foss.meta[[s]]$coord
  mp <- modern.poll.db[[s]]
  mc <- modern.clim.db[[s]]
  N2samples <- Hill.N2(t(mp))
  summary <- summary(N2samples)
  print(mean(N2samples))
  no.eff.sp.per.mdata[[s]] <- list(N2=N2samples,summary=summary)
}


pdf(paste0(basedrive,"/sirius/plots/plot_thesis/HillN2.pdf"),bg= "transparent", width = 7, height = 8)
ISR_threshold <- 800
par(mfcol = c(5, 1), mar = numeric(4), oma = c(4, 4, 1.8, .5), 
    mgp = c(2, .6, 0), cex.axis = 1.5,cex.main=1.5)
ax.cex <- 1.5
for (s in sites){
  fp <- time_restriction(foss.poll[[s]], min.year = miny,max.year = maxy)
  fcoord <- foss.meta[[s]]$coord
  #mp <- modern.poll.db[[s]]
  #mc <- modern.clim.db[[s]]

  x<- as.numeric(rownames(fp))
  y <- Hill.N2(t(fp))
  ISR <- x[-1] - x[-length(x)]
  no.indx.toNA <- sum(ISR > ISR_threshold, na.rm = T)
  if (no.indx.toNA>0){
  for (i in seq(no.indx.toNA)){
    ISR <- x[-1] - x[-length(x)]
    indextoapp <- which.max(ISR)
    print(ISR[indextoapp])
  x <- append(x, NA, after=indextoapp)
  y <- append(y, NA, after=indextoapp)
  }
  }
  plot(x*0.001, y,'l', axes=F,
        xlim = rev(c(14.7,73.5)), ylim=c(0,11))
  abline(h=mean(Hill.N2(t(fp))), lty=2)
  #abline(h=median(Hill.N2(t(fp))), lty=2,col='red')
  
  
  axis(2L)
  box()
  mtext(s, side = 2, outer = F, line = 2.2)
}
axis(1L)
mtext("ka", side = 1, outer = TRUE, line = 2.2, adj=0.5)
#mtext("Hill's N2", side = 3, outer = T, line =0, adj=0.5)
dev.off()



# Hill.N2.core(mp)
# 
# ##### N2 per modern traininsets...
# library(maps)
# # NA
# map(xlim = c(-170,-50), ylim=c(10,85), interior = FALSE) #% using map! (since I don't have the function addland())
# mp<- modern.poll.db[['LIT']]
# rbPal <- colorRampPalette(c('lightgoldenrod2','chartreuse4','forestgreen'))
# rbPal <- colorRampPalette(c('lightgoldenrod2','chartreuse4','forestgreen'))
# N2samples <- Hill.N2(t(mp))
# cols <- rbPal(12)[as.numeric(cut(N2samples,breaks = 10))]
# points(mc$Longitude,mc$Latitude,col=cols)
# range(N2samples)
# summary(N2samples)
# 
# mc$N2 <-N2samples
# 
# ggplot(mc, aes(Longitude, Latitude))+
#   geom_point(aes(color = N2)) 
# 
# 
# x <- runif(100)
# dat <- data.frame(x = x,y = x^2 + 1)
# 
# #Create a function to generate a continuous color palette
# 
# #This adds a column of color values
# # based on the y values
# dat$Col <- rbPal(12)[as.numeric(cut(dat$y,breaks = 10))]
# 
# plot(dat$x,dat$y,pch = 20,col = dat$Col)
# 
