#' Auxilliary script to read, harmonize and clean the Sihailongwan fossil data,
#' and the Asian modern pollen data Called in 01-Sihailongwan-Glacial-Recon.R Kira
#' Rehfeld, 9.12.2016 1 Read data

# fnam.mapping <- paste(basedrive, "pollen/Sihailongwan/fossil/SHLnames.csv", sep = "")  # table for harmonization of taxa
# fnam.pollen <- paste(basedrive, "pollen/Sihailongwan/fossil/SHLpollen.csv", sep = "")  # fossil pollen
library(RColorBrewer)

## Read & clean the fossil pollen dataset
foss.poll3 <- read.csv(fnam.pollen, header = TRUE, sep = ";", stringsAsFactors = FALSE)
fossmap <- read.csv(fnam.mapping, sep = ";", head = TRUE)
# need to map from original names to the names in the modern dataset

foss.age3 <- foss.poll3[, 3]
foss.poll3 <- foss.poll3[, -c(1:4)]
foss.pollsums <- foss.poll3[(dim(foss.poll3)[2] - 2):(dim(foss.poll3)[2])]
foss.poll3 <- foss.poll3[-((dim(foss.poll3)[2] - 2):(dim(foss.poll3)[2]))]
# foss.mat<-as.numeric((foss.poll3))

ind <- which((foss.age3 == 0) | is.na(foss.age3))
foss.age3 <- foss.age3[-ind]
foss.poll3 <- foss.poll3[-ind, ]

# ---- the original data distinguishes a lot more taxa than the modern dataset
# --> need to reassign column names and, if necessary, sum up taxa

nams <- unique(fossmap[["MappedNames"]])
foss.poll4 <- data.frame(matrix(NA, nrow = length(foss.age3), ncol = length(nams)))
for (i in 1:length(nams)) {
    ind <- which(nams[i] == fossmap[["MappedNames"]])
    if (length(ind) == 1) {
        foss.poll4[, i] <- foss.poll3[, ind]
    } else {
        sumup <- apply(foss.poll3[, ind], 1, sum)  #sum(foss.poll3[,ind])
        foss.poll4[, i] <- sumup
        print(paste("Mapped", fossmap[["Vollnamen"]][ind], "to", fossmap[["MappedNames"]][ind]))
    }
}

# ---- take average of replicate samples in time
foss.time <- unique(foss.age3)
foss.poll5 <- data.frame(matrix(NA, nrow = length(foss.time), ncol = length(nams)))
for (i in 1:length(foss.time)) {
    ind <- which(foss.time[i] == foss.age3)
    if (length(ind) == 1) {
        foss.poll5[i, ] <- foss.poll4[ind, ]
    } else {
        sumup <- apply(foss.poll4[ind, ], 2, mean)  #sum(foss.poll3[,ind])
        foss.poll5[i, ] <- sumup
        print(paste("Took mean at", foss.time[i], "yrs BP, samples", ind[1], "to", 
            ind[length(ind)]))
    }
}

colnames(foss.poll5) <- nams
rownames(foss.poll5) <- sprintf("%s", foss.time)



# modern climate data & modern pollen (Cao et al., 2014, under revision)
# mod.clim<-read.csv(file='./Cao/mc.csv',header=TRUE)
mod.clim <- read.csv(file = "~/R/pollen/Sihailongwan/Cao/modern_dataset_xianyong_2016_climate.csv", 
    sep = ";", header = TRUE)
colnames(mod.clim)
mod.poll <- read.csv(file = "~/R/pollen/Sihailongwan/Cao/modern_dataset_xianyong_2016_pollen.csv", 
    header = TRUE, sep = ";")
colnames(mod.poll)

# colnames(mod.clim)

##############
indrec <- sort(match(rec.vars, colnames(mod.clim)))
# colnames(mod.clim[, indrec])

# check the taxonomic consistency of fossil and modern taxa names (they should
# have the same names)
# strat.plot(foss.poll3[,2:dim(foss.poll3)[2]],yvar=foss.poll3$Age)
# foss.poll2$Quercus..deciduous.<-foss.poll2$Quercus foss.poll2$Quercus<-NULL
ind.miss <- setdiff(colnames(foss.poll5), colnames(mod.poll))
# the names are very different <-> this has to be resolved
# ind.miss<-which(!(colnames(foss.poll5)%in%colnames(mod.poll)))
names.orderly <- colnames(foss.poll5)
names.orderly <- make.names(colnames(foss.poll5))
# names.orderly<-
colnames(foss.poll5) <- names.orderly
ind.miss <- setdiff(colnames(foss.poll5), colnames(mod.poll))
colnames(foss.poll5)[70] <- colnames(mod.poll)[210]
foss.poll5[["Viscum"]] <- NULL
# remove Taxon that isn't there in the modern dataset
foss.poll5[is.na(foss.poll5)] <- 0
# some nas have to be replaced by zero (there was no entry in the table in excel)
#'Pinus (undiff.)'


# strat.plot(foss.poll5[, ind], yvar = foss.time, scale.percent = FALSE, y.rev =
# TRUE, ylim = c(10, 60) * 1000)






################ Keep only relevant data (fossil)
# hist(colSums(foss.poll5[, -c(1:5)]))
# ind.rm <- which(colSums(foss.poll5[, -c(1, 5]) < 10)
ind.rm <- which(colSums(foss.poll5) < 1)

foss.poll5 <- foss.poll5[, -ind.rm]

# ind.rm<-which(colSums(foss.poll5[,-c(1,5)])<100)



######################### restrict the modern climate data
# remove zero taxa (not in the cut-down version of the modern dataset)
# mod.poll<-mod.poll[,-which(apply(mod.poll,2,sum)<=1)] dim(mod.poll)
# dim(mod.clim)
ind.rm <- ((apply(mod.clim[, indrec], 2, function(x) {
    (which(is.na(x)))
})))
if (length(ind.rm)>0){
  print("need to check for NA values in the modern climate values")
  mod.clim <- mod.clim[-ind.rm$Tann, ]
  mod.poll <- mod.poll[-ind.rm$Tann, ]
}
# dim(mod.poll) dim(mod.clim) any(is.na(mod.poll))
mod.poll[["Elev...m."]] <- NULL

### OUT: foss.poll, foss.time, mod.clim, mod.poll, mod.poll.meta

### remove duplicate samples from modern dataset
# D<-paldist(mod.poll)
# DM<-as.matrix(D)
# diag(DM)<-NA
# inds.duplicate<-which(DM==0,arr.ind=TRUE)
# mod.poll<-mod.poll[-unique(inds.duplicate[,1]),]
# mod.clim<-mod.clim[-unique(inds.duplicate[,1]),]
# D<-paldist(mod.poll)
# DM<-as.matrix(D)
# diag(DM)<-NA
# inds.duplicate<-which(DM==0,arr.ind=TRUE)
# length(inds.duplicate)
# if (length(inds.duplicate)>0) {warning("zero distances")}

######################################## remove taxa that basically don't occur
mod.poll.meta <- mod.poll[, c(1:4)] 
mod.poll <- mod.poll[, -c(1:4)]  #remove location/name/elevation information
ind.ignore <- which(apply(mod.poll[, ], 2, sum) < 1)
mod.poll <- mod.poll[, -ind.ignore]  #remove species that are always zero
print("Ignoring these species because they are not occurring in the modern dataset")
print(ind.ignore)

apply(mod.poll, 1, sum)
apply(foss.poll5,1,sum)
foss.poll <- foss.poll5

# save full modern dataset (mod.clim,mod.poll, mod.poll.meta)
save("foss.poll","foss.time","mod.poll","mod.clim", "mod.poll.meta",file="~/R/pollen/Sihailongwan/glacial_shl/data/moderndata.RData")
# save restricted modern dataset (0-50N,70E,140E), mod.clim
# calibdata[["full"]]<-list(mod.poll=mod.poll,mod.clim=mod.clim,mod.poll.meta=mod.poll.meta);

###################################---------------------------------------------
########### restrict dataset by summer temperature
lons<-mod.poll.meta$Long....E.
lats<-mod.poll.meta$Lat....N.
# climnam<-"Mtwa"
# lonrec = 126.6
# latrec = 42.283
# display.brewer.all(6,"seq")
plotmodclim<-function(lons,lats,climnam,mod.clim,modclim.unit="C",foss.loc=list(lon=126.6,lat=42.28),mypalette="OrRd",revpal=FALSE){
  mapeps<-5  
  map("world", xlim = c(min(lons) - mapeps, max(lons) + mapeps), ylim = c(min(lats) - mapeps, max(lats) + mapeps))
  map.axes()
  title(sprintf("Modern climate: %s", climnam),line=0.25)
  
  rg<-c(floor(min(mod.clim[[climnam]],na.rm=TRUE)), ceiling(max(mod.clim[[climnam]],na.rm=TRUE)))
  brks<-seq(rg[1],rg[2],length.out = 6)
  col.pts<-cut(mod.clim[[climnam]],breaks = brks,labels=FALSE)
  lvls<- levels(cut(mod.clim[[climnam]],breaks=brks,labels=NULL))
  cols<-brewer.pal(length(lvls),mypalette)#[length(lvls):1]
  if (revpal) cols<-cols[length(cols):1]
  points(lons, lats, col = 8, pch = 1, cex = 0.5)  # all modern analog sites
  points(lons, lats, col = cols[col.pts], pch = 15, lwd = 5, cex = 0.25)  # selected modern analog sites
  points(x = foss.loc$lon, y = foss.loc$lat, col = 'darkblue', pch = 17, cex = 1)  # proxy site
  if (any(is.na(col.pts))) text(lons[is.na(col.pts)],lats[is.na(col.pts)],"x")
  # legend("right",paste(lvls,modclim.unit),col=cols[seq(1:length(lvls))],pch=15,xpd=TRUE,inset=c(-0.5,0))
  legend("bottomright",paste(lvls,modclim.unit),col=cols[seq(1:length(lvls))],pch=15)
  
  }
#x11(width=10,height=10)
mod.clim$Pjja<-(mod.clim$PJun+mod.clim$PJul+mod.clim$PAug)
mod.clim$Pndj<-(mod.clim$PNov+mod.clim$PDez+mod.clim$PJan)
mod.clim$Pwint<-mod.clim$Pndj/mod.clim$Pann
mod.clim$Psum<-mod.clim$Pjja/mod.clim$Pann

plti<-c( "Mtwa","Mtco", "Tann", "Pann" ,"Altitude","Psum","Pwint")
pals<-c("YlOrRd","YlOrRd","YlOrRd","Blues","Greens","Blues","Blues")#rep("YlOrRd",length(plti))
units<-c("C","C","C","mm","m","Pjja/Pann","Pndj/Pann")
for (m in 1:length(plti) ){
png(filename = sprintf("%s/pngs/modclimate_%s.png",outputdir,plti[m],width=800))
plotmodclim(lons,lats,plti[m],mod.clim,mypalette=pals[m],modclim.unit = units[m]);
dev.off()
}
# ################################### 
# # restricted dataset by MTWA
# hist(mod.clim$Mtwa);abline(v=20.7,col="red")
# hist(mod.clim$Pann); abline(v=775,col="red")
# 
# i.o1<-(mod.clim$Mtwa>25)
#             i.o2<-(mod.clim$Mtwa<5)
#             i.o3<-(mod.clim$Pann>1600)
#             i.o4<-(mod.clim$Tann>15)
# x11()
# plot(mod.clim$Longitude,mod.clim$Latitude,cex=0.5)
# addland()
# points(mod.clim$Longitude[i.o1],mod.clim$Latitude[i.o1],col=2,cex=0.5)
# points(mod.clim$Longitude[i.o2],mod.clim$Latitude[i.o2],col=3,pch=2,cex=0.5)
# points(mod.clim$Longitude[i.o3],mod.clim$Latitude[i.o3],col=4,pch=3,cex=0.5)
# points(mod.clim$Longitude[i.o4],mod.clim$Latitude[i.o4],col=5,pch=4,cex=0.5)
# legend("bottomright",col=seq(2,5),c("Mtwa>25C","Mtwa<0","Pann>1600","MAT>15"),pch=c(1,2,3,4))
#  ind.rm<-i.o3|i.o4
 
###################################---------------------------------------------
########### restricted dataset by latitude (for Richard, for now :(
ind.rm<-which(mod.clim$Latitude>55)
mod.poll<-mod.poll[-ind.rm,]
mod.clim<-mod.clim[-ind.rm,]
mod.poll.meta.full<-mod.poll.meta
mod.poll.meta<-mod.poll.meta[-ind.rm,]
save("foss.poll","foss.time","mod.poll","mod.clim", "mod.poll","mod.poll.meta","mod.poll.meta.full",file="~/R/pollen/Sihailongwan/glacial_shl/data/moderndata_restr.RData")

