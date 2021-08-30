# 9-Dec-2016 Kira Rehfeld Analysis of the Sihailongwan Glacial pollen record,
# Script 2

D <- dist(foss.poll5, diag = TRUE, upper = TRUE, method = "euclidean") #% originally instead of foss.poll there was foss.poll5
D <- as.matrix(D)
disttime <- rep(NA, length(foss.time))
for (n in 2:length(foss.time)) {
    disttime[n] <- D[n - 1, n]
}

vegchange <- na.omit(zoo(disttime, order.by = foss.time))
plot(vegchange)
lines(gaussdetr(vegchange, tsc.in = 3000)$Xsmooth, col = "red")

# nospecs<-function(x,thresh){sum((x>=thresh))} # number of species which have at
# least thresh percent plot(foss.time,apply(foss.poll5,1,nospecs,0.01),type='l')
plot(foss.time, specnumber(foss.poll5), type = "l")  # same as self-implemented function above
plot(foss.time, 1 - diversity(foss.poll5, index = "simpson"), type = "l")
# 1-simpson -> proportional measure of diversity that approaches one in the case
# of monoculture
plot(foss.time, diversity(foss.poll5, index = "shannon", base = exp(1)), type = "l")

ts.shl <- list()
ts.shl[[1]] <- zoo(order.by = foss.time, x = diversity(foss.poll5, index = "shannon"))
# ts.shl[[2]]<-zoo(order.by=foss.time,x=1-diversity(foss.poll5,index='simpson'))
ts.shl[[2]] <- zoo(order.by = foss.time, x = diversity(foss.poll5, index = "invsimpson"))
ts.shl[[3]] <- zoo(order.by = foss.time, x = specnumber(foss.poll5))
ts.shl[[4]] <- zoo(order.by = foss.time, x = -pca.shl$x[, 1])
ts.shl[[5]] <- zoo(order.by = foss.time, x = pca.shl$x[, 2])
ts.shl[[6]] <- vegchange
ts.shl.names <- c("shannon", "invsimpson (1/D)", "SpecNumber", "pca1", "pca2", "veg.change")

# diversity simpson's measure -> evenness shannon confounds diversity and
# evenness Typical values are generally between 1.5 and 3.5 in most ecological
# studies, and the index is rarely greater than 4. The Shannon index increases as
# both the richness and the evenness of the community increase. The fact that the
# index incorporates both components of biodiversity can be seen as both a
# strength and a weakness. It is a strength because it provides a simple,
# synthetic summary, but it is a weakness because it makes it difficult to
# compare communities that differ greatly in richness.

# data(BCI) H <- diversity(BCI) simp <- diversity(BCI, 'simpson') invsimp <-
# diversity(BCI, 'inv') ## Unbiased Simpson of Hurlbert 1971 (eq. 5): unbias.simp
# <- rarefy(BCI, 2) - 1 ## Fisher alpha alpha <- fisher.alpha(BCI) ## Plot all
# pairs(cbind(H, simp, invsimp, unbias.simp, alpha), pch='+', col='blue')
load(file = "~/R/HollgmVar/Proxylist_HollgmVar.RData")
comment.run <- "orig"
# which( match(meta[['Name']],'Monticchio')==1)
# minind<-match(c('Sajama','MSM5_5-712-2'),meta[,2])
ind <- match(c("NGRIP"), meta[, 2])
# compare to Hulu stack (~/R/data/Stalagmites/Rohling_2009.csv) ';'... column o
# and p

# plot diversity against NGRIP
plot(prxlist[[ind]], xlim = c(0, end(ts.shl[[1]])), type = "l", axes = FALSE, xlab = "", 
    ylab = "")
axis(1)
axis(2)
par(new = TRUE)
plot(ts.shl[[1]], xlim = c(0, end(ts.shl[[1]])), col = "red", axes = FALSE, xlab = "", 
    ylab = "")
axis(4, col = "red", col.ticks = "red", labels.col = "red")



## FUNCTIONS THAT ARE USEFUL NOW

# sapply(ts.shl,function(x,ts2,win){nexcf(window(x,start=win[1],end=win[2]),y=window(ts2,start=win[1],end=win[2]))},ts2=prxlist[[ind]],win=c(12000,80000))

ts.shl.smoo <- lapply(ts.shl, function(x, h) {
    zoo(x = gausssmooth(tx = index(x), x, h)$Xsmooth, order.by = index(x))
}, h = 1000/6)
ngrip.smoo <- zoo(gausssmooth(tx = index(prxlist[[ind]]), x = prxlist[[ind]], h = 1000/6)$Xsmooth, 
    order.by = index(prxlist[[ind]]))
HE.t <- c(12, 16.8, 24, 31, 38, 45, 60) * 1000
HE.l <- c("H0", "H1", "H2", "H3", "H4", "H5", "H6")

## D/O timing Rahmstorf, 2003 GRL DO timings in ka
DO.t <- c(13.073, 14.63, 23.398, 27.821, 29.021, 32.293, 33.581, 35.27, 38.387, 41.143, 
    42.537, 45.362) * 1000
DO.l <- c("A", 1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12)  #label number
DO.val <- approx(index(prxlist[[ind]]), coredata(prxlist[[ind]]), DO.t)$y
HE.val <- approx(index(prxlist[[ind]]), coredata(prxlist[[ind]]), HE.t)$y


xlimz <- c(0, 90000)
x11(height = 10, width = 5)
par(mfcol = c(8, 1), mar = c(0, 0, 0, 0), oma = c(2, 3, 2, 3))

for (i in 1:length(ts.shl)) {
    plot(ts.shl[[i]], axes = FALSE, xlab = "", ylab = "", xlim = xlimz)
    axis(2)
    lines(ts.shl.smoo[[i]], col = "red", lwd = 2)
    text(70000, mean(window(ts.shl.smoo[[i]], start = 0, end = 10000)), ts.shl.names[i], 
        font = 2, col = "darkblue")
    
    par(new = TRUE)
    plot(ngrip.smoo, col = "grey", axes = FALSE, xlim = xlimz)
    # axis(4,col='grey',col.axis='grey') title(main=ts.shl.names[i])
    abline(v = DO.t, col = "gray80", lty = 3)
    abline(v = HE.t, col = "gray80", lty = 1)
}

plot(prxlist[[ind]], xlim = xlimz)
lines(ngrip.smoo, col = "red", lwd = 2)
text(70000, mean(window(ngrip.smoo, start = 0, end = 10000)), "ngrip", font = 2, 
    col = "darkblue")

text(DO.t, DO.val, labels = DO.l, adj = c(0.25, -2), cex = 0.9, col = "gray20")
text(HE.t, HE.val, labels = HE.l, adj = c(0.25, -2), cex = 0.9, col = "magenta", 
    font = 2)
abline(v = DO.t, col = "gray20", lty = 3)
abline(v = HE.t, col = "magenta", lty = 4)


# compute insolation from palinsol package, use the Berger (1978) solution
latval <- 60  #shl location
insolation1 <- function(times, astrosol = ber78, long = pi/2, lat = latval * pi/180) {
    sapply(times, function(tt) Insol(orbit = astrosol(tt), long = long, lat = lat))
}
insolation2 <- function(times, astrosol = ber78, long = pi/2, lat = -latval * pi/180) {
    sapply(times, function(tt) Insol(orbit = astrosol(tt), long = long, lat = lat))
}

# time
tts <- seq(from = -120000, to = -0, by = 1000)
# winter solstice =3*pi/2 summer solstice pi/2
isl <- matrix(NA, nrow = length(tts), ncol = 4)
isl[, 1] <- insolation1(tts, ber78, long = pi/2, lat = 60 * pi/180)  #NH summer solstice
isl[, 2] <- insolation1(tts, ber78, long = 3 * pi/2, lat = 60 * pi/180)  #NH winter solstice
isl[, 3] <- insolation2(tts, ber78, long = pi/2, lat = -60 * pi/180)  #SH winter solstice
isl[, 4] <- insolation2(tts, ber78, long = 3 * pi/2, lat = -60 * pi/180)  #SH summer solstice
## Need to check how to control latitude and time point. I think this is
## summer/winter solstice insolation right now. Need to validate for publication.
#-------------------------------------

plot(-tts, isl[, 1], type = "l", xlab = "", ylab = "", col = "darkgoldenrod1", xlim = xlimz, 
    axes = FALSE, lwd = 2)
lines(-tts, isl[, 4], col = "darkgoldenrod1", lty = 2, lwd = 2)

axis(1)
axis(2, col = "darkgoldenrod1", col.axis = "darkgoldenrod1")
mtext("Summer [W/m2]", side = 2, line = 1.75, col = "goldenrod1", font = 1, cex = 0.7)
par(new = TRUE)
plot(-tts, isl[, 2], type = "l", xlab = "", ylab = "", col = "darkblue", xlim = xlimz, 
    axes = FALSE, lwd = 2)
lines(-tts, isl[, 3], lty = 2, col = "darkblue", lwd = 2)

axis(4, col = "darkblue", col.axis = "darkblue")
mtext("Winter [W/m2]", side = 4, line = 1.75, col = "darkblue", font = 1, cex = 0.7)
box()
title(main = "SHL: Diversity, Variance and Forcing", outer = TRUE)

dev.copy2pdf(file = "~/R/pollen/Sihailongwan/output/Diversity.pdf")
dev.off()
