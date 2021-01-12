### Check median 
n <- 500
x <- seq(0, 10, length.out = n)
#orig <- cos(0.5*pi*x)
sd(orig);mean(orig)
real <- array(dim=c(100,n))

for (i in c(1:100)){
  #real[i,] <- orig+rnorm(n,sd=4)
  real[i,] <- orig+rnorm(n,sd=1)
}

mean(apply(real, 1, sd))
tsrec <- apply(real, 2, median)
sd(tsrec)

sd(real);mean(real)

plot(x,orig+rnorm(n,sd=4),'l')

library(rioja)
data(IK)
spec <- IK$spec
SumSST <- IK$env$SumSST
core <- IK$core
fit <- list()
indx <- seq(1,51,by=10)
for (i in 1:length(indx)){
fit[[i]] <- WAPLS(spec, SumSST[-c(i:(i+10))])
}
#predict the core
preds <- array(dim=c(length(indx),dim(core)[1]))
for (i in 1:length(indx)){
preds[i,] <- predict(fit[[i]], core, npls=2)$fit[,2]
}
apply(preds, 1, sd)
sd(apply(preds, 2, median))
mean(apply(preds, 1, sd)) #it doesn't change
median(apply(preds, 1, sd))

