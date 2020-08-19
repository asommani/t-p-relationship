all_diagnostics <- function(spp, env, fos, nboot = 1000) {
  # require(rioja) require(analogue)#check libraries are loaded
  allspp <- Merge(spp, fos, split = TRUE)
  spp2 <- allspp$spp
  fos2 <- allspp$fos
  n2 <- Hill.N2(spp2)
  
  #modmat <- MAT(spp / 100, env, k = 5, lean = FALSE)
  #predmat <- predict(modmat, fos / 100, sse = TRUE, nboot = nboot)
  modmat <- MAT(spp, env, k = 5, lean = FALSE)
  predmat <- predict(modmat, fos, sse = TRUE, nboot = nboot)
  modwa <- WA(spp, env)
  predwa <- predict(modwa, fos, sse = TRUE, nboot = nboot)
  res <- list()
  res$residlen <-
    analogue::residLen(spp, env, fos, method = "cca")$passive  #residual length
  res$sum0 <-
    apply(fos2, 1, function(x)
      sum(x[is.infinite(n2)]))  #missing from calibration set
  res$sum5 <-
    apply(fos2, 1, function(x)
      sum(x[n2 <= 5]))  #poorly defined optima
  res$analogue <-
    predmat$dist.n[, 1]  #distance to nearest analogue
  res$S1mat <-
    predmat$v1.boot[, 1]  #standard deviation of MAT bootstrap estimates
  res$S1wa <-
    predwa$v1.boot[, 1]  #standard deviation of WA bootstrap estimates
  as.data.frame(res)
}

