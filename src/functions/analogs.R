analogues_median <- function(matpred){
  dist_n_closest <- matpred[["dist.n"]]
  median_n <- apply(dist_n_closest,1,median)
  median_n <- median_n/200
  return(median_n)
}

analogues_coordinates <- function(matpred, mc){
  sample.idx <- matpred[["match.name"]]
  coords <- array( dim = c(dim(sample.idx),2),dimnames = list(rownames(sample.idx),colnames(sample.idx),c('Longitude','Latitude')))
  for (i in seq(dim(sample.idx)[1])){
      coords[i,,] <- as.matrix(mc[sample.idx[i,],c('Longitude','Latitude')])
  }
  return(coords)
}
