# make a circle and travel along a certain distance
vectordestination <- function(lonlatpoint, travelvector) {
  Rearth <- 6372795
  Dd <- travelvector$magnitude / Rearth
  Cc <- travelvector$direction
  
  if (class(lonlatpoint) == "SpatialPoints") {
    lata <- coordinates(lonlatpoint)[1,2] * (pi/180)
    lona <- coordinates(lonlatpoint)[1,1] * (pi/180)
  }
  else {
    lata <- lonlatpoint[2] * (pi/180)
    lona <- lonlatpoint[1] * (pi/180)
  }
  latb <- asin(cos(Cc) * cos(lata) * sin(Dd) + sin(lata) 
               * cos(Dd))
  dlon <- atan2(cos(Dd) - sin(lata) * sin(latb), sin(Cc) 
                * sin(Dd) * cos(lata))
  lonb <- lona - dlon + pi/2
  
  lonb[lonb >  pi] <- lonb[lonb >  pi] - 2 * pi
  lonb[lonb < -pi] <- lonb[lonb < -pi] + 2 * pi
  
  latb <- latb * (180 / pi)
  lonb <- lonb * (180 / pi)
  
  cbind(longitude = lonb, latitude = latb)
}

mycirc<-function(pt,radi){
  circlevector<-as.data.frame(cbind(direction = seq(0, 2*pi, by=2*pi/100), magnitude = radi))
  mycircl<-vectordestination(pt,circlevector)
  circ<-list()
  circ$y<-mycircl[,2]
  circ$x<-mycircl[,1]
  return(circ)
}

# points(Point[1],Point[2],cex=2,pch=3,col="magenta",lwd=3)
# lines(mycircle1[,1],mycircle1[,2],col="magenta")
# lines(mycirc(Point,400*1000),col="magenta")
# 
# Point<-c(120,60)
# radius1<-400*1000
# circlevector<-as.data.frame(cbind(direction = seq(0, 2*pi, by=2*pi/100), magnitude = radius1))
# mycircle1<-vectordestination(Point,circlevector)
# #plot(Point[1],Point[2],xlim=c(-180,180),ylim=c(-90,90),type="n",xlab="",ylab="")
# #   addland()
# points(Point[1],Point[2],cex=2,pch=3)
# lines(mycircle1[,1],mycircle1[,2],col="red")