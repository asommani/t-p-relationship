#----------------------Elevation maps
lab_elev <- c("> 3000 m","3000,2100 m","2100,1700 m","1700,1300 m","1300,1000 m","1000,750 m","750,500 m","500,250 m","250,100 m","100,0 m", "0,-500 m","-500,-1000 m","-1000,-2000","-2000,-3000","-3000,-4000 m","< -4000 m")
lab_col <- c("aliceblue","azure","antiquewhite2","lightsalmon4","tan4","tan3" ,"peachpuff","darkolivegreen1","chartreuse3","forestgreen","skyblue1","royalblue1","royalblue2","royalblue3","royalblue4","navy")
color_elev <- function(altitudes){
  col=c()
  for (x in altitudes) {
    if (is.na(x)){col = "gray"}
    else if (x <= -4000){col = c(col, "navy")}
    else if (x>-4000 &x <= -3000){col = c(col,"royalblue4")}
    else if (x>-3000 &x <= -2000){col = c(col,"royalblue3")}
    else if (x>-2000 &x <= -1000){col = c(col,"royalblue2")}
    else if (x>-1000 &x <= -500){col = c(col,"royalblue1")}
    else if (x>-500 &x < 0){col = c(col,"skyblue1")}
    else if (x>=0 &x < 100){col = c(col,"forestgreen")}
    else if (x>=100 &x < 250){col = c(col,"chartreuse3")}
    else if (x>=250 &x < 500){col = c(col,"darkolivegreen1")}
    else if (x>=500 &x < 750){col=c(col,"peachpuff")}
    else if (x>=750 &x < 1000){col= c(col,"tan3")}
    else if (x>=1000 & x <1300){col = c(col,"tan4")}
    else if (x>=1300 & x <1700){col =c(col,"lightsalmon4")}
    else if (x>=1700 & x <2100){col =c(col,"antiquewhite2")}
    else if (x>=2100 & x <3000){col =c(col,"azure")}
    else if (x >=3000){col =c(col,"aliceblue")}
    
  }
  return(col)
}
#-------------------------

color_elev(c(100,1000,20))
