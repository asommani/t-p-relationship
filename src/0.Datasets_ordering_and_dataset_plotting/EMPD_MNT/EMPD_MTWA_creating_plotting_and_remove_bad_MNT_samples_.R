#########################
# MNT remove bad samples 
bad_samples <- c("27160","30795","31174","32210","32675")

# colors
library(corrplot)
library(RColorBrewer)
corrcol <- rev((colorRampPalette(c("#67001F", "#B2182B", "#D6604D", "#F4A582",
                               "#FDDBC7", "#FFFFFF", "#D1E5F0", "#92C5DE",
                               "#4393C3", "#2166AC", "#053061")))(200))


# Basedrvie 
#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
'%!in%' <- function(x,y)!('%in%'(x,y))

                 
#########################
library(arm) #discrete hist
#### Add MTWA MTCO
colnames(EMPD_climate_meta)[c(2:13)] # T mesi
colnames(EMPD_climate_meta)[c(19:30)] # P mesi

var_info <- function(var){
  require(arm)
  print(summary(factor(var)))
  discrete.hist(var, xlab = deparse(substitute(var)))
}

MTCO.indx <- apply(EMPD_climate_meta[,c(2:13)], 1, which.min) # find minimum Temp index
var_info(MTCO.indx)

MTWA.indx <- apply(EMPD_climate_meta[,c(2:13)], 1, which.max) #find maximum Temp index
var_info(MTWA.indx)

MPDR.indx <- apply(EMPD_climate_meta[,c(19:30)], 1, which.min) #find minimum Prec index
var_info(MPDR.indx)

MPWT.indx <- apply(EMPD_climate_meta[,c(19:30)], 1, which.max) #find maximum Prec index
var_info(MPWT.indx)

MTCO.indx <- MTCO.indx + 1
MTWA.indx <- MTWA.indx + 1
MPCO.indx <- MTCO.indx + 18 
MPWA.indx <- MTWA.indx + 18

MTDR.indx <- MPDR.indx + 1
MTWT.indx <- MPWT.indx + 1
MPDR.indx <- MPDR.indx + 18
MPWT.indx <- MPWT.indx + 18

subset_element <- function(var.indx, EMPD_climate_meta){
  if (length(var.indx) != dim(EMPD_climate_meta)[1]){return("Error, variables dimentions differ")}
  
  var <- rep(NA,length(var.indx))
  for (i in c(1:length(var))){
    var[i] <- EMPD_climate_meta[i,var.indx[i]]
  }
  return(var)
}

EMPD_climate_meta$MTWA <- subset_element(MTWA.indx,EMPD_climate_meta)
EMPD_climate_meta$MTCO <- subset_element(MTCO.indx,EMPD_climate_meta)
EMPD_climate_meta$MTDR <- subset_element(MTDR.indx,EMPD_climate_meta)
EMPD_climate_meta$MTWT <- subset_element(MTWT.indx,EMPD_climate_meta)
EMPD_climate_meta$MPDR <- subset_element(MPDR.indx,EMPD_climate_meta)
EMPD_climate_meta$MPWT <- subset_element(MPWT.indx,EMPD_climate_meta)
EMPD_climate_meta$MPWA <- subset_element(MPWA.indx,EMPD_climate_meta)
EMPD_climate_meta$MPCO <- subset_element(MPCO.indx,EMPD_climate_meta)

library(corrplot)
corrplot(cor(as.matrix(EMPD_climate_meta[,c(41:48)])),col=corrcol)
cor(EMPD_climate_meta$MTWA,EMPD_climate_meta$MPWA)
cor(EMPD_climate_meta$MTCO,EMPD_climate_meta$MPCO) 
cor(EMPD_climate_meta$MTDR,EMPD_climate_meta$MPDR) # 0
cor(EMPD_climate_meta$MTWT,EMPD_climate_meta$MPWT) # -0.4

                                         
#save(EMPD_climate_meta,EMPD_prc,EMPD_selected_subsets,MNT_foss.time,MNT_prc,file= paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))
###################################################
# do Map of sited MTWA MTCO MPWE MPDR
library(maps)
library(scales)
library(TeachingDemos)
library(arm)

color_months <- c('deepskyblue','deepskyblue4','darkolivegreen1','chartreuse4','greenyellow','palevioletred1','red4','red','khaki','yellow','navajowhite1','dodgerblue1')

MTWA.indx <- apply(EMPD_climate_meta[,c(2:13)], 1, which.max) #find maximum Temp index
MTCO.indx <- apply(EMPD_climate_meta[,c(2:13)], 1, which.min) # find minimum Temp index
MPDR.indx <- apply(EMPD_climate_meta[,c(19:30)], 1, which.min) #find minimum Prec index
MPWT.indx <- apply(EMPD_climate_meta[,c(19:30)], 1, which.max) #find maximum Prec index

index.var <- MTWA.indx
quartz()
plot_extreme_months <- function(index.var,EMPD_longs, EMPD_lats){
  plot(c(-12, 100), c(18, 72), type = "n", xlab="longitude [°E]", ylab="latitude [°N]", main=paste0(substr(deparse(substitute(index.var)),1,4),' month'))
  map(database = "world", add = TRUE, col = "black", interior = FALSE)
  points(EMPD_longs,EMPD_lats, pch=21, bg = alpha(color_months[index.var],0.9))
  length(levels(factor(index.var)))
  legend('bottomright', legend=levels(factor(index.var)),
         col =color_months[as.numeric(levels(factor(index.var)))],
         pch=20, cex=0.7,bg='white',box.col = alpha('black',0.2))
  subplot(barplot(summary(factor(index.var)), 
                  col= 'darkcyan',axes=FALSE, width = 0.25, xlim = c(0,8),cex.names = 0.4) ,
          x=grconvertX(c(0.0,0.50), from='npc'),
    y=grconvertY(c(0.07,0.22), from='npc'),
    type='fig', pars=list( mar=c(0.5,0.5,0,0)+0.1))
}

quartz()
#pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_extreme_months.pdf"),width = 9, height  = 7)
plot_extreme_months(MTWA.indx, EMPD_climate_meta$Longitude,EMPD_climate_meta$Latitude)
plot_extreme_months(MTCO.indx, EMPD_climate_meta$Longitude,EMPD_climate_meta$Latitude)
plot_extreme_months(MPWT.indx, EMPD_climate_meta$Longitude,EMPD_climate_meta$Latitude)
plot_extreme_months(MPDR.indx, EMPD_climate_meta$Longitude,EMPD_climate_meta$Latitude)
#dev.off()
 
#######################
# MAP
library(corrplot)
library(RColorBrewer)

############## IPCC colors

col_ipcc_precip <- function(n) {
  colorRampPalette(c(rgb(84,48,5,maxColorValue = 255),
                     rgb(140,81,10,maxColorValue = 255),
                     rgb(191,129,45,maxColorValue = 255),
                     rgb(223,194,125,maxColorValue = 255),
                     rgb(246,232,195,maxColorValue = 255),
                     rgb(245,245,245,maxColorValue = 255),
                     rgb(199,234,229,maxColorValue = 255),
                     rgb(128,205,193,maxColorValue = 255),
                     rgb(53,151,143,maxColorValue = 255),
                     rgb(1,102,94,maxColorValue = 255),
                     rgb(0,60,48,maxColorValue = 255)),space="rgb")(n)
}

col_ipcc_temperature <- function(n) {
  rev(colorRampPalette(c(rgb(103,0,31,maxColorValue = 255),rgb(178,24,43,maxColorValue = 255),rgb(214,96,77,maxColorValue = 255),rgb(244,165,130,maxColorValue = 255),rgb(253,219,199,maxColorValue = 255),rgb(247,247,247,maxColorValue = 255),rgb(209,229,240,maxColorValue = 255),rgb(146,197,222,maxColorValue = 255),rgb(67,147,195,maxColorValue = 255),rgb(33,102,172,maxColorValue = 255),rgb(5,48,97,maxColorValue = 255)),space="rgb")(n))
}
col_ipcc_sequential_blue <- function(n) {
    colorRampPalette(c(rgb(237,248,251,maxColorValue = 255),
                       rgb(179,205,227,maxColorValue = 255),
                       rgb(140,150,198,maxColorValue = 255),
                       rgb(136,86,167,maxColorValue = 255),
                       rgb(129,15,124,maxColorValue = 255)),space="rgb")(n)
  }
    

### Temperature

range(EMPD_climate_meta[,c("MTWA","MTCO")]) # let's range -30 -- 35
colT <- rev(col_ipcc_temperature(700))

var = 'MTDR'
colnames(EMPD_climate_meta)[c(14:18,41:44)] #interesting temperatures


pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_temperature.pdf"),width = 9, height  = 7)
for (i in c(14:18,41:44)){
var = colnames(EMPD_climate_meta)[i]
print(var)
plot(c(-12, 100), c(18, 72), type = "n", xlab="longitude [°E]", ylab="latitude [°N]", main=paste0(var,' month'))
map(database = "world", add = TRUE, col = "black", interior = FALSE)
points(EMPD_climate_meta$Longitude,EMPD_climate_meta$Latitude, 
       pch=21, 
       bg = colT[abs(round(EMPD_climate_meta[,var]*10,0)-350)])
gradientLegend(valRange=c(-35,35),pos=0.15, side=4, color = rev(colT), nCol=700, pos.num = 2)
subplot(hist(EMPD_climate_meta[,var],breaks = 40, main = '',col='cyan4',freq =FALSE), 
        x=grconvertX(c(0.1,0.40), from='npc'),
        y=grconvertY(c(0.07,0.22), from='npc'),
        type='fig', pars=list( mar=c(0.5,0.5,0,0)+0.1) )
}
dev.off()
### Precipitation - month

range(EMPD_climate_meta[,c("MPWT","MPDR")]) # 0,450
log(range(EMPD_climate_meta[,c("MPWT","MPDR")]))
colP <- col_ipcc_sequential_blue(450)
colPlog <- col_ipcc_sequential_blue(610)
var = 'MPWT'
timesum = 'm'
if (timesum == 'm'){ 
  ncols <- round(max(EMPD_climate_meta[,c("MPWT")]),0)
  colP <- col_ipcc_sequential_blue(n)
  colPlog <- col_ipcc_sequential_blue(round(log(ncols)*100,0))
} else if (timesum == 's'){
  ncols <- round(max(EMPD_climate_meta[,c()]))
  
}

plot(c(-12, 100), c(18, 72), type = "n", xlab="longitude [°E]", ylab="latitude [°N]", main=paste0(var,' month, (log col)'))
map(database = "world", add = TRUE, col = "black", interior = FALSE)
points(EMPD_climate_meta$Longitude,EMPD_climate_meta$Latitude, 
       pch=21, 
       bg = colPlog[round(log(EMPD_climate_meta[,var]+1)*100,0)])
gradientLegend(valRange=c(0,6),pos=0.15, side=4, color = colPlog, nCol=450, pos.num = 2)
subplot(hist(EMPD_climate_meta[,var],breaks = 40, main = '',col='cyan4',freq =FALSE), 
        x=grconvertX(c(0.1,0.40), from='npc'),
        y=grconvertY(c(0.07,0.22), from='npc'),
        type='fig', pars=list( mar=c(0.5,0.5,0,0)+0.1) )

p_variable <- EMPD_climate_meta$MPWA


#################

color_precip <- function(p_variable){
  colors <- c(col_ipcc_precip(10)[2:7],col_ipcc_precip(18)[c(14,15,16)],col_ipcc_sequential_blue(10)[c(6,8,9)])
  sommario <-   summary(p_variable)
  colpoints <- rep(NA,length(p_variable)) #
  for (i in c(1:length(p_variable))){
    if (p_variable[i] <= ((sommario[2]-sommario[1])/3)+sommario[1]){colpoints[i]<- colors[1]}
    else if (p_variable[i] <= ((sommario[2]-sommario[1])*2/3)+sommario[1]){colpoints[i]<-colors[2]}
    else if (p_variable[i] <= sommario[2]){colpoints[i]<-colors[3]} #1st Quartile
    else if (p_variable[i] <= ((sommario[3]-sommario[2])/3)+sommario[2]){colpoints[i]<-colors[4]}
    else if (p_variable[i] <= ((sommario[3]-sommario[2])*2/3)+sommario[2]){colpoints[i]<-colors[5]}
    else if (p_variable[i] <= sommario[3]){colpoints[i]<-colors[6]} #median
    else if (p_variable[i] <= ((sommario[5]-sommario[3])/3)+sommario[3]){colpoints[i]<-colors[7]}#!
    else if (p_variable[i] <= ((sommario[5]-sommario[3])*2/3)+sommario[3]){colpoints[i]<-colors[8]}
    else if (p_variable[i] <= sommario[5]){colpoints[i]<- colors[9]} #3rdQU
    else if (p_variable[i] <= ((sommario[6]-sommario[5])/3)+sommario[5]){colpoints[i]<-colors[10]}#!
    else if (p_variable[i] <= ((sommario[6]-sommario[5])*2/3)+sommario[5]){colpoints[i]<-colors[11]}
    else if (p_variable[i] <= sommario[6]){colpoints[i]<-colors[12]} 
  }
  return(colpoints)
}

quartz()
colnames(EMPD_climate_meta)[c(31:35,45:48)]
var = 'p_ann'

for (var in colnames(EMPD_climate_meta)[c(31:35,45:48)]){
plot(c(-12, 100), c(18, 72), type = "n", xlab="longitude [°E]", ylab="latitude [°N]", main=paste0(var,' quartiles'))
map(database = "world", add = TRUE, col = "black", interior = FALSE)
points(EMPD_climate_meta$Longitude,EMPD_climate_meta$Latitude, 
       pch=21, 
       bg = color_precip(EMPD_climate_meta[,var]))
gradientLegend(valRange = c(0,1),pos=0.15, side=4, color = colors, nCol=450, pos.num = 2)
subplot(hist(EMPD_climate_meta[,var],breaks = 40, main = '',col='cyan4',freq =FALSE), 
        x=grconvertX(c(0.1,0.40), from='npc'),
        y=grconvertY(c(0.07,0.22), from='npc'),
        type='fig', pars=list( mar=c(0.5,0.5,0,0)+0.1) )
}

