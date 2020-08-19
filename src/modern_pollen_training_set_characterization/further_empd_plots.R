# Do map of locations in EMPD where the precipitations are zeros; stratplot; map of Equisetum (really weird in monticchio)
basedrive = '/Users/annarella/Dropbox'

library(maps)

load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))
EMPD_prec <- EMPD_climate_meta[,c(19:35)]
zeros <- which(EMPD_prec == 0 , arr.ind = TRUE)

unique(colnames(EMPD_prec)[zeros[,2]])
# "p_jun" "p_jul" "p_aug" "p_sep" "p_jja"
summary(factor(colnames(EMPD_prec)[zeros[,2]]))
#p_aug p_jja p_jul p_jun p_sep 
#81    43    76    43    41 
EMPD_climate_meta[rownames(zeros),]
rownames(zeros)

rows_with_zeroprecip <- unique(zeros[,1])
#c(6,7,8,9,15)
#pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_sites_with_zero_precipitation.pdf"),width = 10, height=8)
plot(c(-12, 100), c(24, 60), type = "n", xlab="longitude [°E]", ylab="latitude [°N]", main="EMPD sites with zero precipitations")
map(database = "world", add = TRUE, col = "black", interior = FALSE)
points(EMPD_climate_meta[rownames(zeros),]$Longitude,EMPD_climate_meta[rownames(zeros),]$Latitude, pch=21, bg = 'red')
#dev.off()
################
#Strat plot monticchio
relevTaxa <- which(colSums(MNT_prc) > 100) #32 taxa
mnt_sub <- MNT_prc[, relevTaxa]

#pdf(paste0(basedrive,"/sirius/temp/plots/strat_plot_Monticchio_relev_taxa.pdf"),width = 10, height=8)
strat.plot(
  mnt_sub,
  yvar = MNT_foss.time[,"original_age"],
  scale.percent = FALSE,
  y.rev = TRUE
)
#dev.off()

# Equisetum really weird! 
################
# in EMPD Equisetium occurs 826%
sum(EMPD_prc[,c("Equisetum")])
sum(MNT_prc[,c("Equisetum")])

Equisetum_EMPD <- EMPD_prc[,c("Equisetum")]
names(Equisetum_EMPD) <- rownames(EMPD_prc)
Equisetum_EMPD <- Equisetum_EMPD[Equisetum_EMPD>0]
# plot map of sites with Equisetum


#pdf(paste0(basedrive,"/sirius/temp/plots/EMPD_Equisetum.pdf"),width = 10, height=8)
plot(c(-12, 100), c(24, 72), type = "n", xlab="longitude [°E]", ylab="latitude [°N]", main="Equisetum distribution and abbundance in EMPD")
map(database = "world", add = TRUE, col = "black", interior = FALSE)

# rbPal <- colorRampPalette(c('blue','red'))
# colors <- rbPal(100)[as.numeric(cut(Equisetum_EMPD,breaks = 300))]
# points(EMPD_climate_meta[names(Equisetum_EMPD),]$Longitude,EMPD_climate_meta[names(Equisetum_EMPD),]$Latitude, pch=20, bg =colors)

pol.highli = 1
pol.lowlim = 0
colo = 'gray'
alpha = 0.5
points(EMPD_climate_meta[names(Equisetum_EMPD[ Equisetum_EMPD >= pol.lowlim &Equisetum_EMPD < pol.highli]),]$Longitude,EMPD_climate_meta[names(Equisetum_EMPD[ Equisetum_EMPD >= pol.lowlim &Equisetum_EMPD < pol.highli]),]$Latitude, pch=20,
       col = alpha(colo,alpha))




pol.highli = 5
pol.lowlim = 1
colo = 'wheat'
alpha = 0.8
points(EMPD_climate_meta[names(Equisetum_EMPD[ Equisetum_EMPD >= pol.lowlim &Equisetum_EMPD < pol.highli]),]$Longitude,EMPD_climate_meta[names(Equisetum_EMPD[ Equisetum_EMPD >= pol.lowlim &Equisetum_EMPD < pol.highli]),]$Latitude, pch=21,
       bg = alpha(colo,alpha))




pol.highli = 10
pol.lowlim = 5
colo = 'yellow'
alpha = 1
points(EMPD_climate_meta[names(Equisetum_EMPD[ Equisetum_EMPD >= pol.lowlim &Equisetum_EMPD < pol.highli]),]$Longitude,EMPD_climate_meta[names(Equisetum_EMPD[ Equisetum_EMPD >= pol.lowlim &Equisetum_EMPD < pol.highli]),]$Latitude, pch=21,
       bg = alpha(colo,alpha))



pol.highli = 20
pol.lowlim = 10
colo = 'orange'
alpha = 1
points(EMPD_climate_meta[names(Equisetum_EMPD[ Equisetum_EMPD > pol.lowlim &Equisetum_EMPD < pol.highli]),]$Longitude,EMPD_climate_meta[names(Equisetum_EMPD[ Equisetum_EMPD > pol.lowlim &Equisetum_EMPD < pol.highli]),]$Latitude, pch=21,
       bg = alpha(colo,alpha))


pol.highli = 30
pol.lowlim = 20
colo = 'coral'
alpha = 0.8
points(EMPD_climate_meta[names(Equisetum_EMPD[ Equisetum_EMPD > pol.lowlim &Equisetum_EMPD < pol.highli]),]$Longitude,EMPD_climate_meta[names(Equisetum_EMPD[ Equisetum_EMPD > pol.lowlim &Equisetum_EMPD < pol.highli]),]$Latitude, pch=21,
       bg = alpha(colo,alpha))


pol.highli = 40
pol.lowlim = 30
colo = 'tomato'
alpha = 0.9
points(EMPD_climate_meta[names(Equisetum_EMPD[ Equisetum_EMPD > pol.lowlim &Equisetum_EMPD < pol.highli]),]$Longitude,EMPD_climate_meta[names(Equisetum_EMPD[ Equisetum_EMPD > pol.lowlim &Equisetum_EMPD < pol.highli]),]$Latitude, pch=21,
       bg = alpha(colo,alpha))

pol.highli = 50
pol.lowlim = 40
colo = 'red'
alpha = 0.9
points(EMPD_climate_meta[names(Equisetum_EMPD[ Equisetum_EMPD > pol.lowlim &Equisetum_EMPD < pol.highli]),]$Longitude,EMPD_climate_meta[names(Equisetum_EMPD[ Equisetum_EMPD > pol.lowlim &Equisetum_EMPD < pol.highli]),]$Latitude, pch=21,
       bg = alpha(colo,alpha))

legend('bottomright', legend=c("> 40",'(20,10]','(10,5]','(5,1]','(1,0)'),
       col =c(alpha('red',0.9),
            alpha('orange',0.7),
            alpha('yellow',0.7), 
            alpha('wheat',0.7),
            alpha('whitesmoke',0.5)),
       pch=20, cex=0.7,bg='white',box.col = alpha('black',0.2))

#dev.off()
############################
# Do corrplots of climate variables in EMPD
library(corrplot)
library(RColorBrewer)
col2 <- colorRampPalette(c("#67001F", "#B2182B", "#D6604D", "#F4A582",
                           "#FDDBC7", "#FFFFFF", "#D1E5F0", "#92C5DE",
                           "#4393C3", "#2166AC", "#053061"))
corrcol <- (col2)(200)


#pdf(paste0(basedrive,"/sirius/temp/plots/corrplot_EMPD.pdf"),width = 6, height=6)
corrplot(cor(EMPD_climate_meta[,c(2:35)]),mar=c(1,0,2,0),title="EMPD_correlation between variables",col= rev(corrcol), tl.col = c(rep('black',12),rep('firebrick4',4),'tomato3',rep('darkblue',12),rep('dodgerblue3',4),'darkslateblue'))
#dev.off()



#pdf(paste0(basedrive,"/sirius/temp/plots/corrplot_climvars_EMPD_vs_MNT.pdf"),width = 12, height=4)
par(mfrow = c(1,3))
corrplot(cor(EMPD_climate_meta[,c(2:35)]),mar=c(1,0,2,0),title="EMPD_correlation between variables",col= rev(corrcol), tl.col = c(rep('black',12),rep('firebrick4',4),'tomato3',rep('darkblue',12),rep('dodgerblue3',4),'darkslateblue'))
corrplot(cor(array_components[,,1]),mar=c(1,0,2,0),title="Reconstructed climvar MNT, first comp",col= rev(corrcol), tl.col = c(rep('black',12),rep('firebrick4',4),'tomato3',rep('darkblue',12),rep('dodgerblue3',4),'darkslateblue'))
corrplot(cor(array_components[,,2]),mar=c(1,0,2,0),title="Reconstructed climvar MNT, second comp",col= rev(corrcol), tl.col = c(rep('black',12),rep('firebrick4',4),'tomato3',rep('darkblue',12),rep('dodgerblue3',4),'darkslateblue'))
#dev.off()
#####################
# I am corious about correlation of climate variables in Cao's dataset
load(paste0(basedrive,"/sirius/datasets/SHL_data/moderndata.RData"))
quartz()
library(corrplot)
pdf(paste0(basedrive,"/sirius/temp/plots/Cao_mod_pol.pdf"),width = 6, height=6)
corrplot(cor(mod.clim[,c(29:40,42,43,41,16:28)]),mar=c(1,0,2,0),title="EMPD_correlation between variables",col= rev(corrcol), tl.col = c(rep('black',12),rep('firebrick4',2),'tomato3',rep('darkblue',12),'darkslateblue'))
dev.off()


