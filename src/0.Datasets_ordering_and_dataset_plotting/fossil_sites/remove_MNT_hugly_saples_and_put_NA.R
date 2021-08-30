 #rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
'%!in%' <- function(x,y)!('%in%'(x,y))


#######################
# MNT remove bad samples 
bad_samples <- c("27160","30795","31174","32210","32675")

load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/MNT_moderndata.RData"))
to_keep <- rownames(MNT_prc) %!in% bad_samples 

MNT_prc_with_bad <- MNT_prc
MNT_prc <- MNT_prc[to_keep,]

######### put NA every 2000 break! 
rownames(MNT_prc)
ISR <- as.numeric(rownames(MNT_prc))[-1] - as.numeric(rownames(MNT_prc)[-c(length(rownames(MNT_prc)))]) 
index_to_which_append <- which( ISR > 2000) #between sample #no 188 and 189: 27670 -- 	30390
row_to_add <- rep(NA, length(colnames(MNT_prc)))
new_names <- rownames(MNT_prc)
################
#No, better Idea:
 # just put NA when plotting:
#via append( after = )

test <- c(-15:10,12:15)
test <-  v
y <- c(-15:10,12:15)**2
plot(test,y)

