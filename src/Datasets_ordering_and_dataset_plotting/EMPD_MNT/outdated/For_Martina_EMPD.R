#rm(list = ls(all.names = TRUE)) #will clear all objects including hidden objects.
#gc() #free up memrory and report the memory usage.
#basedrive="/stacywork"
#basedrive="/mnt/ssh/dumbledore/stacywork"
basedrive = '/Users/annarella/Dropbox'
load(paste0(basedrive, "/sirius/datasets/MNT-EMPD_data_for_reconstructions/sub_MNT-EMPD_harmonization.RData"))
EMPD_for_matrina <- sub_EMPD_taxae[,-c(4,6)]
colnames(EMPD_for_matrina) <- c('Fullnames','MappedNames', 'groupid','occ.prc','mapped.to.MNT')
EMPD_for_matrina$occ.prc <- round(EMPD_for_matrina$occ.prc,2)

MNT_for_martina <- sub_MNT_harmoniz[,c("MNT_names", "harm_for_EMPD","groupid", "occurence.prc","by.Genus","by.Family","by.Order")]
colnames(MNT_for_martina) <- c('Fullnames','MappedNames', 'groupid','occ.prc',"by.Genus","by.Family","by.Order","id")

library("openxlsx")
write.xlsx(EMPD_for_martina, file = paste0(basedrive,"/sirius/temp/EMPD_names.xlsx"), firstRow = TRUE)
write.xlsx(MNT_for_martina, file = paste0(basedrive,"/sirius/temp/MNT_names.xlsx"), firstRow = TRUE)


