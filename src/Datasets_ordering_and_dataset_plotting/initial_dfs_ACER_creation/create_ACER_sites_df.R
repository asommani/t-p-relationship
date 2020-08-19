#rm(list = ls(all.names = TRUE)) #will clear all objects includes hidden objects.
#gc() #free up memrory and report the memory usage.

#####################Creating dataframe for plotting ACER sites with all the informations I want.
library(pollenpcn)
load.configuration(path= "/stacywork/sirius/pollenpcn-data") #ondumbledore
#load.configuration(path= "mnt/ssh/dumbledore/stacywork/sirius/pollenpcn-data") #ondumbledore

ACER <- ACERdataset$new()
#Example map
# ACER$get_plot_sites_geographic(bathymetry = T, topo = F, pnv = T, lgm_ice = T,
#                                ISR = T, legend_inside = F, labs = F, return = T,
#                                save_plot = list(activate = FALSE,
#                                                 filename = 'site_locations_pnv_ice_ISR',
#                                                 width = 32, height = 20))
#View(ACER$db$sites)
#min and max ages of core are missing...
df_sites <- ACER$db$sites

# sites with ID 5,22,65,78 are missing, missing also in Panagea.

########### I want to add to the database the columns max & min of original age count type of ACER$db$sample_dating dataframe
site_id <- ACER$db$sample_dating$site_id
dated_samples <-summary(factor(site_id))

df_sites$dated_samples <- dated_samples
#change order of data frames: df_sites[,c(1,9,2:8)]
View(ACER$db$sample_dating)

df_sampledating <- ACER$db$sample_dating

min_age = c()
max_age = c()
for (i in df_sites$site_id){
min_age = c(min_age, min(df_sampledating[df_sampledating$site_id == i,]$original_age, na.rm = TRUE))
max_age = c(max_age, max(df_sampledating[df_sampledating$site_id == i,]$original_age, na.rm = TRUE))
}
## strange weird error

#which(min_age == Inf)
#which(max_age == -Inf)
#c(47 ,52 ,86, 94) %in% df_sites$site_id
#View(df_sampledating[df_sampledating$site_id == 94,])

for (i in c(47 ,52 ,86, 94)){
  min_age[i] = min(df_sampledating[df_sampledating$site_id == i,]$original_age, na.rm = TRUE)
  max_age[i] = max(df_sampledating[df_sampledating$site_id == i,]$original_age, na.rm = TRUE)
}

df_sites$min_age = round(min_age,0)
df_sites$max_age = round(max_age,0)
ISR = (max_age-min_age)/dated_samples
df_sites$ISR = round(ISR,0)

# extracting the count tipe
count_type = c()
for (i in df_sites$site_id){
  #count_type= c(count_type, levels(factor(df_sampledating[df_sampledating$site_id == i,]$count_type)))
  if (length(levels(factor(df_sampledating[df_sampledating$site_id == i,]$count_type)))==1){
    count_type= c(count_type, levels(factor(df_sampledating[df_sampledating$site_id == i,]$count_type)))
  }
  else if (length(levels(factor(df_sampledating[df_sampledating$site_id == i,]$count_type)))==2){
    count_type= c(count_type, levels(factor(df_sampledating[df_sampledating$site_id == i,]$count_type))[2])
  }
  else if (length(levels(factor(df_sampledating[df_sampledating$site_id == i,]$count_type)))==3){
    count_type= c(count_type,"COUN/PCNT")
  }
  else { print("maremma boia")}
}

#summary(factor(count_type)) #makes sense! :D

df_sites$count_type = count_type

df_sites = df_sites[,c(1:6,10,11,12,13,9,7,8)]

rm(count_type,max_age,min_age,site_id,ISR,dated_samples,i,df_sampledating)

######### add number of unique taxa from ACER$db$pollen_data

#View(df_pollen[df_pollen$site_id == 1,]$taxon)

df_pollen = ACER$db$pollen_data

no_unique_taxa = c()
for (i in df_sites$site_id){
no_unique_taxa = c(no_unique_taxa,length(levels(factor(df_pollen[df_pollen$site_id == i,]$taxon))))
}
#it also count as different taxas the differen Quescius species. it is fine. 


df_sites$no_unique_taxa = no_unique_taxa

rm(df_pollen,no_unique_taxa,ACER)
# eventually I could merge the different species of same species
# no_unique_taxa
# [1]  65  38  75 113  58  59  93  74  89  96 176  74  51  87  74 253  92  53  61 236 152 191 181  93  65 196  63  57 150 105 155 110 104  89 164 280  77  68 145  86  75 123 134
# [44] 162  20 138  80  90 125 143  17  89  16  49  22  16   7 216 220  77  63 102  52 128  31  29  50  98 115  22  41   9  68 127  49  44 136  40  87 106 161  77  40  71  75  31
# [87]  17 107 121  83  55  49 115  31  65 161
#test = levels(factor(df_pollen[df_pollen$site_id == 3,]$taxon))


df_sites = df_sites[,c(1:11,14,12,13)]

######## and save the table as an R file
save(df_sites,file="/stacywork/sirius/data_tidy/ACER_sites.Rda")
#load("/stacywork/sirius/data_tidy/ACER_sites.Rda")
write.csv(df_sites,"/stacywork/sirius/data_tidy/ACER_sites.csv")

