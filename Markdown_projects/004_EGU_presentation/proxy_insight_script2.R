time_mask <- as.numeric(rownames(MNT_prc)) > mis_transitions[2] & as.numeric(rownames(MNT_prc)) < mis_transitions[5]
MNT.proxy.insight <- rep(NA,length(low_filters))
for (i in 1:length(low_filters)){
  MNT.proxy.insight[i] <- cor(MNT.insight[time_mask,"Tann",comp,as.character(low_filters[i])],MNT.insight[time_mask,"Pann",comp,as.character(low_filters[i])]) 
}

time_mask <- as.numeric(rownames(TUL_prc)) > mis_transitions[2] & as.numeric(rownames(TUL_prc)) < mis_transitions[5]
TUL.proxy.insight <- rep(NA,length(low_filters))
for (i in 1:length(low_filters)){
  TUL.proxy.insight[i] <- cor(TUL.insight[time_mask,"Tann",comp,as.character(low_filters[i])],TUL.insight[time_mask,"Pann",comp,as.character(low_filters[i])]) 
}

time_mask <- as.numeric(rownames(LIT_prc)) > mis_transitions[2] & as.numeric(rownames(LIT_prc)) < mis_transitions[5]
LIT.proxy.insight <- rep(NA,length(low_filters))
for (i in 1:length(low_filters)){
  LIT.proxy.insight[i] <- cor(LIT.insight[time_mask,"Tann",comp,as.character(low_filters[i])],LIT.insight[time_mask,"Pann",comp,as.character(low_filters[i])]) 
}

time_mask <- as.numeric(rownames(FAR_prc)) > mis_transitions[2] & as.numeric(rownames(FAR_prc)) < mis_transitions[5]
FAR.proxy.insight <- rep(NA,length(low_filters))
for (i in 1:length(low_filters)){
  FAR.proxy.insight[i] <- cor(FAR.insight[time_mask,"Tann",comp,as.character(low_filters[i])],FAR.insight[time_mask,"Pann",comp,as.character(low_filters[i])]) 
}