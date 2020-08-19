
corrcol <- rev((colorRampPalette(c("#67001F", "#B2182B", "#D6604D", "#F4A582",
                               "#FDDBC7", "#FFFFFF", "#D1E5F0", "#92C5DE",
                               "#4393C3", "#2166AC", "#053061")))(200))



## FUNCTIONS for predicting and visualizing variables in transfer functions
Ttests_loops_ans_skill_table <- function(models){
  tests_list <- list()
  for (i in c(1:length(models))){ tests_list[[i]] <- rand.t.test(models[[i]]) }
  names(tests_list) <- names(models)
  table_of_skills <- matrix(nrow = length(models), ncol = 5, dimnames = list(names(models),names(tests_list[[1]][,'Skill']) ))
  for (i in c(1:length(models))){
    table_of_skills[i,] <- round(tests_list[[i]][,'Skill'],1)
  }
  return(list(tests_list = tests_list, table_of_skills = table_of_skills))
}

predict_Rioja_models_as_list_and_array <- function(models,fp){
  reconstructions <- list()
  for (i in c(1:length(models))){
    type <- names(models)[i]
    if (substr(type,1,3)!="log"){
    reconstructions[[i]] <- predict(models[[i]],sqrt(fp))
    #reconstructions[[i]]$fit <- exp(reconstructions[[i]]$fit)
    } else if (substr(type,1,3)=="log"){
      reconstructions[[i]] <- predict(models[[i]],sqrt(fp))
      reconstructions[[i]]$fit <- exp(reconstructions[[i]]$fit)
    }
  }
  names(reconstructions) <- names(models)
  
  array_components <- array(dim = c(dim(fp)[1], length(reconstructions), 5))
  for (i in c(1:length(reconstructions))){
    for (j in c(1:5)){
      array_components[,i,j] <- reconstructions[[i]]$fit[,j]
    }
  }
  dimnames(array_components)<-list(rownames(fp),names(reconstructions),c('1st','2nd','3rd','4th','5th'))
  
  return(list(reconstructions = reconstructions,array_components = array_components))
}

Pdifferences_seasons_year <-function(array_components, compare_log = TRUE, plotsave = FALSE, name='',xlim= c(100000,10000),
                                     until.comp = 3, cols =  c("black","blue",'red','yellow','chocolate4'), 
                                     legendlab=c("1st comp",'2nd comp','3rd comp','4th comp','5th comp'), alphav =c(1,0.8,0.6,0.6,0.6), plotsdir = plotsdir){
  if (compare_log){
    if(plotsave){pdf(paste0(plotsdir,"/",name,"_Pdifferences_between_seasons_and_year_log_comparison.pdf"),width = 9, height  = 7)}
    par(mfrow = c(2,1))
    plot(x=dimnames(array_components)[[1]], #years
         y=apply(array_components[,c("Pdjf","Pmam","Pjja","Pson"),1],1,sum, na.rm = TRUE)-array_components[,"Pann",1],
         type="l",
         xlim = xlim, # revert
         ylim = range((t(apply(array_components[,c("Pdjf","Pmam","Pjja","Pson"),],1,colSums, na.rm = TRUE)) - array_components[,"Pann",])[,c(1:until.comp)]),
         main = paste0("Difference  sumPseasons - Pann",name),
         xlab = 'a BP',
         ylab = 'Delta precipitation [mm]',col = alpha(cols[1],alphav[1]))
    abline(h=0,lty = 3, col = 'gray')
    abline(h=mean(apply(array_components[,c("Pdjf","Pmam","Pjja","Pson"),1],1,sum,na.rm=TRUE)-array_components[,"Pann",1]),lty = 3, col = alpha(cols[1],alphav[1]))
    
    if (until.comp > 1) {
      for (i in c(2:until.comp)){
        lines(x=dimnames(array_components)[[1]], #years
              y=apply(array_components[,c("Pdjf","Pmam","Pjja","Pson"),i],1,sum)-array_components[,"Pann",i],   type="l",
              col = alpha(cols[i],alphav[i]))
        abline(h=mean(apply(array_components[,c("Pdjf","Pmam","Pjja","Pson"),i],1,sum,na.rm=TRUE)-array_components[,"Pann",i]),lty = 3, col = alpha(cols[i],alphav[i]))
      }
      legend('top', legend=legendlab[1:until.comp],
             col=cols[1:until.comp], lty=1, cex=0.7,bg ='white',box.col = alpha('black',0.2))
      }
    
    plot(x=dimnames(array_components)[[1]], #years
         y=apply(array_components[,c("logPdjf","logPmam","logPjja","logPson"),1],1,sum, na.rm = TRUE)-array_components[,"logPann",1],
         type="l",
         xlim = xlim, # revert
         ylim = range((t(apply(array_components[,c("logPdjf","logPmam","logPjja","logPson"),],1,colSums, na.rm = TRUE)) - array_components[,"logPann",])[,c(1:until.comp)]),
         main = paste0("Difference  sumlogPseasons - logPann",name),
         xlab = 'a BP',
         ylab = 'Delta precipitation [mm]',
         col = alpha(cols[1],alphav[1]))
    abline(h=0,lty = 3, col = 'gray')
    abline(h=mean(apply(array_components[,c("logPdjf","logPmam","logPjja","logPson"),1],1,sum,na.rm=TRUE)-array_components[,"logPann",1]),lty = 3, col = alpha(cols[1],alphav[1]))
    
    if (until.comp > 1) {
      for (i in c(2:until.comp)){
        lines(x=dimnames(array_components)[[1]], #years
              y=apply(array_components[,c("logPdjf","logPmam","logPjja","logPson"),i],1,sum)-array_components[,"logPann",i],   type="l",
              col = alpha(cols[i],alphav[i]))
        abline(h=mean(apply(array_components[,c("logPdjf","logPmam","logPjja","logPson"),i],1,sum)-array_components[,"logPann",i]),lty = 3, col = alpha(cols[i],alphav[i]))
      }
      legend('top', legend=legendlab[1:until.comp],
             col=cols[1:until.comp], lty=1, cex=0.7,bg ='white',box.col = alpha('black',0.2))
    } 

    if(plotsave){dev.off()}
  } else {
    if(plotsave){pdf(paste0(plotsdir,"/",name,"_Pdifferences_between_seasons_and_year.pdf"),width = 9, height  = 4)}
    par(mfrow = c(1,1))
    plot(x=dimnames(array_components)[[1]], #years
         y=apply(array_components[,c("Pdjf","Pmam","Pjja","Pson"),1],1,sum, na.rm = TRUE)-array_components[,"Pann",1],
         type="l",
         xlim = xlim, # revert
         ylim = range((t(apply(array_components[,c("Pdjf","Pmam","Pjja","Pson"),],1,colSums, na.rm = TRUE)) - array_components[,"Pann",])[,c(1:until.comp)]),
         main = paste0("Difference  sumPseasons - Pann",name),
         xlab = 'a BP',
         ylab = 'Delta precipitation [mm]',
         col = alpha(cols[1],alphav[1]))
    abline(h=0,lty = 3, col = 'gray')
    abline(h=mean(apply(array_components[,c("Pdjf","Pmam","Pjja","Pson"),1],1,sum,na.rm=TRUE)-array_components[,"Pann",1]),lty = 3, col = alpha(cols[1],alphav[1]))
    
    if (until.comp > 1) {
      for (i in c(2:until.comp)){
        lines(x=dimnames(array_components)[[1]], #years
              y=apply(array_components[,c("Pdjf","Pmam","Pjja","Pson"),i],1,sum)-array_components[,"Pann",i],   type="l",
              col = alpha(cols[i],alphav[i]))
        abline(h=mean(apply(array_components[,c("Pdjf","Pmam","Pjja","Pson"),i],1,sum,na.rm=TRUE)-array_components[,"Pann",i]),lty = 3, col = alpha(cols[i],alphav[i]))
      }
      legend('top', legend=legendlab[1:until.comp],
             col=cols[1:until.comp], lty=1, cex=0.7,bg ='white',box.col = alpha('black',0.2))
    }
    
    if(plotsave){dev.off()}
    par(mfrow = c(1,1))
  }
  
}




Tcomparison_seasons_year <- function(array_components, plotsave = FALSE, name='',xlim= c(100000,10000),
                                     until.comp = 3, cols =  c("black","blue",'red','yellow','chocolate4'), 
                                     legendlab=c("1st comp",'2nd comp','3rd comp','4th comp','5th comp'), alphav =c(1,0.8,0.6,0.6,0.6), plotsdir = plotsdir
)
{
  if(plotsave){pdf(paste0(plotsdir,"/",name,"_Tempdiff_seasons_and_year.pdf"),width = 9, height  = 4)}
  
  par(mfrow = c(1,1))
  plot(x=dimnames(array_components)[[1]], #years
       y=apply(array_components[,c("Tdjf","Tmam","Tjja","Tson"),1],1,mean, na.rm = TRUE)-array_components[,"Tann",1],
       type="l",
       xlim = xlim, # revert
       ylim = range((t(apply(array_components[,c("Tdjf","Tmam","Tjja","Tson"),],1,colMeans, na.rm = TRUE)) - array_components[,"Tann",])[,c(1:until.comp)]), #considering range of all
       main = paste0("Difference  meanTseasons - Tann ",name),
       xlab = 'a BP',
       ylab = 'Delta temp [C]',
       col = alpha(cols[1],alphav[1]))
  abline(h=0,lty = 3, col = 'gray')
  abline(h=mean(apply(array_components[,c("Tdjf","Tmam","Tjja","Tson"),1],1,mean,na.rm=TRUE)-array_components[,"Tann",1]),lty = 3, col = alpha(cols[1],alphav[1]))
  
  if (until.comp > 1) {
    for (i in c(2:until.comp)){
      lines(x=dimnames(array_components)[[1]], #years
            y=apply(array_components[,c("Tdjf","Tmam","Tjja","Tson"),i],1,mean)-array_components[,"Tann",i],   type="l",
            col = alpha(cols[i],alphav[i]))
      abline(h=mean(apply(array_components[,c("Tdjf","Tmam","Tjja","Tson"),i],1,mean,na.rm=TRUE)-array_components[,"Tann",i]),lty = 3, col = alpha(cols[i],alphav[i]))
    }
    legend('top', legend=legendlab[1:until.comp],
           col=cols[1:until.comp], lty=1, cex=0.7,bg ='white',box.col = alpha('black',0.2))
  }
  if(plotsave){dev.off()}
  
}
  
  
return_true_rmsep <- function(var, modelsWAPLS,comp){
  if (substr(var,1,3) == 'log'){
    rmsep <- sqrt(mean((exp(modelsWAPLS[[var]]$x) - exp(modelsWAPLS[[var]]$predicted[,comp]))**2))
  } else {rmsep <- sqrt(mean((modelsWAPLS[[var]]$x - modelsWAPLS[[var]]$predicted[,comp])**2))
  }
  return(rmsep)
}


return_true_R2 <- function(var, modelsWAPLS, comp, output = 'R2xval'){ #or 'R2fit'
  if (substr(var,1,3)== 'log'){
    yi <- exp(modelsWAPLS[[var]]$x) #observed values
    pi <- exp(modelsWAPLS[[var]]$predicted[,comp]) #predidted values
    fi <- exp(modelsWAPLS[[var]]$fitted.values[,comp]) #fitted values
  } else { yi <- modelsWAPLS[[var]]$x #observed values
  pi <- modelsWAPLS[[var]]$predicted[,comp] #predidted values
  fi <- modelsWAPLS[[var]]$fitted.values[,comp] #fitted values
  }
  SStot <- sum( (yi - mean(yi))**2 )
  if (output=='R2fit'){
    SSres_model <- sum( (yi - fi)**2 )
    R2fit <- 1 - (SSres_model/SStot)
    return(R2fit)} else if (output == 'R2xval'){
      SSresxval <- sum( (yi - pi)**2 )
      R2xval <- 1 - (SSresxval/SStot)
      return(R2xval) #SKill! *100
    }
}


  