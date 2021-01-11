for(m in c('WA','WAPLS','MAT')){
  y <- lfiltar[[s]][m,v,,bp]
  #ylims=range(y)
  ylims = range(lfiltar[[s]][,v,,bp])
  #if (m =='MAT'){par(mar=c(3,3.5,0.1,0.1))} else {par(mar=c(2,3.5,0.1,0.1))}
  if (m== 'WA'){
    par(mar=c(0.1,4.5,0.1,0.1))
  }else {par(mar=c(0.1,0.1,0.1,0.1))}   
  plot(NULL,ylim=ylims,xlim=xlims*0.001,ylab='',xlab='',xaxt='n',yaxt='n')
  if (millennial){
  abline(v=do_event_onsets*0.001,col=adjustcolor('gray60',0.6),lty=2)
  axis(1, labels = F, tck=0.05)
  if (m== 'WA'){
    if (r%%2==0){
      mtext(ylabel, side=2, line=2)
      a<- axis(2, padj = 0.6)
      
    } else {
      mtext(ylabel, side=2, line=3.2)
      a<- axis(2, padj = -0.8)
      
    }
  }
  abline(h=a,col=adjustcolor('gray80',0.9),lty=2)
  } else { 
    grid()
    axis(1, labels = F, tck=0.05)
    if (m== 'WA'){
      if (r%%2==0){
        mtext(ylabel, side=2, line=2)
        a<- axis(2, padj = 0.6)
        
      } else {
        mtext(ylabel, side=2, line=3.2)
        a<- axis(2, padj = -0.8)
      }
    }

    }
  # if (v %in% Ts){
  # abline(h=seq(-8,8,by=0.5),col=adjustcolor('gray90',0.4),lty=2)
  # } else if (v=='MI'){
  #   abline(h=seq(-1,1,by=0.05),col=adjustcolor('gray90',0.4),lty=2)
  # } else {  abline(h=seq(-100,100,by=20),col=adjustcolor('gray90',0.4),lty=2)
  # }
  lines(as.numeric(dimnames(lfiltar[[s]])[[3]])*0.001,y, col=get_color_only_MI_cor(v))
  if (v=='MI'){
    lines(as.numeric(dimnames(lfiltar[[s]])[[3]])*0.001, lfiltar[[s]][m,'MI_unc',,bp], col=adjustcolor('deepskyblue4',0.8))
    
  }
  mtext(paste0(s,', ',v),site=1, adj=0, line=-1.5)
  if(autoplace){
  if (r %in% c(1,8,15)){
    mtext(m, side=3, outer = F, line=0.1, adj = 0)
  }
  if (r %in% c(7,14,20)){
    axis(1)
    mtext('ka BP', side=1, outer = F, line=2)
  }
  } else {
    if (r %in% c(1)){
      mtext(m, side=3, outer = F, line=0.1, adj = 0)
    }
    if (r %in% c(9)){
      axis(1)
      mtext('ka BP', side=1, outer = F, line=2)
    } }
  
} #models
