

drawns<-function(R,sorted=F ){
  
 
  
  #tworzenie wektorow
  d_t=rep(0,length(R))
  max_vec=rep(0,length(R))
  max_vec_int=rep(0,length(R))
  
  #wyznaczanie skumulowanych zwrotow
  Return_cumulative = cumsum(R)
 
  
  #wyznaczanie drawdowns (
  
  for(i in 1:length(R)){
    max_vec[i]=max(Return_cumulative[1:i],  na.rm = TRUE)
    max_vec_int[i]=which.max(Return_cumulative[1:i] )
    d_t[i]=(max_vec[i]-Return_cumulative[i])
  }
   
  
  relative=exp(-d_t)-1
  #sortowanie drawdowns
  if(sorted){
    sortowane_d_t=sort(d_t,decreasing = T)
    indeks=sort(d_t ,decreasing = T,index.return=T)$ix
    
    lista=list(drawns=sortowane_d_t,from=max_vec_int[indeks],to=indeks,relative=relative[indeks])
  }else{
    lista=list(drawns=d_t,from=max_vec_int,to=1:length(R),relative=relative)
  }
  return(lista)
}




drawns_stat<-function(R,years  ){
  
  #tworzenie wektorow
  d_t=rep(0,length(R))
  max_vec=rep(0,length(R))
  max_vec_int=rep(0,length(R))
  
  #wyznaczanie skumulowanych zwrotow
  Return_cumulative = cumsum(R)
  
  
  #wyznaczanie drawdowns  
  
  for(i in 1:length(R)){
    max_vec[i]=max(Return_cumulative[1:i],  na.rm = TRUE)
    max_vec_int[i]=which.max(Return_cumulative[1:i] )
    d_t[i]=(max_vec[i]-Return_cumulative[i])
  }
  
  len=0
  deep=0
  sofar=0
  temp=0
  for(i in 1:length(R)){
    if(d_t[i]==0){
      start=0
      len=c(len,sofar)
      deep=c(deep,temp)
      temp=0
      sofar=0
    }else{
      sofar=sofar+1
      temp=temp+d_t[i]
    }
  }
  len=len[len != 0]
  deep=deep[deep!= 0]
  deep=deep/len
  U=mean(R)/(mean(deep)/ mean(len))
  
  r=exp(sum(R ,na.rm = T) )-1
  annual=(1+r)^(1/years)-1
  
  return(list(average_len=mean(len),average_deep=mean(deep), U=U,annual=annual))
}



maxDD<-function(R ){
  wyniki=drawns(R, sorted=T)
  lista=list(maxdrawdown=wyniki$drawns[1],relative=wyniki$relative[1],from=wyniki$from[1],to=wyniki$to[1] )
  return(lista)
}


aveDD<-function(R){
  wyniki=drawns(R, sorted=F )
  lista=list(absolute=mean(wyniki$drawns,  na.rm = TRUE),relative=mean(wyniki$relative,  na.rm = TRUE))
  return(lista)
}


CDaR<-function(R, p=0.9,dr_index=FALSE){
  drawns_temp=drawns(R, sorted=F) 
  q_quantile = quantile( drawns_temp$drawns, p,  na.rm = TRUE)
  drawdowns_under_quantile_ind = which(drawns_temp$drawns >= q_quantile)
  
  if(p<1){
    wynik=sum(drawns_temp$drawns[drawdowns_under_quantile_ind])/round(length(drawns_temp$drawns )*(1-p) ,0)
  }else{
    wynik=sum(drawns_temp$drawns[drawdowns_under_quantile_ind])
  }
  if(!dr_index){
  return(wynik)
  }else{
    R_temp=R
    R_temp[,colnames(R)]= drawns_temp$relative  
    return(list(wynik,drawns=R_temp[drawdowns_under_quantile_ind]))
  }
}


CDaR2<-function(R,  p=0.9,dr_index=FALSE){
  drawns_temp=drawns(R, sorted=F) 
  q_quantile = quantile( drawns_temp$relative, 1-p,  na.rm = TRUE)
  drawdowns_under_quantile_ind = which(drawns_temp$relative <= q_quantile)
  if(p<1){
    wynik=sum(drawns_temp$relative[drawdowns_under_quantile_ind])/round(length(drawns_temp$drawns )*(1-p) ,0)
  }else{
    wynik=sum(drawns_temp$relative[drawdowns_under_quantile_ind])
  }
  if(!dr_index){
    return(wynik)
  }else{
    R_temp=R
    R_temp[,colnames(R)]= drawns_temp$relative  
    return(list(wynik,drawns=R_temp[drawdowns_under_quantile_ind]))
  }
}











beta_CDAR<-function(R,Rm, p=0.9){
  
  
  drawns_temp=drawns(Rm,sorted=F)
  q_quantile = quantile( drawns_temp$drawns, p,  na.rm = TRUE)
  drawdowns_under_quantile_ind = which(drawns_temp$drawns >= q_quantile)
  
  sum_dd_R = 0
  for (i in 1:length(drawdowns_under_quantile_ind)) {
    temp_R=0
    if(drawns_temp$drawns[drawdowns_under_quantile_ind[i]]>0){
      temp_R = -R[(drawns_temp$from[drawdowns_under_quantile_ind[i]]+1):drawns_temp$to[drawdowns_under_quantile_ind[i]]]
    }
    cumul_R = sum(temp_R)
    sum_dd_R = sum_dd_R + cumul_R
  }
  sum_dd_R2=sum(drawns_temp$drawns[drawdowns_under_quantile_ind])
  return(sum_dd_R /sum_dd_R2)
}



beta_CDAR2<-function(R,Rm,p=0.9){
  
  
  drawns_temp=drawns(Rm,sorted=F)
  q_quantile = quantile( drawns_temp$drawns, p,  na.rm = TRUE)
  drawdowns_under_quantile_ind = which(drawns_temp$drawns >= q_quantile)
  
  sum_dd_R = 0
  for (i in 1:length(drawdowns_under_quantile_ind)) {
    temp_R=0
    if(drawns_temp$drawns[drawdowns_under_quantile_ind[i]]>0){
      temp_R = -R[(drawns_temp$from[drawdowns_under_quantile_ind[i]]+1):drawns_temp$to[drawdowns_under_quantile_ind[i]]]
    }
    cumul_R = sum(temp_R)
    sum_dd_R = sum_dd_R + exp(-cumul_R)-1
  }
  
  sum_dd_R2 = 0
  for (i in 1:length(drawdowns_under_quantile_ind)) {
    temp_R=0
    if(drawns_temp$drawns[drawdowns_under_quantile_ind[i]]>0){
      temp_R = -Rm[(drawns_temp$from[drawdowns_under_quantile_ind[i]]+1):drawns_temp$to[drawdowns_under_quantile_ind[i]]]
    }
    cumul_R = sum(temp_R)
    sum_dd_R2 = sum_dd_R2 + exp(-cumul_R)-1
  }
  
  return(sum_dd_R /sum_dd_R2)
}




beta_CDAR3<-function(R,Rm, p=0.9){
  
  
  temp_dt=drawns(Rm, sorted=F)$drawns
  temp_from=drawns(Rm, sorted=F)$from
  temp_to=drawns(Rm, sorted=F)$to
  
  
  q_quantile = quantile(temp_dt, p,  na.rm = TRUE)
  drawdowns_under_quantile_ind = which(temp_dt >= q_quantile)
  sum_dd_R2=sum(temp_dt[drawdowns_under_quantile_ind])
  
  
  temp2=cumsum(R)
  temp2=cbind(temp2,as.vector(temp2[temp_from]) )
  colnames(temp2)=c("y","y_from"   )
  temp2=temp2[drawdowns_under_quantile_ind,]
  
  sum_dd_R=sum(temp2$y_from-temp2$y)
  
  return(sum_dd_R /sum_dd_R2)
  
}





beta_CDAR4<-function(R,Rm, p=0.9){
  
  
  temp_dt=drawns(Rm, sorted=F)$relative
  temp_from=drawns(Rm, sorted=F)$from
  temp_to=drawns(Rm, sorted=F)$to
  
  
  q_quantile = quantile(temp_dt, 1-p,  na.rm = TRUE)
  drawdowns_under_quantile_ind = which(temp_dt <= q_quantile)
  sum_dd_R2=sum(temp_dt[drawdowns_under_quantile_ind])
  
  
  temp2=cumsum(R)
  temp2=cbind(temp2,as.vector(temp2[temp_from]) )
  colnames(temp2)=c("y","y_from"   )
  temp2=temp2[drawdowns_under_quantile_ind,]
  
  sum_dd_R=sum(exp(- (temp2$y_from-temp2$y))-1)
  
  return(sum_dd_R /sum_dd_R2)
  
}









beta_ERod<-function(R,Rm, epsilon=1e-06){
  
  drawns_temp=drawns(Rm,sorted=F)
  drawdowns_under_quantile_ind = which(drawns_temp$drawns >= epsilon)
  sum_dd_R = 0
  for (i in 1:length(drawdowns_under_quantile_ind)) {

    temp_R = -R[(drawns_temp$from[drawdowns_under_quantile_ind[i]]+1):drawns_temp$to[drawdowns_under_quantile_ind[i]]]
    cumul_R = sum(temp_R)
    sum_dd_R = sum_dd_R + cumul_R
  }
  sum_dd_R2=sum(drawns_temp$drawns[drawdowns_under_quantile_ind])
  return(sum_dd_R /sum_dd_R2)
}



beta_ERod2<-function(R,Rm, epsilon=1e-06){
  
  drawns_temp=drawns(Rm,sorted=F)
  drawdowns_under_quantile_ind = which(drawns_temp$drawns >= epsilon)
  sum_dd_R = 0
  for (i in 1:length(drawdowns_under_quantile_ind)) {
    temp_R = R[(drawns_temp$from[drawdowns_under_quantile_ind[i]]+1):drawns_temp$to[drawdowns_under_quantile_ind[i]]]
    cumul_R = sum(temp_R)
    sum_dd_R = sum_dd_R + exp(cumul_R)-1
  }
  
  sum_dd_R2 = 0
  for (i in 1:length(drawdowns_under_quantile_ind)) {

    temp_R = Rm[(drawns_temp$from[drawdowns_under_quantile_ind[i]]+1):drawns_temp$to[drawdowns_under_quantile_ind[i]]]
    cumul_R = sum(temp_R)
    sum_dd_R2 = sum_dd_R2 + exp(cumul_R)-1
  }
  
 
  return(sum_dd_R /sum_dd_R2)
}