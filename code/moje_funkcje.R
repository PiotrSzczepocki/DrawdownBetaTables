

drawns<-function(R,geometric=F,sorted="absolute"){
  
  #sorted=c("absolute","relative","none")
  
  #tworzenie wektorow
  d_t=R
  max_vec=R
  max_vec_int=rep(0,length(R))
  
  #wyznaczanie skumulowanych zwrotow
  if (geometric){
    Return_cumulative = cumprod(1 + R)-1
  }else{
    Return_cumulative = cumsum(R)
  }
  
  #wyznaczanie drawdowns (
  
    for(i in 1:length(R)){
      max_vec[i]=max(Return_cumulative[1:i])
      max_vec_int[i]=which.max(Return_cumulative[1:i])
      d_t[i]=(max_vec[i]-Return_cumulative[i])
                        }
  #wyznaczanie wzglednych od szczytu              
  relative=as.vector(d_t)/as.vector(max_vec)
  
  #sortowanie drawdowns
  if(sorted=="absolute"){
    sortowane_d_t=sort(as.vector(d_t),decreasing = T)
    indeks=sort(as.vector(d_t),decreasing = T,index.return=T)$ix
    
    lista=list(drawns=sortowane_d_t,from=max_vec_int[indeks],to=indeks,relative=relative[indeks])
                    }
  if(sorted=="relative"){
    sortowane_relative=sort(as.vector(relative),decreasing = T)
    indeks=sort(as.vector(relative),decreasing = T,index.return=T)$ix
    d_t=as.vector(d_t )
    sortowane_d_t= d_t[indeks] 
    lista=list(drawns=sortowane_d_t,from=max_vec_int[indeks],to=indeks,relative=sortowane_relative)
  }
  if(sorted=="none"){
    lista=list(drawns=d_t,from=max_vec_int,to=1:length(R),relative=relative)
  }
#  else{
#     print("Sorted shoud be ablsolute, relative or none!")   
#      }
  return(lista)
}

 


 
maxDD<-function(R,geometric=F ){
  wyniki=drawns(R,geometric=geometric,sorted="absolute" )
  lista=list(maxdrawdown=wyniki$drawns[1],relative=exp(-wyniki$drawns[1])-1,from=wyniki$from[1],to=wyniki$to[1] )
  return(lista)
}


aveDD<-function(R,geometric=F){
  wyniki=drawns(R,geometric=geometric,sorted="none" )
  return(mean(wyniki$drawns))
}


CDaR<-function(R,geometric=F, p=0.2){
  drawns_temp=drawns(R,geometric=geometric,sorted="none") 
  q_quantile = quantile( drawns_temp$drawns, p)
  drawdowns_under_quantile_ind = which(drawns_temp$drawns >= q_quantile)
  if(p<1){
  wynik=sum(drawns_temp$drawns[drawdowns_under_quantile_ind])/round(length(drawns_temp$drawns )*(1-p) ,0)
  }else{
    wynik=sum(drawns_temp$drawns[drawdowns_under_quantile_ind])
  }
  return(wynik)
}

 

beta_CDAR<-function(R,Rm,geometric=F,p=0.9){
  
  
  drawns_temp=drawns(Rm,sorted="none")
  q_quantile = quantile( drawns_temp$drawns, p)
  drawdowns_under_quantile_ind = which(drawns_temp$drawns >= q_quantile)
  
  sum_dd_R = 0
  for (i in 1:length(drawdowns_under_quantile_ind)) {
    if(drawns_temp$drawns[drawdowns_under_quantile_ind[i]]>0){
      temp_R = -R[(drawns_temp$from[drawdowns_under_quantile_ind[i]]+1):drawns_temp$to[drawdowns_under_quantile_ind[i]]]
    }
   if (geometric){
     cumul_R = prod(temp_R + 1) - 1
  }else{
    cumul_R = sum(temp_R)
  }
  sum_dd_R = sum_dd_R + cumul_R
  }
  sum_dd_R2=sum(drawns_temp$drawns[drawdowns_under_quantile_ind])
  return(sum_dd_R /sum_dd_R2)
}



beta_CDAR2<-function(R,Rm,geometric=F,p=0.9){
  
  
  drawns_temp=drawns(Rm,sorted="none")
  q_quantile = quantile( drawns_temp$drawns, p)
  drawdowns_under_quantile_ind = which(drawns_temp$drawns >= q_quantile)
  
  sum_dd_R = 0
  for (i in 1:length(drawdowns_under_quantile_ind)) {
    if(drawns_temp$drawns[drawdowns_under_quantile_ind[i]]>0){
      temp_R = -R[(drawns_temp$from[drawdowns_under_quantile_ind[i]]+1):drawns_temp$to[drawdowns_under_quantile_ind[i]]]
    }
    if (geometric){
      cumul_R = prod(temp_R + 1) - 1
    }else{
      cumul_R = sum(temp_R)
    }
    sum_dd_R = sum_dd_R + (exp(-cumul_R)-1)
  }
  sum_dd_R2=sum(exp(-drawns_temp$drawns[drawdowns_under_quantile_ind])-1)
  return(sum_dd_R /sum_dd_R2)
}
