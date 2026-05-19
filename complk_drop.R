complk_drop <- function(S,R,yv,piv,Pi,Psi,k){

#---- Preliminaries ----
  sS = dim(S)
  ns = sS[1]
  TT = sS[2]
  if(length(sS)==2) r = 1 else r = sS[3]
  if(r==1){
    if(is.matrix(S)) S = array(S,c(dim(S),1))
    if(is.matrix(R)) R = array(R,c(dim(R),1))
  }
  miss = !is.null(R)
  drop = any(S==999,na.rm=TRUE)
  if(drop){
    Dr = 0*R[,,1]
    Dr[S[,,1]==999] = 1
    R[S==999] = 0
    S[S==999] = 0
  }

#---- Compute log-likelihood ----
  if(drop){
    Phi = array(1,c(ns,k+1,TT)); L = array(0,c(ns,k+1,TT))
    Phi[,k+1,] = 0
  }else{
    Phi = array(1,c(ns,k,TT)); L = array(0,c(ns,k,TT))
  }
  if(miss) for(j in 1:r) Phi[,1:k,1] = Phi[,1:k,1]*(Psi[S[,1,j]+1,1:k,j]*R[,1,j]+(1-R[,1,j]))
  else for(j in 1:r) Phi[,1:k,1] = Phi[,1:k,1]*Psi[S[,1,j]+1,1:k,j]
  if(drop){
    Phi[Dr[,1]==1,1:k,1] = 0
    Phi[Dr[,1]==1,k+1,1] = 1
  }
  L[,,1] = Phi[,,1]%*%diag(piv)
  for(t in 2:TT){
    if(miss) for(j in 1:r) Phi[,1:k,t] = Phi[,1:k,t]*(Psi[S[,t,j]+1,1:k,j]*R[,t,j]+(1-R[,t,j]))
    else for(j in 1:r) Phi[,1:k,t] = Phi[,1:k,t]*Psi[S[,t,j]+1,1:k,j]
    if(drop){
      Phi[Dr[,t]==1,1:k,t] = 0
      Phi[Dr[,t]==1,k+1,t] = 1
    }
    L[,,t] = Phi[,,t]*(L[,,t-1]%*%Pi[,,t])
  }
  if(ns==1) pv = sum(L[1,,TT])
  else pv = rowSums(L[,,TT])
  lk = sum(yv*log(pv))
  out = list(lk=lk,Phi=Phi,L=L,pv=pv)
}
