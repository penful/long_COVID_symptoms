lk_comp_latent_drop <- function(S,R,yv,Piv,PI,Psi,k,fort=TRUE,der=FALSE,dlPsi=NULL,dlPiv=NULL,dlPI=NULL){

# der = TRUE for derivative
  miss = !is.null(R)
  drop = any(S==999,na.rm=TRUE)
  if(drop){
    Dr = 0*R[,,1]
    Dr[S[,,1]==999] = 1
    R[S==999] = 0
    S[S==999] = 0
  }
  k1 = k+drop
  if(miss || drop) fort=FALSE

# Preliminaries
  sS = dim(S)
  ns = sS[1]
  TT = sS[2]
  l = dim(Psi)[1]
  if(length(sS)==2) r = 1 else r = sS[3]
  if(r==1) if(is.matrix(S)) S = array(S,c(dim(S),1))
# Compute log-likelihood
  Phi = array(1,c(ns,k1,TT)); L = array(0,c(ns,k1,TT))
  if(drop) Phi[,k1,] = 0
  if(fort){
    Psi[is.na(Psi)] = 0
    o = .Fortran("for_mult",as.integer(TT),as.integer(r),as.integer(k),as.integer(ns),as.integer(l),as.integer(S),Psi,Piv,PI,Phi=Phi,LL=array(0,c(ns,k,TT)))
    Phi = o$Phi; L = o$LL
  }else{
    if(miss) for(j in 1:r) Phi[,1:k,1] = Phi[,1:k,1]*(Psi[S[,1,j]+1,1:k,j]*R[,1,j]+(1-R[,1,j]))
    else for(j in 1:r) Phi[,1:k,1] = Phi[,1:k,1]*Psi[S[,1,j]+1,1:k,j]
    if(drop){
      Phi[Dr[,1]==1,1:k,1] = 0
      Phi[Dr[,1]==1,k+1,1] = 1
    }
    L[,,1] = Phi[,,1]*Piv
    for(t in 2:TT){
      if(miss) for(j in 1:r) Phi[,1:k,t] = Phi[,1:k,t]*(Psi[S[,t,j]+1,1:k,j]*R[,t,j]+(1-R[,t,j]))
      else for(j in 1:r) Phi[,1:k,t] = Phi[,1:k,t]*Psi[S[,t,j]+1,1:k,j]
      if(drop){
        Phi[Dr[,t]==1,1:k,t] = 0
        Phi[Dr[,t]==1,k+1,t] = 1
      }
      for(i in 1:ns) L[i,,t] = L[i,,t-1]%*%PI[,,i,t]
      L[,,t] = L[,,t]*Phi[,,t]
    }
  }
  if(ns==1) pv = sum(L[,,TT])
  else pv = rowSums(L[,,TT])
  lk = sum(yv*log(pv))

#---- if the derivative is required ----
  if(der){
    nal = dim(dlPsi)[4]; nbe = dim(dlPiv)[3]; nga = dim(dlPI)[5]
    npar = nal+nbe+nga
    indal = 1:nal
    if(nbe>0) indbe = nal+(1:nbe)
    indga = nal+nbe+(1:nga)
    dlPhi = array(0,c(ns,k1,TT,nal)); dlL = array(0,c(ns,k1,TT,npar))
    if(miss) for(t in 1:TT) for(j in 1:r) dlPhi[,1:k,t,] = dlPhi[,1:k,t,]+(dlPsi[S[,t,j]+1,1:k,j,]*R[,t,j])
    else for(t in 1:TT) for(j in 1:r) dlPhi[,1:k,t,] = dlPhi[,1:k,t,]+dlPsi[S[,t,j]+1,1:k,j,]
    dlL[,,1,indal] = dlPhi[,,1,]
    if(nbe>0) dlL[,,1,indbe] = dlPiv
    dlL2 = array(0,c(ns,k1,k1,t,npar))
    for(t in 2:TT){
      L2 = array(0,c(ns,k1,k1))
      for(ub in 1:k1) for(u in 1:k1){
        L2[,ub,u] = L[,ub,t-1]*PI[ub,u,,t]*Phi[,u,t]
        dlL2[,ub,u,t,] = dlL[,ub,t-1,]
        dlL2[,ub,u,t,indal] = dlL2[,ub,u,t,indal]+dlPhi[,u,t,]
        dlL2[,ub,u,t,indga] = dlL2[,ub,u,t,indga]+dlPI[ub,u,,t,]
      }
      for(ub in 1:k1) for(u in 1:k1) dlL[,u,t,] = dlL[,u,t,]+L2[,ub,u]/pmax(L[,u,t],10^-300)*dlL2[,ub,u,t,]
    }
    dlpv = matrix(0,ns,npar)
    for(u in 1:k1) dlpv = dlpv+L[,u,TT]/pv*dlL[,u,TT,]
    dlk = colSums(yv*dlpv)
  }else{
    dlk=NULL; dlL=NULL; dlL2=NULL; dlpv = NULL; dlPhi=NULL
  }

# output
  out = list(lk=lk,Phi=Phi,L=L,pv=pv,dlk=dlk,dlPhi=dlPhi,dlL=dlL,dlL2=dlL2,dlpv=dlpv)
}
