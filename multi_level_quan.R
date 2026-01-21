######Example of Multiple quantile modeling with common slopes
library(MASS)
library(coda)
library(jmuOutlier)
library(quantreg)

 # define the loss function
er <- function(theta) {
 preds <- X1 %*% theta
  n <- nrow(preds)
 ind <- (Y_mat < preds)
  tau_mat <- matrix(rep(tau, each = n), nrow = n, ncol = 3)
  z <- ind * (1 - tau_mat) + (!ind) * tau_mat
  abs_res <- abs(Y_mat - preds)
  sum(colMeans(abs_res * z))
}

# define the full gradient
gr_full <- function(w) {
h <- X1 %*% w
z <- Y_mat - h
  
  k <- ifelse(z == 0, 0, ifelse(z > 0, -tau_mat, 1 - tau_mat))
  a <-X_mat*k
  
  a<-cbind(k,a)
  return(a)
}

# define the Riemannian gradient
gr <- function(w) {
 
  h <- X1 %*% w
   z <- Y_mat - h
  
  k <- ifelse(z == 0, 0, ifelse(z > 0, -tau_mat, 1 - tau_mat))
  a <-X_mat*k
  
  a<-cbind(k,rowSums(a))
  return(a)
}


### compute the full gradient ETEL
lel_full <- function(w) {
  d=6
  l0<-rep(0,d)
  
  
  Xg=gr_full(w)  # Xg is n by d, obtained from some function gr
  n <- nrow(Xg)  # Number of rows in Xg
  l0<-rep(0,d)
 
  a0 <- exp(Xg %*% l0)
  
  # Initialize matrices and vectors
  H <- matrix(0, ncol = d, nrow = d)
  G <- rep(0, d)
  iend <- 1
  ite=0
  tryCatch({
    while (iend == 1) {
      ite=ite+1
    
      Xg_weighted <- sweep(Xg, 1, a0, "*")
      H <- t(Xg) %*% Xg_weighted / n
      G <- colSums(Xg_weighted) / n
      gamma <- 1
      HG=solve(H) %*% G
      l1 <- l0 - gamma * HG
      
      a1 <- exp(Xg %*% l1)
      
      
      if (mean(a1) <= mean(a0)) {
        l0 <- l1
        a0 <- a1
      } else {
        iiend <- 1
        while (iiend == 1 && gamma > 0.00001) {
          gamma <- gamma * 0.5
          l1 <- l0 - gamma * HG
          a1 <- exp(Xg %*% l1)
          if (mean(a1) <= mean(a0)) {
            iiend <- 0
          }
        }
        l0 <- l1
        a0 <- a1
      }
      
      if ((norm(HG) <= 0.000001) || ite>10) {
        iend <- 0
      }
    }
    
  
    lss <- Xg %*% l0
    s <- sum(exp(lss))
   
    return(sum(lss) - n * log(s))},
    
    error = function(e) {
      return(-Inf)
    })
  
}


### compute the Riemannian gradient ETEL
lel <- function(w) {
  d=4
  l0<-rep(0,d)
  Xg=gr(w)  
  n <- nrow(Xg)   
  l0<-rep(0,d)
  a0 <- exp(Xg %*% l0)
  H <- matrix(0, ncol = d, nrow = d)
  G <- rep(0, d)
  iend <- 1
  ite=0
  tryCatch({
    while (iend == 1) {
      ite=ite+1
      Xg_weighted <- sweep(Xg, 1, a0, "*")
      H <- t(Xg) %*% Xg_weighted / n
      G <- colSums(Xg_weighted) / n
      gamma <- 1
      HG=solve(H) %*% G
      l1 <- l0 - gamma * HG
      
      a1 <- exp(Xg %*% l1)
      
      
      if (mean(a1) <= mean(a0)) {
        l0 <- l1
        a0 <- a1
      } else {
        iiend <- 1
        while (iiend == 1 && gamma > 0.00001) {
          gamma <- gamma * 0.5
          l1 <- l0 - gamma * HG
          a1 <- exp(Xg %*% l1)
          if (mean(a1) <= mean(a0)) {
            iiend <- 0
          }
        }
        l0 <- l1
        a0 <- a1
      }
      
      if ((norm(HG) <= 0.000001) || ite>10) {
        iend <- 0
      }
    }
    
 
    lss <- Xg %*% l0
    s <- sum(exp(lss))
    return(sum(lss) - n * log(s))},
    
    error = function(e) {
      return(-Inf)
    })
  
}

 

###################Gennerate data###########################

##########################################################


covpp90=matrix(0,nrow=3,ncol=4)
covpp95=matrix(0,nrow=3,ncol=4)
cl90=matrix(0,nrow=3,ncol=4)
cl95=matrix(0,nrow=3,ncol=4)
ESSize=matrix(0,nrow=3,ncol=6)
MSE_M=rep(0,3)
MSE=rep(0,3)
tau=c(0.2,0.4,0.7)
Total_time=1000


fac=0.1
#fac=0 for correctly specified setting
w_true=rbind(qlaplace(tau),1+fac*qlaplace(tau))
if(fac==0)
{ ww=c(w_true[1,],w_true[2,1])
w_tM=w_true
}else{
  #compute the risk minimizer over manifold
  n=500000
  X=mvrnorm(n,rep(0,1),diag(1,1))
  err=rlaplace(n,0,1)
  Y=X+(fac*X+1)*err
  X1=cbind(1,X)
  tau_mat <- matrix(rep(tau, each = n), nrow = n)
  Y_mat<- matrix(Y,n,3,byrow=FALSE)
  X_mat<-matrix(X,n,3,byrow=FALSE)
  ww=c(qlaplace(tau),mean(1+fac*qlaplace(tau)))
  w=rbind(ww[1:3],rep(ww[4],3))
  step=0.1
  for(k in 1:100)
  {ww=ww-colSums(gr(w))/n*step
  w=rbind(ww[1:3],rep(ww[4],3))
  }
  w_tM=w}





for (time in 1:Total_time)
{
  n=500
  X=mvrnorm(n,rep(0,1),diag(1,1))
  err=rlaplace(n,0,1)
  
  
  Y=X+(fac*X+1)*err
 
  X1=cbind(1,X)
  
   rq1 <- rq(Y ~., tau=tau, data=data.frame(X,Y))
   # initializations of the Markov chains
  w0=as.matrix(rq1$coefficients)
  w0_M=rbind(w0[1,],rep(mean(w0[2,]),3))
  
  tau_mat <- matrix(rep(tau, each = n), nrow = n)
  Y_mat<- matrix(Y,n,3,byrow=FALSE)
  X_mat<-matrix(X,n,3,byrow=FALSE)
  
  
  
  alpha=2*(log(n))
  
  
  ###########################BPETEL_M#####################################
  
  #########################################################################
  KK=15000
  accp=0
  Theta= matrix(0,nrow=KK, ncol=6)
  Theta[1,]=c(t(w0_M))
  q1=lel_full(matrix(Theta[1,],ncol=3,byrow=TRUE))-alpha*er(matrix(Theta[1,],ncol=3,byrow=TRUE))
  for (l in 2:KK)
  {ss=mvrnorm(1,Theta[l-1,1:4], diag(c(1/n,1/n,1/n,1/n)))
  ss=rbind(ss[1:3],rep(ss[4],3))
  q2=lel_full(ss)-alpha*er(ss)
  if(any(abs(ss) > 100))
  {t=0 }else
    t=exp(q2-q1)
  if (t>1)
  {Theta[l,]=c(t(ss))
  q1=q2
  accp=accp+1}else
  {u=runif(1,0,1)
  if (u<t)
  {Theta[l,]=c(t(ss))
  q1=q2
  accp=accp+1
  }else
  {Theta[l,]=Theta[l-1,]}
  }
  }
  Theta_1=Theta[2000:KK,]
  

  
  ###########################BRPETEL#####################################
  
  #########################################################################
  accp=0
  Theta= matrix(0,nrow=KK, ncol=6)
  Theta[1,]=c(t(w0_M))
  q1=lel(matrix(Theta[1,],ncol=3,byrow=TRUE))-alpha*er(matrix(Theta[1,],ncol=3,byrow=TRUE))
  for (l in 2:KK)
  {ss=mvrnorm(1,Theta[l-1,1:4],diag(c(1/n,1/n,1/n,1/n)))
  ss=rbind(ss[1:3],rep(ss[4],3))
  q2=lel(ss)-alpha*er(ss)
  if(any(abs(ss) > 100))
  {t=0 }else
    t=exp(q2-q1)
  if (t>1)
  {Theta[l,]=c(t(ss))
  q1=q2
  accp=accp+1}else
  {u=runif(1,0,1)
  if (u<t)
  {Theta[l,]=c(t(ss))
  q1=q2
  accp=accp+1
  }else
  {Theta[l,]=Theta[l-1,]}
  }
  }
  Theta_2=Theta[2000:KK,]
  
 
  
  
  
 
  
  ###########################BPETEL_E#####################################
  
  #########################################################################
 
  accp=0
  Theta= matrix(0,nrow=KK, ncol=6)
  Theta[1,]=c(t(w0))
  q1=lel_full(matrix(Theta[1,],ncol=3,byrow=TRUE))-alpha*er(matrix(Theta[1,],ncol=3,byrow=TRUE))
  for (l in 2:KK)
  {ss=mvrnorm(1,Theta[l-1,],  diag(c(1/n,1/n,1/n,1/n,1/n,1/n)))
  ss=rbind(ss[1:3],ss[4:6])
  q2=lel_full(ss)-alpha*er(ss)
  if(any(abs(ss) > 100))
  {t=0 }else
    t=exp(q2-q1)
  if (t>1)
  {Theta[l,]=c(t(ss))
  q1=q2
  accp=accp+1}else
  {u=runif(1,0,1)
  if (u<t)
  {Theta[l,]=c(t(ss))
  q1=q2
  accp=accp+1
  }else
  {Theta[l,]=Theta[l-1,]}
  }
  }
  Theta_3=Theta[2000:KK,]
  
  
  
  
  ##compute summary statistics for manifold-supported posteriors#####
  Theta_list=list(Theta_1,Theta_2)
  
  for(i in 1:2 )
  {Theta=Theta_list[[i]]
  
  for (j in 1:4)
  {seqq=sort(Theta[,j])
  l1=seqq[length(Theta[,j])*0.05]
  u1=seqq[length(Theta[,j])*0.95]
  l2=seqq[length(Theta[,j])*0.025]
  u2=seqq[length(Theta[,j])*0.975]
  #### credible interval length
  cl90[i,j]=cl90[i,j]+(u1-l1)/Total_time
  cl95[i,j]=cl95[i,j]+(u2-l2)/Total_time
  #coverage for covering risk minimizer on manifold
  if(( c(t(w_tM))[j]<=u1)&&( c(t(w_tM))[j]>=l1))
    covpp90[i,j]=covpp90[i,j]+1/Total_time
  if(( c(t(w_tM))[j]<=u2)&&( c(t(w_tM))[j]>=l1))
    covpp95[i,j]=covpp95[i,j]+1/Total_time
 
  }
  # effective sample size
  mcmc_chain <- mcmc(Theta)
  ESSize[i,]=ESSize[i,]+effectiveSize(mcmc_chain)/Total_time
  #MSE for risk minimizer on manifold (MSE_M) and risk minimizer on full Euclidean space (MSE)
  MSE_M[i]=MSE_M[i]+sum((apply(Theta,2,mean)-c(t(w_tM)))^2)/Total_time
  MSE[i]=MSE[i]+sum((apply(Theta,2,mean)-c(t(w_true)))^2)/Total_time
  }
  
  
  
  ##compute summary statistics for Euclidean posteriors#####
  Theta=Theta_3
  mcmc_chain <- mcmc(Theta)
  # effective sample size
  ESSize[3,]=ESSize[3,]+effectiveSize(mcmc_chain)/Total_time
  #MSE for risk minimizer on manifold (MSE_M) and risk minimizer on full Euclidean space (MSE)
  MSE_M[3]=MSE_M[3]+sum((apply(Theta,2,mean)-c(t(w_tM)))^2)/Total_time
  MSE[3]=MSE[3]+sum((apply(Theta,2,mean)-c(t(w_true)))^2)/Total_time
  for (j in 1:4)
  {seqq=sort(Theta[,j])
  l1=seqq[length(Theta[,j])*0.05]
  u1=seqq[length(Theta[,j])*0.95]
  l2=seqq[length(Theta[,j])*0.025]
  u2=seqq[length(Theta[,j])*0.975]
  #### credible interval length
  cl90[3,j]=cl90[3,j]+(u1-l1)/Total_time
  cl95[3,j]=cl95[3,j]+(u2-l2)/Total_time
  #coverage for covering Euclidean risk minimizer  
  if((c(t(w_true))[j]<=u1)&&(c(t(w_true))[j]>=l1))
    covpp90[3,j]=covpp90[3,j]+1/Total_time
  if((c(t(w_true))[j]<=u2)&&(c(t(w_true))[j]>=l1))
    covpp95[3,j]=covpp95[3,j]+1/Total_time
  }
  
}
print("90_cov")
print(covpp90)
print("95_cov")
print(covpp95)
print("90_length")
print(cl90)
print("95_length")
print(cl95)
print("ESS")
print(ESSize)
print("MSE_M")
print(MSE_M)
print("MSE")
print(MSE)
print(tau)
print(fac)