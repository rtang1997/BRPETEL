.brpetel_sources <- Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile))
.brpetel_file <- if (length(.brpetel_sources)) tail(.brpetel_sources,1)[[1]] else NULL
if (is.null(.brpetel_file)) {
  .brpetel_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(.brpetel_arg)) .brpetel_file <- sub("^--file=", "", .brpetel_arg[1])
}
.brpetel_dir <- if (is.null(.brpetel_file)) getwd() else dirname(normalizePath(.brpetel_file))
source(file.path(.brpetel_dir, "brpetel_numerics.R"))

# Multiple quantile modeling with common slopes.
library(MASS)
library(coda)
library(jmuOutlier)
library(quantreg)

 # Loss function
er <- function(theta) {
 preds <- X1 %*% theta
  n <- nrow(preds)
 ind <- (Y_mat < preds)
  tau_mat <- matrix(rep(tau, each = n), nrow = n, ncol = 3)
  z <- ind * (1 - tau_mat) + (!ind) * tau_mat
  abs_res <- abs(Y_mat - preds)
  sum(colMeans(abs_res * z))
}

# Euclidean gradient
gr_full <- function(w) {
h <- X1 %*% w
z <- Y_mat - h
  
  k <- ifelse(z == 0, 0, ifelse(z > 0, -tau_mat, 1 - tau_mat))
  a <-X_mat*k
  
  a<-cbind(k,a)
  return(a)
}

# Riemannian gradient
gr <- function(w) {
 
  h <- X1 %*% w
   z <- Y_mat - h
  
  k <- ifelse(z == 0, 0, ifelse(z > 0, -tau_mat, 1 - tau_mat))
  a <-X_mat*k
  
  a<-cbind(k,rowSums(a))
  return(a)
}


# Euclidean-gradient ETEL
lel_full <- function(w) {
  brpetel_etel(gr_full(w))$logL
}


# Riemannian-gradient ETEL
lel <- function(w) {
  brpetel_etel(gr(w))$logL
}

 

# Data generation



covpp90=matrix(0,nrow=3,ncol=4)
covpp95=matrix(0,nrow=3,ncol=4)
cl90=matrix(0,nrow=3,ncol=4)
cl95=matrix(0,nrow=3,ncol=4)
ESSize=matrix(0,nrow=3,ncol=6)
MSE_M=rep(0,3)
MSE=rep(0,3)
tau=c(0.2,0.4,0.7)
Total_time=getOption("brpetel.replicates", 1000L)


fac=getOption("brpetel.quantile_epsilon", 0.1)
# fac=0 gives a correctly specified model.
w_true=rbind(qlaplace(tau),1+fac*qlaplace(tau))
if(fac==0)
{ ww=c(w_true[1,],w_true[2,1])
w_tM=w_true
}else{
  # Constrained risk minimizer
  n=getOption("brpetel.population_n", 500000L)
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
  n=getOption("brpetel.n", 500L)
  X=mvrnorm(n,rep(0,1),diag(1,1))
  err=rlaplace(n,0,1)
  
  
  Y=X+(fac*X+1)*err
 
  X1=cbind(1,X)
  
   rq1 <- rq(Y ~., tau=tau, data=data.frame(X,Y))
  w0=as.matrix(rq1$coefficients)
  w0_M=rbind(w0[1,],rep(mean(w0[2,]),3))
  
  tau_mat <- matrix(rep(tau, each = n), nrow = n)
  Y_mat<- matrix(Y,n,3,byrow=FALSE)
  X_mat<-matrix(X,n,3,byrow=FALSE)
  
  
  
  alpha=2*(log(n))
  
  
  # Proposal covariance I_4/n for the four free
  # coefficients, with the shared-slope increment copied to all three slopes.
  # BPETEL_M
  
  # KK counts stored states, including the initial state.
  KK=getOption("brpetel.steps", 17000L)
  burnin=getOption("brpetel.burnin", 2000L)
  if (burnin < 0 || KK - burnin < 2L) stop("Retain at least two draws after burn-in.")
  keep=seq.int(burnin + 1L, KK)
  accp=0
  Theta= matrix(0,nrow=KK, ncol=6)
  Theta[1,]=c(t(w0_M))
  if(any(abs(Theta[1,])>100)) stop("Initial state is outside the prior support.")
  q1=lel_full(matrix(Theta[1,],ncol=3,byrow=TRUE))-alpha*er(matrix(Theta[1,],ncol=3,byrow=TRUE))
  brpetel_check_initial(q1)
  for (l in 2:KK)
  {ss=mvrnorm(1,Theta[l-1,1:4], diag(c(1/n,1/n,1/n,1/n)))
  ss=rbind(ss[1:3],rep(ss[4],3))
  q2=if (any(abs(ss)>100)) -Inf else lel_full(ss)-alpha*er(ss)
  t=q2-q1  # log acceptance ratio
  if (t>=0)
  {Theta[l,]=c(t(ss))
  q1=q2
  accp=accp+1}else
  {u=runif(1,0,1)
  if (log(u)<t)
  {Theta[l,]=c(t(ss))
  q1=q2
  accp=accp+1
  }else
  {Theta[l,]=Theta[l-1,]}
  }
  }
  Theta_1=Theta[keep,,drop=FALSE]
  

  
  # BRPETEL
  
  accp=0
  Theta= matrix(0,nrow=KK, ncol=6)
  Theta[1,]=c(t(w0_M))
  if(any(abs(Theta[1,])>100)) stop("Initial state is outside the prior support.")
  q1=lel(matrix(Theta[1,],ncol=3,byrow=TRUE))-alpha*er(matrix(Theta[1,],ncol=3,byrow=TRUE))
  brpetel_check_initial(q1)
  for (l in 2:KK)
  {ss=mvrnorm(1,Theta[l-1,1:4],diag(c(1/n,1/n,1/n,1/n)))
  ss=rbind(ss[1:3],rep(ss[4],3))
  q2=if (any(abs(ss)>100)) -Inf else lel(ss)-alpha*er(ss)
  t=q2-q1  # log acceptance ratio
  if (t>=0)
  {Theta[l,]=c(t(ss))
  q1=q2
  accp=accp+1}else
  {u=runif(1,0,1)
  if (log(u)<t)
  {Theta[l,]=c(t(ss))
  q1=q2
  accp=accp+1
  }else
  {Theta[l,]=Theta[l-1,]}
  }
  }
  Theta_2=Theta[keep,,drop=FALSE]
  
 
  
  
  
 
  
  # BPETEL_E
  
 
  accp=0
  Theta= matrix(0,nrow=KK, ncol=6)
  Theta[1,]=c(t(w0))
  if(any(abs(Theta[1,])>100)) stop("Initial state is outside the prior support.")
  q1=lel_full(matrix(Theta[1,],ncol=3,byrow=TRUE))-alpha*er(matrix(Theta[1,],ncol=3,byrow=TRUE))
  brpetel_check_initial(q1)
  for (l in 2:KK)
  {ss=mvrnorm(1,Theta[l-1,],  diag(c(1/n,1/n,1/n,1/n,1/n,1/n)))
  ss=rbind(ss[1:3],ss[4:6])
  q2=if (any(abs(ss)>100)) -Inf else lel_full(ss)-alpha*er(ss)
  t=q2-q1  # log acceptance ratio
  if (t>=0)
  {Theta[l,]=c(t(ss))
  q1=q2
  accp=accp+1}else
  {u=runif(1,0,1)
  if (log(u)<t)
  {Theta[l,]=c(t(ss))
  q1=q2
  accp=accp+1
  }else
  {Theta[l,]=Theta[l-1,]}
  }
  }
  Theta_3=Theta[keep,,drop=FALSE]
  
  
  
  
  # Manifold posterior summaries
  Theta_list=list(Theta_1,Theta_2)
  
  for(i in 1:2 )
  {Theta=Theta_list[[i]]
  
  for (j in 1:4)
  {limits=quantile(Theta[,j], c(0.05,0.95,0.025,0.975), type=1, names=FALSE)
  l1=limits[1]
  u1=limits[2]
  l2=limits[3]
  u2=limits[4]
  cl90[i,j]=cl90[i,j]+(u1-l1)/Total_time
  cl95[i,j]=cl95[i,j]+(u2-l2)/Total_time
  # Coverage of the constrained risk minimizer.
  if(( c(t(w_tM))[j]<=u1)&&( c(t(w_tM))[j]>=l1))
    covpp90[i,j]=covpp90[i,j]+1/Total_time
  if(( c(t(w_tM))[j]<=u2)&&( c(t(w_tM))[j]>=l2))
    covpp95[i,j]=covpp95[i,j]+1/Total_time
 
  }
  mcmc_chain <- mcmc(Theta)
  ESSize[i,]=ESSize[i,]+effectiveSize(mcmc_chain)/Total_time
  # MSE_M uses the constrained minimizer; MSE uses the unconstrained minimizer.
  MSE_M[i]=MSE_M[i]+sum((apply(Theta,2,mean)-c(t(w_tM)))^2)/Total_time
  MSE[i]=MSE[i]+sum((apply(Theta,2,mean)-c(t(w_true)))^2)/Total_time
  }
  
  
  
  # Euclidean posterior summaries
  Theta=Theta_3
  mcmc_chain <- mcmc(Theta)
  ESSize[3,]=ESSize[3,]+effectiveSize(mcmc_chain)/Total_time
  MSE_M[3]=MSE_M[3]+sum((apply(Theta,2,mean)-c(t(w_tM)))^2)/Total_time
  MSE[3]=MSE[3]+sum((apply(Theta,2,mean)-c(t(w_true)))^2)/Total_time
  for (j in 1:4)
  {limits=quantile(Theta[,j], c(0.05,0.95,0.025,0.975), type=1, names=FALSE)
  l1=limits[1]
  u1=limits[2]
  l2=limits[3]
  u2=limits[4]
  cl90[3,j]=cl90[3,j]+(u1-l1)/Total_time
  cl95[3,j]=cl95[3,j]+(u2-l2)/Total_time
  # Coverage of the unconstrained risk minimizer.
  if((c(t(w_true))[j]<=u1)&&(c(t(w_true))[j]>=l1))
    covpp90[3,j]=covpp90[3,j]+1/Total_time
  if((c(t(w_true))[j]<=u2)&&(c(t(w_true))[j]>=l2))
    covpp95[3,j]=covpp95[3,j]+1/Total_time
  }
  
}
# Stored row order: BPETEL_M, BRPETEL, BPETEL_E.
methods=c("BPETEL_M","BRPETEL","BPETEL_E")
parameters=c("u_1","u_2","u_3","beta_1")
rownames(covpp95)=rownames(cl95)=methods
colnames(covpp95)=colnames(cl95)=parameters
order=c(2,1,3)
PointSummary=data.frame(Method=methods[order],MSE=MSE[order],
  MSE_x100=100*MSE[order],ESS_mean=rowMeans(ESSize)[order])
cat("n =",n,"; epsilon =",fac,"; replications =",Total_time,"\n")
cat("Stored states:",KK,"(including the initial state); transitions:",KK-1,
    "; discarded states:",burnin,"; retained:",length(keep),"\n")
cat("MSE targets the unconstrained coefficients; ESS is averaged across all six coordinates.\n")
print(PointSummary,digits=5,row.names=FALSE)
cat("95% marginal coverage (%) for the constrained risk minimizer\n")
print(100*covpp95[c(2,1),,drop=FALSE],digits=5)
cat("Mean 95% interval length on the original coefficient scale\n")
print(cl95[c(2,1),,drop=FALSE],digits=5)
