# Load numerical routines.
.brpetel_sources <- Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile))
.brpetel_file <- if (length(.brpetel_sources)) tail(.brpetel_sources,1)[[1]] else NULL
if (is.null(.brpetel_file)) {
  .brpetel_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(.brpetel_arg)) .brpetel_file <- sub("^--file=", "", .brpetel_arg[1])
}
.brpetel_dir <- if (is.null(.brpetel_file)) getwd() else dirname(normalizePath(.brpetel_file))
source(file.path(.brpetel_dir, "brpetel_numerics.R"))

##Code for simulation of Spectral projectors of the covariance matrix####

library(pracma)
library(MASS)
library(movMF)
library(expm)
library(base)
library(ExtDist)
library(LaplacesDemon)
p=3
r=2
D=p^2
d=p*r-0.5*r*(r+1)-(0.5*r^2-0.5*r)

Sigma0=matrix(0.1,nrow=p,ncol=p)
diag(Sigma0)=c(1,1.2,0.3)
u_true=eigen(Sigma0/2+diag(p)/6,symmetric=TRUE)$vectors[,seq_len(r),drop=FALSE]
theta_true=tcrossprod(u_true)

 
meanerror=rep(0,3)
covpp90=matrix(0,nrow=3,ncol=4)
covpp95=matrix(0,nrow=3,ncol=4)
Total_time=getOption("brpetel.replicates", 2L)
###################Define Loss function and gradient of Loss function###################

##################################################################################
er<-function(w)
{ A=w%*%Sigma
k=-sum(diag(A))
return(k)}


q=matrix(0,nrow=D,ncol=p*(p-1)/2)
t=0
for(j in 1:(p-1))
  for(i in (j+1):p)
  {t=t+1
  q[((j-1)*p+i),t]=1
  q[((i-1)*p+j),t]=-1}




gr<-function(V)
{return(Xsq%*%V)}


 
###################Projection function  (solving retraction)##################

###################################################
 
Jacobian<-function(A)
{
   q1=matrix(0,nrow=D,ncol=p*(p+1)/2)
  t=0
  for(j in 1:p)
    for(i in j:p)
    {t=t+1
    B=matrix(0,nrow=p,ncol=p)
    if(i==j)
    {for(k in 1:p)
      B[i,k]=2*A[i,k]-(i==k)
    }else{
      for (k in 1:p)
      {B[i,k]=A[j,k]-(k==j)
      B[j,k]=A[i,k]
      }
    }
    q1[,t]=matrix(B,ncol=1)
    }
  q2=matrix(diag(1,p),ncol=1)
  Q=cbind(q,q1,q2)
  return(Q)
  
}

 
qq<-function(A)
{ q=numeric()
t=0
for(j in 1:(p-1))
  for(i in (j+1):p)
  {t=t+1
  q[t]=A[i,j]-A[j,i]
  }
q1=numeric()
t=0
A2=A%*%A
for(j in 1:p)
  for(i in j:p)
  {t=t+1
  q1[t]=A2[i,j]-A[i,j]
  }
q2=sum(diag(A))-r
Q=c(q,q1,q2)
return(Q)
}







# Form a tangent frame from the two eigenspaces of a rank-r projector.
# Rank detection on the redundant constraint Jacobian is unstable at
# numerically retracted points.
tangent_frame <- function(w) {
  A <- matrix(w,nrow=p,ncol=p)
  U <- eigen((A+t(A))/2,symmetric=TRUE)$vectors
  V <- matrix(0,nrow=D,ncol=d)
  k <- 0L
  for (i in seq_len(r)) {
    for (j in seq.int(r+1L,p)) {
      B <- tcrossprod(U[,i],U[,j])
      k <- k+1L
      V[,k] <- c((B+t(B))/sqrt(2))
    }
  }
  V
}

project <- function(w,V) {
  w <- matrix(w,ncol=1); a <- numeric(ncol(V)); flag <- 0
  control <- brpetel_control()
  tolerance <- min(control$projection_tol,1e-10)
  for (i in seq_len(control$projection_max_iter)) {
    x <- w+V%*%a; qx <- qq(matrix(x,ncol=p))
    if (sqrt(sum(qx^2)) <= tolerance) { flag <- 1; break }
    JqV <- t(Jacobian(matrix(x,ncol=p)))%*%V
    delta <- tryCatch(qr.solve(JqV,-qx), error=function(e) NULL)
    if (is.null(delta) || any(!is.finite(delta))) break
    gamma <- 1; accepted <- FALSE
    for (j in seq_len(control$max_backtrack)) {
      candidate <- a+gamma*delta
      if (sum(qq(matrix(w+V%*%candidate,ncol=p))^2) < sum(qx^2)) {
        a <- candidate; accepted <- TRUE; break
      }
      gamma <- gamma/2
    }
    if (!accepted) break
  }
  if (sqrt(sum(qq(matrix(w+V%*%a,ncol=p))^2)) <= tolerance) flag <- 1
  c(a,flag)
}




###################Compute RETEL###################

###################################################




lel <- function(w,l0,V) {
  fit <- brpetel_etel(gr(V))
  c(fit$lambda, fit$logL)
}



 


for(time in 1:Total_time)
{
  
  ###################Generate data###########################
  
  ##########################################################
  
  n=getOption("brpetel.n", 500L)
  X=matrix(0,nrow=n,ncol=p)
  for(i in 1:n)
  {u=runif(1,0,1)
  if(u<=0.5)
  {X[i,]=mvrnorm(1,rep(0,p),Sigma0)}else{
    X[i,]=runif(3,-1,1)
  }}
  
  
  Xsq<- -t(sapply(1:n, function(i) as.vector(X[i,] %*% t(X[i,]))))
  
  
  
  
  ##############################Generate Markov chain for Bayesian RPETEL##########################
  
  #######################################################################################################  
  ############select initial state###############
  mu=apply(X,2,mean)
  Sigma=cov(X)*(n-1)/n+mu%*%t(mu)
  up=svd(Sigma)$u
  w=up[,1]%*%t(up[,1])+up[,2]%*%t(up[,2]) 
  
  ###############generate Markov chain using RRWM########
  L=getOption("brpetel.steps", 5000L)
  alpha=2*log(n)
  theta0= matrix(w,ncol=1)
  burnin=getOption("brpetel.burnin", 500L)
  sigma=0.15/sqrt(n/500)
  accp=0
  Theta=matrix(0,nrow=L+1,ncol=D)
  Theta[1,]=theta0
  
  V=tangent_frame(theta0)
  Vp=matrix(nullspace(t(V)),nrow=D,ncol=D-d)
  lt0=lel(matrix(theta0,ncol=p),rep(0,d),V)
  lambda=lt0[1:d]
  lt=lt0[d+1]
brpetel_check_initial(lt)
  # Isotropic covariance sigma^2 I in orthonormal tangent frames: normalizers cancel.
  for(t in 1:L)
  {v=mvrnorm(1,rep(0,d),sigma^2*diag(1,d))
  tv=V%*%v
  aflag=project((Theta[t,]+tv),Vp)
  if (aflag[D-d+1]==0)
  {Theta[t+1,]=Theta[t,]
  }else{ 
    y=Theta[t,]+tv+Vp%*%aflag[1:(D-d)]
    Vy=tangent_frame(y)
    if(t(y)%*%y>100)
    {Theta[t+1,]=Theta[t,]
    }else
    {Vyp=matrix(nullspace(t(Vy)),nrow=D,ncol=D-d)
    tvprime=t(Vy)%*%(Theta[t,]-y)
    u=runif(1,0,1)
    ly0=lel(matrix(y,ncol=p),lambda,Vy)
    ly=ly0[d+1]
    
  u0=(ly-alpha*er(matrix(y,ncol=p))-(lt-alpha*er(matrix(Theta[t,],ncol=p))))+((t(v)%*%v-t(tvprime)%*%tvprime)/(2*sigma^2))  # log acceptance ratio
    if(!brpetel_log_accept(u0,u))
    {Theta[t+1,]=Theta[t,]
    }else{
      raflag=project((y+Vy%*%tvprime),Vyp)
      if(raflag[D-d+1]==0 || sqrt(sum((y+Vy%*%tvprime+Vyp%*%raflag[1:(D-d)]-Theta[t,])^2)) > brpetel_control()$projection_tol)
      {Theta[t+1,]=Theta[t,]
      }else{
        Theta[t+1,]=y
        lambda=ly0[1:d]
        lt=ly0[1+d]
        V=Vy
        Vp=Vyp
        accp=accp+1
      }
    }
    }
  }
  }
  
  
  Theta_1=Theta[(burnin+1):L,]
  
  
  
  
  #######Gibbs posterior##############################################################
  
  #####################################*#############################################
  alpha=0.95
  L=getOption("brpetel.steps", 3000L)
  theta0= matrix(w,ncol=1)
  burnin=getOption("brpetel.burnin", 500L)
  sigma=0.15/sqrt(n/500)
  accp=0
  Theta=matrix(0,nrow=L+1,ncol=D)
  Theta[1,]=theta0
  hh=sample(seq(1,n,1),n,replace=TRUE)
  V=tangent_frame(theta0)
  Vp=matrix(nullspace(t(V)),nrow=D,ncol=D-d)
  lt=er(matrix(Theta[1,],ncol=p))
  Dv1=numeric()
  Dv1[1]=-alpha*n*lt
  for(t in 1:L)
  {v=mvrnorm(1,rep(0,d),sigma^2*diag(1,d))
  tv=V%*%v
  aflag=project((Theta[t,]+tv),Vp)
  if (aflag[D-d+1]==0)
  {Theta[t+1,]=Theta[t,]
  Dv1[t+1]=Dv1[t]
  }else{ 
    y=Theta[t,]+tv+Vp%*%aflag[1:(D-d)]
    Vy=tangent_frame(y)
    if(t(y)%*%y>100)
    {Theta[t+1,]=Theta[t,]
    Dv1[t+1]=Dv1[t]
    }else
    {Vyp=matrix(nullspace(t(Vy)),nrow=D,ncol=D-d)
    tvprime=t(Vy)%*%(Theta[t,]-y)
    u=runif(1,0,1)
    ly=er(matrix(y,ncol=p))
  u0=(-n*alpha*ly-Dv1[t])+((t(v)%*%v-t(tvprime)%*%tvprime)/(2*sigma^2))  # log acceptance ratio
    if(!brpetel_log_accept(u0,u))
    {Theta[t+1,]=Theta[t,]
    Dv1[t+1]=Dv1[t]
    }else{
      raflag=project((y+Vy%*%tvprime),Vyp)
      if(raflag[D-d+1]==0 || sqrt(sum((y+Vy%*%tvprime+Vyp%*%raflag[1:(D-d)]-Theta[t,])^2)) > brpetel_control()$projection_tol)
      {Theta[t+1,]=Theta[t,]
      Dv1[t+1]=Dv1[t]
      }else{
        Theta[t+1,]=y
        Dv1[t+1]=-alpha*n*ly
        V=Vy
        Vp=Vyp
        accp=accp+1
      }
    }
    }
  }
  }
  
  
  Theta_2=Theta[(burnin+1):L,]

  
  ########WVN-IW########################################################
  
  ######################################################################################
  
  v=n+p+1
  
  S=t(X)%*%X+diag(1,p)
 
  
  L=getOption("brpetel.steps", 3000L)
  Theta=matrix(0,nrow=L,ncol=D)
  for(t in 1:L)
  { a=rinvwishart(v,S)
  u=eigen(a)$vectors[,1:r]
  Theta[t,]=c(u%*%t(u))
  }
  
  
  Theta_3=Theta 
  
  ######get summary statistics #########
  th_list=list(Theta_1,Theta_2,Theta_3)
  for(jj in 1:3)
  {TTheta=th_list[[jj]]
     Thetap0=matrix(apply(TTheta,2,mean),ncol=p)
  U=svd(Thetap0)$u
  c=c(rep(1,r),rep(0,p-r))
  Thetap=matrix(U%*%diag(c)%*%t(U),ncol=1)
  ytheta=matrix(0,nrow=dim(TTheta)[1],ncol=d)
  x=Thetap
  
  Vthetap=tangent_frame(x)
  ytheta=(TTheta-matrix(Thetap,nrow=dim(TTheta)[1],ncol=dim(TTheta)[2],byrow=TRUE))%*%(Vthetap)
  
  Sigmap=cov(ytheta)
  iSigmap=solve(Sigmap)
  yytheta=rowSums((ytheta %*% iSigmap) * ytheta)
  seq1=sort(yytheta)
  u1=seq1[dim(ytheta)[1]*0.95]
  true_u=t(matrix(theta_true,ncol=1)-Thetap)%*%Vthetap%*%iSigmap%*%t(Vthetap)%*%(matrix(theta_true,ncol=1)-Thetap)
  # On this Grassmannian the tangent chart is injective within distance 1.
  in_chart=sqrt(sum((c(theta_true)-Thetap)^2)) < 1
  if(in_chart && true_u<=u1)
    covpp95[jj,1]=covpp95[jj,1]+1
  u2=seq1[dim(ytheta)[1]*0.9]
  if(in_chart && true_u<=u2)
    covpp90[jj,1]=covpp90[jj,1]+1
  
  meanerror[jj]=meanerror[jj]+norm(matrix(matrix(Thetap,ncol=p)-theta_true,ncol=1),"F")/Total_time
  index=0
  for(j in c(1,5,9))
  {index=index+1
  Thetaop=TTheta[,j]
  seq=sort(Thetaop)
  l1=seq[length(Thetaop)*0.05]
  u1=seq[length(Thetaop)*0.95]
  l2=seq[length(Thetaop)*0.025]
  u2=seq[length(Thetaop)*0.975]
  
  true_u=theta_true[index,index]
  if((true_u<=u1)&&(true_u>=l1))
    covpp90[jj,index+1]=covpp90[jj,index+1]+1
  
  if((true_u<=u2)&&(true_u>=l2))
    covpp95[jj,index+1]=covpp95[jj,index+1]+1
  
  
  ###############################################
  }
  
  }
}
print(meanerror)
print(covpp90)
print(covpp95)
