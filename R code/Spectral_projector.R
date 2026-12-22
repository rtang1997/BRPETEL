.brpetel_sources <- Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile))
.brpetel_file <- if (length(.brpetel_sources)) tail(.brpetel_sources,1)[[1]] else NULL
if (is.null(.brpetel_file)) {
  .brpetel_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(.brpetel_arg)) .brpetel_file <- sub("^--file=", "", .brpetel_arg[1])
}
.brpetel_dir <- if (is.null(.brpetel_file)) getwd() else dirname(normalizePath(.brpetel_file))
source(file.path(.brpetel_dir, "brpetel_numerics.R"))

# Spectral projectors of the covariance matrix.
# Report 95% coverage (%) and mean length x100 for P11, P22, P33
# (theta_1, theta_5, theta_9).

library(pracma)
library(MASS)
library(LaplacesDemon)
p=3
r=2
D=p^2
d=p*r-0.5*r*(r+1)-(0.5*r^2-0.5*r)

Sigma0=matrix(0.1,nrow=p,ncol=p)
diag(Sigma0)=c(1,1.2,0.3)
u_true=eigen(Sigma0/2+diag(p)/6,symmetric=TRUE)$vectors[,seq_len(r),drop=FALSE]
theta_true=tcrossprod(u_true)

 
Total_time=getOption("brpetel.replicates", 1000L)
n_values=getOption("brpetel.n", c(500L,1000L))
stopifnot(length(Total_time)==1L,Total_time>=1,Total_time==as.integer(Total_time),
          length(n_values)>=1L,!anyDuplicated(n_values),
          all(n_values>=10),all(n_values==as.integer(n_values)))
methods=c("RPETEL","Gibbs","MVN-IW")
Replications=list()
record_index=0L
# Loss and gradient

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


 
# Retraction

 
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




# RETEL





lel <- function(w,l0,V) {
  fit <- brpetel_etel(gr(V))
  c(fit$lambda, fit$logL)
}



 


for(n in n_values) for(time in seq_len(Total_time))
{
  
  # Data generation
  
  
  X=matrix(0,nrow=n,ncol=p)
  for(i in 1:n)
  {u=runif(1,0,1)
  if(u<=0.5)
  {X[i,]=mvrnorm(1,rep(0,p),Sigma0)}else{
    X[i,]=runif(3,-1,1)
  }}
  
  
  Xsq<- -t(sapply(1:n, function(i) as.vector(X[i,] %*% t(X[i,]))))
  
  
  
  
  # RPETEL: RRWM
  
  mu=apply(X,2,mean)
  Sigma=cov(X)*(n-1)/n+mu%*%t(mu)
  up=svd(Sigma)$u
  w=up[,1]%*%t(up[,1])+up[,2]%*%t(up[,2]) 
  
  L=getOption("brpetel.steps", 10000L)
  alpha=2*log(n)
  theta0= matrix(w,ncol=1)
  burnin=getOption("brpetel.burnin", 2000L)
  stopifnot(L==as.integer(L),burnin==as.integer(burnin),burnin>=0,L-burnin>=40)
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
  
  
  Theta_1=Theta[(burnin+1):L,,drop=FALSE]
  
  
  
  
  # Gibbs posterior: RRWM
  
  alpha=0.95 # Fixed Gibbs learning rate beta.
  L=getOption("brpetel.steps", 10000L)
  theta0= matrix(w,ncol=1)
  burnin=getOption("brpetel.burnin", 2000L)
  stopifnot(L==as.integer(L),burnin==as.integer(burnin),burnin>=0,L-burnin>=40)
  sigma=0.15/sqrt(n/500)
  accp=0
  Theta=matrix(0,nrow=L+1,ncol=D)
  Theta[1,]=theta0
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
  
  
  Theta_2=Theta[(burnin+1):L,,drop=FALSE]

  
  # MVN-IW
  
  
  v=n+p+1
  
  S=t(X)%*%X+diag(1,p)
 
  
  L=getOption("brpetel.steps", 10000L)
  Theta=matrix(0,nrow=L,ncol=D)
  for(t in 1:L)
  { a=rinvwishart(v,S)
  u=eigen(a)$vectors[,1:r]
  Theta[t,]=c(u%*%t(u))
  }
  
  
  Theta_3=Theta 
  
  # Marginal summaries
  th_list=list(Theta_1,Theta_2,Theta_3)
  for(jj in seq_along(methods)) {
    TTheta=th_list[[jj]]
    # Use the order statistic at one-based rank floor(N * probability).
    if (nrow(TTheta)<40) stop("Keep at least 40 draws for the 2.5% cutoff.")
    interval=apply(TTheta[,c(1,5,9),drop=FALSE],2,function(z)
      sort(z)[as.integer(length(z)*c(.025,.975))])
    row=data.frame(n=n,replicate=time,method=methods[jj])
    for(j in 1:3) {
      row[[paste0("P",j,j,"_95")]]=as.integer(interval[1,j]<=theta_true[j,j] &&
                                             theta_true[j,j]<=interval[2,j])
      row[[paste0("length_P",j,j,"_95")]]=interval[2,j]-interval[1,j]
    }
    record_index=record_index+1L
    Replications[[record_index]]=row
  }
  cat("n =",n,"; replicate =",time,"of",Total_time,"\n")
}
Replications=do.call(rbind,Replications)
Summary=list()
record_index=0L
for(n in n_values) for(method in methods) {
  rows=Replications[Replications$n==n & Replications$method==method,]
  row=data.frame(n=n,method=method,replications=nrow(rows))
  for(j in 1:3) {
    row[[paste0("P",j,j,"_coverage")]]=100*mean(rows[[paste0("P",j,j,"_95")]])
    row[[paste0("P",j,j,"_length_x100")]]=100*mean(rows[[paste0("length_P",j,j,"_95")]])
  }
  record_index=record_index+1L
  Summary[[record_index]]=row
}
Summary=do.call(rbind,Summary)
cat("95% intervals: coverage (%) and mean length x100\n")
cat("P11 = theta_1; P22 = theta_5; P33 = theta_9 (columnwise vectorization).\n")
print(Summary,digits=4,row.names=FALSE)
