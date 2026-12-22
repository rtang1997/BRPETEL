.brpetel_sources <- Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile))
.brpetel_file <- if (length(.brpetel_sources)) tail(.brpetel_sources,1)[[1]] else NULL
if (is.null(.brpetel_file)) {
  .brpetel_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(.brpetel_arg)) .brpetel_file <- sub("^--file=", "", .brpetel_arg[1])
}
.brpetel_dir <- if (is.null(.brpetel_file)) getwd() else dirname(normalizePath(.brpetel_file))
source(file.path(.brpetel_dir, "brpetel_numerics.R"))

# Mean parameter inference for diffusion tensors.
 
# Data

load(file.path(.brpetel_dir, "DTI.Rdata"))
library(CholWishart)
library(pracma)
library(MASS)
library(movMF)
library(expm)
library(base)
library(stats)
library(LaplacesDemon)
p=3
D=p^2
d=p*(p+1)/2
q=matrix(0,nrow=D,ncol=D-d)
t=0

for(j in 1:(p-1))
  for(i in (j+1):p)
  {t=t+1
  q[((j-1)*p+i),t]=1
  q[((i-1)*p+j),t]=-1}
V=nullspace(t(q))


 




 
Replications <- list()
Total_time=getOption("brpetel.replicates", 1000L)
type=match.arg(getOption("brpetel.dti_type", "intrinsic"),
               c("intrinsic", "extrinsic"))
set.seed(getOption("brpetel.seed", 1234L))

sym <- function(A) (A + t(A)) / 2
   
   sym_sqrt <- function(A) {
     ev <- eigen((A + t(A)) / 2, symmetric = TRUE)
     vals <- pmax(ev$values, 0)
     ev$vectors %*% (diag(sqrt(vals), nrow = length(vals))) %*% t(ev$vectors)
   }
   
   
   bw_barycenter_cov <- function(Sigmas, max_iter = getOption("brpetel.barycenter_max_iter", 100L), tol = 1e-6,   verbose = FALSE) {
     m <- length(Sigmas)
     d <- nrow(Sigmas[[1]])
     w <- rep(1/m, m)
     Sigma <- matrix(0, d, d)
     for (i in seq_len(m)) {
       Sigma <- Sigma + w[i] * Sigmas[[i]]
     }
     for (iter in seq_len(max_iter)) {
       SqrtSigma <- sqrtm(Sigma)
       T_Sigma <- matrix(0, d, d)
       for (i in seq_len(m)) {
         B <- sym(SqrtSigma %*% Sigmas[[i]] %*% SqrtSigma)
         T_Sigma <- T_Sigma + w[i] * sym_sqrt(B)
       }
       T_Sigma <- sym(T_Sigma)
       diff_norm <- norm(T_Sigma - Sigma, type = "F")
       Sigma <- T_Sigma
       if (diff_norm < tol)  
         break
     }
     if (diff_norm >= tol) warning("BW barycenter reached the iteration limit; increase max_iter.")
     return(Sigma)
   }

# Coverage target: the empirical risk minimizer of the full DTI population.
if (type=="extrinsic") {
  theta_true <- matrix(colMeans(Xtotal), ncol=p)
} else {
  theta_true <- bw_barycenter_cov(
    lapply(seq_len(nrow(Xtotal)), function(i) matrix(Xtotal[i,], ncol=p)),
    max_iter=getOption("brpetel.reference_max_iter", 200L), tol=1e-8)
}

tensor_functionals <- function(w) {
  lam <- eigen((w+t(w))/2, symmetric=TRUE, only.values=TRUE)$values
  c(FA=sqrt(1.5*sum((lam-mean(lam))^2)/sum(lam^2)),
    Trace=sum(lam), Max_eigenvalue=max(lam))
}


# Loss and gradient


 

 
 if (type== "intrinsic")
{
   gr_er <- function(w) {
     n <- nrow(SX)   
    vec_Ip <- as.vector(diag(1, p))   
    build_row <- function(i) {
    x1 <- matrix(SX[i,], ncol = p)   
    ea <- eigen(x1 %*% w %*% t(x1), symmetric = TRUE)
    ad <- ea$values
    au <- ea$vectors
    B=diag(0,D)
    s=0
    for(j in 1:p)
      for(m in 1:p)
      {s=s+1
      B[,s]=matrix(x1[m,]%*%t(x1[,j]),ncol=1)}
    A=rep(0,D)
    for(j in 1:p)
    {if(ad[j]>1*10^(-8))
    {A1=1/sqrt(ad[j])*t(matrix(au[,j]%*%t(au[,j]),ncol=1))%*%B}else
    {A1=1/sqrt(10^(-8))*t(matrix(au[,j]%*%t(au[,j]),ncol=1))%*%B}
      A=A+t(A1)}
    dd=sqrt(pmax(ad,0))
    k=DXsum[i]-2*sum(dd)
    return(c(vec_Ip - A,k))
  }
  Gfull <- t(vapply(seq_len(n), function(i) build_row(i), numeric(D+1)))
  risk=mean(Gfull[,D+1])+sum(diag(w))
  Gfull=Gfull[,1:D]
 return(list(Gfull %*% V,risk))
}}else{
  
  gr_er <- function(w) {
    risk= sum((X - matrix(w, nrow = nrow(X), ncol = length(w), byrow = TRUE))^2) / n
  gr=2*( matrix(w, nrow = nrow(X), ncol = length(w), byrow = TRUE)-X)%*%V
    return(list(gr,risk))
  }
  
  }
  
 
  

# Projection
project1<-function(x)
{x1=V%*%t(V)%*%matrix(x,ncol=1)
x1=matrix(x1,ncol=p)
a=eigen(x1)
return((a$vectors)%*%diag((a$values>0)*(a$values))%*%t(a$vectors))
}



 
# ETEL



lel <- function(w,l0,Xg) {
  fit <- brpetel_etel(Xg)
  c(fit$lambda, fit$logL)
}

 

for(time in 1:Total_time)
{ # Resample data
  
n=getOption("brpetel.n", 1000L)
hh=sample(seq(1,dim(Xtotal)[1],1),n,replace=TRUE)
X=Xtotal[hh,]

SX=t(apply(X,1,function(x){matrix(sqrtm(matrix(x,ncol=p)),ncol=1)}))
DXsum=apply(X,1,function(x){sum(diag(matrix(x,ncol=p)))})

# Initial state
if (type== "intrinsic")
{w=diag(2,3)
alpha=0.1
for(l in 1:200)
{ 
Xg=gr_er(w)[[1]]
G=colMeans(Xg)
w=w-alpha*matrix(V%*%G,ncol=p)
w=project1(w)
}
gg1=w}else{w=matrix(apply(X,2,mean),ncol=3)
gg1=w}
# Pilot proposal covariance

alpha=2*log(n)
L=getOption("brpetel.pilot_steps", 2000L)
accp=0
theta0=gg1
Theta=matrix(0,nrow=L+1,ncol=D)
Theta[1,]=matrix(theta0,ncol=1)
Xg=gr_er(theta0)
Xg0=Xg[[1]]
risk0=Xg[[2]]
sigma=0.018 
lt0=lel(matrix(Theta[1,],ncol=p),rep(0,d),Xg0)
lambda=lt0[1:d]
lt=lt0[d+1]
brpetel_check_initial(lt)
for(t in 1:L)
{nu1=mvrnorm(1,rep(0,d),sigma^2*diag(1,d))
nu=V%*%nu1
y=Theta[t,]+nu
if ( min(eigen(matrix(y,ncol=p), symmetric=TRUE)$values)<=0)
{Theta[t+1,]=Theta[t,]
}else{
  tvprime=t(V)%*%(Theta[t,]-y)
  Xg=gr_er(matrix(y,ncol=p))
  Xgy=Xg[[1]]
  risky=Xg[[2]]
  u=runif(1,0,1)
  ly0=lel(matrix(y,ncol=p),lambda,Xgy)
  ly=ly0[d+1]
  u0=(ly-alpha*risky-(lt-alpha*risk0))+((t(nu)%*%nu-t(tvprime)%*%tvprime)/(2*sigma^2))  # log acceptance ratio
  if(!brpetel_log_accept(u0,u))
  {Theta[t+1,]=Theta[t,]
  }else{
    Theta[t+1,]=y
    lambda=ly0[1:d]
    lt=ly0[1+d]
    risk0=risky
    Xg0=Xgy
    accp=accp+1 }
}}



burnin=getOption("brpetel.pilot_burnin", 500L)
stopifnot(burnin>=0, L-burnin>=8)
TTheta=Theta[seq.int(burnin+1L,L),,drop=FALSE]
Thetap0=apply(TTheta,2,mean)
Thetap=project1(matrix(Thetap0,ncol=p))
ytheta=matrix(0,nrow=dim(TTheta)[1],ncol=d)
Vthetap=V
Thetap=matrix(Thetap,ncol=1)
for(i in 1:dim(ytheta)[1])
{ytheta[i,]=t(Vthetap)%*%(TTheta[i,]-Thetap)}
Sigmap=cov(ytheta)
I=Vthetap%*%Sigmap%*%t(Vthetap)+0.01*nullspace(t(Vthetap))%*%t(nullspace(t(Vthetap)))

# RPETEL chain


 
alpha=2*log(n)
L=getOption("brpetel.steps", 10000L)
accp=0
theta0=gg1
Theta=matrix(0,nrow=L+1,ncol=D)
Theta[1,]=matrix(theta0,ncol=1)

Xg=gr_er(theta0)
Xg0=Xg[[1]]
risk0=Xg[[2]]
 lt0=lel(matrix(Theta[1,],ncol=p),rep(0,d),Xg0)
lambda=lt0[1:d]
lt=lt0[d+1]
brpetel_check_initial(lt)
sigma=1.1
# V and I are fixed in this chain, so the tangent Gaussian normalizers cancel.
for(t in 1:L)
{nu1=mvrnorm(1,rep(0,D),sigma^2*I)
nu=V%*%t(V)%*%nu1
y=Theta[t,]+nu
if ( min(eigen(matrix(y,ncol=p), symmetric=TRUE)$values)<=0)
{Theta[t+1,]=Theta[t,]
}else{
  tvprime=t(V)%*%(Theta[t,]-y)
  
  
  Xg=gr_er(matrix(y,ncol=p))
  Xgy=Xg[[1]]
  risky=Xg[[2]]
  u=runif(1,0,1)
  ly0=lel(matrix(y,ncol=p),lambda,Xgy)
  ly=ly0[d+1]
  
 
  a1=(t(nu)%*%V%*%solve(t(V)%*%I%*%V)%*%t(V)%*%nu)/(2*sigma^2)
  a2=(t(tvprime)%*%solve(t(V)%*%I%*%V)%*%tvprime)/(2*sigma^2)
  u0=(ly-alpha*risky-(lt-alpha*risk0))+(a1-a2)  # log acceptance ratio
  if(!brpetel_log_accept(u0,u))
  {Theta[t+1,]=Theta[t,]
  }else{
    Theta[t+1,]=y
    lambda=ly0[1:d]
    lt=ly0[1+d]
    risk0=risky
    Xg0=Xgy
    accp=accp+1
  }
}

}





burnin=getOption("brpetel.burnin", 1000L)
stopifnot(burnin>=0, L-burnin>=2)
Theta_1=Theta[seq.int(burnin+1L,L),,drop=FALSE]
 



# Wishart modeling


logdet=numeric()
for(i in 1:n)
{x=matrix(X[i,],ncol=p)
logdet[i]=log(det(x))}

sumlogdet=sum(logdet)
SumXinv=diag(0,p)
for(i in 1:n)
  SumXinv=SumXinv+solve(matrix(X[i,],ncol=p))
 
SumX=matrix(colSums(X),ncol=p)


logdensity<-function(V,m)
{ V1=m*solve(V)%*%SumX
a1=-m*n*log(det(V/m))/2-n*m*p/2*log(2)-n*lmvgamma(m/2,p)+(m-p-1)/2*sumlogdet-1/2*sum(diag(V1))
return(a1)
}

m=7
v=5
parawishart<-function(m)
{return(m*SumX+(v-p-1)*diag(p))
}



L=getOption("brpetel.wishart_steps", 600L)
accp=0

Theta=matrix(0,nrow=L+1,ncol=D)
Theta[1,]=apply(X,2,mean)
mseq=rep(0,L+1)
mseq[1]=20
for(t in 1:L)
{m=mseq[t]
Vp=rinvwishart((n*m+v),parawishart(m))
Theta[t,]=matrix(Vp,nrow=1)
y=rnorm(1,m,0.2)
if ((y>=5)&&(y<=50)){
  logaccp=logdensity(Vp,y)-logdensity(Vp,m)
  u=runif(1,0,1) 
  if(log(u)<=logaccp){
    mseq[t+1]=y
    accp=accp+1}else{
      mseq[t+1]=m
    }
}else{
  mseq[t+1]=m 
}
}


burnin=getOption("brpetel.wishart_burnin", 300L)
stopifnot(burnin>=0, L-burnin>=2)
if (type=="extrinsic")
{Theta_2=Theta[(burnin+1):L,]}else{
   TTheta=Theta[(burnin+1):L,]
  mseq=mseq[(burnin+1):L]
   Theta_2=matrix(0,nrow=(L-burnin),ncol=D)
   
   # BW barycenter
   
   rWishart1 <- function(v, Theta) {
     array(rWishart(1, df = v, Sigma = Theta), dim = dim(Theta))
   }
   
  for(k in 1:(L-burnin))
  {w=matrix(TTheta[k,],ncol=p)
  N=getOption("brpetel.barycenter_draws", 3000L)
  Sigmas_sample <- replicate(N, rWishart1(mseq[k],w/mseq[k]), simplify = FALSE)
  w <- bw_barycenter_cov(Sigmas_sample, verbose = TRUE)
  
  Theta_2[k,]=matrix(w,ncol=1)
  }
  
  }
 




th_list=list(Theta_1,Theta_2)
for (jj in 1:2) {
  TTheta <- th_list[[jj]]
  values <- t(vapply(seq_len(nrow(TTheta)), function(i)
    tensor_functionals(matrix(TTheta[i,],ncol=p)), numeric(3)))
  limits <- apply(values,2,quantile,probs=c(.025,.975),type=1,names=FALSE)
  target <- tensor_functionals(theta_true)
  Replications[[length(Replications)+1L]] <- data.frame(
    replicate=time, Method=c("Bayesian RPETEL","Wishart Modeling")[jj],
    Summary=names(target),
    Coverage95=as.numeric(limits[1,]<=target & target<=limits[2,]),
    Length95=limits[2,]-limits[1,], row.names=NULL)
}
cat("Completed",type,"replication",time,"of",Total_time,"\n")
}

Replications <- do.call(rbind,Replications)
Summary <- aggregate(cbind(Coverage95,Length95)~Method+Summary,
                     data=Replications,FUN=mean)
Summary$Coverage95 <- 100*Summary$Coverage95
Summary <- Summary[order(match(Summary$Method,c("Bayesian RPETEL","Wishart Modeling")),
                         match(Summary$Summary,c("FA","Trace","Max_eigenvalue"))),]
cat("DTI",type,"mean: nominal 95% intervals;",Total_time,"replications\n")
print(Summary,row.names=FALSE,digits=6)
cat("Coverage is a percentage; Length95 is the mean interval length on the original scale.\n")
