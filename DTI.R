####Code for Mean parameter inference for diffusion tensors######
 
#########################Load data#########################################################

#########################################################################################
load("DTI.Rdata")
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


 




 
covpp90=rep(0,2)
covpp95=rep(0,2)
covpptr90=rep(0,2)
covpptr95=rep(0,2)
covppeigen95=rep(0,2)
covppeigen90=rep(0,2)
covppFA95=rep(0,2)
covppFA90=rep(0,2)
Total_time=10
type="intrinsic" #intrinsic mean
#ype="extrinsic" ##extrinsic mean

###################Define Loss function and gradient of Loss function###################

##################################################################################

 

 
 if (type== "intrinsic")
{
   theta_true=matrix(c(2.204385202,-0.011084892,0.006299974,-0.01108489, 2.11975114,0.08770346,0.006299974,0.087703462,2.323901756),ncol=3) 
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
    dd=sqrt(ad)
    k=DXsum[i]-2*sum(dd)
    return(c(vec_Ip - A,k))
  }
  Gfull <- t(vapply(seq_len(n), function(i) build_row(i), numeric(D+1)))
  risk=mean(Gfull[,D+1])+sum(diag(w))
  Gfull=Gfull[,1:D]
 return(list(Gfull %*% V,risk))
}}else{
  theta_true=matrix(c( 2.49163845,-0.01271651 ,0.01068463 ,-0.01271651, 2.37213987, 0.08351475,0.01068463,0.08351475,2.53104402),ncol=3)
  
  gr_er <- function(w) {
    risk= sum((X - matrix(w, nrow = nrow(X), ncol = length(w), byrow = TRUE))^2) / n
  gr=2*( matrix(w, nrow = nrow(X), ncol = length(w), byrow = TRUE)-X)%*%V
    return(list(gr,risk))
  }
  
  }
  
 
  

##########Define Projection function########
project1<-function(x)
{x1=V%*%t(V)%*%matrix(x,ncol=1)
x1=matrix(x1,ncol=p)
a=eigen(x1)
return((a$vectors)%*%diag((a$values>0)*(a$values))%*%t(a$vectors))
}



 
###################Compute ETEL###################

########


lel <- function(w,l0,Xg) {
 
  n <- nrow(Xg)   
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
    
    # Compute the final statistics without a loop
    lss <- Xg %*% l0
    s <- sum(exp(lss))
    
    return(c(l0,sum(lss) - n * log(s)))},
    
    error = function(e) {
      # If an error occurs (i.e., matrix is not positive definite), return 0
      return(c(rep(0,d),-Inf))
    })
  
  
}

 

for(time in 1:Total_time)
{ ###################Subsample data###################
  
  ##################################################################################
n=1000
hh=sample(seq(1,dim(Xtotal)[1],1),n,replace=TRUE)
X=Xtotal[hh,]

SX=t(apply(X,1,function(x){matrix(sqrtm(matrix(x,ncol=p)),ncol=1)}))
DXsum=apply(X,1,function(x){sum(diag(matrix(x,ncol=p)))})

#########select the initial state in Markov chain######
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
#################select covariance matrix I used in RRWM algorithm################

alpha=2*log(n)
L=1000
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
for(t in 1:L)
{nu1=mvrnorm(1,rep(0,d),sigma^2*diag(1,d))
nu=V%*%nu1
y=Theta[t,]+nu
if ( min(eigen(matrix(y,ncol=p))$values)<0)
{Theta[t+1,]=Theta[t,]
}else{
  tvprime=t(V)%*%(Theta[t,]-y)
  Xg=gr_er(matrix(y,ncol=p))
  Xgy=Xg[[1]]
  risky=Xg[[2]]
  u=runif(1,0,1)
  ly0=lel(matrix(y,ncol=p),lambda,Xgy)
  ly=ly0[d+1]
  u0=exp(ly-alpha*risky-(lt-alpha*risk0))*exp((t(nu)%*%nu-t(tvprime)%*%tvprime)/(2*sigma^2))
  if(u>u0)
  {Theta[t+1,]=Theta[t,]
  }else{
    Theta[t+1,]=y
    lambda=ly0[1:d]
    lt=ly0[1+d]
    risk0=risky
    Xg0=Xgy
    accp=accp+1 }
}}



burnin=100
TTheta=Theta[(burnin+1):L,]
Thetap0=apply(TTheta,2,mean)
Thetap=project1(matrix(Thetap0,ncol=p))
ytheta=matrix(0,nrow=dim(TTheta)[1],ncol=d)
Vthetap=V
Thetap=matrix(Thetap,ncol=1)
for(i in 1:dim(ytheta)[1])
{ytheta[i,]=t(Vthetap)%*%(TTheta[i,]-Thetap)}
Sigmap=cov(ytheta)
I=Vthetap%*%Sigmap%*%t(Vthetap)+0.01*nullspace(t(Vthetap))%*%t(nullspace(t(Vthetap)))

##############################Generate Markov chain##########################

####################################################################################################### 

 
alpha=2*log(n)
L=3000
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
sigma=1.1
for(t in 1:L)
{nu1=mvrnorm(1,rep(0,D),sigma^2*I)
nu=V%*%t(V)%*%nu1
y=Theta[t,]+nu
if ( min(eigen(matrix(y,ncol=p))$values)<0)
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
  u0=exp(ly-alpha*risky-(lt-alpha*risk0))*exp(a1-a2)
  if(u>u0)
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





burnin=500
Theta_1=Theta[(burnin+1):L,]
 



######Wishart Modelling#############################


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
{return(m*SumX+(v-p-1))
}



L=600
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


burnin=300
if (type=="extrinsic")
{Theta_2=Theta[(burnin+1):L,]}else{
   TTheta=Theta[(burnin+1):L,]
  mseq=mseq[(burnin+1):L]
   Theta_2=matrix(0,nrow=(L-burnin),ncol=D)
   
   #### define function for compute BW barycenter ##################
   
   #########################################################
   rWishart1 <- function(v, Theta) {
     array(rWishart(1, df = v, Sigma = Theta), dim = dim(Theta))
   }
   
   sym <- function(A) (A + t(A)) / 2
   
   sym_sqrt <- function(A) {
     ev <- eigen((A + t(A)) / 2, symmetric = TRUE)
     vals <- pmax(ev$values, 0)
     ev$vectors %*% (diag(sqrt(vals), nrow = length(vals))) %*% t(ev$vectors)
   }
   
   
   bw_barycenter_cov <- function(Sigmas, max_iter = 100L, tol = 1e-6,   verbose = FALSE) {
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
     return(Sigma)
   }
   
   
   
   
   
   
  for(k in 1:(L-burnin))
  {w=matrix(TTheta[k,],ncol=p)
  N=3000
  Sigmas_sample <- replicate(N, rWishart1(mseq[k],w/mseq[k]), simplify = FALSE)
  w <- bw_barycenter_cov(Sigmas_sample, verbose = TRUE)
  
  Theta_2[k,]=matrix(w,ncol=1)
  }
  
  }
 




# #################################################################

# #################################Get summary statistic############
th_list=list(Theta_1,Theta_2)
for(jj in 1:2)
{ TTheta=th_list[[jj]]

  # ################################################
  # #################################FA############
ThetaFA=numeric()
for (i in 1:dim(TTheta)[1])
  {lam=eigen(matrix(TTheta[i,],p))$values
   hatlam=mean(lam)
   d1=0
   n1=0
   for(j in 1:p)
   {d1=d1+lam[j]^2
    n1=n1+(lam[j]-hatlam)^2}
   ThetaFA[i]=sqrt(3/2)*sqrt(n1)/sqrt(d1)
}
# 
seq=sort(ThetaFA)

l1=seq[length(ThetaFA)*0.05]
u1=seq[length(ThetaFA)*0.95]
l2=seq[length(ThetaFA)*0.025]
u2=seq[length(ThetaFA)*0.975]

lam=eigen(theta_true)$values
hatlam=mean(lam)
d1=0
n1=0
for(j in 1:p)
{d1=d1+lam[j]^2
n1=n1+(lam[j]-hatlam)^2}
true_u=sqrt(3/2)*sqrt(n1)/sqrt(d1)


if((true_u<=u1)&&(true_u>=l1))
  covppFA90[jj]= covppFA90[jj]+1

if((true_u<=u2)&&(true_u>=l2))
  covppFA95[jj]=covppFA95[jj]+1

################################################
#################################Trace##########
Thetatr=apply(TTheta[,c(1,5,9)],1,sum)
seq=sort(Thetatr)
l1=seq[length(Thetatr)*0.05]
u1=seq[length(Thetatr)*0.95]
l2=seq[length(Thetatr)*0.025]
u2=seq[length(Thetatr)*0.975]

true_u=theta_true[1,1]+theta_true[2,2]+theta_true[3,3]
if((true_u<=u1)&&(true_u>=l1))
  covpptr90[jj]= covpptr90[jj]+1

if((true_u<=u2)&&(true_u>=l2))
  covpptr95[jj]=covpptr95[jj]+1

################################################
#################Maximum eigenvalue##############################
Thetaop=numeric()
for (i in 1:dim(TTheta)[1])
  Thetaop[i]=max(eigen(matrix(TTheta[i,],p))$values)
seq=sort(Thetaop)
l1=seq[length(Thetaop)*0.05]
u1=seq[length(Thetaop)*0.95]
l2=seq[length(Thetaop)*0.025]
u2=seq[length(Thetaop)*0.975]

true_u=max(eigen(theta_true)$values)
if((true_u<=u1)&&(true_u>=l1))
  covppeigen90[jj]=covppeigen90[jj]+1

if((true_u<=u2)&&(true_u>=l2))
  covppeigen95[jj]=covppeigen95[jj]+1

}


}

 
covpptr90
covpptr95 
covppeigen95 
covppeigen90 
covppFA95 
covppFA90 






  