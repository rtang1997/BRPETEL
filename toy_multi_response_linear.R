#Example of Reduced-rank multi-response regression

library(MASS)
library(pracma)
library(coda)
 
library(ggplot2)
library(dplyr)
library(tidyr)
library(abind)

###define loss function
er<-function(w)
{ return(norm((Y-X%*%w),type="F")^2/(p*n))}


#solve for the retraction (inverse map of the projection map onto the tangent space)
Lgradient <- function(u, v, nu, theta0, theta) {
  S <- u %*% theta + theta %*% v - u %*% theta %*% v - theta0 - nu  
  Yg <- 2 * (crossprod(u, S) + S %*% t(v) - crossprod(u, S) %*% v)
  return(Yg)
}

project<-function(Y)
{u=svd(Y)$u[,1:r]
v=svd(Y)$v[,1:r]
d=diag(svd(Y)$d[1:r],r)
return(u%*%d%*%t(v))}

tangentp<-function(u,v,Y)
{return(u%*%Y+Y%*%v-u%*%Y%*%v)}


solvepro<-function(u,v,nu,theta0)
{ theta=project(theta0+matrix(nu,ncol=p))
alpha=0.5
iend=1
flag=0
for(iteration in 1:30)
{if (iend==1)
{gr=Lgradient(u,v,matrix(nu,ncol=p),theta0,theta)
gr1=tangentp(u,v,gr)
theta=project(theta-alpha*gr1)
if(norm(gr1,"F")<=10^(-5))
{flag=1}
}
  
}
theta=matrix(theta,ncol=1)
return(c(theta,flag))
}

#### compute the Riemannian gradient

gr <- function(w,V) {
  R <-  2*(X %*% w - Y)              
  X_rep <- do.call(cbind, replicate(p, X, simplify = FALSE))   
  R_rep <- R[, rep(seq_len(p), each = m), drop = FALSE]         
  G_full <- X_rep * R_rep                                      
  return(G_full%*%V)
}

 
 
##### compute RETEL function
lel <- function(w,l0,V) {
 
  Xg=gr(w,V)  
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
    
  
    lss <- Xg %*% l0
    s <- sum(exp(lss))
    
  
    return(c(l0,sum(lss) - n * log(s)))},
    
    error = function(e) {
      return(c(rep(0,d),-Inf))
    })
  
}

  
covpp90=rep(0,3)
covpp95=rep(0,3)
cl90=rep(0,3)
cl95=rep(0,3)
ESSize=rep(0,3)
 
MSE=rep(0,3)
Total_time=1000
for(time in 1:Total_time)
{
  n=1000
  m=2
  p=2
  r=1
  D=m*p
  d=m*r+p*r-r^2 
  rho=0.3
  #rho=0 for correctly specified likelihood
  Sigma=matrix(c(1,rho,rho,1),nrow=2)
  
  X=mvrnorm(n,rep(0,m),diag(1,m))
  
  epsilon=mvrnorm(n,rep(0,p),Sigma)
  
  theta_true=t(matrix(c(1,2,1,2),nrow=p,ncol=m))
  
  
  Y=X%*%theta_true+epsilon
 ##get initialization of the Markov chain
  lm1 <- lm(Y1 ~.-1, data=data.frame(X,Y1=Y[,1]))
  lm2 <- lm(Y2 ~.-1, data=data.frame(X,Y2=Y[,2]))
 
  gg<-cbind(lm1$coefficients,lm2$coefficients)
  gg1<-project(gg)
  
  
  ######Run the RRWM algorithm for Bayeian RPETEL################
  alpha=2*log(n)
  L=30000
  accp=0
  theta0=gg1
  Theta=matrix(0,nrow=L+1,ncol=D)
  Theta[1,]=matrix(theta0,ncol=1)
  sigma=1.5/sqrt(n)
  #####get projection matrix of the manifold at current theta
  U0=svd(matrix(Theta[1,],ncol=p))$u[,1:r]
  V0=svd(matrix(Theta[1,],ncol=p))$v[,1:r]
  u0=U0%*%t(U0)
  v0=V0%*%t(V0)
  V=eigen(diag(1,p) %x% u0  + v0%x% diag(1,m)-v0%x%u0)$vectors[,1:d] ##VV^T is the projection matrix
 
  lt0=lel(matrix(Theta[1,],ncol=p),rep(0,d),V)
  lambda=lt0[1:d]
  lt=lt0[d+1]
  

  for(t in 1:L)
  {nu1=mvrnorm(1,rep(0,d),sigma^2*diag(1,d))
  nu=V%*%nu1
  aflag=solvepro(u0,v0,nu,matrix(Theta[t,],nrow=m))
  if (aflag[m*p+1]==0)
  {Theta[t+1,]=Theta[t,]
  }else{
    y=aflag[1:(m*p)]
    if(t(y)%*%y>100){
      Theta[t+1,]=Theta[t,]
    }else{
    U1=svd(matrix(y,ncol=p))$u[,1:r]
    V1=svd(matrix(y,ncol=p))$v[,1:r]
    u1=U1%*%t(U1)
    v1=V1%*%t(V1)
    Vy=eigen(diag(1,p) %x% u1  + v1%x% diag(1,m)-v1%x%u1)$vectors[,1:d]
    tvprime=t(Vy)%*%(Theta[t,]-y)
    u=runif(1,0,1)
    ly0=lel(matrix(y,ncol=p),lambda,Vy)
    ly=ly0[d+1]
    ut=exp(ly-alpha*er(matrix(y,ncol=p))-(lt-alpha*er(matrix(Theta[t,],ncol=p))))*exp((t(nu)%*%nu-t(tvprime)%*%tvprime)/(2*sigma^2))
    if(u>ut)
    {Theta[t+1,]=Theta[t,]
    }else{
   raflag=solvepro(u1,v1,Vy%*%tvprime,matrix(y,ncol=p))
     if(raflag[D-d+1]==0)
      {Theta[t+1,]=Theta[t,]
      }else{
        Theta[t+1,]=y
        lambda=ly0[1:d]
        lt=ly0[1+d]
        V=Vy
        u0=u1
        v0=v1
        accp=accp+1
      }
    }}
  }
  
  }
  Theta_1=Theta[2000:L,]
  th_1=Theta_1[,1]-Theta_1[,3]
 
 
  
 
 
 
 
 #########Run the RRWM algorithm for manifold-supported Bayesian posterior###########
 accp=0
 theta0=gg1
 Theta=matrix(0,nrow=L+1,ncol=D)
 Theta[1,]=matrix(theta0,ncol=1)
 sigma=1.5/sqrt(n)
 
 U0=svd(matrix(Theta[1,],ncol=p))$u[,1:r]
 V0=svd(matrix(Theta[1,],ncol=p))$v[,1:r]
 u0=U0%*%t(U0)
 v0=V0%*%t(V0)
 V=eigen(diag(1,p) %x% u0  + v0%x% diag(1,m)-v0%x%u0)$vectors[,1:d]
 
 q0=n*er(matrix(Theta[1,],ncol=p))
 
 
 
 
 for(t in 1:L)
 {nu1=mvrnorm(1,rep(0,d),sigma^2*diag(1,d))
 nu=V%*%nu1
 aflag=solvepro(u0,v0,nu,matrix(Theta[t,],nrow=m))
 if (aflag[m*p+1]==0)
 {Theta[t+1,]=Theta[t,]
 }else{
   y=aflag[1:(m*p)]
   if(t(y)%*%y>100){
     Theta[t+1,]=Theta[t,]
   }else{
   U1=svd(matrix(y,ncol=p))$u[,1:r]
   V1=svd(matrix(y,ncol=p))$v[,1:r]
   u1=U1%*%t(U1)
   v1=V1%*%t(V1)
   Vy=eigen(diag(1,p) %x% u1  + v1%x% diag(1,m)-v1%x%u1)$vectors[,1:d]
   tvprime=t(Vy)%*%(Theta[t,]-y)
   u=runif(1,0,1)
   qy=n*er(matrix(y,ncol=p))
   ut=exp(-qy+q0)*exp((t(nu)%*%nu-t(tvprime)%*%tvprime)/(2*sigma^2))
   if(u>ut)
   {Theta[t+1,]=Theta[t,]
   }else{
     raflag=solvepro(u1,v1,Vy%*%tvprime,matrix(y,ncol=p))
     if(raflag[D-d+1]==0)
     {Theta[t+1,]=Theta[t,]
     }else{
       Theta[t+1,]=y
       q0=qy
       V=Vy
       u0=u1
       v0=v1
       accp=accp+1
     }
   }
   }
   }
 
 }
 Theta_2=Theta[2000:L,]
 th_2=Theta_2[,1]-Theta_2[,3]
 
 
 
 #########Run the RWM algorithm for the Euclidean Bayesian posterior###########
 

 accp=0
 theta0=gg
 Theta=matrix(0,nrow=L+1,ncol=D)
 Theta[1,]=matrix(theta0,ncol=1)
 sigma=1.5/sqrt(n)
 
 
 q0=n*er(matrix(Theta[1,],ncol=p))
 
 
 
 
 for(t in 1:L)
 {y=mvrnorm(1,Theta[t,],sigma^2*diag(1,D))
 if(t(y)%*%y>100){
   Theta[t+1,]=Theta[t,]
 }else{
  u=runif(1,0,1)
   qy=n*er(matrix(y,ncol=p))
   ut=exp(-qy+q0)
   if(u>ut)
   {Theta[t+1,]=Theta[t,]
   }else{ Theta[t+1,]=y
       q0=qy
       accp=accp+1
     
   }
 
 }
 }
 Theta_3=Theta[2000:L,]
 th_3=Theta_3[,1]-Theta_3[,3]
 
 
 #compute summary statistics
 
th_list=list(th_1,th_2,th_3)
 
 for(i in 1:3)
 {th=th_list[[i]]
 
 
 seqq=sort(th)
 l1=seqq[length(th)*0.05]
 u1=seqq[length(th)*0.95]
 l2=seqq[length(th)*0.025]
 u2=seqq[length(th)*0.975]
 
 cl90[i]=cl90[i]+(u1-l1)/Total_time
 cl95[i]=cl95[i]+(u2-l2)/Total_time
 if((-1<=u1)&&(-1>=l1))
   covpp90[i]=covpp90[i]+1/Total_time
 if((-1<=u2)&&(-1>=l1))
   covpp95[i]=covpp95[i]+1/Total_time
 
 mcmc_chain <- mcmc(th)
 ESSize[i]=ESSize[i]+effectiveSize(mcmc_chain)/Total_time
 
 MSE[i]=MSE[i]+(mean(th)+1)^2/Total_time
 }
 # 

 
 
 
 
 
}



##### get the plot

data <- data.frame(value = c(th_3, th_2,th_1),group= factor(rep(c("1","2","3"),
                                     c(length(th_3),length(th_2),length(th_2)))))

data$group <- factor(data$group, levels = c("1","2","3"))


density_data <- data %>%
  group_by(group) %>%
  do({
    d <- density(.$value)
    data.frame(x = d$x, y = d$y, group = unique(.$group))
  }) %>%
  ungroup()
# Plot

ggplot(density_data, aes(x = x, y = y, color = group)) +
  geom_line(size = 1.1) +
 
  scale_color_discrete(
    labels = c(
      "1" ="Euclidean Bayesian Posterior",
      "2" = "Manifold Bayesian Posterior",
      "3" = "Bayesian RPETEL Posterior"
    )
  )   +
  labs(title="",
       x = expression(theta[11]-theta[21]), y = "Density"
  ) +
  guides(
    color = guide_legend(title = "Legend"),
    linetype = guide_legend(title = "Legend")
  ) +
 
  theme_minimal() +
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 1.5),
    panel.background = element_rect(fill = "white"),
    plot.background = element_rect(color = "black", fill = "white", size = 1.5),
    panel.grid.major = element_blank(),
    legend.position = c(0.24, 0.88),
    panel.grid.minor = element_blank(),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 15),
    axis.text.x = element_text(size = 15),
    axis.text.y = element_text(size = 15),
    axis.title.y = element_text(size = 15),
    axis.title.x = element_text(size = 15),
    plot.title = element_text(             # Center and enlarge the title
      size = 18,
      hjust = 0.5, # Center the title horizontally
      face = "bold" # Make the title bold
    )
  )






print("toy_multi_response_linear")
print("n")
print(n)
print("SIGMA")
print(rho)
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
print("MSE")
print(MSE)
 



 