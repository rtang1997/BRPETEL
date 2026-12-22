.brpetel_sources <- Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile))
.brpetel_file <- if (length(.brpetel_sources)) tail(.brpetel_sources,1)[[1]] else NULL
if (is.null(.brpetel_file)) {
  .brpetel_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(.brpetel_arg)) .brpetel_file <- sub("^--file=", "", .brpetel_arg[1])
}
.brpetel_dir <- if (is.null(.brpetel_file)) getwd() else dirname(normalizePath(.brpetel_file))
source(file.path(.brpetel_dir, "brpetel_numerics.R"))

# Reduced-rank multi-response regression.

library(MASS)
library(pracma)
library(coda)
 
library(ggplot2)
library(dplyr)
library(tidyr)
library(abind)

# Loss function
er<-function(w)
{ return(norm((Y-X%*%w),type="F")^2/(p*n))}


# Retraction by inverse tangent projection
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


solvepro <- function(u,v,nu,theta0) {
  nu <- matrix(nu,ncol=p)
  theta <- project(theta0+nu)
  control <- brpetel_control()
  flag <- 0
  for (iteration in seq_len(control$projection_max_iter)) {
    residual <- tangentp(u,v,theta-theta0)-nu
    if (norm(residual,"F") <= control$projection_tol) { flag <- 1; break }
    gr <- Lgradient(u,v,nu,theta0,theta)
    theta <- project(theta-0.5*tangentp(u,v,gr))
  }
  if (norm(tangentp(u,v,theta-theta0)-nu,"F") <= control$projection_tol) flag <- 1
  c(as.vector(theta),flag)
}

# Riemannian gradient

gr <- function(w,V) {
  R <-  2*(X %*% w - Y)              
  X_rep <- do.call(cbind, replicate(p, X, simplify = FALSE))   
  R_rep <- R[, rep(seq_len(p), each = m), drop = FALSE]         
  G_full <- X_rep * R_rep                                      
  return(G_full%*%V)
}

 
 
# RETEL
lel <- function(w,l0,V) {
  fit <- brpetel_etel(gr(w,V))
  c(fit$lambda, fit$logL)
}

  
covpp90=rep(0,3)
covpp95=rep(0,3)
cl90=rep(0,3)
cl95=rep(0,3)
ESSize=rep(0,3)
 
MSE=rep(0,3)
Total_time=getOption("brpetel.replicates", 1000L)
for(time in 1:Total_time)
{
  n=getOption("brpetel.n", 1000L)
  m=2
  p=2
  r=1
  D=m*p
  d=m*r+p*r-r^2 
  rho=getOption("brpetel.regression_rho", 0.3)
  # rho=0 gives a correctly specified likelihood.
  Sigma=matrix(c(1,rho,rho,1),nrow=2)
  
  X=mvrnorm(n,rep(0,m),diag(1,m))
  
  epsilon=mvrnorm(n,rep(0,p),Sigma)
  
  theta_true=t(matrix(c(1,2,1,2),nrow=p,ncol=m))
  
  
  Y=X%*%theta_true+epsilon
  lm1 <- lm(Y1 ~.-1, data=data.frame(X,Y1=Y[,1]))
  lm2 <- lm(Y2 ~.-1, data=data.frame(X,Y2=Y[,2]))
 
  gg<-cbind(lm1$coefficients,lm2$coefficients)
  gg1<-project(gg)
  
  
  # RPETEL: RRWM
  alpha=2*log(n)
  L=getOption("brpetel.steps", 12000L)
  burnin=getOption("brpetel.burnin", 2000L)
  if (burnin < 0 || L - burnin < 2L) stop("Retain at least two draws after burn-in.")
  keep=seq.int(burnin + 2L, L + 1L)
  accp=0
  theta0=gg1
  Theta=matrix(0,nrow=L+1,ncol=D)
  Theta[1,]=matrix(theta0,ncol=1)
  sigma=1.5/sqrt(n)
  U0=svd(matrix(Theta[1,],ncol=p))$u[,1:r]
  V0=svd(matrix(Theta[1,],ncol=p))$v[,1:r]
  u0=U0%*%t(U0)
  v0=V0%*%t(V0)
  V=eigen(diag(1,p) %x% u0  + v0%x% diag(1,m)-v0%x%u0)$vectors[,1:d] ##VV^T is the projection matrix
 
  lt0=lel(matrix(Theta[1,],ncol=p),rep(0,d),V)
  lambda=lt0[1:d]
  lt=lt0[d+1]
brpetel_check_initial(lt)
  

  # Isotropic covariance sigma^2 I in orthonormal tangent frames: normalizers cancel.
  for(t in 1:L)
  {nu1=mvrnorm(1,rep(0,d),sigma^2*diag(1,d))
  nu=V%*%nu1
  aflag=solvepro(u0,v0,nu,matrix(Theta[t,],nrow=m))
  if (aflag[m*p+1]==0)
  {Theta[t+1,]=Theta[t,]
  }else{
    y=aflag[1:(m*p)]
    if(sum(y^2)>100^2){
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
  ut=(ly-alpha*er(matrix(y,ncol=p))-(lt-alpha*er(matrix(Theta[t,],ncol=p))))+((t(nu)%*%nu-t(tvprime)%*%tvprime)/(2*sigma^2))  # log acceptance ratio
    if(!brpetel_log_accept(ut,u))
    {Theta[t+1,]=Theta[t,]
    }else{
   raflag=solvepro(u1,v1,Vy%*%tvprime,matrix(y,ncol=p))
     if(raflag[D+1]==0 || sqrt(sum((raflag[1:D]-Theta[t,])^2)) > brpetel_control()$projection_tol)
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
  Theta_1=Theta[keep,,drop=FALSE]
  th_1=Theta_1[,1]-Theta_1[,3]
 
 
  
 
 
 
 
 # Manifold Bayes: RRWM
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
   if(sum(y^2)>100^2){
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
  ut=(-qy+q0)+((t(nu)%*%nu-t(tvprime)%*%tvprime)/(2*sigma^2))  # log acceptance ratio
   if(!brpetel_log_accept(ut,u))
   {Theta[t+1,]=Theta[t,]
   }else{
     raflag=solvepro(u1,v1,Vy%*%tvprime,matrix(y,ncol=p))
     if(raflag[D+1]==0 || sqrt(sum((raflag[1:D]-Theta[t,])^2)) > brpetel_control()$projection_tol)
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
 Theta_2=Theta[keep,,drop=FALSE]
 th_2=Theta_2[,1]-Theta_2[,3]
 
 
 
 # Euclidean Bayes: RWM
 

 accp=0
 theta0=gg
 Theta=matrix(0,nrow=L+1,ncol=D)
 Theta[1,]=matrix(theta0,ncol=1)
 sigma=1.5/sqrt(n)
 
 
 q0=n*er(matrix(Theta[1,],ncol=p))
 
 
 
 
 for(t in 1:L)
 {y=mvrnorm(1,Theta[t,],sigma^2*diag(1,D))
 if(sum(y^2)>100^2){
   Theta[t+1,]=Theta[t,]
 }else{
  u=runif(1,0,1)
   qy=n*er(matrix(y,ncol=p))
  ut=-qy+q0  # log acceptance ratio
   if(!brpetel_log_accept(ut,u))
   {Theta[t+1,]=Theta[t,]
   }else{ Theta[t+1,]=y
       q0=qy
       accp=accp+1
     
   }
 
 }
 }
 Theta_3=Theta[keep,,drop=FALSE]
 th_3=Theta_3[,1]-Theta_3[,3]
 
 
 # Posterior summaries
 
th_list=list(th_1,th_2,th_3)
 
 for(i in 1:3)
 {th=th_list[[i]]
 
 
 limits=quantile(th, c(0.05,0.95,0.025,0.975), type=1, names=FALSE)
 l1=limits[1]
 u1=limits[2]
 l2=limits[3]
 u2=limits[4]
 
 cl90[i]=cl90[i]+(u1-l1)/Total_time
 cl95[i]=cl95[i]+(u2-l2)/Total_time
 if((-1<=u1)&&(-1>=l1))
   covpp90[i]=covpp90[i]+1/Total_time
 if((-1<=u2)&&(-1>=l2))
   covpp95[i]=covpp95[i]+1/Total_time
 
 mcmc_chain <- mcmc(th)
 ESSize[i]=ESSize[i]+effectiveSize(mcmc_chain)/Total_time
 
 MSE[i]=MSE[i]+(mean(th)+1)^2/Total_time
 }

 
 
 
 
 
}



# Posterior density plot

# Use 5,000 retained draws for the plot.
plot_draws <- min(getOption("brpetel.plot_draws", 5000L), length(th_1))
stopifnot(plot_draws >= 2)
plot_ids <- seq_len(plot_draws)
data <- data.frame(value = c(th_3[plot_ids], th_2[plot_ids], th_1[plot_ids]),
                   group=factor(rep(c("1","2","3"), each=plot_draws)))

data$group <- factor(data$group, levels = c("1","2","3"))


density_data <- data %>%
  group_by(group) %>%
  do({
    d <- density(.$value)
    data.frame(x = d$x, y = d$y, group = unique(.$group))
  }) %>%
  ungroup()

density_plot <- ggplot(density_data, aes(x = x, y = y, color = group)) +
  geom_line(size = 1.1) +
 
  scale_color_discrete(
    labels = c(
      "1" ="Euclidean Bayesian Posterior",
      "2" = "Manifold Bayesian Posterior",
      "3" = "Bayesian RPETEL Posterior"
    )
  )   +
  labs(title="",
       x = expression(theta[11]-theta[12]), y = "Density"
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
    plot.title = element_text(
      size = 18,
      hjust = 0.5,
      face = "bold"
    )
  )






if (interactive()) print(density_plot)

# Summaries ordered as Euclidean Bayes, manifold Bayes, and RPETEL.
Summary <- data.frame(
  Method=c("Euclidean Bayes", "Manifold Bayes", "RPETEL"),
  Coverage95=100*covpp95[c(3,2,1)],
  Mean_length95=cl95[c(3,2,1)],
  MSE=MSE[c(3,2,1)],
  Mean_ESS=ESSize[c(3,2,1)])
cat("n =",n,"; error correlation =",rho,"; replications =",Total_time,"\n")
print(Summary, row.names=FALSE, digits=6)
cat("Coverage is a percentage; lengths and MSE are on their original scales.\n")
cat("For the manuscript table, multiply length by 10 and MSE by 1000.\n")
cat("ESS is averaged across chains of",L-burnin,"retained draws.\n")
