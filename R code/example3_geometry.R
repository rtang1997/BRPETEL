# Reduced-rank regression with deteriorating geometry.
# Run section 1 before coverage (section 2) or graphs (section 3).
# For selected lines, use the folder containing brpetel_numerics.R as the working directory.

# 1. Common functions and numerical routines

.brpetel_sources <- Filter(Negate(is.null), lapply(sys.frames(), function(f) f$ofile))
.brpetel_file <- if (length(.brpetel_sources)) tail(.brpetel_sources,1)[[1]] else NULL
if (is.null(.brpetel_file)) {
  .brpetel_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
  if (length(.brpetel_arg)) .brpetel_file <- sub("^--file=", "", .brpetel_arg[1])
}
.brpetel_dir <- if (is.null(.brpetel_file)) getwd() else dirname(normalizePath(.brpetel_file))
source(file.path(.brpetel_dir, "brpetel_numerics.R"))

FIXED_PRIOR_SD <- 100
alpha_c <- 0.2 # alpha_n = alpha_c*s^(-2)*log(n).

# Loss, tangent space, and retraction

# Half-squared loss, omitting the term independent of the parameter.
er <- function(w, XX, XY) {
  sum(w*(XX%*%w))/2-sum(w*XY)
}

project <- function(w) {
  z <- svd(w)
  z$u[,1:2,drop=FALSE]%*%diag(z$d[1:2],2)%*%t(z$v[,1:2,drop=FALSE])
}

# Exact reduced-rank least-squares estimate for the random design.
reduced_ls <- function(X,Y) {
  C <- chol(crossprod(X))
  solve(C,project(solve(t(C),crossprod(X,Y))))
}

tangent_frame <- function(w) {
  z <- svd(w)
  V <- kronecker(z$v,z$u)[,1:8,drop=FALSE]
  list(U=z$u,V=z$v,d=z$d,basis=V)
}

# In singular-vector coordinates, the bottom-right entry is the normal direction.
# The Schur complement gives the inverse tangent-projection retraction exactly.
solvepro <- function(frame,nu) {
  C <- crossprod(frame$U,nu)%*%frame$V
  C[3,3] <- 0
  A <- diag(frame$d[1:2],2)+C[1:2,1:2]
  if (!all(is.finite(A)) || rcond(A)<1e-12) return(NULL)
  z <- tryCatch(solve(A,C[1:2,3]),error=function(e) NULL)
  if (is.null(z)) return(NULL)
  C[3,3] <- sum(C[3,1:2]*z)
  C[1:2,1:2] <- A
  y <- frame$U%*%C%*%t(frame$V)
  if (all(is.finite(y))) y else NULL
}

# Riemannian-gradient moments in an orthonormal tangent frame.
gr <- function(w,frame,X,Y) {
  Xu <- X%*%frame$U
  residual <- (X%*%w-Y)%*%frame$V
  Xu[,rep(1:3,3),drop=FALSE][,1:8,drop=FALSE]*
    residual[,rep(1:3,each=3),drop=FALSE][,1:8,drop=FALSE]
}

lel <- function(w,frame,X,Y,control) {
  brpetel_etel(gr(w,frame,X,Y),control)$logL
}

# RRWM for the three posteriors

# Density of the fixed-coordinate prior relative to manifold volume.
# The prior is defined after rotating w to the coordinates of theta_s^*.
fixed_log_prior <- function(w,frame,eta) {
  b <- sqrt(1-eta^2)
  second_column <- eta*w[,2]-b*w[,3]
  upper_left_det <- w[1,1]*second_column[2]-w[2,1]*second_column[1]
  theta33 <- b*w[3,2]+eta*w[3,3]
  log_jacobian <- log(abs(upper_left_det))-sum(log(frame$d[1:2]))
  log_jacobian-(sum(w^2)-theta33^2)/(2*FIXED_PRIOR_SD^2)
}

rrwm <- function(X,Y,theta0,L,burnin,alpha,robust,control,fixed_eta=NULL) {
  if (burnin<0 || L-burnin<20) stop("Require at least 20 retained transitions.")
  n <- nrow(X)
  XX <- crossprod(X)/n
  XY <- crossprod(X,Y)/n
  sigma <- 2.38/sqrt(8*n)
  theta <- theta0
  frame <- tangent_frame(theta)
  if (sum(theta^2)>=25 || frame$d[2]<=1e-12 || frame$d[3]>1e-8*frame$d[1])
    stop("The initial state is outside the rank-two prior support.")
  target <- function(w,f) {
    if (robust) return(lel(w,f,X,Y,control)-alpha*er(w,XX,XY))
    value <- -n*er(w,XX,XY)
    if (!is.null(fixed_eta)) value <- value+fixed_log_prior(w,f,fixed_eta)
    value
  }
  lt <- target(theta,frame)
  brpetel_check_initial(lt)
  Theta <- matrix(0,nrow=L-burnin,ncol=9)

  for (iteration in seq_len(L)) {
    nu <- matrix(frame$basis%*%rnorm(8,sd=sigma),3,3)
    y <- solvepro(frame,nu)
    if (!is.null(y) && sum(y^2)<25) {
      fy <- tangent_frame(y)
      vprime <- matrix(fy$basis%*%crossprod(fy$basis,as.vector(theta-y)),3,3)
      recovered <- solvepro(fy,vprime)
      if (!is.null(recovered) &&
          norm(recovered-theta,"F")<=1e-8*(1+norm(theta,"F"))) {
        ly <- target(y,fy)
        # Only infeasible moments yield -Inf; numerical failures stop.
        # The tangent proposal is isotropic, so its Gaussian normalizer is
        # constant. Forward/reverse tangent-projection Jacobians also cancel.
        log_ratio <- ly-lt+(sum(nu^2)-sum(vprime^2))/(2*sigma^2)
        if (brpetel_log_accept(log_ratio)) {
          theta <- y
          frame <- fy
          lt <- ly
        }
      }
    }
    # Exclude the initial state and the first burnin transitions.
    if (iteration>burnin) Theta[iteration-burnin,] <- as.vector(theta)
  }
  Theta
}

# Marginal summaries

rotate_draws <- function(Theta,eta) {
  b <- sqrt(1-eta^2)
  rotated <- Theta
  rotated[,4:6] <- eta*Theta[,4:6]-b*Theta[,7:9]
  rotated[,7:9] <- b*Theta[,4:6]+eta*Theta[,7:9]
  rotated
}

# Estimate ESS from initial-positive, monotone autocorrelation pairs.
autocorrelation_ess <- function(x) {
  if (length(x)<2 || any(!is.finite(x)))
    stop("ESS requires at least two finite scalar draws.")
  if (all(x==x[1])) return(0)
  n <- length(x)
  transformed <- fft(c(x-mean(x),numeric(n)))
  autocov <- Re(fft(transformed*Conj(transformed),inverse=TRUE))/(2*n)
  if (autocov[1]<=0) return(0)
  autocorrelation <- autocov[seq_len(n)]/autocov[1]
  last <- 2*floor(n/2)
  pairs <- autocorrelation[seq(1,last,by=2)]+autocorrelation[seq(2,last,by=2)]
  nonpositive <- which(pairs<=0)
  if (length(nonpositive)) pairs <- pairs[seq_len(nonpositive[1]-1)]
  tau <- max(1,-1+2*sum(cummin(pairs)))
  n/tau
}

posterior_summary <- function(Theta,truth,method) {
  CI <- quantile(Theta[,5],c(.025,.975),type=1,names=FALSE)
  data.frame(method=method,
    CI_coverage=as.integer(CI[1]<=truth[2,2] && truth[2,2]<=CI[2]),
    CI_length=diff(CI),
    ESS_theta22=autocorrelation_ess(Theta[,5]))
}

paired_data <- function(n,replicate,seed) {
  cell <- if(n==500) 1 else if(n==2000) 2 else n
  set.seed((seed+1000000*cell+replicate)%%2147483647)
  list(X=matrix(rnorm(n*3),n,3),epsilon=matrix(rnorm(n*3),n,3))
}


# 2. Coverage simulation

RUN_COVERAGE=TRUE
Total_time=1000
n_values=c(500,2000)
L=20000
burnin=2000
eta=0.1
seed=123
control=brpetel_control()

if (RUN_COVERAGE) {
  stopifnot(Total_time>=1,Total_time==as.integer(Total_time),
            all(n_values>=20),all(n_values==as.integer(n_values)),
            !anyDuplicated(n_values),L==as.integer(L),
            burnin>=0,burnin==as.integer(burnin),L-burnin>=20,
            eta>0,eta<1)
  if (!requireNamespace("lpSolve",quietly=TRUE)) stop("Install the package lpSolve first.")

  Q=diag(3)
  Q[2:3,2:3]=matrix(c(eta,sqrt(1-eta^2),-sqrt(1-eta^2),eta),2,2)
  Replications=list()
  index=0

  for (n in n_values)
  {
    cell=if(n==500) 1 else if(n==2000) 2 else n
    for (time in seq_len(Total_time))
    {
      data=paired_data(n,time,seed)
      X=data$X
      epsilon=data$epsilon
      chain_seed=(seed+10000000*cell+200000+time)%%2147483647

      for (geometry in 1:2)
      {
        # The same X and epsilon are used for both geometry settings.
        s=if(geometry==1) 1 else n^(-1/4)
        theta_base=diag(c(1,s,0))
        theta_true=theta_base%*%t(Q)
        Y=X%*%theta_base+epsilon
        theta0=reduced_ls(X,Y)
        alpha=alpha_c*s^(-2)*log(n)
        cat("n =",n,"; replicate =",time,"; s =",signif(s,5),"\n")

        set.seed(chain_seed)
        Bayes=rotate_draws(rrwm(X,Y,theta0,L,burnin,alpha,FALSE,control),eta)
        set.seed((chain_seed+1000000000)%%2147483647)
        RPETEL=rotate_draws(rrwm(X,Y,theta0,L,burnin,alpha,TRUE,control),eta)
        set.seed((chain_seed+2000000000)%%2147483647)
        Fixed=rotate_draws(rrwm(X,Y,theta0,L,burnin,alpha,FALSE,control,fixed_eta=eta),eta)

        fits=list(
          posterior_summary(RPETEL,theta_true,"Volume-prior RPETEL"),
          posterior_summary(Bayes,theta_true,"Volume-prior Bayes"),
          posterior_summary(Fixed,theta_true,"Fixed-chart Bayes"))
        for (fit in fits)
        {
          index=index+1
          Replications[[index]]=cbind(data.frame(n=n,s=s,
            geometry=geometry,replicate=time),fit)
        }
      }
    }
  }

  Replications=do.call(rbind,Replications)
  groups=unique(Replications[,c("n","s","geometry","method")])
  Summary=do.call(rbind,lapply(seq_len(nrow(groups)),function(j) {
    g=groups[j,]
    z=Replications[Replications$n==g$n & Replications$geometry==g$geometry &
                     Replications$method==g$method,]
    cbind(g,data.frame(replications=nrow(z),
      CI_coverage=100*mean(z$CI_coverage),
      CI_length=mean(z$CI_length),
      ESS_theta22_median=median(z$ESS_theta22)))
  }))
  rownames(Summary)=NULL

  cat("95% interval coverage, mean length, and median ESS for theta_22\n")
  print(Summary[,c("n","geometry","s","method","replications","CI_coverage",
                   "CI_length","ESS_theta22_median")],digits=4,row.names=FALSE)
  cat("Coverage is a percentage; length is on the original theta_22 scale.\n")
  cat("ESS uses",L-burnin,"post-burn-in draws per chain, without thinning.\n")
  cat("Monte Carlo SE at 95% coverage:",round(100*sqrt(.95*.05/Total_time),2),
      "percentage points (replication uncertainty only).\n")
}


# 3. Drawing graphs

RUN_GRAPH=FALSE
n=2000
L=20000
burnin=2000
eta=0.1
seed=27112026
control=brpetel_control()

if (RUN_GRAPH) {
  stopifnot(n>=20,n==as.integer(n),L==as.integer(L),
            burnin>=0,burnin==as.integer(burnin),L-burnin>=20,
            eta>0,eta<1)
  if (!requireNamespace("lpSolve",quietly=TRUE)) stop("Install the package lpSolve first.")
  cell=if(n==500) 1 else if(n==2000) 2 else n
  data=paired_data(n,1,seed)
  X=data$X
  epsilon=data$epsilon
  chain_seed=(seed+10000000*cell+200000+1)%%2147483647
  Q=diag(3)
  Q[2:3,2:3]=matrix(c(eta,sqrt(1-eta^2),-sqrt(1-eta^2),eta),2,2)
  Figure=list()

  for (geometry in 1:2)
  {
    s=if(geometry==1) 1 else n^(-1/4)
    theta_base=diag(c(1,s,0))
    theta_true=theta_base%*%t(Q)
    Y=X%*%theta_base+epsilon
    theta0=reduced_ls(X,Y)
    alpha=alpha_c*s^(-2)*log(n)
    cat("Graph: n =",n,"; s =",signif(s,5),"\n")

    set.seed(chain_seed)
    Bayes=rotate_draws(rrwm(X,Y,theta0,L,burnin,alpha,FALSE,control),eta)
    set.seed((chain_seed+1000000000)%%2147483647)
    RPETEL=rotate_draws(rrwm(X,Y,theta0,L,burnin,alpha,TRUE,control),eta)
    set.seed((chain_seed+2000000000)%%2147483647)
    Fixed=rotate_draws(rrwm(X,Y,theta0,L,burnin,alpha,FALSE,control,fixed_eta=eta),eta)
    Figure[[geometry]]=list(n=n,s=s,truth=theta_true,
      scalar=list(Bayes=Bayes[,5],RPETEL=RPETEL[,5],Fixed=Fixed[,5]))
  }

  screen_devices=c("RStudioGD","quartz","X11","X11cairo","windows")
  if (interactive() && dev.cur()==1L)
  {
    device=getOption("device")
    rstudio_device=identical(device,"RStudioGD") ||
      (is.function(device) && any(grepl("rs_createGD|RStudioGD",deparse(body(device)))))
    if (rstudio_device) {
      dev.new()
    } else if (.Platform$OS.type=="windows") {
      windows()
    } else if (capabilities("aqua")) {
      quartz()
    } else if (capabilities("X11") && nzchar(Sys.getenv("DISPLAY"))) {
      X11()
    }
  }
  if (interactive() && names(dev.cur())%in%screen_devices)
  {
    oldpar <- par(no.readonly=TRUE)
    layout(matrix(c(1,2,3,3),2,2,byrow=TRUE),heights=c(1,.16))
    par(mar=c(4.3,4.4,2.1,.8),mgp=c(2.6,.7,0),las=1,cex=.9)
    densities <- lapply(Figure,function(case) {
      lapply(c("Bayes","RPETEL","Fixed"),function(method) {
        density(case$scalar[[method]],bw=.18/sqrt(case$n),
                from=case$truth[2,2]-4/sqrt(case$n),
                to=case$truth[2,2]+4/sqrt(case$n),n=1024)
      })
    })
    ymax <- max(vapply(densities,function(ds) max(vapply(ds,function(z) max(z$y),numeric(1))),numeric(1)))
    colors <- c("#777777","#0072B2","#D55E00")
    for (j in 1:2) {
      title <- if (j==1) expression("(a) "*s==1~"(regular geometry)") else
        expression("(b) "*s==n^{-1/4}~"(deteriorating geometry)")
      plot(NA,xlim=range(densities[[j]][[1]]$x),ylim=c(0,1.1*ymax),
           xaxs="i",yaxs="i",main=title,xlab=expression(theta[22]),ylab="Posterior density")
      abline(v=Figure[[j]]$truth[2,2],lty=3,col="gray40")
      for (k in 1:3) lines(densities[[j]][[k]],col=colors[k],lty=c(2,1,5)[k],lwd=2)
    }
    par(mar=c(0,0,0,0));plot.new()
    legend("center",c("Volume-prior Bayes","Volume-prior RPETEL","Fixed-chart Bayes"),
           col=colors,lty=c(2,1,5),lwd=2,ncol=3,bty="n",cex=.9)
    layout(1)
    par(oldpar)
  } else {
    cat("Graph display requires an interactive R/RStudio session with a screen device; no file was written.\n")
  }
}
