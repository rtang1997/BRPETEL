# Figure 3: Bayesian RPETEL and Bayesian PETEL

library(ggplot2)
library(gridExtra)
library(grid)

### Define the loss and its gradients

ell = function(x,theta) {
  drop(x %*% exp(-(theta-0.5)^2)) - sum(exp(-theta^2))
}

er = function(theta) {
  mean(ell(X,theta))
}

risk = function(theta) {
  sum(exp(-(theta-0.5)^2) - exp(-theta^2))
}

gr = function(theta) {
  A = -2*(theta-0.5)*exp(-(theta-0.5)^2)
  B = 2*theta*exp(-theta^2)
  sweep(sweep(X,2,A,"*"),2,B,"+")
}

theta_t = function(t) c(t,a*t+b)

### Compute the exponentially tilted empirical likelihood

inside_hull = function(z) {
  next_point = rbind(X_hull[-1,,drop=FALSE],X_hull[1,,drop=FALSE])
  edge = next_point-X_hull
  difference = sweep(-X_hull,2,z,"+")
  cross = edge[,1]*difference[,2]-edge[,2]*difference[,1]
  tol = 1e-10*sqrt(rowSums(edge^2))
  all(cross>tol) || all(cross< -tol)
}

tilt = function(G) {
  G = as.matrix(G)
  mu = colMeans(G)
  Z = sweep(G,2,mu,"-")
  s = sqrt(colMeans(Z^2))
  if(any(s<1e-14)) stop("The estimating functions are degenerate.")
  Z = sweep(Z,2,s,"/")
  target = -mu/s
  lambda = rep(0,ncol(Z))

  for(iter in 1:40) {
    v = drop(Z %*% lambda)
    v_max = max(v)
    log_mean = v_max+log(mean(exp(v-v_max)))
    p = exp(v-v_max)
    p = p/sum(p)
    mu_p = drop(crossprod(Z,p))
    gradient = mu_p-target
    if(max(abs(gradient))<1e-9) {
      return(min(0,n*(mean(v)-log_mean)))
    }

    Z_p = sweep(Z,2,mu_p,"-")
    H = crossprod(Z_p,Z_p*p)
    direction = tryCatch(drop(solve(H,gradient)),error=function(e) NULL)
    if(is.null(direction) || any(!is.finite(direction))) {
      stop("The ETEL Hessian could not be solved.")
    }
    decrease = sum(gradient*direction)
    objective = log_mean-sum(lambda*target)
    step = 1
    accepted = FALSE

    for(j in 1:20) {
      lambda_new = lambda-step*direction
      v_new = drop(Z %*% lambda_new)
      objective_new = max(v_new)+log(mean(exp(v_new-max(v_new))))-
        sum(lambda_new*target)
      if(objective_new<=objective-1e-4*step*decrease+1e-13) {
        lambda = lambda_new
        accepted = TRUE
        break
      }
      step = step/2
    }
    if(!accepted) stop("The ETEL line search did not converge.")
  }
  stop("The ETEL calculation reached its iteration limit.")
}

lel = function(theta,riemannian=TRUE) {
  G = gr(theta)
  if(riemannian) {
    G = drop(G %*% W)
    if(min(G)>=0 || max(G)<=0) return(-Inf)
  } else {
    A = -2*(theta-0.5)*exp(-(theta-0.5)^2)
    B = 2*theta*exp(-theta^2)
    if(any(abs(A)<1e-12) || !inside_hull(-B/A)) return(-Inf)
  }
  # Return log{L(theta)/(1/n)^n}.
  tilt(G)
}

### Find the population and empirical stationary points

stationary = function(mu) {
  derivative = function(t) {
    theta = theta_t(t)
    A = -2*(theta-0.5)*exp(-(theta-0.5)^2)
    B = 2*theta*exp(-theta^2)
    sum(c(1,a)*(mu*A+B))
  }
  t = seq(-2,2,length.out=2001)
  value = vapply(t,derivative,numeric(1))
  crossing = which(head(value,-1)*tail(value,-1)<0)
  vapply(crossing,function(i) {
    uniroot(derivative,t[c(i,i+1)],tol=1e-12)$root
  },numeric(1))
}

### Simulate observations

set.seed(20261108)
n = 200
a = 0.9
b = 0.2
alpha = log(n)

# Use the first n rows of a fixed Gaussian reference sample.
n_ref = 1000
X_all = matrix(rnorm(2*n_ref), ncol=2)
X = X_all[1:n, , drop=FALSE] + 1
W = c(1,a)/sqrt(1+a^2)
X_hull = X[chull(X), , drop=FALSE]

roots = stationary(c(1,1))
risk_at_roots = vapply(roots,function(t) risk(theta_t(t)),numeric(1))
theta_star = theta_t(roots[which.min(risk_at_roots)])
theta_max = theta_t(roots[which.max(risk_at_roots)])
theta_E = rep(optimize(function(t) exp(-(t-0.5)^2)-exp(-t^2),
                       c(-2,0),tol=1e-12)$minimum,2)

### Evaluate the four posterior densities on the line

trap = function(x,y) sum(diff(x)*(head(y,-1)+tail(y,-1))/2)
t_grid = seq(max(-2,(-2-b)/a),min(2,(2-b)/a),length.out=4001)
Theta = cbind(t_grid,a*t_grid+b)
LogL = matrix(0,nrow(Theta),2)
Risk_n = numeric(nrow(Theta))

for(i in 1:nrow(Theta)) {
  LogL[i,1] = lel(Theta[i,],riemannian=TRUE)
  LogL[i,2] = lel(Theta[i,],riemannian=FALSE)
  Risk_n[i] = er(Theta[i,])
}

normalize = function(log_density) {
  density = exp(log_density-max(log_density))
  density/trap(t_grid,density)
}

Density = cbind(normalize(LogL[,1]-alpha*Risk_n),
                 normalize(LogL[,1]),
                 normalize(LogL[,2]-alpha*Risk_n),
                 normalize(LogL[,2]))
method = c("BRPETEL_log","BRPETEL_zero","BPETEL_log","BPETEL_zero")
Posterior = data.frame(theta1=rep(t_grid,4),density=as.vector(Density),
                       Method=factor(rep(method,each=length(t_grid)),levels=method))
Summary = data.frame(
  Method=c("BRPETEL, alpha=log(n)","BRPETEL, alpha=0",
           "BPETEL, alpha=log(n)","BPETEL, alpha=0"),
  Mode=t_grid[apply(Density,2,which.max)],
  Mean=apply(Density,2,function(y) trap(t_grid,t_grid*y)),
  Pr_theta1_below_0=apply(Density,2,function(y) trap(t_grid,y*(t_grid<0)))
)

cat("n =",n,"; slope =",a,"; intercept =",b,"\n")
cat("Population risk minimizer on M:",theta_star,"\n")
cat("Population local risk maximizer on M:",theta_max,"\n")
print(Summary,row.names=FALSE,digits=6)

### Plot the population risk

if(!interactive()) grDevices::pdf(file=NULL)
surface = expand.grid(theta1=seq(-2,2,length.out=601),
                       theta2=seq(-2,2,length.out=601))
surface$Risk = exp(-(surface$theta1-0.5)^2)+exp(-(surface$theta2-0.5)^2)-
  exp(-surface$theta1^2)-exp(-surface$theta2^2)
legend_points = c("Manifold M","Global Risk Minimizer",
                  "Mode of BRPETEL","Mode of BPETEL")
points = data.frame(theta1=c(theta_E[1],Summary$Mode[c(1,3)]),
                    theta2=c(theta_E[2],a*Summary$Mode[c(1,3)]+b),
                    Point=legend_points[2:4])
line = data.frame(Point=legend_points[1])

p1 = ggplot(surface,aes(theta1,theta2))+
  geom_raster(aes(fill=Risk),interpolate=TRUE)+
  geom_segment(data=line,aes(x=-2,xend=2,y=-2*a+b,yend=2*a+b,color=Point),
               inherit.aes=FALSE,linewidth=1.1,key_glyph="path")+
  geom_point(data=points,aes(color=Point),size=3.5)+
  scale_fill_viridis_c(name="Risk",direction=-1,limits=c(-0.84,0.84),
                       breaks=c(-0.8,-0.4,0,0.4,0.8))+
  scale_color_manual(name="Legend",breaks=legend_points,
                       values=setNames(c("#FF2D00","#1F78B4","#2CA02C","#FF8C00"),
                                       legend_points))+
  coord_equal(xlim=c(-2.2,2.2),ylim=c(-2.2,2.2),expand=FALSE)+
  scale_x_continuous(breaks=-2:2)+scale_y_continuous(breaks=-2:2)+
  labs(x=expression(theta[1]),y=expression(theta[2]))+
  theme_minimal(base_size=14)+
  theme(axis.title=element_text(size=17,color="black"),
        axis.text=element_text(size=13,color="grey30"),
        panel.grid.major=element_line(color="grey91",linewidth=0.5),
        panel.grid.minor=element_line(color="grey94",linewidth=0.35),
        legend.position="right",legend.box="vertical",
        legend.title=element_text(size=16),legend.text=element_text(size=14),
        legend.spacing.y=unit(0.35,"cm"),legend.key.height=unit(0.75,"cm"),
        legend.key.width=unit(0.75,"cm"),plot.margin=margin(5,5,5,5))+
  guides(fill=guide_colorbar(order=1,title.position="top",
                             barheight=unit(4.7,"cm"),barwidth=unit(0.7,"cm")),
          color=guide_legend(order=2,
                             override.aes=list(linetype=c(1,0,0,0),
                                               shape=c(NA,16,16,16))))

### Plot the posterior densities

levels_all = c(method,"Target")
colors = setNames(c("#E41A1C","#0066FF","#29B34A","#000000","grey65"),levels_all)
types = setNames(c("solid","dashed","solid","dashed","solid"),levels_all)
widths = setNames(c(0.95,0.9,1.6,0.65,0.65),levels_all)
target = data.frame(theta1=theta_star[1],Method="Target")
labels = expression(plain(BRPETEL)~alpha==log(n),plain(BRPETEL)~alpha==0,
                     plain(BPETEL)~alpha==log(n),plain(BPETEL)~alpha==0,
                     plain("Risk Minimizer on M"))
curve_key = function(data,params,size) {
  if(data$colour=="grey65") return(nullGrob())
  draw_key_path(data,params,size)
}
target_key = function(data,params,size) {
  if(data$colour!="grey65") return(nullGrob())
  draw_key_vpath(data,params,size)
}
ymax = ceiling(1.9*max(Density)/5)*5

p2 = ggplot(Posterior,aes(theta1,density,color=Method,
                         linetype=Method,linewidth=Method))+
  geom_vline(data=target,aes(xintercept=theta1,color=Method),
              linewidth=0.65,show.legend=TRUE,key_glyph=target_key)+
  geom_line(key_glyph=curve_key)+
  scale_color_manual(name="Legend",breaks=levels_all,values=colors,labels=labels)+
  scale_linetype_manual(values=types,guide="none")+
  scale_linewidth_manual(values=widths,guide="none")+
  scale_x_continuous(breaks=c(-0.5,0,0.5,1))+
  scale_y_continuous(breaks=pretty(c(0,ymax),n=4))+
  coord_cartesian(xlim=c(-0.8,1.1),ylim=c(-0.03*ymax,ymax),expand=FALSE)+
  labs(x=expression(theta[1]),y="Density")+
  theme_classic(base_size=18)+
  theme(axis.title=element_text(size=20,color="black"),
        axis.text=element_text(size=17,color="grey30"),axis.line=element_blank(),
        panel.border=element_rect(color="black",fill=NA,linewidth=1),
        legend.position="inside",legend.position.inside=c(0.16,0.995),
        legend.justification=c(0,1),legend.title=element_text(size=20),
        legend.text=element_text(size=18),legend.background=element_blank(),
        legend.key=element_blank(),legend.key.width=unit(0.75,"cm"),
        legend.key.height=unit(0.65,"cm"),legend.margin=margin(0,0,0,0),
        plot.margin=margin(5,5,5,5))+
  guides(color=guide_legend(override.aes=list(linewidth=unname(widths),
                                             linetype=unname(types))))

figure3 = arrangeGrob(p1,p2,ncol=2,widths=c(7.4,6.2))
if(interactive()) {
  print(p1)
  print(p2)
  grid.newpage()
  grid.draw(figure3)
}

### Optional figure export
# Rscript figure3.R /path/to/output_directory

args = commandArgs(trailingOnly=TRUE)
if(length(args)>0) {
  output_dir = args[1]
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  plots = list(figure3_risk=p1,figure3_density=p2,figure3_combined=figure3)
  size = list(figure3_risk=c(7.4,5.1),figure3_density=c(6.2,5.2),
               figure3_combined=c(13.6,5.2))
  for(name in names(plots)) {
    ggsave(file.path(output_dir,paste0(name,".png")),plots[[name]],
             width=size[[name]][1],height=size[[name]][2],dpi=600,bg="white")
    ggsave(file.path(output_dir,paste0(name,".pdf")),plots[[name]],
             width=size[[name]][1],height=size[[name]][2],
             device=grDevices::pdf,useDingbats=FALSE)
  }
}
if(!interactive()) invisible(grDevices::dev.off())
