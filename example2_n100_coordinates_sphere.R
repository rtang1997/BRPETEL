# Example 2: coordinate marginals and exact posterior draws on spheres.
# Self-contained: run in RStudio or an interactive R session.
# Generates the data, displays two figures, and prints results; no file I/O.
# Required packages: install.packages(c("ggplot2", "gridExtra"))

# 1. Settings ------------------------------------------------------------
library(ggplot2)
library(gridExtra)
# Layout calculations need a graphics device. In a headless session, use
# an in-memory device so R cannot create its default Rplots.pdf.
display_plots <- interactive() || grDevices::dev.cur() > 1L
if (!display_plots) grDevices::pdf(file = NULL)
n <- 200L
radii <- c(1.0, 0.5, 0.2)
kappa_star <- 1
mu_star <- rep(1/sqrt(3), 3)  # True mean direction in Example 2.
seed_data <- 20261104L
seed_posterior <- 20261107L
posterior_draws <- 1000L
A_star <- 1/tanh(kappa_star)-1/kappa_star

# 2. Data and exact posterior --------------------------------------------
unit <- function(x) x/sqrt(sum(x^2))
cross3 <- function(a, b) c(a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3],
                          a[1]*b[2]-a[2]*b[1])
tangent_frame <- function(m) {
  east <- if (sqrt(sum(m[1:2]^2)) > 1e-10) unit(c(-m[2], m[1], 0))
          else unit(cross3(c(1, 0, 0), m))
  cbind(east, cross3(m, east))
}
r_vmf3 <- function(size, m, kappa) {
  m <- unit(m)
  u <- runif(size)
  t <- if (kappa < 1e-8) 2*u-1 else 1+log(u+(1-u)*exp(-2*kappa))/kappa
  t <- pmax(-1, pmin(1, t))
  azimuth <- runif(size, 0, 2*pi)
  radial <- sqrt(pmax(0, 1-t^2))
  W <- tangent_frame(m)
  outer(t, m)+outer(radial*cos(azimuth), W[, 1])+outer(radial*sin(azimuth), W[, 2])
}
set.seed(seed_data)
X <- r_vmf3(n, mu_star, kappa_star)
S <- colSums(X)
m <- unit(S)
W <- tangent_frame(m)
P_star <- diag(3)-tcrossprod(mu_star)
posterior_info <- function(r) {
  list(r = r, m = m, K = r*sqrt(sum(S^2)),
       theta1_center = r*m[1],
       theta1_sd = sqrt(r*(1-mu_star[1]^2)/(n*A_star)),
       tangent_sd = sqrt(r/(n*A_star)*as.numeric(crossprod(W[, 1], P_star %*% W[, 1]))))
}
# Uniform surface prior on S_r^2: U=theta/r | X ~ vMF_3(m, K), K=r||S||.
# The extrinsic posterior mean is theta_hat_p=r*m; e=W[,1].
# This is the ordinary likelihood-based posterior, not the RPETEL posterior.

# 3. Exact marginal densities and population Gaussian approximations -----
# For a unit vector a, q=a^T*m and y=a^T*theta has support [-r,r].
# q=m[1] gives theta_1; q=0 gives e^T*(theta-theta_hat_p).
d_axis <- function(y, info, q) {
  t <- y/info$r
  ans <- numeric(length(t))
  inside <- abs(t) <= 1
  v <- sqrt(pmax(0, (1-q^2)*(1-t[inside]^2)))
  ans[inside] <- info$K/(-expm1(-2*info$K))*exp(info$K*(q*t[inside]+v-1))*
    besselI(info$K*v, nu = 0, expon.scaled = TRUE)/info$r
  ans
}
original_grid <- function(limits, support, length.out = 2001L) {
  tiny <- diff(limits)*1e-8
  x <- sort(unique(c(seq(limits[1], limits[2], length.out = length.out),
                     support[1]-tiny, support[1], support[2], support[2]+tiny)))
  x[x >= limits[1] & x <= limits[2]]
}
curve_data <- function(x, posterior, gaussian) {
  data.frame(x = rep(x, 2), density = c(posterior, gaussian),
             distribution = factor(rep(c("Posterior", "Gaussian approximation"), each = length(x)),
                                   levels = c("Posterior", "Gaussian approximation")))
}

# 4. Plot style and coordinate comparison --------------------------------
draft_theme <- theme_bw(base_size = 16, base_family = "sans") +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.text = element_text(colour = "grey30", size = 12),
        axis.title = element_text(colour = "black", size = 14),
        axis.ticks = element_line(colour = "black"),
        legend.position = "none",
        legend.justification = "center", legend.background = element_blank(),
        legend.key = element_blank(), legend.title = element_text(size = 12),
        legend.text = element_text(size = 10.5),
        legend.key.width = grid::unit(0.65, "cm"), legend.key.height = grid::unit(0.45, "cm"),
        plot.title = element_text(size = 14, hjust = 0.5),
        plot.subtitle = element_text(size = 11, hjust = 0.5), plot.margin = margin(8, 10, 8, 8))
plot_density <- function(dd, title, subtitle, xlabel, xlimits,
                         breaks = waiver(), labels = waiver()) {
  ggplot(dd, aes(x, density, colour = distribution, linetype = distribution)) +
    geom_line(linewidth = 0.85) +
    scale_colour_manual(name = NULL, values = c("Posterior" = "#F8766D",
                                                   "Gaussian approximation" = "#619CFF")) +
    scale_linetype_manual(name = NULL, values = c("Posterior" = "solid",
                                                     "Gaussian approximation" = "dashed")) +
    scale_x_continuous(breaks = breaks, labels = labels) +
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    coord_cartesian(xlim = xlimits, ylim = c(0, max(dd$density)*1.10), expand = FALSE) +
    labs(title = title, subtitle = subtitle, x = xlabel, y = "Density") + draft_theme
}
shared_legend <- function(plot) {
  grob <- ggplotGrob(plot + theme(legend.position = "bottom",
    legend.justification = "center", legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0)))
  grob$grobs[[which(grob$layout$name == "guide-box-bottom")]]
}
coordinate_plots <- vector("list", 6)
density_tables <- list()
for (j in seq_along(radii)) {
  info <- posterior_info(radii[j])
  for (coordinate in c("theta_1", "Tangent coordinate")) {
    is_theta1 <- coordinate == "theta_1"
    panel <- j+if (is_theta1) 0L else 3L
    center <- if (is_theta1) info$theta1_center else 0
    sd_gaussian <- if (is_theta1) info$theta1_sd else info$tangent_sd
    limits <- range(c(c(-1.04, 1.04)*info$r, center+c(-4, 4)*sd_gaussian))
    support <- c(-info$r, info$r)
    x <- original_grid(limits, support)
    q <- if (is_theta1) m[1] else 0
    density <- function(y) d_axis(y, info, q)
    dd <- curve_data(x, density(x), dnorm(x, center, sd_gaussian))
    dd$radius <- info$r
    dd$coordinate <- coordinate
    density_tables[[panel]] <- dd
    coordinate_plots[[panel]] <- plot_density(dd,
      NULL, NULL,
      if (is_theta1) expression(theta[1]) else expression(e^T*(theta-hat(theta)[p])), limits)

  }
}
coordinate_figure <- arrangeGrob(
  grobs = c(list(grid::nullGrob()),
    lapply(radii, function(r) grid::textGrob(sprintf("r = %.1f", r),
                                          gp = grid::gpar(fontsize = 14))),
    list(grid::textGrob("Ambient coordinate", rot = 90, gp = grid::gpar(fontsize = 14))),
    coordinate_plots[1:3],
    list(grid::textGrob("Tangent coordinate", rot = 90, gp = grid::gpar(fontsize = 14))),
    coordinate_plots[4:6]),
  ncol = 4,
  widths = grid::unit.c(grid::unit(0.32, "in"), grid::unit(rep(1, 3), "null")),
  heights = grid::unit.c(grid::unit(0.3, "in"), grid::unit(c(1, 1), "null")),
  top = grid::textGrob(sprintf("Posterior coordinate marginals (n = %d)", n),
                       gp = grid::gpar(fontsize = 16)),
  bottom = shared_legend(coordinate_plots[[1]]))

# 5. Sphere drawing helpers ---------------------------------------------
# Static orthographic sphere view. Only ggplot2 and base R are required.
# Each panel has its own physical scale; the viewing direction is fixed.
sphere_panel <- function(draws, r, mu_star, m) {
  stopifnot(is.matrix(draws), ncol(draws) == 3L, r > 0)
  camera_longitude <- 35*pi/180
  camera_latitude <- 20*pi/180
  camera <- c(cos(camera_latitude)*cos(camera_longitude),
              cos(camera_latitude)*sin(camera_longitude), sin(camera_latitude))
  screen_right <- c(-sin(camera_longitude), cos(camera_longitude), 0)
  screen_up <- c(-sin(camera_latitude)*cos(camera_longitude),
                 -sin(camera_latitude)*sin(camera_longitude), cos(camera_latitude))
  project <- function(points) {
    points <- matrix(points, ncol = 3L)
    data.frame(x = as.vector(points %*% screen_right),
               y = as.vector(points %*% screen_up),
               depth = as.vector(points %*% camera))
  }
  sphere_points <- function(longitude, latitude) {
    cbind(r*cos(latitude)*cos(longitude), r*cos(latitude)*sin(longitude),
          r*sin(latitude))
  }
  segments <- function(points) {
    v <- project(points)
    data.frame(x = head(v$x, -1), y = head(v$y, -1),
               xend = tail(v$x, -1), yend = tail(v$y, -1),
               front = (head(v$depth, -1)+tail(v$depth, -1)) >= 0)
  }

  # A neutral, softly lit disk shows the sphere without obscuring the points.
  pixel <- seq(-1, 1, length.out = 501L)
  sx <- matrix(rep(pixel, each = length(pixel)), nrow = length(pixel))
  sy <- matrix(rep(rev(pixel), times = length(pixel)), nrow = length(pixel))
  rr <- sx^2+sy^2
  depth <- sqrt(pmax(0, 1-rr))
  light <- pmax(0, -0.28*sx+0.36*sy+0.89*depth)
  shade <- pmin(0.99, 0.87+0.11*light)
  background <- matrix(grDevices::rgb(shade, shade, shade,
                                      alpha = as.numeric(rr <= 1)),
                       nrow = length(pixel))
  longitude_lines <- lapply(seq(0, 330, by = 30)*pi/180, function(a) {
    b <- seq(-pi/2, pi/2, length.out = 241L)
    segments(sphere_points(rep(a, length(b)), b))
  })
  latitude_lines <- lapply(seq(-60, 60, by = 30)*pi/180, function(b) {
    a <- seq(-pi, pi, length.out = 361L)
    segments(sphere_points(a, rep(b, length(a))))
  })
  mesh <- do.call(rbind, c(longitude_lines, latitude_lines))
  angle <- seq(0, 2*pi, length.out = 721L)
  outline <- data.frame(x = r*cos(angle), y = r*sin(angle))
  cloud <- project(draws)
  cloud <- cloud[order(cloud$depth), ]
  locations <- project(rbind(r*mu_star, r*m))
  locations$point <- factor(c("Constrained target", "Posterior center"),
                            levels = c("Constrained target", "Posterior center"))

  ggplot2::ggplot() +
    ggplot2::annotation_raster(background, xmin = -r, xmax = r,
                              ymin = -r, ymax = r, interpolate = TRUE) +
    ggplot2::geom_segment(data = mesh[!mesh$front, ],
      ggplot2::aes(x, y, xend = xend, yend = yend),
      colour = "grey65", linewidth = 0.22, linetype = "dashed", alpha = 0.35) +
    ggplot2::geom_point(data = cloud[cloud$depth < 0, ],
      ggplot2::aes(x, y, colour = "Posterior draw"),
      size = 0.95, alpha = 0.12, show.legend = FALSE) +
    ggplot2::geom_segment(data = mesh[mesh$front, ],
      ggplot2::aes(x, y, xend = xend, yend = yend),
      colour = "grey65", linewidth = 0.25, alpha = 0.55) +
    ggplot2::geom_point(data = cloud[cloud$depth >= 0, ],
      ggplot2::aes(x, y, colour = "Posterior draw"), size = 0.95, alpha = 0.55) +
    ggplot2::geom_path(data = outline, ggplot2::aes(x, y),
                      colour = "grey45", linewidth = 0.4) +
    ggplot2::geom_point(data = locations, ggplot2::aes(x, y, shape = point, colour = point),
                       fill = "white", size = 3.1, stroke = 1.05) +
    ggplot2::scale_shape_manual(name = NULL,
      values = c("Constrained target" = 23, "Posterior center" = 4), guide = "none") +
    ggplot2::scale_colour_manual(name = NULL,
      breaks = c("Posterior draw", "Constrained target", "Posterior center"),
      values = c("Posterior draw" = "#F8766D",
                 "Constrained target" = "black", "Posterior center" = "black")) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2, byrow = TRUE,
      override.aes = list(alpha = 1, shape = c(16, 23, 4), size = 2.5))) +
    ggplot2::coord_equal(xlim = c(-1.035, 1.035)*r, ylim = c(-1.035, 1.035)*r,
                         expand = FALSE) +
    ggplot2::labs(title = sprintf("r = %.1f", r), subtitle = NULL) +
    ggplot2::theme_void(base_size = 10, base_family = "sans") +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.85),
      plot.title = ggplot2::element_text(hjust = 0.5, size = 10,
                                        margin = ggplot2::margin(b = 1)),
      legend.position = "none", legend.text = ggplot2::element_text(size = 8),
      legend.key.width = grid::unit(0.35, "cm"),
      legend.key.height = grid::unit(0.25, "cm"),
      legend.spacing.y = grid::unit(0.05, "cm"),
      plot.margin = ggplot2::margin(1, 2, 1, 2))
}

# 6. Untruncated posterior draws and sphere comparison -------------------
set.seed(seed_posterior)
sphere_plots <- list()
draw_tables <- list()
posterior_summary <- list()
for (j in seq_along(radii)) {
  info <- posterior_info(radii[j])
  U <- r_vmf3(posterior_draws, m, info$K)
  draws <- info$r*U
  wrong_hemisphere_probability <- 1/(1+exp(info$K))
  wrong_hemisphere_count <- sum(as.vector(U %*% m) <= 0)
  draw_tables[[j]] <- data.frame(radius = info$r, draw = seq_len(posterior_draws),
    theta1 = draws[, 1], theta2 = draws[, 2], theta3 = draws[, 3])
  posterior_summary[[j]] <- data.frame(n = n, radius = info$r, K = info$K,
    posterior_draws = posterior_draws,
    correct_hemisphere_probability = 1-wrong_hemisphere_probability,
    wrong_hemisphere_probability = wrong_hemisphere_probability,
    wrong_hemisphere_count = wrong_hemisphere_count,
    theta1_gaussian_center = info$theta1_center,
    theta1_gaussian_sd = info$theta1_sd,
    tangent_gaussian_sd = info$tangent_sd,
    theta1_star = info$r*mu_star[1], theta2_star = info$r*mu_star[2], theta3_star = info$r*mu_star[3])
  sphere_plots[[j]] <- sphere_panel(draws, info$r, mu_star, m)
}
sphere_footer <- shared_legend(sphere_plots[[1]])
sphere_figure <- arrangeGrob(grobs = sphere_plots, ncol = 1,
  top = grid::textGrob("Posterior draws on spheres",
                       gp = grid::gpar(fontsize = 10)),
  bottom = sphere_footer)

# 7. Display figures and print results ----------------------------------
# Tables and figures remain in memory for inspection in RStudio.
posterior_summary <- do.call(rbind, posterior_summary)
posterior_samples <- do.call(rbind, draw_tables)
marginal_densities <- do.call(rbind, density_tables)

cat("\nPosterior summary\n")
print(posterior_summary, row.names = FALSE)

# In RStudio, use the Plots pane's Back/Forward buttons to view both figures.
# A headless run prints the results without creating an automatic Rplots.pdf.
if (display_plots) {
  grid::grid.newpage()
  grid::grid.draw(coordinate_figure)
  grid::grid.newpage()
  grid::grid.draw(sphere_figure)
} else {
  invisible(grDevices::dev.off())
  message("Run interactively in RStudio to display coordinate_figure and sphere_figure.")
}
