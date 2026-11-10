Bayesian RPETEL: R implementation

FILES
multi_level_quan.R                 Multiple quantiles with common slopes
Spectral_projector.R               Spectral projectors of covariance matrices
DTI.R                             Diffusion-tensor mean inference
DTI.Rdata                         Diffusion-tensor data
toy_multi_response_linear.R       Reduced-rank multivariate regression
example2_n100_coordinates_sphere.R Example 2 figures (n=200)
brpetel_numerics.R                 RETEL optimization and numerical utilities
figure3.R                          RPETEL versus PETEL illustration

RUNNING
Keep these files in the same directory. Run an experiment with source(),
for example source("multi_level_quan.R"), or Rscript multi_level_quan.R.
Install the packages listed at the top of the chosen script and lpSolve.
The Example 2 script displays its figures in an interactive R session.

NUMERICAL CONTROLS
The default RETEL limits are 20 Newton updates, 12 line-search trials per
update, and a one-second feasibility-optimization timeout. The normalized
moment tolerance is 1e-8. Projection solves allow 30 updates with default
tolerance 1e-6. The spectral-projector retraction uses at most 1e-10 for
its constraint residual. Infeasible proposals have zero likelihood. Numerical failures produce
an error instead of an unconverged likelihood value.

Set options before sourcing a script to change these values:
  options(brpetel.etel_max_iter=20L,
          brpetel.max_backtrack=12L,
          brpetel.etel_tol=1e-8,
          brpetel.feasibility_tol=1e-9,
          brpetel.lp_timeout=1L,
          brpetel.projection_max_iter=30L,
          brpetel.projection_tol=1e-6)

Experiment controls are available through brpetel.replicates, brpetel.n,
brpetel.steps, and brpetel.burnin. The quantile population approximation
uses brpetel.population_n. DTI barycenter calculations use
brpetel.barycenter_draws and brpetel.barycenter_max_iter. Each script uses
its specified default when an option is unset. Set burnin smaller than steps.

EXPERIMENT SETTINGS
For the manuscript simulations, set brpetel.replicates=1000L explicitly.
For quantile and spectral-projector inference, run separately with
brpetel.n=500L and brpetel.n=1000L. For multiple quantiles, set
brpetel.quantile_epsilon to 0 or 0.1 for the two cases. The Laplace
errors have standard deviation 1 (scale 1/sqrt(2)). The proposal for
the common-slope methods has covariance I_4/n in the four free
coefficients, with the slope increment copied across all three slopes.
The script stores 15000 states by default, including the initial state,
and discards the first 1999 states.

For reduced-rank regression, set brpetel.regression_rho to 0 or 0.3.
The default runs 7000 transitions and retains 5000 draws after 2000
burn-in transitions. Results and ESS refer to theta[1,1]-theta[1,2].

For diffusion tensors, set brpetel.dti_type to "extrinsic" or "intrinsic"
to select the arithmetic mean or the Bures-Wasserstein barycenter.
The Gibbs spectral-projector comparator uses the fixed learning rate
0.95. The script does not perform its bootstrap calibration.
