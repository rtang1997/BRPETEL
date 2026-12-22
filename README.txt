Bayesian RPETEL: R and GPU/CPU Python implementations
===================================================

This package implements the numerical experiments in "Robust and Intrinsic
Bayesian Inference on Riemannian Submanifolds" in R and Python.
It includes reduced-rank regression, deteriorating rank-two
geometry, multiple quantiles with common slopes, spectral projectors,
and diffusion-tensor means. The example3_geometry scripts implement
Example 2, the deteriorating-geometry experiment. The manuscript's
Example 3 is the theoretical sphere/von Mises--Fisher example.

FILES
-----
The two implementation folders contain corresponding experiments:

R code/                             Gpu-accelerated python code/
toy_multi_response_linear.R         toy_multi_response_linear_gpu.py
example3_geometry.R                 example3_geometry_gpu.py
multi_level_quan.R                   multi_level_quan_gpu.py
Spectral_projector.R                Spectral_projector_gpu.py
DTI.R                               DTI_gpu.py

R code/brpetel_numerics.R supplies the shared RETEL solver.
R code/figure3.R produces the population-risk and marginal-posterior plots
comparing BRPETEL and BPETEL under the constraint theta_2 = 0.9 theta_1 + 0.2.
DTI.Rdata is included in both folders and contains the selected tensor
sample Xtotal. 
 

REQUIREMENTS AND RUNNING
------------------------
R: install the packages used by the selected experiment:
  Regression: MASS, pracma, coda, ggplot2, dplyr, tidyr, abind, lpSolve.
  Geometry: lpSolve.
  Quantiles: MASS, coda, jmuOutlier, quantreg, lpSolve.
  Spectral projector: MASS, pracma, LaplacesDemon, lpSolve.
  DTI: CholWishart, pracma, MASS, movMF, expm, LaplacesDemon, lpSolve.
  RPETEL/PETEL illustration: ggplot2 (3.5 or later), gridExtra; grid is
  included with R.
Keep brpetel_numerics.R beside the R experiment scripts. For example, from
this package directory:

  Rscript "R code/Spectral_projector.R"

When sourcing a file by its path, it locates the helper and DTI data beside
it. When running selected lines in an editor, set the working directory to
R code first. Use a fresh R session for each experiment or reset options
before changing experiments, since brpetel.* options persist.

Python: numpy, scipy, torch; matplotlib is needed for figures. DTI also
needs either pyreadr or Rscript on PATH to read DTI.Rdata. For example:

  python "Gpu-accelerated python code/Spectral_projector_gpu.py"

Each Python script has three cells: common functions, coverage simulation,
and graph generation. Run the common-functions cell first. To draw only
figures, set RUN_COVERAGE=False and RUN_GRAPH=True in the two settings
blocks. The default is coverage only. DEVICE="auto" selects CUDA when
available and CPU otherwise; calculations use float64. BATCH_SIZE controls
the number of replications processed together. Smaller batches reduce
memory use. CPU fallback LP/RETEL solves are still used when needed.

The geometry R script uses the same three-section layout and RUN_COVERAGE /
RUN_GRAPH switches. Its figures require an interactive R/RStudio session.
Other R experiments run their simulation when sourced. Results are printed
and retained in R/Python objects; the simulation scripts do not save result
files automatically. figure3.R can explicitly export figures:

  Rscript "R code/figure3.R" path/to/figure_output

Sourcing that script without an output argument does not export files.

EXPERIMENT SETTINGS AND OUTPUT UNITS
-----------------------------------
Full-study defaults use 1,000 replications per configuration. All reported
coverage values are percentages for nominal 95% equal-tailed intervals.
Mean length is the average of upper endpoint minus lower endpoint over
replications; any display scaling is stated below.

1. Reduced-rank regression (Example 1)
   n=1000, error correlation rho=0 or 0.3, alpha_n=2*log(n).
   R selects rho with options(brpetel.regression_rho=0) or 0.3;
   Python runs both values in rho_values.
   The scalar summary is theta[1,1]-theta[1,2].
   Output: coverage, mean interval length, MSE of the posterior mean,
   and average chain ESS for Euclidean Bayes, manifold Bayes and RPETEL.
   Length and MSE are printed without scaling. To obtain the numeric
   entries in the manuscript table, multiply length by 10 and MSE by 1000.
   Table runs: 12,000 transitions, 2,000 burn-in, 10,000 retained draws.
   Density panels use 5,000 retained draws. The R plot uses the first 5,000
   retained draws from its last replication; Python has a separate graph run.

2. Deteriorating rank-two geometry (Example 2)
   n=500 and 2000; s=1 and s=n^(-1/4), paired covariates and errors.
   alpha_n=0.2*s^(-2)*log(n), uniform volume prior on ||theta||_F<5,
   or a Gaussian prior with SD 100 on the eight fixed coordinates,
   conditioned on the same bound. The fixed-chart posterior is sampled
   directly. Output: theta_22 coverage, unscaled mean length, median ESS.
   Runs: 20,000 transitions, 2,000 burn-in, 18,000 retained draws.
   The figure has two marginal-density panels.
   Edit this script's section settings directly; brpetel.steps/n/replicates
   options do not control the geometry R script.

3. Multiple quantiles with common slopes
   n=500 and 1000; epsilon=0 and 0.1; levels=(0.2,0.4,0.7).
   alpha_n=2*log(n). R selects one setting using brpetel.n and
   brpetel.quantile_epsilon; Python runs n_values and fac_values.
   Laplace errors have SD 1, equivalently scale 1/sqrt(2).
   The manifold-supported methods use proposal covariance I_4/n for the
   four free coefficients (u1,u2,u3,shared slope). The shared-slope increment
   is copied to all three slopes. The Euclidean method uses covariance
   I_6/n for its six coefficients.
   Output: MSE relative to the unconstrained population coefficients and
   ESS averaged across the six coordinates and then across replications.
   Both raw MSE and MSE multiplied by 100 are reported. The latter gives
   the numeric MSE entries in the manuscript table.
   Marginal coverage and unscaled lengths for u1,u2,u3,beta1 are reported
   for the two manifold-supported methods, relative to the constrained
   population risk minimizer. For epsilon=0 the target is analytic; for
   epsilon=0.1 its approximation uses 500,000 simulated observations.
   Both scripts retain 15,000 draws: 17,000 stored states including the
   initial state, with the first 2,000 states discarded (16,999 transitions).
   Here brpetel.steps / KK counts stored states, not transitions.

4. Spectral projectors
   n=500 and 1000, alpha_n=2*log(n). Methods: RPETEL, Gibbs, MVN-IW.
   Output: 95% coverage and mean length multiplied by 100 for P11,P22,P33,
   corresponding to theta_1,theta_5,theta_9 under columnwise vectorization.
   Per-replication lengths are unscaled in Replications. Interval endpoints
   use one-based sorted rank floor(N*p), for retained sample size N and
   tail probability p. Use at least 40 draws for the 2.5% endpoint.
   RPETEL/Gibbs: 10,000 transitions, 2,000 burn-in, 8,000 retained draws.
   MVN-IW: 10,000 independent inverse-Wishart draws, without burn-in.
   The Gibbs learning rate is fixed at 0.95, as in the main-text experiment.
   These scripts do not repeat the bootstrap calibration used to select it.
   R accepts options(brpetel.n=c(500L,1000L)) or a single sample size.

5. Diffusion-tensor means
   n=1000 observations sampled with replacement from Xtotal in DTI.Rdata;
   alpha_n=2*log(n). Methods: RPETEL and Wishart Modeling.
   Run both targets: brpetel.dti_type="extrinsic" or "intrinsic" in R;
   TYPE="extrinsic" or "intrinsic" in Python. Intrinsic means the
   Bures--Wasserstein barycenter here.
   Coverage targets are computed from the full tensor sample.
   Output: 95% coverage and unscaled mean length for FA, trace and the
   maximum eigenvalue. Raw per-replication summaries are also retained.
   Pilot: 2,000 transitions, 500 discarded; RPETEL: 10,000 transitions,
   1,000 discarded; Wishart: 600 updates, 300 discarded.
   Each Wishart BW transformation uses 3,000 simulated tensors by default.
   Data units are those of DTI.Rdata; no additional rescaling is done.

POSTERIOR SAMPLE INDICES
------------------------
The spectral RRWM and DTI RPETEL samplers keep states with transition
indices burnin,...,steps-1; the last transition is evaluated but its state
is excluded. This yields steps-burnin retained states in R and Python.
Regression, geometry, and quantile sample counts are described above.

QUICK CHECKS AND R OPTIONS
-------------------------
The defaults above are full experiments. A small spectral smoke run from
this package directory is:

  Rscript -e 'options(brpetel.replicates=2L, brpetel.n=100L, brpetel.steps=100L, brpetel.burnin=20L); source("R code/Spectral_projector.R")'

Regression, quantile, spectral and DTI R scripts accept brpetel.replicates,
brpetel.n, brpetel.steps and brpetel.burnin. Keep burn-in below the relevant
chain length. Quantiles also use brpetel.population_n and
brpetel.quantile_epsilon; regression uses brpetel.regression_rho and
brpetel.plot_draws. The geometry script instead has editable section settings.

DTI additionally separates brpetel.pilot_steps, brpetel.pilot_burnin,
brpetel.wishart_steps, brpetel.wishart_burnin, brpetel.barycenter_draws,
brpetel.barycenter_max_iter and brpetel.reference_max_iter.
Its seed is set by brpetel.seed (default 1234).

NUMERICAL CONTROLS
------------------
The shared R RETEL solver uses at most 20 Newton updates and 12 line-search
trials per update, tolerance 1e-8, and a one-second feasibility LP timeout.
Projection solves allow 30 updates with tolerance 1e-6; the spectral
retraction uses at most 1e-10 for its constraint residual. Override before
sourcing an experiment, for example:

  options(brpetel.etel_max_iter=20L, brpetel.max_backtrack=12L,
          brpetel.etel_tol=1e-8, brpetel.feasibility_tol=1e-9,
          brpetel.lp_timeout=1L, brpetel.projection_max_iter=30L,
          brpetel.projection_tol=1e-6)

Python exposes its numerical tolerances in Control at the beginning of
each file. figure3.R has its own grid-based ETEL calculations and does
not use brpetel_numerics.R. Infeasible moment constraints give zero
likelihood. Unresolved numerical failures stop execution.

RANDOM NUMBERS AND REPRODUCIBILITY
---------------------------------
R and Python implement the same statistical targets, but their random
number generators, linear algebra and some numerical routines differ.
Matching settings does not imply identical realized tables or chains.
Geometry and quantile Python scripts provide DATA_RNG="R" where indicated.
This option uses Rscript to generate the data; posterior sampling uses
PyTorch random numbers. The Python CHECK_DEVICE switch runs a small numerical comparison
against CPU calculations.
