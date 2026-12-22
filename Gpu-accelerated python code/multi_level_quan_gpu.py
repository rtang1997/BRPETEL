# %% 1. Common functions and numerical routines
# Multiple quantile regression with common slopes.
# Run cell 1 before either simulation cell.

import math
import shutil
import subprocess
import time
from dataclasses import dataclass

import numpy as np
import torch
from scipy.optimize import linprog
from scipy.special import logsumexp


@dataclass(frozen=True)
class Control:
    max_iter: int = 20
    max_backtrack: int = 12
    tol: float = 1e-10       # Gradient-norm tolerance.
    feasibility_tol: float = 1e-9
    lp_timeout: float = 10.0
    strict_lp: bool = False # True checks every RETEL evaluation by CPU LP.


def choose_device(name="auto"):
    if name == "auto":
        name = "cuda" if torch.cuda.is_available() else "cpu"
    device = torch.device(name)
    if device.type not in ("cuda", "cpu"):
        raise ValueError("Use CUDA or CPU: this implementation requires float64.")
    if device.type == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA is unavailable. Install a CUDA-enabled PyTorch build.")
    return device


def _whiten_reference(G):
    """Scale moments and remove redundant columns by SVD."""
    G = np.asarray(G, dtype=np.float64)
    if G.ndim != 2 or min(G.shape) == 0 or not np.isfinite(G).all():
        raise ValueError("RETEL requires a nonempty matrix of finite moments.")
    scale = np.max(np.abs(G), axis=0)
    active = scale > 0
    if not active.any():
        return np.empty((len(G), 0))
    S = G[:, active] / scale[active]
    _, d, Vh = np.linalg.svd(S, full_matrices=False)
    keep = d > max(S.shape) * np.finfo(float).eps * d[0]
    return S @ (Vh[keep].T / (d[keep] / np.sqrt(len(G))))


def strict_feasible(S, control=Control()):
    """Check strict feasibility: w_i = v_i + s/n, maximize s >= 0."""
    n, d = S.shape
    if d == 0:
        return True
    A = np.vstack((np.ones(n+1), np.column_stack((S.T, S.mean(axis=0)))))
    result = linprog(np.r_[np.zeros(n), -1.0], A_eq=A,
                     b_eq=np.r_[1.0, np.zeros(d)], bounds=(0, None),
                     method="highs", options={"time_limit": control.lp_timeout,
                     "primal_feasibility_tolerance": 1e-10,
                     "dual_feasibility_tolerance": 1e-10})
    if result.status == 2:
        return False
    if not result.success:
        raise RuntimeError("RETEL feasibility LP failed: " + result.message)
    return -result.fun > control.feasibility_tol


def etel_reference(G, control=Control()):
    """SVD-whitened ETEL with a strict-feasibility LP."""
    S = _whiten_reference(G)
    n, d = S.shape
    if not d:
        return -n * np.log(n)
    if not strict_feasible(S, control):
        return -np.inf
    lam = np.zeros(d)
    for iteration in range(control.max_iter+1):
        logits = S @ lam
        objective = logsumexp(logits)
        logw = logits-objective
        w = np.exp(logw)
        g = S.T @ w
        if np.linalg.norm(g) <= control.tol:
            return float(logw.sum())
        if iteration == control.max_iter:
            break
        centered = S-g
        H = centered.T @ (centered*w[:, None])
        step = np.linalg.solve(H, g)
        descent = g @ step
        if not np.isfinite(step).all() or not descent > 0:
            raise RuntimeError("RETEL Newton direction failed.")
        for backtrack in range(control.max_backtrack):
            size = 0.5**backtrack
            candidate = lam-size*step
            if logsumexp(S @ candidate) <= objective-1e-4*size*descent+1e-14:
                lam = candidate
                break
        else:
            raise RuntimeError("RETEL line search reached its iteration limit.")
    raise RuntimeError(f"RETEL did not converge in {control.max_iter} iterations.")


class BatchedETEL:
    """Newton ETEL with an interior certificate and SVD/LP fallback.

    Cholesky whitening requires well-conditioned, full-rank moments;
    it differs from SVD whitening by an orthogonal transformation.
    Uncertified feasibility or failed Newton solves use the reference solver."""
    def __init__(self, control=Control()):
        self.control = control
        self.evaluations = 0
        self.fallbacks = 0

    @torch.no_grad()
    def __call__(self, G):
        c = self.control
        B, n, d = G.shape
        self.evaluations += B
        if G.dtype != torch.float64:
            raise TypeError("RETEL calculations require torch.float64.")
        scale = G.abs().amax(dim=1)
        scaled = G/scale.clamp_min(torch.finfo(G.dtype).tiny)[:, None, :]
        gram = scaled.transpose(1, 2) @ scaled/n
        eye = torch.eye(d, dtype=G.dtype, device=G.device).expand(B, d, d)
        eigen = torch.linalg.eigvalsh(gram)
        trusted = (scale > 0).all(dim=1) & (eigen[:, 0] > 1e-8*eigen[:, -1])
        safe_gram = torch.where(trusted[:, None, None], gram, eye)
        L, info = torch.linalg.cholesky_ex(safe_gram)
        trusted &= info == 0
        L = torch.where(trusted[:, None, None], L, eye)
        S = torch.linalg.solve_triangular(L, scaled.transpose(1, 2), upper=False).transpose(1, 2)
        S = torch.where(trusted[:, None, None], S, torch.zeros_like(S))
        lam = torch.zeros((B, d), dtype=G.dtype, device=G.device)
        failed = ~trusted
        done = torch.zeros_like(trusted)
        for iteration in range(c.max_iter+1):
            logits = (S @ lam[..., None]).squeeze(-1)
            objective = torch.logsumexp(logits, dim=1)
            logw = logits-objective[:, None]
            w = logw.exp()
            g = (S.transpose(1, 2) @ w[..., None]).squeeze(-1)
            done |= torch.linalg.vector_norm(g, dim=1) <= c.tol
            active = ~(failed | done)
            if iteration == c.max_iter or not bool(active.any()):
                break
            centered = S-g[:, None, :]
            H = centered.transpose(1, 2) @ (centered*w[..., None])
            LH, info = torch.linalg.cholesky_ex(torch.where(active[:, None, None], H, eye))
            failed |= active & (info != 0)
            active &= ~failed
            LH = torch.where(active[:, None, None], LH, eye)
            step = torch.cholesky_solve(g[..., None], LH).squeeze(-1)
            descent = (g*step).sum(dim=1)
            failed |= active & (~torch.isfinite(step).all(dim=1) | (descent <= 0))
            pending = active & ~failed
            size = torch.ones(B, dtype=G.dtype, device=G.device)
            for _ in range(c.max_backtrack):
                candidate = lam-size[:, None]*step
                candidate_objective = torch.logsumexp((S @ candidate[..., None]).squeeze(-1), dim=1)
                accepted = pending & torch.isfinite(candidate_objective) & (
                    candidate_objective <= objective-1e-4*size*descent+1e-14)
                lam = torch.where(accepted[:, None], candidate, lam)
                pending &= ~accepted
                if not bool(pending.any()):
                    break
                size = torch.where(pending, size*0.5, size)
            failed |= pending

        # Bound the positive-weight correction by ||b-Aw||/sigma_min(A),
        # A=[ones; S.T], including whitening and roundoff errors.
        # Positive weights and a small residual alone do not certify feasibility.
        mean = S.mean(dim=1)
        whitening_error = torch.linalg.matrix_norm(S.transpose(1, 2) @ S/n-eye, ord="fro")
        eps = torch.finfo(G.dtype).eps
        eigen_lower = 1-torch.linalg.vector_norm(mean, dim=1)-whitening_error-64*eps*(n+d)
        sigma_lower = torch.sqrt((n*eigen_lower).clamp_min(torch.finfo(G.dtype).tiny))
        residual = torch.sqrt((w.sum(dim=1)-1)**2+(g*g).sum(dim=1))
        gamma = (n+2)*eps/(1-(n+2)*eps)
        residual_roundoff = 4*gamma*(1+(w*torch.sqrt(1+(S*S).sum(dim=2))).sum(dim=1))
        correction_bound = (residual+residual_roundoff)/sigma_lower
        certified = trusted & done & ~failed & (eigen_lower > 1e-6) & (
            w.amin(dim=1) > c.feasibility_tol/n+correction_bound+64*eps)
        if c.strict_lp:
            certified = torch.zeros_like(certified)
        result = logw.sum(dim=1)
        indices = torch.where(~certified)[0].cpu().tolist()
        self.fallbacks += len(indices)
        for k in indices:
            result[k] = etel_reference(G[k].cpu().numpy(), c)
        return result


# Quantile regression model.
from scipy import sparse

TAU = np.array([0.2, 0.4, 0.7])
# Laplace errors have SD 1 and scale 1/sqrt(2).
LAPLACE_SCALE = 1 / np.sqrt(2)
METHODS = (("BPETEL_M", True, True), ("RPETEL", True, False),
           ("BPETEL_E", False, True))


def quantile_laplace(tau=TAU):
    tau = np.asarray(tau)
    return LAPLACE_SCALE * np.where(tau <= 0.5, np.log(2*tau), -np.log(2*(1-tau)))


def make_data(n, replicate_ids, fac, seed, rng="numpy"):
    """Fixed data streams per replication; rng='R' requires Rscript."""
    seeds = [(int(seed)+1000003*int(n)+int(rep)) % 2147483647 for rep in replicate_ids]
    if rng == "R":
        rscript = shutil.which("Rscript")
        if rscript is None:
            raise RuntimeError("DATA_RNG='R' requires Rscript on PATH.")
        code = ("for(s in c("+",".join(map(str, seeds))+
                f")){{set.seed(s);x<-rnorm({n});e<-rexp({n})*sample(c(-1,1),{n},replace=TRUE)/sqrt(2);"
                "cat(sprintf('%.17g',c(x,e)),sep='\\n');cat('\\n')}")
        output = subprocess.run([rscript, "--vanilla", "-e", code], check=True,
                                capture_output=True, text=True).stdout
        data = np.fromstring(output, sep=" ").reshape(len(seeds), 2*n)
        x, error = data[:, :n], data[:, n:]
    elif rng == "numpy":
        rows = []
        for s in seeds:
            generator = np.random.default_rng(s)
            rows.append((generator.normal(size=n), generator.laplace(scale=LAPLACE_SCALE, size=n)))
        x = np.stack([row[0] for row in rows])
        error = np.stack([row[1] for row in rows])
    else:
        raise ValueError("DATA_RNG must be 'numpy' or 'R'.")
    return x, x+(1+fac*x)*error, seeds


def expand_coefficients(z, common):
    """Order coefficients as three intercepts followed by three slopes."""
    if common:
        return torch.cat((z[..., :3], z[..., 3:4].expand(*z.shape[:-1], 3)), dim=-1)
    return z


def quantile_moments_risk(z, x, y, common, full_moments):
    """x,y: [batch,n]; z: [batch,4] or [batch,6]."""
    six = expand_coefficients(z, common)
    residual = y[..., None]-six[:, None, :3]-x[..., None]*six[:, None, 3:]
    tau = torch.as_tensor(TAU, dtype=z.dtype, device=z.device)
    k = torch.where(residual > 0, -tau, 1-tau)
    k = torch.where(residual == 0, torch.zeros_like(k), k)
    slope = x[..., None]*k
    moments = (torch.cat((k, slope), dim=-1) if full_moments else
               torch.cat((k, slope.sum(dim=-1, keepdim=True)), dim=-1))
    risk = torch.maximum(tau*residual, (tau-1)*residual).sum(dim=-1).mean(dim=-1)
    return moments, risk


def fit_quantiles(x, y):
    """Fit three separate quantile regressions by sparse LP.

    Initialize the common slope by averaging the fitted slopes."""
    x, y = np.asarray(x), np.asarray(y)
    n = len(y)
    design = sparse.csr_matrix(np.column_stack((np.ones(n), x)))
    eye = sparse.eye(n, format="csr")
    equality = sparse.hstack((design, eye, -eye), format="csr")
    fits = []
    for tau in TAU:
        result = linprog(np.r_[np.zeros(2), np.full(n, tau), np.full(n, 1-tau)],
                         A_eq=equality, b_eq=y,
                         bounds=[(None, None)]*2+[(0, None)]*(2*n), method="highs")
        if not result.success:
            raise RuntimeError("Quantile-regression initialization failed: "+result.message)
        fits.append(result.x[:2])
    coefficients = np.asarray(fits).T
    return coefficients.reshape(-1)


@torch.no_grad()
def population_targets(fac, population_n=500000, iterations=100, seed=12345,
                       device="auto", rng="numpy", data=None):
    """Approximate the population risk minimizer by gradient descent."""
    device = choose_device(device)
    q = quantile_laplace()
    ambient = np.r_[q, 1+fac*q]
    if fac == 0:
        return ambient, ambient.copy()
    if data is None:
        x, y, _ = make_data(population_n, [0], fac, seed, rng)
    else:
        x, y = data
        x, y = np.asarray(x).reshape(1, -1), np.asarray(y).reshape(1, -1)
    x = torch.as_tensor(x, dtype=torch.float64, device=device)
    y = torch.as_tensor(y, dtype=torch.float64, device=device)
    z = torch.as_tensor(np.r_[q, (1+fac*q).mean()][None], dtype=torch.float64, device=device)
    for _ in range(iterations):
        moments, _ = quantile_moments_risk(z, x, y, True, False)
        z = z-0.1*moments.mean(dim=1)
    constrained = expand_coefficients(z, True)[0].cpu().numpy()
    return ambient, constrained


@torch.no_grad()
def quantile_chain(x, y, initial, steps, burnin, common, full_moments,
                   chain_seeds, device="auto", control=Control(), random_tape=None):
    """Batched RWM; steps includes the initial state.

    Retain states burnin,...,steps-1. Free-coordinate proposal covariance
    is I_4/n (common slope) or I_6/n (Euclidean).
    Nonsmooth empirical optimizers require an explicit feasibility check."""
    if not 0 <= burnin < steps or steps-burnin < 20:
        raise ValueError("Require at least 20 retained states and 0 <= burnin < steps.")
    device = choose_device(device)
    x = torch.as_tensor(x, dtype=torch.float64, device=device)
    y = torch.as_tensor(y, dtype=torch.float64, device=device)
    z = torch.as_tensor(initial, dtype=torch.float64, device=device).clone()
    batch, n = x.shape
    dim = 4 if common else 6
    if y.shape != x.shape or z.shape != (batch, dim):
        raise ValueError("Data or initial-state dimensions do not agree.")
    if len(chain_seeds) != batch or not bool(torch.isfinite(z).all()) or bool((z.abs() > 100).any()):
        raise ValueError("Invalid initial states or seed count.")
    etel = BatchedETEL(control)
    alpha = 2*np.log(n)
    def target(a):
        scores, risk = quantile_moments_risk(a, x, y, common, full_moments)
        return etel(scores)-alpha*risk
    logp = target(z)
    if not bool(torch.isfinite(logp).all()):
        bad = torch.where(~torch.isfinite(logp))[0].cpu().tolist()
        raise RuntimeError(f"Initial states lack strictly positive feasible ETEL weights: chains {bad}.")
    if random_tape is None:
        noise = torch.empty((steps-1, batch, dim), dtype=torch.float64, device=device)
        uniforms = torch.empty((steps-1, batch), dtype=torch.float64, device=device)
        for k, s in enumerate(chain_seeds):
            generator = torch.Generator(device=device).manual_seed(int(s))
            noise[:, k] = torch.randn((steps-1, dim), generator=generator,
                                      dtype=torch.float64, device=device)
            generator = torch.Generator(device=device).manual_seed(int(s)+2147483647)
            uniforms[:, k] = torch.rand(steps-1, generator=generator,
                                       dtype=torch.float64, device=device)
    else:
        noise = torch.as_tensor(random_tape[0], dtype=torch.float64, device=device)
        uniforms = torch.as_tensor(random_tape[1], dtype=torch.float64, device=device)
        if noise.shape != (steps-1, batch, dim) or uniforms.shape != (steps-1, batch):
            raise ValueError("Unexpected random-tape shape.")
        if not bool(((uniforms > 0) & (uniforms < 1)).all()):
            raise ValueError("Validation uniforms must lie strictly between zero and one.")
    draws = torch.empty((batch, steps-burnin, 6), dtype=torch.float64, device=device)
    accepts = torch.zeros(batch, dtype=torch.int64, device=device)
    if burnin == 0:
        draws[:, 0] = expand_coefficients(z, common)
    for iteration in range(1, steps):
        proposal = z+noise[iteration-1]/np.sqrt(n)
        valid = torch.isfinite(proposal).all(dim=1) & (proposal.abs() <= 100).all(dim=1)
        safe = torch.where(valid[:, None], proposal, z)
        logq = target(safe)
        log_ratio = torch.where(valid, logq-logp, torch.full_like(logp, -torch.inf))
        if bool(torch.isnan(log_ratio).any()):
            raise RuntimeError("Undefined Metropolis acceptance ratio.")
        accepted = valid & (torch.log(uniforms[iteration-1]) < torch.minimum(log_ratio, torch.zeros_like(log_ratio)))
        z = torch.where(accepted[:, None], proposal, z)
        logp = torch.where(accepted, logq, logp)
        accepts += accepted
        if iteration >= burnin:
            draws[:, iteration-burnin] = expand_coefficients(z, common)
    return draws.cpu().numpy(), {
        "acceptance": accepts.cpu().numpy()/(steps-1),
        "etel_evaluations": etel.evaluations, "cpu_fallbacks": etel.fallbacks,
        "retained": steps-burnin, "transitions": steps-1,
    }


def ess_coda(draws):
    """AIC-selected Yule-Walker spectral ESS, following coda::effectiveSize (uncapped)."""
    x = np.asarray(draws, dtype=float).reshape(len(draws), -1)
    n = len(x)
    if n < 3:
        raise ValueError("At least three draws are needed for ESS.")
    max_order = min(n-2, int(np.floor(10*np.log10(n))))
    result = []
    trend = np.column_stack((np.ones(n), np.arange(1, n+1)))
    for col in x.T:
        residual = col-trend@np.linalg.lstsq(trend, col, rcond=None)[0]
        if np.std(residual, ddof=1) <= np.sqrt(np.finfo(float).eps):
            result.append(0.0)
            continue
        centered = col-col.mean()
        acov = np.array([centered[:n-j]@centered[j:]/n for j in range(max_order+1)])
        coefficients = np.empty(0)
        innovation = acov[0]
        best_aic = n*np.log(innovation)
        best_coef, best_var, best_order = coefficients, innovation, 0
        for k in range(1, max_order+1):
            reflection = (acov[k]-coefficients@acov[1:k][::-1])/innovation
            coefficients = np.r_[coefficients-reflection*coefficients[::-1], reflection]
            innovation *= 1-reflection**2
            if innovation <= 0 or not np.isfinite(innovation):
                raise RuntimeError("Invalid autoregressive variance while estimating ESS.")
            aic = n*np.log(innovation)+2*k
            if aic < best_aic:
                best_aic = aic
                best_coef, best_var, best_order = coefficients.copy(), innovation, k
        spectrum = best_var*n/(n-best_order-1)/(1-best_coef.sum())**2
        result.append(n*np.var(col, ddof=1)/spectrum)
    return np.asarray(result)


def quantile_summary(draws, truth, truth_M, common):
    reference = truth_M if common else truth
    # Type-1 quantiles: inverse empirical CDF, without interpolation.
    limits = np.quantile(draws[:, :4], [0.05, 0.95, 0.025, 0.975], axis=0, method="inverted_cdf")
    return {
        "coverage90": ((limits[0] <= reference[:4]) & (reference[:4] <= limits[1])).astype(float),
        "coverage95": ((limits[2] <= reference[:4]) & (reference[:4] <= limits[3])).astype(float),
        "length90": limits[1]-limits[0], "length95": limits[3]-limits[2],
        "ESS": ess_coda(draws),
        "MSE_M": np.sum((draws.mean(axis=0)-truth_M)**2),
        "MSE": np.sum((draws.mean(axis=0)-truth)**2),
    }


def sample_quantile_batch(n, ids, fac, seed, steps, burnin, device, data_rng="numpy", control=Control()):
    x, y, seeds = make_data(n, ids, fac, seed, data_rng)
    full_initial = np.stack([fit_quantiles(a, b) for a, b in zip(x, y)])
    common_initial = np.column_stack((full_initial[:, :3], full_initial[:, 3:].mean(axis=1)))
    posteriors, diagnostics = {}, {}
    for k, (name, common, full_moments) in enumerate(METHODS):
        posteriors[name], diagnostics[name] = quantile_chain(
            x, y, common_initial if common else full_initial,
            steps, burnin, common, full_moments,
            [s+(k+1)*100000000 for s in seeds], device, control)
    return posteriors, diagnostics


@torch.no_grad()
def validate_device(device="auto"):
    """Check moments and shared-noise CPU/CUDA paths."""
    device = choose_device(device)
    x, y, seeds = make_data(160, [1, 2], 0.1, 27011)
    full = np.stack([fit_quantiles(a, b) for a, b in zip(x, y)])
    # Avoid check-loss knots in the shared-input check.
    full += np.array([0.0021, -0.0017, 0.0013, 0.0012, -0.0018, 0.0016])
    for method, common, full_moments in METHODS:
        initial = np.column_stack((full[:, :3], full[:, 3:].mean(axis=1))) if common else full
        dimension = 4 if common else 6
        rng = np.random.default_rng(441+dimension+int(full_moments))
        tape = (rng.normal(size=(31, 2, dimension)), rng.uniform(size=(31, 2)))
        cpu, _ = quantile_chain(x, y, initial, 32, 8, common, full_moments, seeds, "cpu", random_tape=tape)
        candidate, _ = quantile_chain(x, y, initial, 32, 8, common, full_moments, seeds, device, random_tape=tape)
        if not np.allclose(cpu, candidate, rtol=1e-8, atol=1e-9):
            raise RuntimeError(f"CPU/{device.type} validation failed for {method}.")
    print(f"Shared-noise CPU/{device.type} quantile validation passed for all three posteriors.")


def print_summary(records):
    names = [m[0] for m in METHODS]
    averages = {}
    for key in ("coverage90", "coverage95", "length90", "length95", "ESS", "MSE_M", "MSE"):
        values = np.asarray([[r[name][key] for r in records] for name in names])
        averages[key] = values.mean(axis=1)
    averages["coverage95_percent"] = 100*averages["coverage95"]
    averages["ESS_mean"] = averages["ESS"].mean(axis=1)
    averages["MSE_x100"] = 100*averages["MSE"]
    print("MSE targets the unconstrained coefficients; ESS is averaged across all six coordinates.")
    print(f"{'Method':<12} {'MSE':>12} {'MSE_x100':>12} {'ESS_mean':>12}")
    for name in ("RPETEL", "BPETEL_M", "BPETEL_E"):
        i = names.index(name)
        label = "BRPETEL" if name == "RPETEL" else name
        print(f"{label:<12} {averages['MSE'][i]:12.5g} {averages['MSE_x100'][i]:12.5g} "
              f"{averages['ESS_mean'][i]:12.5g}")
    print("95% intervals: u_1, u_2, u_3, beta_1; coverage targets the constrained risk minimizer.")
    for name in ("RPETEL", "BPETEL_M"):
        i = names.index(name)
        label = "BRPETEL" if name == "RPETEL" else name
        print(label, "coverage (%)", np.array2string(averages["coverage95_percent"][i], precision=5))
        print(label, "mean length ", np.array2string(averages["length95"][i], precision=5))
    print("Interval lengths are on the original coefficient scale. Array rows:", ", ".join(names))
    return averages


def plot_quantiles(posteriors, truth, truth_M):
    import matplotlib.pyplot as plt
    from scipy.stats import gaussian_kde
    names = [m[0] for m in METHODS]
    colors = ("#D55E00", "#009E73", "#0072B2")
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.4))
    for j, ax in enumerate(axes):
        samples = np.concatenate([posteriors[name][0, :, j] for name in names])
        grid = np.linspace(samples.min()-0.05*np.ptp(samples), samples.max()+0.05*np.ptp(samples), 500)
        for name, color in zip(names, colors):
            values = posteriors[name][0, :, j]
            if np.std(values) == 0:
                ax.axvline(values[0], color=color, label=name)
            else:
                ax.plot(grid, gaussian_kde(values)(grid), color=color, label=name, lw=1.7)
        ax.axvline(truth_M[j], color="0.35", ls="--", lw=1, label="Constrained target")
        if abs(truth[j]-truth_M[j]) > 1e-10:
            ax.axvline(truth[j], color="0.35", ls=":", lw=1, label="Ambient target")
        ax.set_xlabel((r"$u_1$", r"$u_2$", r"$u_3$", r"$\beta_1$")[j])
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Posterior density")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=5, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.88))
    plt.show()
    return fig


# %% 2. Coverage simulation
RUN_COVERAGE = True
Total_time = 1000            # Replications per setting.
n_values = (500, 1000)
fac_values = (0, 0.1)       # fac=0 is the correctly specified common-slope setting.
KK = 17000                  # Includes initial state; 15000 retained after burn-in.
burnin = 2000
POPULATION_N = 500000
POPULATION_ITERATIONS = 100
BATCH_SIZE = 128
SEED=11
DEVICE = "auto"             # "cuda", "cuda:0", or "cpu".
DATA_RNG = "numpy"          # "R" uses R data generators via Rscript.
CHECK_DEVICE = True
CPU_THREADS = 1

if __name__ == "__main__" and RUN_COVERAGE:
    if Total_time < 1 or BATCH_SIZE < 1:
        raise ValueError("Total_time and BATCH_SIZE must be positive.")
    torch.set_num_threads(CPU_THREADS)
    device = choose_device(DEVICE)
    print(f"Device: {device}; float64; batch size {BATCH_SIZE}.")
    print(f"Stored states: {KK} (including initial); transitions: {KK-1}; "
          f"discarded: {burnin}; retained: {KK-burnin}.")
    if device.type == "cuda":
        print(torch.cuda.get_device_name(device))
    if CHECK_DEVICE:
        validate_device(device)
    Summary = {}
    for fac in fac_values:
        print(f"\nReference targets for fac={fac:g}", flush=True)
        truth, truth_M = population_targets(fac, POPULATION_N, POPULATION_ITERATIONS,
                                            SEED, device, DATA_RNG)
        print("Ambient reference target:", truth)
        print("Constrained reference target:", truth_M)
        for n in n_values:
            print(f"\nCoverage setting: n={n}, fac={fac:g}", flush=True)
            records = []
            start = time.perf_counter()
            for first in range(1, Total_time+1, BATCH_SIZE):
                ids = list(range(first, min(first+BATCH_SIZE, Total_time+1)))
                start_batch = time.perf_counter()
                posteriors, diagnostics = sample_quantile_batch(
                    n, ids, fac, SEED, KK, burnin, device, DATA_RNG)
                for k in range(len(ids)):
                    records.append({name: quantile_summary(posteriors[name][k], truth, truth_M, common)
                                    for name, common, _ in METHODS})
                print(f"Replications {ids[0]}-{ids[-1]}: {time.perf_counter()-start_batch:.1f}s; "
                      f"estimated remaining {(time.perf_counter()-start)/ids[-1]*(Total_time-ids[-1])/3600:.2f}h.", flush=True)
                for name, _, _ in METHODS:
                    print(f"  {name}: acceptance {diagnostics[name]['acceptance'].mean():.3f}; "
                          f"CPU ETEL fallbacks {diagnostics[name]['cpu_fallbacks']}/{diagnostics[name]['etel_evaluations']}")
                del posteriors
            print(f"Summary for n={n}, fac={fac:g}")
            Summary[(n, fac)] = print_summary(records)


# %% 3. Drawing graphs
RUN_GRAPH = False
GRAPH_N = 500
GRAPH_KK = 17000             # 15000 retained states after burn-in.
GRAPH_BURNIN = 2000
GRAPH_FAC = 0.1
GRAPH_SEED = 27112026
GRAPH_DEVICE = "auto"
GRAPH_DATA_RNG = "numpy"
GRAPH_POPULATION_N = 500000
GRAPH_POPULATION_ITERATIONS = 100

if __name__ == "__main__" and RUN_GRAPH:
    torch.set_num_threads(1)
    graph_device = choose_device(GRAPH_DEVICE)
    graph_truth, graph_truth_M = population_targets(
        GRAPH_FAC, GRAPH_POPULATION_N, GRAPH_POPULATION_ITERATIONS,
        GRAPH_SEED, graph_device, GRAPH_DATA_RNG)
    graph_posteriors, graph_diagnostics = sample_quantile_batch(
        GRAPH_N, [1], GRAPH_FAC, GRAPH_SEED, GRAPH_KK, GRAPH_BURNIN,
        graph_device, GRAPH_DATA_RNG)
    for name, _, _ in METHODS:
        print(name, graph_diagnostics[name])
    Figure = plot_quantiles(graph_posteriors, graph_truth, graph_truth_M)
