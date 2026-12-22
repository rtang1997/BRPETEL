# %% 1. Common functions and numerical routines
# Rank-two regression with deteriorating geometry.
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

FIXED_PRIOR_SD = 100.0

# Adjustable c in alpha_n = c*s_n**(-2)*log(n), for coverage and graphs.
alpha_c = 0.2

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


def _frame(B):
    U, s, Vh = torch.linalg.svd(B, full_matrices=False)
    return U, s, Vh.transpose(-2, -1)


def _retract(frame, nu):
    U, s, V = frame
    C = U.transpose(1, 2) @ nu @ V
    C = C.clone()
    C[:, 2, 2] = 0
    C[:, 0, 0] += s[:, 0]
    C[:, 1, 1] += s[:, 1]
    a, b, c, d = C[:, 0, 0], C[:, 0, 1], C[:, 1, 0], C[:, 1, 1]
    det = a*d-b*c
    norm1 = torch.maximum(a.abs()+c.abs(), b.abs()+d.abs())
    adj_norm1 = torch.maximum(d.abs()+c.abs(), b.abs()+a.abs())
    rcond = det.abs()/(norm1*adj_norm1).clamp_min(torch.finfo(C.dtype).tiny)
    valid = torch.isfinite(C).all(dim=(1, 2)) & (rcond >= 1e-12)
    denominator = torch.where(valid, det, torch.ones_like(det))
    z0 = (d*C[:, 0, 2]-b*C[:, 1, 2])/denominator
    z1 = (-c*C[:, 0, 2]+a*C[:, 1, 2])/denominator
    C[:, 2, 2] = C[:, 2, 0]*z0+C[:, 2, 1]*z1
    y = U @ C @ V.transpose(1, 2)
    valid &= torch.isfinite(y).all(dim=(1, 2))
    return y, valid


def _project_tangent(frame, Z):
    U, _, V = frame
    normal = U[:, :, 2, None]*V[:, None, :, 2]
    return Z-(Z*normal).sum(dim=(1, 2))[:, None, None]*normal


def _scores(theta, frame, X, Y):
    U, _, V = frame
    Xu = X @ U
    residual = (X @ theta-Y) @ V
    # j then i: column-major vec of each 3x3 gradient; omit entry (3,3).
    return (residual[..., :, None]*Xu[..., None, :]).flatten(-2)[..., :8]


def _risk(theta, XX, XY):
    return 0.5*(theta*(XX @ theta)).sum(dim=(1, 2))-(theta*XY).sum(dim=(1, 2))


def _fixed_log_prior(theta, singular_values, eta):
    """Gaussian prior on the first eight entries of the rotated matrix B."""
    b = math.sqrt(1 - eta**2)
    second_column = eta*theta[:, :, 1] - b*theta[:, :, 2]
    upper_left_det = theta[:, 0, 0]*second_column[:, 1] - theta[:, 1, 0]*second_column[:, 0]
    B33 = b*theta[:, 2, 1] + eta*theta[:, 2, 2]
    # Convert to a density with respect to manifold volume. The denominator
    # is the Frobenius norm of the cofactor matrix at a rank-two matrix.
    log_jacobian = upper_left_det.abs().log() - singular_values[:, :2].log().sum(dim=1)
    return log_jacobian - (theta.square().sum(dim=(1, 2)) - B33.square())/(2*FIXED_PRIOR_SD**2)


def reduced_ls_batch(X, Y):
    X, Y = np.asarray(X), np.asarray(Y)
    C = np.linalg.cholesky(np.swapaxes(X, -2, -1) @ X)
    Z = np.linalg.solve(C, np.swapaxes(X, -2, -1) @ Y)
    U, s, Vh = np.linalg.svd(Z, full_matrices=False)
    s[..., -1] = 0
    return np.linalg.solve(np.swapaxes(C, -2, -1), (U*s[..., None, :]) @ Vh)


@torch.no_grad()
def rrwm_batch(X, Y, theta0, steps, burnin, alpha, robust, chain_seeds,
               device="auto", control=Control(), random_tape=None, *, fixed_eta=None):
    """Batched RRWM; return column-major draws of shape (chains, retained, 9).

    Project isotropic 9D noise to the 8D tangent space.
    For fixed-chart Bayes, use robust=False and the rotation's fixed_eta.
    random_tape=(normals, uniforms) has shapes (steps,chains,3,3)/(steps,chains)."""
    device = choose_device(device)
    if not (0 <= burnin < steps and steps-burnin >= 20):
        raise ValueError("Require at least 20 retained transitions.")
    X = torch.as_tensor(X, dtype=torch.float64, device=device)
    Y = torch.as_tensor(Y, dtype=torch.float64, device=device)
    theta = torch.as_tensor(theta0, dtype=torch.float64, device=device).clone()
    B, n, _ = X.shape
    XX, XY = X.transpose(1, 2) @ X/n, X.transpose(1, 2) @ Y/n
    sigma = 2.38/math.sqrt(8*n)
    frame = _frame(theta)
    if not bool((torch.isfinite(theta).all(dim=(1, 2)) &
                 ((theta*theta).sum(dim=(1, 2)) < 25) &
                 (frame[1][:, 1] > 1e-12) &
                 (frame[1][:, 2] <= 1e-8*frame[1][:, 0])).all()):
        raise ValueError("Initial state is outside the rank-two prior support.")
    etel = BatchedETEL(control)
    def target(th, fr):
        r = _risk(th, XX, XY)
        if robust:
            return etel(_scores(th, fr, X, Y))-alpha*r
        if fixed_eta is not None:
            return -n*r+_fixed_log_prior(th, fr[1], fixed_eta)
        return -n*r
    lt = target(theta, frame)
    if not bool(torch.isfinite(lt).all()):
        raise RuntimeError("Initial state must have positive, finite posterior density.")
    if random_tape is None:
        noise = torch.empty((steps, B, 3, 3), dtype=torch.float64, device=device)
        uniforms = torch.empty((steps, B), dtype=torch.float64, device=device)
        for k, seed in enumerate(chain_seeds):
            gen = torch.Generator(device=device).manual_seed(int(seed))
            noise[:, k] = torch.randn((steps, 3, 3), generator=gen, dtype=torch.float64, device=device)
            gen = torch.Generator(device=device).manual_seed(int(seed)+2147483647)
            uniforms[:, k] = torch.rand(steps, generator=gen, dtype=torch.float64, device=device)
    else:
        noise = torch.as_tensor(random_tape[0], dtype=torch.float64, device=device)
        uniforms = torch.as_tensor(random_tape[1], dtype=torch.float64, device=device)
        if noise.shape != (steps, B, 3, 3) or uniforms.shape != (steps, B):
            raise ValueError("Unexpected random-tape shape.")
        if not bool(((uniforms > 0) & (uniforms < 1)).all()):
            raise ValueError("Validation uniforms must lie strictly between zero and one.")
    draws = torch.empty((B, steps-burnin, 9), dtype=torch.float64, device=device)
    accepts = torch.zeros(B, dtype=torch.int64, device=device)
    for iteration in range(steps):
        nu = _project_tangent(frame, sigma*noise[iteration])
        y, valid = _retract(frame, nu)
        valid &= (y*y).sum(dim=(1, 2)) < 25
        y = torch.where(valid[:, None, None], y, theta)
        fy = _frame(y)
        vprime = _project_tangent(fy, theta-y)
        recovered, reverse_valid = _retract(fy, vprime)
        valid &= reverse_valid & (torch.linalg.matrix_norm(recovered-theta) <=
                                   1e-8*(1+torch.linalg.matrix_norm(theta)))
        # Evaluate invalid proposals at the current state, then reject them.
        y = torch.where(valid[:, None, None], y, theta)
        fy = tuple(torch.where(valid[:, None] if z.ndim == 2 else valid[:, None, None], z, old)
                   for z, old in zip(fy, frame))
        ly = target(y, fy)
        log_ratio = ly-lt+((nu*nu).sum(dim=(1, 2))-(vprime*vprime).sum(dim=(1, 2)))/(2*sigma*sigma)
        log_ratio = torch.where(valid, log_ratio, torch.full_like(log_ratio, -torch.inf))
        if bool(torch.isnan(log_ratio).any()):
            raise RuntimeError("Undefined Metropolis acceptance ratio.")
        accepted = valid & (torch.log(uniforms[iteration]) < torch.minimum(log_ratio, torch.zeros_like(log_ratio)))
        theta = torch.where(accepted[:, None, None], y, theta)
        frame = tuple(torch.where(accepted[:, None] if z.ndim == 2 else accepted[:, None, None], z, old)
                      for z, old in zip(fy, frame))
        lt = torch.where(accepted, ly, lt)
        accepts += accepted
        if iteration >= burnin:
            draws[:, iteration-burnin] = theta.transpose(1, 2).reshape(B, 9)
    return draws.cpu().numpy(), {"etel_evaluations": etel.evaluations,
                               "cpu_fallbacks": etel.fallbacks,
                               "acceptance": accepts.cpu().numpy()/steps}


def paired_data(n, replicate_ids, seed=27112026, rng="numpy"):
    """Paired covariates and errors; rng='R' requires Rscript."""
    cell = 1 if n == 500 else 2 if n == 2000 else n
    seeds = [(seed+1000000*cell+int(rep)) % 2147483647 for rep in replicate_ids]
    if rng == "R":
        rscript = shutil.which("Rscript")
        if rscript is None:
            raise RuntimeError("DATA_RNG='R' requires Rscript on PATH; use 'numpy' for a standalone run.")
        code = ("for(s in c("+",".join(map(str, seeds))+
                f")){{set.seed(s);cat(sprintf('%.17g',rnorm({6*n})),sep='\\n');cat('\\n')}}")
        output = subprocess.run([rscript, "--vanilla", "-e", code],
                                check=True, capture_output=True, text=True).stdout
        data = np.fromstring(output, sep=" ").reshape(len(seeds), 6*n)
    elif rng == "numpy":
        data = np.stack([np.random.default_rng(s).standard_normal(6*n) for s in seeds])
    else:
        raise ValueError("DATA_RNG must be 'numpy' or 'R'.")
    X = data[:, :3*n].reshape(len(seeds), 3, n).transpose(0, 2, 1)
    error = data[:, 3*n:].reshape(len(seeds), 3, n).transpose(0, 2, 1)
    return X, error


def make_batch(n, replicate_ids, seed, eta, data_rng, *, geometry=2):
    if geometry not in (1, 2):
        raise ValueError("geometry must be 1 (regular) or 2 (shrinking).")
    replicates = [int(rep) for rep in replicate_ids]
    X, errors = paired_data(n, replicates, seed, data_rng)
    s = 1.0 if geometry == 1 else n ** (-0.25)
    truth_base = np.diag([1.0, s, 0.0])
    Y = X @ truth_base + errors
    theta0 = reduced_ls_batch(X, Y)
    Q = np.eye(3)
    Q[1:, 1:] = [[eta, -np.sqrt(1-eta*eta)], [np.sqrt(1-eta*eta), eta]]
    truth = np.broadcast_to(truth_base @ Q.T, (len(replicates), 3, 3))
    cell = 1 if n == 500 else 2 if n == 2000 else n
    # Pair the chain seeds across the two geometry settings.
    seeds = [(seed+10000000*cell+200000+rep) % 2147483647 for rep in replicates]
    return X, Y, theta0, truth, replicates, s, seeds


# Posterior summaries and plots.


def rotate_draws(Theta, eta):
    """Apply the geometry-setting right rotation to column-major draws."""
    Theta = np.asarray(Theta, dtype=float)
    b = math.sqrt(1.0 - eta**2)
    rotated = Theta.copy()
    rotated[:, 3:6] = eta * Theta[:, 3:6] - b * Theta[:, 6:9]
    rotated[:, 6:9] = b * Theta[:, 3:6] + eta * Theta[:, 6:9]
    return rotated


def autocorrelation_ess(x):
    """ESS from initial-positive, monotone autocorrelation pairs.

    Capped at the draw count; a constant chain returns zero."""
    x = np.asarray(x, dtype=float)
    if x.ndim != 1 or len(x) < 2 or not np.isfinite(x).all():
        raise ValueError("ESS requires at least two finite scalar draws.")
    if np.all(x == x[0]):
        return 0.0
    n = len(x)
    centered = x - x.mean()
    transform = np.fft.rfft(centered, n=2*n)
    autocov = np.fft.irfft(transform * np.conjugate(transform), n=2*n)[:n]
    if autocov[0] <= 0:
        return 0.0
    autocorrelation = autocov / autocov[0]
    pairs = autocorrelation[:2*(n//2)].reshape(-1, 2).sum(axis=1)
    nonpositive = np.flatnonzero(pairs <= 0)
    if len(nonpositive):
        pairs = pairs[:nonpositive[0]]
    tau = max(1.0, -1.0 + 2.0*np.minimum.accumulate(pairs).sum())
    return float(n / tau)


def posterior_summary(Theta, truth, method):
    """Equal-tailed interval and autocorrelation ESS for theta_22."""
    Theta = np.asarray(Theta, dtype=float)
    truth = np.asarray(truth, dtype=float)
    CI = np.quantile(Theta[:, 4], [0.025, 0.975], method="inverted_cdf")
    return {"row": {
        "method": method,
        "CI_coverage": int(CI[0] <= truth[1, 1] <= CI[1]),
        "CI_length": float(CI[1] - CI[0]),
        "ESS_theta22": autocorrelation_ess(Theta[:, 4]),
    }}


def _print_table(rows, columns):
    def format_value(value):
        if isinstance(value, (float, np.floating)):
            return "NA" if np.isnan(value) else format(value, ".4g")
        return str(value)

    cells = [[format_value(row[column]) for column in columns] for row in rows]
    widths = [max([len(column)] + [len(row[j]) for row in cells]) for j, column in enumerate(columns)]
    print("  ".join(column.ljust(widths[j]) for j, column in enumerate(columns)))
    for row in cells:
        print("  ".join(cell.ljust(widths[j]) for j, cell in enumerate(row)))


def summarize_run(replications):
    if not replications:
        raise ValueError("No replications to summarize.")
    groups = {}
    for row in replications:
        key = (row["n"], row["geometry"], row["s"], row["method"])
        groups.setdefault(key, []).append(row)
    summary = []
    for (n, geometry, s, method), rows in groups.items():
        summary.append({
            "n": n, "geometry": geometry, "s": s, "method": method,
            "replications": len(rows),
            "CI_coverage": 100.0 * float(np.mean([row["CI_coverage"] for row in rows])),
            "CI_length": float(np.mean([row["CI_length"] for row in rows])),
            "ESS_theta22_median": float(np.median([row["ESS_theta22"] for row in rows])),
        })
    print("95% marginal interval coverage, mean length and median ESS for theta_22")
    _print_table(summary, ["n", "geometry", "s", "method", "replications",
                           "CI_coverage", "CI_length", "ESS_theta22_median"])
    print("Coverage is a percentage. Interval lengths are on the original theta_22 scale.")
    print("ESS uses the retained draws in their original order, without thinning.")
    counts = sorted({row["replications"] for row in summary})
    if len(counts) == 1:
        se = 100 * math.sqrt(0.95 * 0.05 / counts[0])
        print(f"Monte Carlo SE at 95% coverage: {se:.2f} percentage points (replication uncertainty only).")
    else:
        se_min = 100 * math.sqrt(0.95 * 0.05 / max(counts))
        se_max = 100 * math.sqrt(0.95 * 0.05 / min(counts))
        print(f"Monte Carlo SE at 95% coverage: {se_min:.2f} to {se_max:.2f} percentage points "
              "(replication uncertainty only; group sizes differ).")
    return summary


def _fixed_bandwidth_density(x, grid, bandwidth):
    """Evaluate a Gaussian KDE at an absolute, fixed bandwidth."""
    x = np.asarray(x)
    density = np.zeros(len(grid))
    for first in range(0, len(x), 4096):
        z = (grid[:, None] - x[None, first:first + 4096]) / bandwidth
        np.square(z, out=z)
        z *= -0.5
        np.exp(z, out=z)
        density += z.sum(axis=1)
    return density / (len(x) * math.sqrt(2 * math.pi) * bandwidth)


def make_figure(cases):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator

    if len(cases) != 2:
        raise ValueError("The comparison requires two geometry settings.")
    methods = ("Bayes", "RPETEL", "Fixed")
    colors = dict(zip(methods, ("#777777", "#0072B2", "#D55E00")))
    styles = dict(zip(methods, ("--", "-", (0, (7, 3)))))
    plot_data = []
    ymax = 0.0
    for case in cases:
        center = np.asarray(case["truth"])[1, 1]
        sample_scale = 1 / math.sqrt(case["n"])
        grid = np.linspace(center - 4 * sample_scale, center + 4 * sample_scale, 1024)
        densities = {
            method: _fixed_bandwidth_density(case["scalar"][method], grid, 0.18 * sample_scale)
            for method in methods
        }
        ymax = max(ymax, max(float(np.max(y)) for y in densities.values()))
        plot_data.append((case["geometry"], center, grid, densities))

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), sharey=True)
    fig.subplots_adjust(left=0.08, right=0.98, bottom=0.24, top=0.86, wspace=0.15)
    for ax, (geometry, center, grid, densities) in zip(axes, plot_data):
        ax.set(xlim=(grid[0], grid[-1]), ylim=(0, 1.1 * ymax), xlabel=r"$\theta_{22}$")
        title = (r"(a) $s=1$ (regular geometry)" if geometry == 1
                 else r"(b) $s=n^{-1/4}$ (deteriorating geometry)")
        ax.set_title(title, fontsize=12)
        ax.axvline(center, color="0.4", linestyle=":", linewidth=2)
        for method in methods:
            ax.plot(grid, densities[method], color=colors[method],
                    linestyle=styles[method], linewidth=2)
        ax.xaxis.label.set_size(13)
        ax.tick_params(axis="both", direction="out", labelsize=10)
        ax.ticklabel_format(axis="both", style="plain", useOffset=False)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.grid(False)
    axes[0].set_ylabel("Posterior density", fontsize=13)
    labels = ("Volume-prior Bayes", "Volume-prior RPETEL", "Fixed-chart Bayes")
    handles = [Line2D([0], [0], color=colors[m], linestyle=styles[m], linewidth=2, label=label)
               for m, label in zip(methods, labels)]
    handles.append(Line2D([0], [0], color="0.4", linestyle=":", linewidth=2,
                          label="True value"))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.03),
               ncol=4, frameon=False, fontsize=10, columnspacing=1.4)
    plt.show()
    return fig


def validate_device(device="auto"):
    """Check CPU/CUDA agreement on fixed inputs."""
    device = choose_device(device)
    if device.type == "cpu":
        print("CPU selected; CUDA speed and agreement cannot be tested on this device.")
        return
    rng = np.random.default_rng(81231)
    n, B, steps, burnin = 100, 2, 80, 20
    X = rng.standard_normal((B, n, 3))
    error = rng.standard_normal((B, n, 3))
    s = n**(-0.25)
    truth = np.diag([1, s, 0])
    Y = X @ truth+error
    theta0 = reduced_ls_batch(X, Y)
    noise = rng.standard_normal((steps, B, 3, 3))
    uniform = rng.uniform(0.001, 0.999, (steps, B))
    alpha = alpha_c*s**(-2)*np.log(n)
    for robust, fixed_eta in ((False, None), (True, None), (False, 0.1)):
        cpu, _ = rrwm_batch(X, Y, theta0, steps, burnin, alpha, robust,
                           [11, 12], "cpu", random_tape=(noise, uniform), fixed_eta=fixed_eta)
        gpu, _ = rrwm_batch(X, Y, theta0, steps, burnin, alpha, robust,
                           [11, 12], device, random_tape=(noise, uniform), fixed_eta=fixed_eta)
        if not np.allclose(cpu, gpu, rtol=1e-7, atol=1e-8):
            raise RuntimeError("CPU/CUDA validation failed; inspect numerical precision before the long run.")
    print("CPU/CUDA matched on shared-noise test chains for all three posteriors.")


# %% 2. Coverage simulation
RUN_COVERAGE = True
Total_time = 1000
n_values = (500, 2000)
L = 20000
burnin = 2000
eta = 0.1
seed = 123
DEVICE = "auto"           # "cuda", "cuda:0", or "cpu"
BATCH_SIZE = 128           # Replications per posterior batch.
DATA_RNG = "numpy"        # "R" requires Rscript on PATH.
CHECK_DEVICE = True
CPU_THREADS = 1

if __name__ == "__main__" and RUN_COVERAGE:
    if Total_time < 1 or BATCH_SIZE < 1 or not 0 < eta < 1:
        raise ValueError("Check replication count, batch size, and eta.")
    torch.set_num_threads(CPU_THREADS)
    device = choose_device(DEVICE)
    print(f"Device: {device}; float64; {BATCH_SIZE} replications per batch.")
    if device.type == "cuda":
        print(torch.cuda.get_device_name(device))
    if CHECK_DEVICE:
        validate_device(device)
    control = Control()
    Replications = []
    for n in n_values:
        if n < 20 or int(n) != n:
            raise ValueError("Sample sizes must be integers >= 20.")
        for geometry in (1, 2):
            start_geometry = time.perf_counter()
            for first in range(1, Total_time+1, BATCH_SIZE):
                ids = list(range(first, min(first+BATCH_SIZE, Total_time+1)))
                print(f"Starting n={n}, geometry={geometry}, replications {ids[0]}-{ids[-1]}...", flush=True)
                start_batch = time.perf_counter()
                X, Y, theta0, truth, replicates, s, seeds = make_batch(
                    n, ids, seed, eta, DATA_RNG, geometry=geometry)
                alpha = alpha_c*s**(-2)*np.log(n)
                # Assign chain seeds independently of batch size.
                Bayes, _ = rrwm_batch(X, Y, theta0, L, burnin, alpha, False, seeds, device, control)
                RPETEL, diagnostics = rrwm_batch(X, Y, theta0, L, burnin, alpha, True,
                                                [chain_seed+1000000000 for chain_seed in seeds], device, control)
                Fixed, _ = rrwm_batch(X, Y, theta0, L, burnin, alpha, False,
                                      [chain_seed+2000000000 for chain_seed in seeds], device, control,
                                      fixed_eta=eta)
                for k, rep in enumerate(replicates):
                    bayes = rotate_draws(Bayes[k], eta)
                    rpetel = rotate_draws(RPETEL[k], eta)
                    fixed = rotate_draws(Fixed[k], eta)
                    fits = [
                        posterior_summary(rpetel, truth[k], "Volume-prior RPETEL"),
                        posterior_summary(bayes, truth[k], "Volume-prior Bayes"),
                        posterior_summary(fixed, truth[k], "Fixed-chart Bayes"),
                    ]
                    for fit in fits:
                        row = {"n": n, "geometry": geometry, "s": s, "replicate": rep, **fit["row"]}
                        Replications.append(row)
                elapsed = time.perf_counter()-start_geometry
                remaining = elapsed/ids[-1]*(Total_time-ids[-1])
                print(f"n={n}, geometry={geometry}, replications {ids[0]}-{ids[-1]} took "
                      f"{time.perf_counter()-start_batch:.1f}s. About {remaining/3600:.2f}h left for this setting. "
                      f"RETEL CPU fallbacks {diagnostics['cpu_fallbacks']}/{diagnostics['etel_evaluations']}", flush=True)
                del Bayes, RPETEL, Fixed
    Summary = summarize_run(Replications)


# %% 3. Drawing graphs
RUN_GRAPH = False
n = 2000
L = 20000
burnin = 2000
eta = 0.1
seed = 27112026
DEVICE = "auto"
DATA_RNG = "numpy"        # "R" requires Rscript on PATH.
CPU_THREADS = 1

if __name__ == "__main__" and RUN_GRAPH:
    torch.set_num_threads(CPU_THREADS)
    device = choose_device(DEVICE)
    control = Control()
    print(f"Drawing graphs: n={n}, device={device}, data RNG={DATA_RNG}.", flush=True)
    Figures = []
    for geometry in (1, 2):
        X, Y, theta0, truth, _, s, seeds = make_batch(n, [1], seed, eta, DATA_RNG, geometry=geometry)
        alpha = alpha_c*s**(-2)*np.log(n)
        print(f"Sampling for geometry={geometry}, s={s:.5g}.", flush=True)
        Bayes, _ = rrwm_batch(X, Y, theta0, L, burnin, alpha, False, seeds, device, control)
        RPETEL, _ = rrwm_batch(X, Y, theta0, L, burnin, alpha, True,
                             [chain_seed+1000000000 for chain_seed in seeds], device, control)
        Fixed, _ = rrwm_batch(X, Y, theta0, L, burnin, alpha, False,
                              [chain_seed+2000000000 for chain_seed in seeds], device, control,
                              fixed_eta=eta)
        bayes, rpetel = rotate_draws(Bayes[0], eta), rotate_draws(RPETEL[0], eta)
        fixed = rotate_draws(Fixed[0], eta)
        Figures.append({
            "n": n, "geometry": geometry, "s": s, "truth": truth[0],
            "scalar": {"Bayes": bayes[:, 4], "RPETEL": rpetel[:, 4], "Fixed": fixed[:, 4]},
        })
    fig = make_figure(Figures)
