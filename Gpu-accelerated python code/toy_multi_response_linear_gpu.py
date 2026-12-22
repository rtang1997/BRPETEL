# %% 1. Numerical routines and experiment functions
# Rank-one multi-response regression.
# Run cell 1 before either simulation cell.

import math
import time
from dataclasses import dataclass

import numpy as np
import torch
from scipy.optimize import linprog
from scipy.special import logsumexp

METHODS = ("RPETEL", "Manifold_Bayes", "Euclidean_Bayes")
TRUE_THETA = np.array([[1., 2.], [1., 2.]])
TRUE_CONTRAST = -1.0

@dataclass(frozen=True)
class Control:
    max_iter: int = 20
    max_backtrack: int = 12
    tol: float = 1e-10       # Gradient-norm tolerance.
    feasibility_tol: float = 1e-9
    lp_timeout: float = 10.0
    strict_lp: bool = False # True checks every RETEL evaluation by CPU LP.
    projection_max_iter: int = 30
    projection_tol: float = 1e-6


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



def ess_coda(draws):
    """AIC-selected Yule-Walker spectral ESS, following coda::effectiveSize (uncapped)."""
    x = np.asarray(draws, dtype=float).reshape(len(draws), -1)
    n = len(x)
    if n < 2:
        raise ValueError("At least two draws are needed for ESS.")
    max_order = min(n-1, int(np.floor(10*np.log10(n))))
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


def _frame(theta):
    U, s, Vh = torch.linalg.svd(theta, full_matrices=False)
    return U, s, Vh.transpose(-2, -1)


def _rank_one(theta):
    U, s, V = _frame(theta)
    return (U[:, :, :1]*s[:, None, :1]) @ V[:, :, :1].transpose(1, 2)


def _project_tangent(frame, Z):
    U, _, V = frame
    left = U[:, :, :1] @ U[:, :, :1].transpose(1, 2)
    right = V[:, :, :1] @ V[:, :, :1].transpose(1, 2)
    return left @ Z + Z @ right - left @ Z @ right


def _retract(frame, nu, theta0, control=Control()):
    """Invert the tangent projection iteratively, using rank-one SVD truncation."""
    theta = _rank_one(theta0+nu)
    failed = torch.zeros(len(theta), dtype=torch.bool, device=theta.device)
    for _ in range(control.projection_max_iter):
        residual = _project_tangent(frame, theta-theta0)-nu
        done = torch.linalg.matrix_norm(residual) <= control.projection_tol
        active = ~(done | failed)
        if not bool(active.any()):
            break
        gradient = 2*_project_tangent(frame, residual)
        candidate = theta-0.5*_project_tangent(frame, gradient)
        finite = torch.isfinite(candidate).all(dim=(1, 2))
        failed |= active & ~finite
        safe = torch.where((active & finite)[:, None, None], candidate, theta)
        updated = _rank_one(safe)
        theta = torch.where((active & finite)[:, None, None], updated, theta)
    valid = ~failed & (torch.linalg.matrix_norm(
        _project_tangent(frame, theta-theta0)-nu) <= control.projection_tol)
    return theta, valid


def _scores(theta, frame, X, Y):
    """Tangent-gradient coordinates: first three column-major entries of U.T*(2*x*r.T)*V.

    The fourth entry is normal to the manifold. ETEL weights are invariant
    under orthonormal changes of tangent basis."""
    U, _, V = frame
    xu = X @ U
    residual = (2*(X @ theta-Y)) @ V
    return (residual[..., :, None]*xu[..., None, :]).flatten(-2)[..., :3]


def _risk(theta, XX, XY):
    """SSE/(2*n), omitting its theta-independent Y.T*Y term."""
    return 0.5*(theta*(XX @ theta)).sum(dim=(1, 2))-(theta*XY).sum(dim=(1, 2))


def make_data(n, replicate_ids, rho=0.3, seed=123):
    """Generate regression data with a fixed stream per replication.

    Reusing seed and IDs pairs the normal draws across rho settings."""
    if not isinstance(n, (int, np.integer)) or n < 3:
        raise ValueError("n must be an integer >= 3.")
    if not np.isfinite(rho) or not -1 < rho < 1:
        raise ValueError("rho must be finite and strictly between -1 and 1.")
    ids = list(replicate_ids)
    if not ids or any(int(rep) != rep or rep < 0 for rep in ids):
        raise ValueError("Supply at least one nonnegative integer replication ID.")
    X, Y = [], []
    cholesky = np.linalg.cholesky([[1.0, rho], [rho, 1.0]])
    for rep in ids:
        rng = np.random.default_rng(np.random.SeedSequence([seed, n, int(rep), 0]))
        x = rng.standard_normal((n, 2))
        error = rng.standard_normal((n, 2)) @ cholesky.T
        X.append(x)
        Y.append(x @ TRUE_THETA + error)
    return np.stack(X), np.stack(Y)


def initial_states(X, Y):
    full = np.stack([np.linalg.lstsq(x, y, rcond=None)[0] for x, y in zip(X, Y)])
    U, s, Vh = np.linalg.svd(full, full_matrices=False)
    rank_one = (U[:, :, :1]*s[:, None, :1]) @ Vh[:, :1, :]
    return full, rank_one


@torch.no_grad()
def regression_chain(X, Y, theta0, method, steps, burnin, chain_seeds,
                     device="auto", alpha_c=2.0, control=Control(),
                     random_tape=None):
    """Batched RRWM/RWM; return column-major draws on the CPU.

    steps counts transitions; retain steps-burnin draws without thinning.
    Project isotropic 4D noise to obtain isotropic tangent proposals.
    random_tape=(normal_noise, uniforms) supplies fixed inputs."""
    if method not in METHODS:
        raise ValueError(f"Unknown method {method!r}.")
    if int(steps) != steps or int(burnin) != burnin or not 0 <= burnin <= steps-2:
        raise ValueError("steps and burnin must be integers retaining at least two draws.")
    steps, burnin = int(steps), int(burnin)
    if not np.isfinite(alpha_c) or alpha_c < 0:
        raise ValueError("alpha_c must be finite and nonnegative.")
    if control.projection_max_iter < 1 or control.projection_tol <= 0:
        raise ValueError("Projection controls must be positive.")
    device = choose_device(device)
    X = torch.as_tensor(X, dtype=torch.float64, device=device)
    Y = torch.as_tensor(Y, dtype=torch.float64, device=device)
    theta = torch.as_tensor(theta0, dtype=torch.float64, device=device).clone()
    if X.ndim != 3 or X.shape[-1] != 2 or X.shape[1] < 3 or Y.shape != X.shape:
        raise ValueError("X and Y must have matching (batch, n, 2) shapes, n >= 3.")
    B, n, _ = X.shape
    if theta.shape != (B, 2, 2) or len(chain_seeds) != B or B < 1:
        raise ValueError("Supply one 2x2 initial matrix and one seed per chain.")
    if not bool(torch.isfinite(X).all() & torch.isfinite(Y).all() & torch.isfinite(theta).all()):
        raise ValueError("Data and initial states must be finite.")
    if not bool((theta.square().sum(dim=(1, 2)) <= 100**2).all()):
        raise ValueError("Initial state lies outside the prior support.")
    manifold = method != "Euclidean_Bayes"
    frame = _frame(theta) if manifold else None
    if manifold and not bool(((frame[1][:, 0] > 0) &
                              (frame[1][:, 1] <= 1e-10*frame[1][:, 0])).all()):
        raise ValueError("Manifold initial states must have rank one.")
    XX, XY = X.transpose(1, 2) @ X/n, X.transpose(1, 2) @ Y/n
    alpha = alpha_c*math.log(n)
    sigma = 1.5/math.sqrt(n)
    etel = BatchedETEL(control)

    def target(th, fr):
        risk = _risk(th, XX, XY)
        if method == "RPETEL":
            return etel(_scores(th, fr, X, Y))-alpha*risk
        return -n*risk

    lt = target(theta, frame)
    if not bool(torch.isfinite(lt).all()):
        raise RuntimeError("Initial state must have positive, finite posterior density.")
    if random_tape is None:
        noise = torch.empty((steps, B, 2, 2), dtype=torch.float64, device=device)
        uniforms = torch.empty((steps, B), dtype=torch.float64, device=device)
        for k, seed in enumerate(chain_seeds):
            generator = torch.Generator(device=device).manual_seed(int(seed))
            noise[:, k] = torch.randn((steps, 2, 2), generator=generator,
                                      dtype=torch.float64, device=device)
            generator = torch.Generator(device=device).manual_seed(int(seed)+2147483647)
            uniforms[:, k] = torch.rand(steps, generator=generator,
                                        dtype=torch.float64, device=device)
    else:
        noise = torch.as_tensor(random_tape[0], dtype=torch.float64, device=device)
        uniforms = torch.as_tensor(random_tape[1], dtype=torch.float64, device=device)
        if noise.shape != (steps, B, 2, 2) or uniforms.shape != (steps, B):
            raise ValueError("Random tape must have shapes (steps,B,2,2) and (steps,B).")
        if not bool(torch.isfinite(noise).all() & ((uniforms > 0) & (uniforms < 1)).all()):
            raise ValueError("Noise must be finite and validation uniforms in (0,1).")
    draws = torch.empty((B, steps-burnin, 4), dtype=torch.float64, device=device)
    accepts = torch.zeros(B, dtype=torch.int64, device=device)
    projection_rejects = torch.zeros_like(accepts)
    support_rejects = torch.zeros_like(accepts)
    for iteration in range(steps):
        nu = sigma*noise[iteration]
        if manifold:
            nu = _project_tangent(frame, nu)
            y, forward = _retract(frame, nu, theta, control)
        else:
            y = theta+nu
            forward = torch.isfinite(y).all(dim=(1, 2))
        in_support = torch.isfinite(y).all(dim=(1, 2)) & (y.square().sum(dim=(1, 2)) <= 100**2)
        valid = forward & in_support
        support_rejects += forward & ~in_support
        y = torch.where(valid[:, None, None], y, theta)
        if manifold:
            fy = _frame(y)
            vprime = _project_tangent(fy, theta-y)
            recovered, reverse = _retract(fy, vprime, y, control)
            reverse &= torch.linalg.matrix_norm(recovered-theta) <= control.projection_tol
            projection_rejects += ~forward | (valid & ~reverse)
            valid &= reverse
            correction = (nu.square().sum(dim=(1, 2))-vprime.square().sum(dim=(1, 2)))/(2*sigma**2)
            y = torch.where(valid[:, None, None], y, theta)
            fy = tuple(torch.where(valid[:, None] if z.ndim == 2 else valid[:, None, None], z, old)
                       for z, old in zip(fy, frame))
        else:
            fy, correction = None, 0.0
        # Substitute current states for invalid proposals before evaluating ETEL.
        # Failure of a numerical ETEL solve raises; only infeasibility gives -inf.
        ly = target(y, fy)
        ratio = ly-lt+correction
        if bool(torch.isnan(ratio).any()):
            raise RuntimeError("Undefined Metropolis acceptance ratio.")
        accepted = valid & (uniforms[iteration].log() < torch.minimum(ratio, torch.zeros_like(ratio)))
        theta = torch.where(accepted[:, None, None], y, theta)
        if manifold:
            frame = tuple(torch.where(accepted[:, None] if z.ndim == 2 else accepted[:, None, None], z, old)
                          for z, old in zip(fy, frame))
        lt = torch.where(accepted, ly, lt)
        accepts += accepted
        if iteration >= burnin:
            draws[:, iteration-burnin] = theta.transpose(1, 2).reshape(B, 4)
    return draws.cpu().numpy(), {
        "acceptance": accepts.cpu().numpy()/steps,
        "projection_rejects": projection_rejects.cpu().numpy(),
        "support_rejects": support_rejects.cpu().numpy(),
        "etel_evaluations": etel.evaluations,
        "cpu_fallbacks": etel.fallbacks,
        "transitions": steps,
        "retained": steps-burnin,
        "alpha": alpha if method == "RPETEL" else None,
    }


def sample_regression_batch(n, replicate_ids, rho, seed, steps, burnin,
                            device="auto", alpha_c=2.0, control=Control()):
    """Share each dataset across all three posteriors."""
    ids = list(replicate_ids)
    X, Y = make_data(n, ids, rho, seed)
    full, rank_one = initial_states(X, Y)
    posteriors, diagnostics = {}, {}
    for index, method in enumerate(METHODS):
        seeds = [int(np.random.SeedSequence([seed, n, int(rep), index+1]).generate_state(1)[0])
                 for rep in ids]
        initial = full if method == "Euclidean_Bayes" else rank_one
        posteriors[method], diagnostics[method] = regression_chain(
            X, Y, initial, method, steps, burnin, seeds, device, alpha_c, control)
    return posteriors, diagnostics


def scalar_summary(draws):
    """Summarize theta11-theta12 using type-1 quantiles and coda-style ESS."""
    draws = np.asarray(draws, dtype=float)
    if draws.ndim != 2 or draws.shape[1] != 4 or len(draws) < 2 or not np.isfinite(draws).all():
        raise ValueError("Expected at least two finite column-major 2x2 draws.")
    contrast = draws[:, 0]-draws[:, 2]
    q = np.quantile(contrast, [0.05, 0.95, 0.025, 0.975], method="inverted_cdf")
    return {
        "coverage90": float(q[0] <= TRUE_CONTRAST <= q[1]),
        "coverage95": float(q[2] <= TRUE_CONTRAST <= q[3]),
        "length90": float(q[1]-q[0]),
        "length95": float(q[3]-q[2]),
        "posterior_mean": float(contrast.mean()),
        "squared_error": float((contrast.mean()-TRUE_CONTRAST)**2),
        "ess": float(ess_coda(contrast)[0]),
    }


def print_summary(records):
    if not records:
        raise ValueError("No replications to summarize.")
    summary = {}
    print("Method              Cov90(%) Cov95(%) Length90 Length95      MSE  MeanESS MedianESS Accept")
    for method in METHODS:
        rows = [record[method] for record in records]
        mean = lambda name: float(np.mean([row[name] for row in rows]))
        result = {"replications": len(rows), "coverage90": 100*mean("coverage90"),
                  "coverage95": 100*mean("coverage95"), "length90": mean("length90"),
                  "length95": mean("length95"), "mse": mean("squared_error"),
                  "ess_mean": mean("ess"), "ess_median": float(np.median([row["ess"] for row in rows])),
                  "acceptance": mean("acceptance")}
        summary[method] = result
        print(f"{method:19s} {result['coverage90']:8.2f} {result['coverage95']:8.2f} "
              f"{result['length90']:8.5f} {result['length95']:8.5f} {result['mse']:8.5g} "
              f"{result['ess_mean']:8.1f} {result['ess_median']:9.1f} {result['acceptance']:6.3f}")
    print(f"Across {len(records)} independent datasets; ESS and lengths refer to theta11-theta12.")
    print("Coverage is in percent. Length and MSE use the original scale; ESS is not capped.")
    print("For the manuscript table, multiply length by 10 and MSE by 1000; use MeanESS.")
    if len(records) < 1000:
        print("This is a pilot run. Set Total_time=1000 for the full coverage experiment.")
    return summary


def run_coverage(n_values=(1000,), rho_values=(0.0, 0.3), total_time=1,
                 steps=12000, burnin=2000, batch_size=64, seed=123,
                 device="auto", alpha_c=2.0, control=Control()):
    """Return (Summary, Replications) containing scalar posterior summaries."""
    if int(total_time) != total_time or total_time < 1 or int(batch_size) != batch_size or batch_size < 1:
        raise ValueError("Replication count and batch size must be positive integers.")
    total_time, batch_size = int(total_time), int(batch_size)
    device = choose_device(device)
    Summary, Replications = {}, {}
    for n in n_values:
        for rho in rho_values:
            print(f"\nn={n}, rho={rho:g}, alpha={alpha_c:g}*log(n), retained={steps-burnin}", flush=True)
            start, records = time.perf_counter(), []
            for first in range(1, total_time+1, batch_size):
                ids = list(range(first, min(first+batch_size, total_time+1)))
                start_batch = time.perf_counter()
                posterior, diagnostics = sample_regression_batch(
                    n, ids, rho, seed, steps, burnin, device, alpha_c, control)
                for k, rep in enumerate(ids):
                    record = {method: {**scalar_summary(posterior[method][k]),
                                       "acceptance": float(diagnostics[method]["acceptance"][k])}
                              for method in METHODS}
                    record["replication"] = rep
                    records.append(record)
                elapsed = time.perf_counter()-start
                print(f"Replications {ids[0]}-{ids[-1]}: {time.perf_counter()-start_batch:.1f}s; "
                      f"estimated remaining {elapsed/ids[-1]*(total_time-ids[-1])/3600:.2f}h", flush=True)
                for method in METHODS:
                    d = diagnostics[method]
                    print(f"  {method}: acceptance {d['acceptance'].mean():.3f}; "
                          f"projection rejects {d['projection_rejects'].sum()}; "
                          f"CPU ETEL fallbacks {d['cpu_fallbacks']}/{d['etel_evaluations']}", flush=True)
                del posterior
            Summary[(n, rho)] = print_summary(records)
            Replications[(n, rho)] = records
    return Summary, Replications


def _density_nrd0(x):
    """Gaussian KDE with bw.nrd0 bandwidth and a 512-point grid."""
    x = np.asarray(x, dtype=float)
    sd = np.std(x, ddof=1)
    iqr = np.subtract(*np.quantile(x, [0.75, 0.25]))
    low = min(sd, iqr/1.34)
    if low <= 0:
        low = sd if sd > 0 else abs(x[0]) if x[0] else 1.0
    bandwidth = 0.9*low*len(x)**(-0.2)
    grid = np.linspace(x.min()-3*bandwidth, x.max()+3*bandwidth, 512)
    density = np.zeros(512)
    for first in range(0, len(x), 4096):
        z = (grid[:, None]-x[None, first:first+4096])/bandwidth
        density += np.exp(-0.5*z*z).sum(axis=1)
    return grid, density/(len(x)*bandwidth*math.sqrt(2*math.pi))


def plot_posteriors(cases):
    """cases contains (rho, posterior_dict) pairs."""
    import matplotlib.pyplot as plt
    if not cases:
        raise ValueError("No posteriors to plot.")
    fig, axes = plt.subplots(1, len(cases), figsize=(6*len(cases), 4.2), squeeze=False)
    labels = {"Euclidean_Bayes": "Euclidean Bayesian posterior",
              "Manifold_Bayes": "Manifold Bayesian posterior", "RPETEL": "Bayesian RPETEL posterior"}
    colors = {"Euclidean_Bayes": "#F8766D", "Manifold_Bayes": "#00BA38", "RPETEL": "#619CFF"}
    for ax, (rho, posterior) in zip(axes[0], cases):
        for method in ("Euclidean_Bayes", "Manifold_Bayes", "RPETEL"):
            samples = posterior[method][0]
            grid, density = _density_nrd0(samples[:, 0]-samples[:, 2])
            ax.plot(grid, density, color=colors[method], label=labels[method], linewidth=1.8)
        ax.axvline(TRUE_CONTRAST, color="0.4", linestyle=":", linewidth=1)
        ax.set(xlabel=r"$\theta_{11}-\theta_{12}$", ylabel="Density",
               title=f"rho = {rho:g}" + (" (correctly specified)" if rho == 0 else " (misspecified)"))
        ax.grid(False)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    plt.show()
    return fig


def validate_device(device="auto"):
    """Check CPU/CUDA agreement on fixed inputs."""
    device = choose_device(device)
    if device.type == "cpu":
        print("CPU selected. CUDA agreement and performance are not tested on this device.")
        return
    X, Y = make_data(100, [1, 2], rho=0.3, seed=81231)
    full, rank_one = initial_states(X, Y)
    rng = np.random.default_rng(81231)
    tape = (rng.standard_normal((80, 2, 2, 2)), rng.uniform(0.001, 0.999, (80, 2)))
    for method in METHODS:
        initial = full if method == "Euclidean_Bayes" else rank_one
        cpu, _ = regression_chain(X, Y, initial, method, 80, 20, [11, 12], "cpu", random_tape=tape)
        gpu, _ = regression_chain(X, Y, initial, method, 80, 20, [11, 12], device, random_tape=tape)
        if not np.allclose(cpu, gpu, rtol=1e-7, atol=1e-8):
            raise RuntimeError(f"CPU/CUDA check failed for {method}. Inspect precision before running coverage.")
    print("CPU/CUDA checks passed for all three methods on shared-noise test chains.")


# %% 2. Coverage simulation
RUN_COVERAGE = True
Total_time = 1000            # Datasets per setting.
n_values = (1000,)
rho_values = (0.0, 0.3)    # Correctly specified and misspecified likelihoods.
L = 12000                  # Number of transitions, excluding the initial state.
burnin = 2000              # Retains 10000 draws per method per replication.
ALPHA_C = 2.0              # alpha_n = ALPHA_C*log(n).
BATCH_SIZE = 128
SEED = 123
DEVICE = "auto"            # "auto", "cuda", "cuda:0", or "cpu".
CHECK_DEVICE = True
CPU_THREADS = 1

if __name__ == "__main__" and RUN_COVERAGE:
    torch.set_num_threads(CPU_THREADS)
    device = choose_device(DEVICE)
    print(f"Device: {device}; float64; batch size {BATCH_SIZE}.", flush=True)
    if device.type == "cuda":
        print(torch.cuda.get_device_name(device), flush=True)
    if CHECK_DEVICE:
        validate_device(device)
    Summary, Replications = run_coverage(
        n_values, rho_values, Total_time, L, burnin, BATCH_SIZE, SEED, device, ALPHA_C)


# %% 3. Drawing graphs
RUN_GRAPH = False
GRAPH_N = 1000
GRAPH_RHO_VALUES = (0.0, 0.3)
GRAPH_L = 7000
GRAPH_BURNIN = 2000
GRAPH_ALPHA_C = 2.0
GRAPH_SEED = 27112026
GRAPH_DEVICE = "auto"

if __name__ == "__main__" and RUN_GRAPH:
    torch.set_num_threads(1)
    Graph_posteriors, Graph_diagnostics = {}, {}
    for rho in GRAPH_RHO_VALUES:
        posterior, diagnostics = sample_regression_batch(
            GRAPH_N, [1], rho, GRAPH_SEED, GRAPH_L, GRAPH_BURNIN, GRAPH_DEVICE, GRAPH_ALPHA_C)
        Graph_posteriors[rho] = posterior
        Graph_diagnostics[rho] = diagnostics
    Figure = plot_posteriors(list(Graph_posteriors.items()))
