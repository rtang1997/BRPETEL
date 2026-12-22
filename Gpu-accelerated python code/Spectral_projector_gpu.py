# %% 1. Common functions and numerical routines
# Rank-two spectral projectors.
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



# Geometry: rank-two orthogonal projectors in R^(3 x 3).
Sigma0 = np.full((3, 3), 0.1)
np.fill_diagonal(Sigma0, [1.0, 1.2, 0.3])
Sigma_true = Sigma0/2 + np.eye(3)/6
_, _u = np.linalg.eigh(Sigma_true)
theta_true = _u[:, 1:] @ _u[:, 1:].T
METHODS = ("RPETEL", "Gibbs", "MVN-IW")


def vec(A):
    return np.swapaxes(A, -1, -2).reshape(*np.asarray(A).shape[:-2], 9)


def unvec(a):
    return np.asarray(a).reshape(*np.asarray(a).shape[:-1], 3, 3).swapaxes(-1, -2)


def projector_frame(P):
    _, U = torch.linalg.eigh((P + P.transpose(-1, -2))/2)
    return U[..., 1:], U[..., 0]


def tangent_projection(M, frame):
    U, z = frame
    a = (U.transpose(-1, -2) @ ((M + M.transpose(-1, -2))/2) @ z[..., None]).squeeze(-1)
    v = (U @ a[..., None]).squeeze(-1)
    return v[..., :, None]*z[..., None, :] + z[..., :, None]*v[..., None, :]


def inverse_tangent_chart(P, increment, frame=None):
    U, z = projector_frame(P) if frame is None else frame
    a = (U.transpose(-1, -2) @ increment @ z[..., None]).squeeze(-1)
    q = (a*a).sum(-1)
    valid = torch.isfinite(q) & (q < 0.25)
    # cos(angle)^2 is the branch equal to one at the chart center.
    cosine = torch.sqrt((1 + torch.sqrt((1-4*q).clamp_min(0)))/2)
    new_normal = cosine[..., None]*z - (U @ a[..., None]).squeeze(-1)/cosine[..., None]
    new_normal = new_normal/torch.linalg.vector_norm(new_normal, dim=-1, keepdim=True)
    eye = torch.eye(3, dtype=P.dtype, device=P.device)
    candidate = eye - new_normal[..., :, None]*new_normal[..., None, :]
    return torch.where(valid[..., None, None], candidate, P), valid


def spectral_scores(X, frame):
    U, z = frame
    return -math.sqrt(2)*(X @ U)*(X @ z[..., None])


def spectral_risk(P, Sigma):
    return -(P*Sigma).sum(dim=(-1, -2))


def spectral_initial(X):
    Sigma = np.swapaxes(X, -1, -2) @ X/X.shape[1]
    _, U = np.linalg.eigh(Sigma)
    return U[..., 1:] @ U[..., 1:].swapaxes(-1, -2)


# One data stream per replication.
def generate_data(n, ids, seed):
    if n < 10 or int(n) != n:
        raise ValueError("n must be an integer >= 10.")
    data = []
    for rep in ids:
        rng = np.random.default_rng(np.random.SeedSequence([seed, n, int(rep), 1]))
        normal = rng.multivariate_normal(np.zeros(3), Sigma0, n)
        uniform = rng.uniform(-1, 1, (n, 3))
        mask = rng.uniform(size=n) > 0.5
        normal[mask] = uniform[mask]
        data.append(normal)
    return np.stack(data)


def random_tape(steps, ids, n, seed, stream, device):
    noise = torch.empty((steps, len(ids), 3, 3), dtype=torch.float64, device=device)
    uniforms = torch.empty((steps, len(ids)), dtype=torch.float64, device=device)
    for k, rep in enumerate(ids):
        value = int(np.random.SeedSequence([seed, n, int(rep), stream]).generate_state(1)[0])
        generator = torch.Generator(device=device).manual_seed(value)
        noise[:, k] = torch.randn((steps, 3, 3), dtype=torch.float64, device=device, generator=generator)
        generator = torch.Generator(device=device).manual_seed(value+2147483647)
        uniforms[:, k] = torch.rand(steps, dtype=torch.float64, device=device, generator=generator)
    return noise, uniforms


@torch.no_grad()
def sample_spectral(X, steps, burnin, robust, ids, seed=27112026,
                    device="auto", beta=0.95, control=Control(), tape=None):
    """Batched RRWM; retain states burnin,...,steps-1.

    Project isotropic ambient noise onto the tangent plane.
    Forward/reverse chart Jacobians and Gaussian normalizers cancel."""
    if burnin < 0 or steps-burnin < 20:
        raise ValueError("Retain at least 20 draws; require 0 <= burnin <= steps-20.")
    device = choose_device(device)
    P = torch.as_tensor(spectral_initial(np.asarray(X)), dtype=torch.float64, device=device)
    X = torch.as_tensor(X, dtype=torch.float64, device=device)
    B, n, _ = X.shape
    if len(ids) != B:
        raise ValueError("Provide one replication ID per chain.")
    Sigma = X.transpose(-1, -2) @ X/n
    sigma = 0.15/math.sqrt(n/500)
    alpha = 2*math.log(n)
    etel = BatchedETEL(control)
    frame = projector_frame(P)
    def target(A, fr):
        risk = spectral_risk(A, Sigma)
        return etel(spectral_scores(X, fr))-alpha*risk if robust else -beta*n*risk
    current = target(P, frame)
    if not bool(torch.isfinite(current).all()):
        raise RuntimeError("The initial projector has no finite positive posterior density.")
    if tape is None:
        noise, uniforms = random_tape(steps, ids, n, seed, 11 if robust else 12, device)
    else:
        noise, uniforms = [torch.as_tensor(a, dtype=torch.float64, device=device) for a in tape]
        if noise.shape != (steps, B, 3, 3) or uniforms.shape != (steps, B):
            raise ValueError("Unexpected random-tape dimensions.")
    draws = torch.empty((B, steps-burnin, 9), dtype=torch.float64, device=device)
    accepted_count = torch.zeros(B, dtype=torch.int64, device=device)
    for t in range(steps):
        if t >= burnin:
            draws[:, t-burnin] = P.transpose(-1, -2).reshape(B, 9)
        v = tangent_projection(sigma*noise[t], frame)
        y, valid = inverse_tangent_chart(P, v, frame)
        fy = projector_frame(y)
        reverse_v = tangent_projection(P-y, fy)
        recovered, reverse_valid = inverse_tangent_chart(y, reverse_v, fy)
        valid &= reverse_valid & (torch.linalg.matrix_norm(recovered-P) <= 1e-6)
        # Evaluate invalid proposals at the current state, then reject them.
        y = torch.where(valid[:, None, None], y, P)
        fy = tuple(torch.where(valid[:, None] if z.ndim == 2 else valid[:, None, None], z, old)
                   for z, old in zip(fy, frame))
        proposal = target(y, fy)
        ratio = proposal-current + ((v*v).sum((1, 2))-(reverse_v*reverse_v).sum((1, 2)))/(2*sigma*sigma)
        ratio = torch.where(valid, ratio, torch.full_like(ratio, -torch.inf))
        if bool(torch.isnan(ratio).any()):
            raise RuntimeError("Undefined Metropolis acceptance ratio.")
        accept = valid & (torch.log(uniforms[t]) < torch.minimum(ratio, torch.zeros_like(ratio)))
        P = torch.where(accept[:, None, None], y, P)
        frame = tuple(torch.where(accept[:, None] if z.ndim == 2 else accept[:, None, None], z, old)
                      for z, old in zip(fy, frame))
        current = torch.where(accept, proposal, current)
        accepted_count += accept
    return draws.cpu().numpy(), {"acceptance": accepted_count.cpu().numpy()/steps,
                                "etel_evaluations": etel.evaluations,
                                "cpu_fallbacks": etel.fallbacks}


@torch.no_grad()
def sample_inverse_wishart(X, draws, ids, seed=27112026, device="auto", draw_batch=256):
    """Independent IW(n+4, I+X'X) draws using Bartlett factors."""
    if draws < 20 or draw_batch < 1:
        raise ValueError("Use at least 20 IW draws and a positive draw_batch.")
    device = choose_device(device)
    B, n, _ = X.shape
    S = np.swapaxes(X, -1, -2) @ X + np.eye(3)
    LS = torch.linalg.cholesky(torch.as_tensor(S, dtype=torch.float64, device=device))
    rngs = [np.random.default_rng(np.random.SeedSequence([seed, n, int(rep), 13])) for rep in ids]
    result = np.empty((B, draws, 9))
    # Keep RNG order independent of draw_batch.
    factors = np.zeros((B, draws, 3, 3))
    for k, rng in enumerate(rngs):
        for j in range(3):
            factors[k, :, j, j] = np.sqrt(rng.chisquare(n+4-j, draws))
        factors[k, :, 1, 0] = rng.standard_normal(draws)
        factors[k, :, 2, 0] = rng.standard_normal(draws)
        factors[k, :, 2, 1] = rng.standard_normal(draws)
    for first in range(0, draws, draw_batch):
        last = min(first+draw_batch, draws)
        A = torch.as_tensor(factors[:, first:last], dtype=torch.float64, device=device)
        # V = LS A^{-T}; V V' follows IW(df,S).
        Vt = torch.linalg.solve_triangular(A, LS.transpose(-1, -2)[:, None].expand(B, last-first, 3, 3), upper=False)
        covariance = Vt.transpose(-1, -2) @ Vt
        _, U = torch.linalg.eigh(covariance)
        P = U[..., 1:] @ U[..., 1:].transpose(-1, -2)
        result[:, first:last] = P.transpose(-1, -2).reshape(B, last-first, 9).cpu().numpy()
    return result


def r_sorted_quantile(values, probability):
    """Order statistic at one-based rank floor(length*probability), at least 1.

    Type-1 empirical quantiles instead use ceiling(length*probability)."""
    a = np.asarray(values)
    index = int(len(a)*probability)-1
    if index < 0:
        raise ValueError("Too few retained draws for the R order-statistic cutoff.")
    return np.partition(a, index, axis=0)[index]


def summarize_posterior(draws, truth=theta_true):
    """Coverage and unscaled lengths of 95% diagonal-entry intervals."""
    draws = np.asarray(draws)
    if draws.ndim != 2 or draws.shape[1] != 9 or len(draws) < 40 or not np.isfinite(draws).all():
        raise ValueError("Provide at least 40 finite, columnwise-vectorized projector draws for the 2.5% order-statistic cutoff.")
    lower = r_sorted_quantile(draws[:, [0, 4, 8]], 0.025)
    upper = r_sorted_quantile(draws[:, [0, 4, 8]], 0.975)
    out = {}
    for j in range(3):
        out[f"P{j+1}{j+1}_95"] = float(lower[j] <= truth[j, j] <= upper[j])
        out[f"length_P{j+1}{j+1}_95"] = float(upper[j]-lower[j])
    return out


def print_summary(records):
    summary = []
    print("\n95% intervals: coverage (%) and mean length x100")
    print("P11 = theta_1; P22 = theta_5; P33 = theta_9 (columnwise vectorization).")
    print("n      Method     Replications    P11: Cov. Length    P22: Cov. Length    P33: Cov. Length")
    for n in sorted({row["n"] for row in records}):
        for method in METHODS:
            rows = [row for row in records if row["n"] == n and row["method"] == method]
            if not rows:
                continue
            result = {"n": n, "method": method, "replications": len(rows)}
            cells = []
            for j in (1, 2, 3):
                coverage = 100*np.mean([row[f"P{j}{j}_95"] for row in rows])
                length = 100*np.mean([row[f"length_P{j}{j}_95"] for row in rows])
                result[f"P{j}{j}_coverage"] = float(coverage)
                result[f"P{j}{j}_length_x100"] = float(length)
                cells.append(f"{coverage:6.2f} {length:6.2f}")
            print(f"{n:<6d} {method:<10s} {len(rows):<13d} " + "      ".join(cells))
            summary.append(result)
    return summary


def run_coverage(total_time, n_values, steps_rp, steps_gibbs, burnin_rp, burnin_gibbs,
                 iw_draws, batch_size=64, seed=27112026, device="auto", beta=0.95):
    device = choose_device(device)
    if total_time < 1 or batch_size < 1:
        raise ValueError("Use positive total_time and batch_size.")
    records = []
    for n in n_values:
        for first in range(1, total_time+1, batch_size):
            ids = list(range(first, min(first+batch_size, total_time+1)))
            started = time.perf_counter()
            X = generate_data(n, ids, seed)
            rp, diagnostics = sample_spectral(X, steps_rp, burnin_rp, True, ids, seed, device)
            gibbs, _ = sample_spectral(X, steps_gibbs, burnin_gibbs, False, ids, seed, device, beta)
            iw = sample_inverse_wishart(X, iw_draws, ids, seed, device)
            for k, rep in enumerate(ids):
                for method, samples in zip(METHODS, (rp, gibbs, iw)):
                    records.append({"n": n, "replicate": rep, "method": method,
                                    **summarize_posterior(samples[k])})
            print(f"n={n}, replications {ids[0]}-{ids[-1]}: {time.perf_counter()-started:.1f}s; "
                  f"RETEL CPU fallbacks {diagnostics['cpu_fallbacks']}/{diagnostics['etel_evaluations']}", flush=True)
    print_summary(records)
    return records


def plot_example(n, steps_rp, steps_gibbs, burnin_rp, burnin_gibbs, iw_draws,
                 seed=27112026, device="auto", beta=0.95):
    import matplotlib.pyplot as plt
    from scipy.stats import gaussian_kde
    X = generate_data(n, [1], seed)
    rp, _ = sample_spectral(X, steps_rp, burnin_rp, True, [1], seed, device)
    gibbs, _ = sample_spectral(X, steps_gibbs, burnin_gibbs, False, [1], seed, device, beta)
    iw = sample_inverse_wishart(X, iw_draws, [1], seed, device)
    colors = ("#159447", "#2468B4", "#E07A20")
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.5), constrained_layout=True)
    for ax, coordinate, label, truth in zip(axes, (0, 4, 8), ("P11", "P22", "P33"), np.diag(theta_true)):
        all_values = np.concatenate([a[0, :, coordinate] for a in (rp, gibbs, iw)])
        lower, upper = np.quantile(all_values, [0.002, 0.998])
        grid = np.linspace(max(0, lower-0.15*(upper-lower)), min(1, upper+0.15*(upper-lower)), 500)
        for method, values, color in zip(METHODS, (rp, gibbs, iw), colors):
            ax.plot(grid, gaussian_kde(values[0, :, coordinate])(grid), color=color, lw=1.7, label=method)
        ax.axvline(truth, color="0.45", linestyle="--", linewidth=1.2, label="Truth")
        ax.set(xlabel=label, ylabel="Posterior density")
        ax.spines[["top", "right"]].set_visible(False)
    axes[-1].legend(frameon=False)
    fig.suptitle(f"Spectral projector, n={n}")
    plt.show()
    return fig


def validate_device(device="auto"):
    """Check CPU/CUDA agreement on fixed inputs."""
    device = choose_device(device)
    if device.type == "cpu":
        print("CPU execution: CUDA timing and numerical checks require a CUDA host.")
        return
    X = generate_data(100, [1, 2], 331)
    rng = np.random.default_rng(721)
    tape = (rng.normal(size=(70, 2, 3, 3)), rng.uniform(size=(70, 2)))
    for robust in (False, True):
        cpu, _ = sample_spectral(X, 70, 20, robust, [1, 2], device="cpu", tape=tape)
        gpu, _ = sample_spectral(X, 70, 20, robust, [1, 2], device=device, tape=tape)
        if not np.allclose(cpu, gpu, rtol=1e-6, atol=1e-8):
            raise RuntimeError("CPU/CUDA test chains differ; inspect precision before a long run.")
    print("CPU/CUDA shared-input checks passed for spectral RRWM.")


# %% 2. Coverage simulation
RUN_COVERAGE = True
Total_time = 1000
n_values = (500,1000)
L_RPETEL = 10000
L_Gibbs = 10000
burnin_RPETEL = 2000
burnin_Gibbs = 2000
N_IW = 10000
beta = 0.95               # Fixed calibrated learning rate.
BATCH_SIZE = 128
seed = 27112026
DEVICE = "auto"
CHECK_DEVICE = True
CPU_THREADS = 1

if __name__ == "__main__" and RUN_COVERAGE:
    torch.set_num_threads(CPU_THREADS)
    device = choose_device(DEVICE)
    print(f"Spectral projector: {device}, float64, up to {BATCH_SIZE} replications per batch.")
    if device.type == "cuda":
        print(torch.cuda.get_device_name(device))
    if CHECK_DEVICE:
        validate_device(device)
    Replications = run_coverage(Total_time, n_values, L_RPETEL, L_Gibbs,
                               burnin_RPETEL, burnin_Gibbs, N_IW, BATCH_SIZE, seed, device, beta)


# %% 3. Drawing graphs
RUN_GRAPH = False
n_graph = 500
L_RPETEL_graph = 10000
L_Gibbs_graph = 10000
burnin_RPETEL_graph = 2000
burnin_Gibbs_graph = 2000
N_IW_graph = 10000
beta_graph = 0.95
seed_graph = 27112026
DEVICE_graph = "auto"

if __name__ == "__main__" and RUN_GRAPH:
    torch.set_num_threads(1)
    Figure = plot_example(n_graph, L_RPETEL_graph, L_Gibbs_graph,
                          burnin_RPETEL_graph, burnin_Gibbs_graph, N_IW_graph,
                          seed_graph, DEVICE_graph, beta_graph)
