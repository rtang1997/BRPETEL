# %% 1. Common functions and numerical routines
# DTI arithmetic and Bures--Wasserstein means.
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




# DTI loss functions, symmetric tangent coordinates, and posterior samplers.
from pathlib import Path
import warnings


def sym(A):
    return (A + A.transpose(-1, -2)) / 2


def symmetric_basis(device="cpu"):
    """Orthonormal symmetric-matrix basis in column-major order."""
    matrices = []
    for j in range(3):
        for i in range(j, 3):
            A = torch.zeros((3, 3), dtype=torch.float64, device=device)
            A[i, j] = A[j, i] = 1.0 if i == j else 1 / math.sqrt(2)
            matrices.append(A.T.reshape(-1))
    return torch.stack(matrices, dim=1)


def matrix_coordinates(A, basis):
    return A.transpose(-1, -2).reshape(*A.shape[:-2], 9) @ basis


def coordinates_matrix(z, basis):
    return (z @ basis.T).reshape(*z.shape[:-1], 3, 3).transpose(-1, -2)


def matrix_sqrt(A):
    eig, vectors = torch.linalg.eigh(sym(A))
    # The argument is positive (semi)definite. Clamping only removes roundoff.
    return (vectors * eig.clamp_min(0).sqrt().unsqueeze(-2)) @ vectors.transpose(-1, -2)


def load_dti(data_file="DTI.Rdata"):
    """Read Xtotal from Rdata; requires pyreadr or Rscript."""
    path = Path(data_file).expanduser()
    if not path.exists() and not path.is_absolute():
        base = Path(globals().get("__file__", ".")).resolve().parent
        if (base / path).exists():
            path = base / path
    if not path.exists():
        raise FileNotFoundError("Set DATA_FILE to the path of DTI.Rdata.")
    try:
        import pyreadr
    except ImportError:
        rscript = shutil.which("Rscript")
        if rscript is None:
            raise RuntimeError("Install pyreadr or put Rscript on PATH to read DTI.Rdata.")
        code = ('args<-commandArgs(TRUE);load(args[1]);'
                'if(!exists("Xtotal"))stop("Xtotal missing");'
                'write.table(Xtotal,stdout(),row.names=FALSE,col.names=FALSE)')
        answer = subprocess.run([rscript, "--vanilla", "-e", code, str(path)],
                                check=True, text=True, capture_output=True)
        flat = np.fromstring(answer.stdout, sep=" ").reshape(-1, 9)
    else:
        contents = pyreadr.read_r(str(path))
        if "Xtotal" not in contents:
            raise ValueError("DTI.Rdata must contain Xtotal.")
        flat = np.asarray(contents["Xtotal"], dtype=np.float64)
    X = flat.reshape(-1, 3, 3).transpose(0, 2, 1)
    if (not np.isfinite(X).all() or
            not np.allclose(X, X.transpose(0, 2, 1), atol=1e-8, rtol=1e-8) or
            np.linalg.eigvalsh(X).min() <= 0):
        raise ValueError("Xtotal must contain finite symmetric positive-definite tensors.")
    return (X + X.transpose(0, 2, 1)) / 2


def empirical_truth(population, kind, device="cpu", max_iter=200, tol=1e-8):
    """Full-data empirical risk minimizer used as the resampling target."""
    if kind == "extrinsic":
        return np.asarray(population).mean(axis=0)
    if kind != "intrinsic":
        raise ValueError("TYPE must be 'intrinsic' (BW) or 'extrinsic'.")
    X = torch.as_tensor(population, dtype=torch.float64, device=choose_device(device))[None]
    truth, converged = bw_barycenter_batch(X, max_iter=max_iter, tol=tol)
    if not bool(converged.all()):
        raise RuntimeError("Full-data BW reference did not converge; increase max_iter in empirical_truth().")
    return truth[0].cpu().numpy()


class DTILoss:
    def __init__(self, X, kind, basis):
        if kind not in ("intrinsic", "extrinsic"):
            raise ValueError("Unknown DTI mean type.")
        self.X, self.kind, self.basis = X, kind, basis
        self.traceX = torch.diagonal(X, dim1=-2, dim2=-1).sum(-1)
        self.rootX = matrix_sqrt(X) if kind == "intrinsic" else None

    def __call__(self, theta):
        """Return moments of shape (B,n,6) and B risks."""
        if self.kind == "extrinsic":
            delta = theta[:, None] - self.X
            return matrix_coordinates(2 * delta, self.basis), (delta * delta).sum((-1, -2)).mean(1)
        middle = sym(self.rootX @ theta[:, None] @ self.rootX)
        eig, vectors = torch.linalg.eigh(middle)
        inverse = (vectors * eig.clamp_min(1e-8).rsqrt().unsqueeze(-2)) @ vectors.transpose(-1, -2)
        grad = torch.eye(3, dtype=theta.dtype, device=theta.device) - self.rootX @ inverse @ self.rootX
        risk = (self.traceX + torch.diagonal(theta, dim1=-2, dim2=-1).sum(-1)[:, None]
                - 2 * eig.clamp_min(0).sqrt().sum(-1)).mean(1)
        return matrix_coordinates(grad, self.basis), risk

    def initial(self):
        if self.kind == "extrinsic":
            return self.X.mean(1)
        theta = torch.eye(3, dtype=self.X.dtype, device=self.X.device).expand(len(self.X), 3, 3).clone() * 2
        for _ in range(200):
            moments, _ = self(theta)
            theta = sym(theta - 0.1 * coordinates_matrix(moments.mean(1), self.basis))
            eig, vectors = torch.linalg.eigh(theta)
            theta = (vectors * eig.clamp_min(0).unsqueeze(-2)) @ vectors.transpose(-1, -2)
        return theta


@torch.no_grad()
def rp_sampler(loss, initial, covariance, steps, burnin, seeds, control=Control(), random_tape=None):
    """Fixed-covariance random walk on SPD(3).

    Compute states 0,...,steps; retain states burnin,...,steps-1."""
    if not 0 <= burnin < steps or steps - burnin < 8:
        raise ValueError("Require at least eight retained states, and 0 <= burnin < steps.")
    B, device = len(initial), initial.device
    covariance = torch.as_tensor(covariance, dtype=torch.float64, device=device)
    if covariance.ndim == 2:
        covariance = covariance.expand(B, 6, 6)
    chol, info = torch.linalg.cholesky_ex(sym(covariance))
    if bool((info != 0).any()):
        raise RuntimeError("Pilot covariance is not positive definite; increase PILOT_STEPS or adjust its proposal scale.")
    if random_tape is None:
        noise = torch.empty((steps, B, 6), dtype=torch.float64, device=device)
        uniforms = torch.empty((steps, B), dtype=torch.float64, device=device)
        for k, seed in enumerate(seeds):
            gen = torch.Generator(device=device).manual_seed(int(seed))
            noise[:, k] = torch.randn((steps, 6), generator=gen, dtype=torch.float64, device=device)
            uniforms[:, k] = torch.rand(steps, generator=gen, dtype=torch.float64, device=device)
    else:
        noise, uniforms = [torch.as_tensor(t, dtype=torch.float64, device=device) for t in random_tape]
        if noise.shape != (steps, B, 6) or uniforms.shape != (steps, B):
            raise ValueError("Unexpected random-tape dimensions.")
    theta = initial.clone()
    if not bool((torch.linalg.eigvalsh(theta)[:, 0] > 0).all()):
        raise RuntimeError("The initial tensor is not strictly positive definite.")
    etel = BatchedETEL(control)
    alpha = 2 * math.log(loss.X.shape[1])
    def target(point):
        G, risk = loss(point)
        return etel(G) - alpha * risk
    logp = target(theta)
    if not bool(torch.isfinite(logp).all()):
        raise RuntimeError("The initial tensor does not have positive finite RPETEL density.")
    draws = torch.empty((B, steps - burnin, 3, 3), dtype=torch.float64, device=device)
    accepted_count = torch.zeros(B, dtype=torch.int64, device=device)
    for iteration in range(steps):
        if iteration >= burnin:
            draws[:, iteration - burnin] = theta
        z = (chol @ noise[iteration, :, :, None]).squeeze(-1)
        proposal = sym(theta + coordinates_matrix(z, loss.basis))
        valid = torch.linalg.eigvalsh(proposal)[:, 0] > 0
        proposal = torch.where(valid[:, None, None], proposal, theta)
        logq = target(proposal)
        ratio = torch.where(valid, logq - logp, torch.full_like(logp, -torch.inf))
        if bool(torch.isnan(ratio).any()):
            raise RuntimeError("Undefined RPETEL acceptance ratio.")
        accept = valid & (torch.log(uniforms[iteration]) < torch.minimum(ratio, torch.zeros_like(ratio)))
        theta = torch.where(accept[:, None, None], proposal, theta)
        logp = torch.where(accept, logq, logp)
        accepted_count += accept
    return draws, {"acceptance": accepted_count.cpu().numpy() / steps,
                   "etel_evaluations": etel.evaluations, "cpu_fallbacks": etel.fallbacks}


def sample_covariance(z):
    centered = z - z.mean(1, keepdim=True)
    return centered.transpose(1, 2) @ centered / (z.shape[1] - 1)


def bartlett(df, sample_count=None):
    """Bartlett factor of a 3x3 Wishart matrix."""
    df = torch.as_tensor(df)
    shape = df.shape if sample_count is None else (*df.shape, sample_count)
    degrees = df if sample_count is None else df[..., None].expand(shape)
    offset = torch.arange(3, dtype=df.dtype, device=df.device)
    diagonal = torch.distributions.Gamma((degrees[..., None] - offset) / 2, 0.5).sample().sqrt()
    A = torch.zeros((*shape, 3, 3), dtype=df.dtype, device=df.device)
    A[..., range(3), range(3)] = diagonal
    normals = torch.randn((*shape, 3), dtype=df.dtype, device=df.device)
    A[..., 1, 0], A[..., 2, 0], A[..., 2, 1] = normals.unbind(-1)
    return A


def inverse_wishart(df, scale):
    L = torch.linalg.cholesky(sym(scale))
    A = bartlett(df)
    T = torch.linalg.solve_triangular(A, L.transpose(-1, -2), upper=False)
    return sym(T.transpose(-1, -2) @ T)


def wishart_draws(mean, df, count):
    L = torch.linalg.cholesky(sym(mean / df[:, None, None]))
    A = bartlett(df, count)
    LA = L[:, None] @ A
    return sym(LA @ LA.transpose(-1, -2))


def wishart_logdensity(theta, df, SumX, sumlogdet, n):
    """Wishart log-likelihood parameterized by mean theta and df."""
    logdet = torch.linalg.slogdet(theta)[1] - 3 * torch.log(df)
    trace = torch.diagonal(torch.linalg.solve(theta, SumX), dim1=-2, dim2=-1).sum(-1)
    return (-df * n * logdet / 2 - n * df * 3 * math.log(2) / 2
            - n * torch.mvlgamma(df / 2, 3) + (df - 4) * sumlogdet / 2 - df * trace / 2)


@torch.no_grad()
def wishart_posterior(X, steps=600, burnin=300, seed=27112026):
    if not 0 <= burnin < steps:
        raise ValueError("Require 0 <= WISHART_BURNIN < WISHART_STEPS.")
    B, n = X.shape[:2]
    SumX = X.sum(1)
    sumlogdet = torch.linalg.slogdet(X)[1].sum(1)
    df = torch.full((B,), 20.0, dtype=X.dtype, device=X.device)
    matrices = torch.empty((B, steps - burnin, 3, 3), dtype=X.dtype, device=X.device)
    dfs = torch.empty((B, steps - burnin), dtype=X.dtype, device=X.device)
    accepted_count = torch.zeros(B, dtype=torch.int64, device=X.device)
    # Gamma RNG streams depend on batch size.
    cuda_devices = [X.device.index or 0] if X.device.type == "cuda" else []
    with torch.random.fork_rng(devices=cuda_devices):
        torch.manual_seed(int(seed))
        if X.device.type == "cuda":
            torch.cuda.manual_seed(int(seed))
        for iteration in range(steps):
            theta = inverse_wishart(n * df + 5, df[:, None, None] * SumX + torch.eye(3, dtype=X.dtype, device=X.device))
            # Retain the degrees of freedom used for this conditional draw.
            if iteration >= burnin:
                matrices[:, iteration - burnin] = theta
                dfs[:, iteration - burnin] = df
            proposal = df + 0.2 * torch.randn_like(df)
            valid = (proposal >= 5) & (proposal <= 50)
            safe_proposal = proposal.clamp(5, 50)
            ratio = (wishart_logdensity(theta, safe_proposal, SumX, sumlogdet, n)
                     - wishart_logdensity(theta, df, SumX, sumlogdet, n))
            accept = valid & (torch.rand_like(df).log() <= torch.minimum(ratio, torch.zeros_like(ratio)))
            df = torch.where(accept, proposal, df)
            accepted_count += accept
    return matrices, dfs, accepted_count.cpu().numpy() / steps


@torch.no_grad()
def bw_barycenter_batch(X, max_iter=100, tol=1e-6):
    """Bures--Wasserstein fixed-point iteration.

    X has shape (batch, draws, 3, 3). Stop when the absolute Frobenius
    norm of the change is below tol."""
    if max_iter < 1 or tol <= 0:
        raise ValueError("Check barycenter iteration controls.")
    sigma = X.mean(1)
    done = torch.zeros(len(X), dtype=torch.bool, device=X.device)
    for _ in range(max_iter):
        root = matrix_sqrt(sigma)
        candidate = sym(matrix_sqrt(root[:, None] @ X @ root[:, None]).mean(1))
        newly_done = torch.linalg.matrix_norm(candidate - sigma) < tol
        sigma = torch.where(done[:, None, None], sigma, candidate)
        done |= newly_done
        if bool(done.all()):
            break
    return sigma, done


@torch.no_grad()
def transform_bw(matrices, dfs, count=3000, chunk_size=8, max_iter=100, tol=1e-6, seed=27112027):
    if count < 2 or chunk_size < 1:
        raise ValueError("Check BARYCENTER_DRAWS and BARYCENTER_BATCH_SIZE.")
    flat = matrices.reshape(-1, 3, 3)
    flat_df = dfs.reshape(-1)
    output = torch.empty_like(flat)
    nonconverged = 0
    cuda_devices = [matrices.device.index or 0] if matrices.device.type == "cuda" else []
    with torch.random.fork_rng(devices=cuda_devices):
        torch.manual_seed(int(seed))
        if matrices.device.type == "cuda":
            torch.cuda.manual_seed(int(seed))
        for start in range(0, len(flat), chunk_size):
            stop = min(start + chunk_size, len(flat))
            samples = wishart_draws(flat[start:stop], flat_df[start:stop], count)
            output[start:stop], converged = bw_barycenter_batch(samples, max_iter, tol)
            nonconverged += int((~converged).sum().cpu())
    if nonconverged:
        warnings.warn(f"{nonconverged} BW transformations reached the iteration limit; "
                      "the final iterates are returned, as in DTI.R. Increase BARYCENTER_MAX_ITER.")
    return output.reshape_as(matrices), nonconverged


def tensor_functionals(draws):
    eig = np.linalg.eigvalsh(draws)
    fa = np.sqrt(1.5 * ((eig - eig.mean(-1, keepdims=True)) ** 2).sum(-1) / (eig * eig).sum(-1))
    return np.stack((fa, eig.sum(-1), eig[..., -1]), axis=-1)


def posterior_summary(draws, truth):
    """Type-1 empirical quantiles: the inverse empirical distribution function."""
    values = tensor_functionals(draws)
    target = tensor_functionals(truth)
    quantiles = np.quantile(values, [0.025, 0.05, 0.95, 0.975], axis=0, method="inverted_cdf")
    return {"coverage90": ((quantiles[1] <= target) & (target <= quantiles[2])).astype(float),
            "coverage95": ((quantiles[0] <= target) & (target <= quantiles[3])).astype(float),
            "length90": quantiles[2] - quantiles[1], "length95": quantiles[3] - quantiles[0],
            "mse": (values.mean(0) - target) ** 2}


def print_summary(records):
    if not records:
        raise ValueError("No replications to summarize.")
    summary = {}
    print("\nNominal 95% intervals; coverage (%) and mean length on the original scale.")
    print("Method             Summary          Coverage95   MeanLength95")
    for method in ("RPETEL", "Wishart Modeling"):
        selected = [row["summary"] for row in records if row["method"] == method]
        if not selected:
            continue
        coverage = 100*np.mean([row["coverage95"] for row in selected], axis=0)
        length = np.mean([row["length95"] for row in selected], axis=0)
        summary[method] = {"coverage95": coverage, "length95": length,
                           "replications": len(selected)}
        for k, label in enumerate(("FA", "Trace", "Max eigenvalue")):
            print(f"{method:18s} {label:16s} {coverage[k]:10.3f} {length[k]:14.6g}")
    return summary


def data_batch(population, ids, n, seed):
    return np.stack([population[np.random.default_rng(seed + int(i)).integers(0, len(population), n)] for i in ids])


@torch.no_grad()
def run_batch(X, kind="intrinsic", device="auto", pilot_steps=2000, pilot_burnin=500,
              steps=10000, burnin=1000, wishart_steps=600, wishart_burnin=300,
              barycenter_draws=3000, barycenter_batch=8, barycenter_max_iter=100,
              barycenter_tol=1e-6, seed=27112026, ids=None, control=Control()):
    device = choose_device(device)
    X = torch.as_tensor(X, dtype=torch.float64, device=device)
    ids = list(range(len(X))) if ids is None else list(ids)
    basis = symmetric_basis(device)
    loss = DTILoss(X, kind, basis)
    initial = loss.initial()
    pilot, pilot_diagnostics = rp_sampler(loss, initial, 0.018 ** 2 * torch.eye(6, dtype=X.dtype, device=device),
                                           pilot_steps, pilot_burnin, [seed + 100000 + i for i in ids], control)
    pilot_covariance = sample_covariance(matrix_coordinates(pilot, basis))
    del pilot
    rp, rp_diagnostics = rp_sampler(loss, initial, 1.1 ** 2 * pilot_covariance, steps, burnin,
                                    [seed + 200000 + i for i in ids], control)
    rp_cpu = rp.cpu().numpy()
    del rp
    wishart, dfs, wishart_acceptance = wishart_posterior(X, wishart_steps, wishart_burnin, seed + 300000 + ids[0])
    nonconverged = 0
    if kind == "intrinsic":
        wishart, nonconverged = transform_bw(wishart, dfs, barycenter_draws, barycenter_batch,
                                            barycenter_max_iter, barycenter_tol, seed + 400000 + ids[0])
    return {"RPETEL": rp_cpu, "Wishart Modeling": wishart.cpu().numpy()}, {
        "pilot": pilot_diagnostics, "RPETEL": rp_diagnostics,
        "Wishart acceptance": wishart_acceptance, "BW nonconverged": nonconverged}


def validate_device(device):
    """Check CPU/CUDA agreement on fixed inputs."""
    device = choose_device(device)
    if device.type != "cuda":
        return
    rng = np.random.default_rng(104)
    A = rng.normal(size=(2, 40, 3, 3))
    X = A @ A.transpose(0, 1, 3, 2) / 4 + np.eye(3)
    initial = X.mean(1)
    for kind in ("intrinsic", "extrinsic"):
        outputs = []
        for dev in ("cpu", device):
            xt = torch.as_tensor(X, dtype=torch.float64, device=dev)
            theta = torch.as_tensor(initial, dtype=torch.float64, device=dev)
            loss = DTILoss(xt, kind, symmetric_basis(dev))
            G, risk = loss(theta)
            logL = BatchedETEL()(G)
            outputs.append((G.cpu().numpy(), risk.cpu().numpy(), logL.cpu().numpy()))
        for a, b in zip(*outputs):
            if not np.allclose(a, b, atol=2e-7, rtol=1e-8):
                raise RuntimeError("CPU/CUDA DTI loss or RETEL check failed.")
    tape = (rng.normal(size=(24, 2, 6)), rng.uniform(size=(24, 2)))
    for kind in ("extrinsic", "intrinsic"):
        paths = []
        for dev in ("cpu", device):
            xt = torch.as_tensor(X, dtype=torch.float64, device=dev)
            loss = DTILoss(xt, kind, symmetric_basis(dev))
            initial = loss.initial()
            path, _ = rp_sampler(loss, initial, 0.0001 * np.eye(6), 24, 4, [1, 2], random_tape=tape)
            paths.append(path.cpu().numpy())
        if not np.allclose(*paths, atol=1e-7, rtol=1e-7):
            raise RuntimeError(f"CPU/CUDA fixed-proposal DTI {kind} chain check failed.")
    print("CPU/CUDA DTI moments, risks, RETEL values, and short shared-proposal chains agree.")



# %% 2. Coverage simulation
RUN_COVERAGE = True
DATA_FILE = "DTI.Rdata"
TYPE = "intrinsic"          # "intrinsic": BW Frechet mean; "extrinsic": arithmetic mean.
Total_time = 1000
n = 1000
BATCH_SIZE = 128            # Replications per batch.
PILOT_STEPS = 2000
PILOT_BURNIN = 500
L = 10000
burnin = 1000
WISHART_STEPS = 600
WISHART_BURNIN = 300
BARYCENTER_DRAWS = 3000
BARYCENTER_BATCH_SIZE = 8   # Independent posterior tensors transformed together.
BARYCENTER_MAX_ITER = 100
BARYCENTER_TOL = 1e-6
SEED = 1234
DEVICE = "auto"
CHECK_DEVICE = True
CPU_THREADS = 1

if __name__ == "__main__" and RUN_COVERAGE:
    if Total_time < 1 or BATCH_SIZE < 1 or n < 8:
        raise ValueError("Check replication, batch, and sample sizes.")
    torch.set_num_threads(CPU_THREADS)
    device = choose_device(DEVICE)
    if CHECK_DEVICE:
        validate_device(device)
    population = load_dti(DATA_FILE)
    truth = empirical_truth(population, TYPE, device)
    print(f"DTI {TYPE}: {len(population)} reference tensors; device={device}; float64.")
    Replications = []
    start_all = time.perf_counter()
    for first in range(1, Total_time + 1, BATCH_SIZE):
        ids = list(range(first, min(first + BATCH_SIZE, Total_time + 1)))
        start_batch = time.perf_counter()
        print(f"Starting replications {ids[0]}-{ids[-1]}...", flush=True)
        X = data_batch(population, ids, n, SEED)
        samples, diagnostics = run_batch(X, TYPE, device, PILOT_STEPS, PILOT_BURNIN, L, burnin,
            WISHART_STEPS, WISHART_BURNIN, BARYCENTER_DRAWS, BARYCENTER_BATCH_SIZE,
            BARYCENTER_MAX_ITER, BARYCENTER_TOL, SEED, ids)
        for j, rep in enumerate(ids):
            for method, draws in samples.items():
                Replications.append({"replicate": rep, "method": method,
                                     "summary": posterior_summary(draws[j], truth)})
        elapsed = time.perf_counter() - start_all
        print(f"Replications {ids[0]}-{ids[-1]}: {time.perf_counter() - start_batch:.1f}s; "
              f"remaining about {elapsed / ids[-1] * (Total_time - ids[-1]) / 3600:.2f}h; "
              f"RPETEL CPU fallbacks {diagnostics['RPETEL']['cpu_fallbacks']}/"
              f"{diagnostics['RPETEL']['etel_evaluations']}", flush=True)
        del samples
    Summary = print_summary(Replications)


# %% 3. Drawing graphs
RUN_GRAPH = False
GRAPH_DATA_FILE = "DTI.Rdata"
GRAPH_TYPE = "extrinsic"
GRAPH_N = 1000
GRAPH_PILOT_STEPS = 2000
GRAPH_PILOT_BURNIN = 500
GRAPH_STEPS = 10000
GRAPH_BURNIN = 1000
GRAPH_WISHART_STEPS = 600
GRAPH_WISHART_BURNIN = 300
GRAPH_BARYCENTER_DRAWS = 3000
GRAPH_BARYCENTER_BATCH = 128
GRAPH_SEED = 27112026
GRAPH_DEVICE = "auto"

if __name__ == "__main__" and RUN_GRAPH:
    import matplotlib.pyplot as plt
    from scipy.stats import gaussian_kde
    torch.set_num_threads(1)
    population = load_dti(GRAPH_DATA_FILE)
    X = data_batch(population, [1], GRAPH_N, GRAPH_SEED)
    samples, diagnostics = run_batch(X, GRAPH_TYPE, GRAPH_DEVICE,
        GRAPH_PILOT_STEPS, GRAPH_PILOT_BURNIN, GRAPH_STEPS, GRAPH_BURNIN,
        GRAPH_WISHART_STEPS, GRAPH_WISHART_BURNIN,
        GRAPH_BARYCENTER_DRAWS, GRAPH_BARYCENTER_BATCH, seed=GRAPH_SEED, ids=[1])
    truth = tensor_functionals(empirical_truth(population, GRAPH_TYPE, GRAPH_DEVICE))
    values = {method: tensor_functionals(draws[0]) for method, draws in samples.items()}
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.5))
    colors = {"RPETEL": "#218C74", "Wishart Modeling": "#D35400"}
    for k, (ax, label) in enumerate(zip(axes, ("Fractional anisotropy", "Trace", "Maximum eigenvalue"))):
        pooled = np.concatenate([z[:, k] for z in values.values()])
        width = max(float(np.ptp(pooled)), 1e-5)
        grid = np.linspace(min(pooled.min(), truth[k]) - 0.1 * width,
                           max(pooled.max(), truth[k]) + 0.1 * width, 600)
        for method, z in values.items():
            ax.plot(grid, gaussian_kde(z[:, k])(grid), color=colors[method], lw=2, label=method)
        ax.axvline(truth[k], color="0.4", linestyle="--", lw=1.3, label="Reference target")
        ax.set(xlabel=label, ylabel="Density")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].legend(frameon=False, fontsize=9)
    fig.suptitle(f"DTI {GRAPH_TYPE} mean, n={GRAPH_N}")
    fig.tight_layout()
    plt.show()
    print("Graphs displayed; no files saved.")
