"""Self-contained numerical library for the barrier, mixture, LAWGD and coupled 3D experiments of the BKT paper.

Reproduces the protocol of BKT_experiments.ipynb (Euler step 2e-3, lag 0.1, 500 chains,
burn-in 20, reversible gEDMD with Gaussian dictionaries, RK4 transport with the density
threshold and the velocity bound), with a few additions needed for these experiments:
per-chain transition counts, the generator/lag eigenvalue disagreement, per-particle
safeguard masks, a LAWGD transport with the same eigenpairs, and 3D finite differences.
"""
import numpy as np
from scipy.linalg import eigh
import scipy.sparse as sp
import scipy.sparse.linalg as spla

DTSIM, TAU = 2e-3, 0.1


# ----------------------------------------------------------------------------- simulation
def simulate_chains(grad, box, n, rng, chains=500, burn=20.0, init=None, dt_sim=DTSIM, tau=TAU, reflect=True):
    """Pairs (X_0, X_tau) along `chains` reversible diffusions dX = -grad(X) dt + sqrt(2) dW.
    Returns X, Y of shape (steps, chains, d) so that transitions can be counted per chain."""
    box = np.asarray(box, float); d = box.shape[0]
    x = init(chains, rng) if init is not None else rng.uniform(box[:, 0] * 0.5, box[:, 1] * 0.5, size=(chains, d))
    sub = max(1, int(round(tau / dt_sim))); dt_sim = tau / sub
    def step(x):
        y = x - grad(x) * dt_sim + np.sqrt(2 * dt_sim) * rng.standard_normal(x.shape)
        return np.clip(y, box[:, 0], box[:, 1]) if reflect else y
    for _ in range(int(round(burn / dt_sim))): x = step(x)
    st = int(np.ceil(n / chains)); X = np.empty((st, chains, d)); Y = np.empty_like(X)
    for s in range(st):
        X[s] = x
        for _ in range(sub): x = step(x)
        Y[s] = x
    return X, Y


def count_transitions(X, saddle=0.0, coord=0):
    """Number of sign changes of X[:, :, coord] - saddle along each chain, summed over chains."""
    s = np.sign(X[:, :, coord] - saddle)
    return int((s[1:] * s[:-1] < 0).sum())


# ----------------------------------------------------------------------------- dictionaries
class TensorRBF:
    """Constant plus a tensor grid of Gaussians, n per coordinate, on the box."""
    def __init__(self, box, n, wfrac=0.075, width=None):
        box = np.asarray(box, float); self.d = box.shape[0]
        self.cen = [np.linspace(box[i, 0], box[i, 1], n) for i in range(self.d)]
        self.wid = [width if width is not None else wfrac * (box[i, 1] - box[i, 0]) for i in range(self.d)]
    def size(self): return 1 + len(self.cen[0]) ** self.d
    def eval(self, X):
        X = np.atleast_2d(X); M, d = X.shape
        g, dg = [], []
        for i in range(d):
            z = (X[:, i][:, None] - self.cen[i][None, :]) / self.wid[i]; e = np.exp(-0.5 * z ** 2)
            g.append(e); dg.append(-z / self.wid[i] * e)
        if d == 1:
            return np.hstack([np.ones((M, 1)), g[0]]), np.hstack([np.zeros((M, 1)), dg[0]])[:, :, None]
        # tensor product over coordinates
        P = g[0]; dPs = [dg[0]] + [g[0]] * (d - 1)
        for i in range(1, d):
            P = np.einsum('ma,mb->mab', P, g[i]).reshape(M, -1)
            dPs = [np.einsum('ma,mb->mab', dPs[j], dg[i] if j == i else g[i]).reshape(M, -1) for j in range(d)]
        return np.hstack([np.ones((M, 1)), P]), np.concatenate([np.zeros((M, 1, d)), np.stack(dPs, 2)], 1)


# ----------------------------------------------------------------------------- reversible gEDMD
class GEDMD:
    """Reversible gEDMD (Klus et al. 2020) from the Gram matrix G and the Dirichlet matrix D of the
    dictionary, with whitening at tolerance `tol`. Also keeps the lag matrix A = E[psi(X_0) psi(X_tau)^T]
    to compute the Koopman (lag) eigenvalues of the same eigenvectors, which gives the consistency
    diagnostic disagreement(k) = |lam_k - lam_k^lag| / lam_k."""
    def __init__(self, dic, X, Y, tol=1e-8, chunk=5000, tau=TAU):
        J = dic.size(); G = np.zeros((J, J)); D = np.zeros((J, J)); A = np.zeros((J, J))
        for a in range(0, len(X), chunk):
            P, dP = dic.eval(X[a:a + chunk]); Q, _ = dic.eval(Y[a:a + chunk])
            G += P.T @ P; A += P.T @ Q; D += np.einsum('mjd,mkd->jk', dP, dP, optimize=True)
        n = len(X); G /= n; D /= n; A /= n
        sg, U = np.linalg.eigh(G); keep = sg > tol * sg.max(); W = U[:, keep] / np.sqrt(sg[keep])
        lw, Z = np.linalg.eigh(W.T @ D @ W); V = W @ Z; o = np.argsort(lw); lam, V = lw[o], V[:, o]; lam[0] = 0.0
        nrm = np.sqrt(np.einsum('jk,jk->k', V, G @ V)); V = V / nrm; V[:, 0] *= np.sign(G[0] @ V[:, 0])
        ray = np.einsum('jk,jk->k', V, A @ V) / np.einsum('jk,jk->k', V, G @ V)
        self.dic, self.V, self.lam, self.kept, self.G = dic, V, lam, int(keep.sum()), G
        self.lam_lag = -np.log(np.clip(ray, 1e-300, None)) / tau
    def disagreement(self, k): return float(abs(self.lam[k] - self.lam_lag[k]) / max(self.lam[k], 1e-300))
    def field(self, coef):
        """rho and grad rho for the dictionary coefficients `coef` (J,)."""
        def f(Y):
            P, dP = self.dic.eval(Y)
            return P @ coef, np.einsum('mjd,j->md', dP, coef)
        return f
    def modes(self, Y, idx):
        P, dP = self.dic.eval(Y); Vr = self.V[:, idx]
        return P @ Vr, np.einsum('mjd,jk->mkd', dP, Vr)



class WeightedGEDMD(GEDMD):
    """Reversible gEDMD from samples of a biased law with importance weights w, for instance data of a simulation
    with a bias potential V_b and w = exp(-(V - V_b)). The Gram and Dirichlet matrices are averages over pi and are
    estimated as weighted averages. The subspace kept by the whitening is chosen with the Gram matrix of the samples
    themselves, which measures the linear dependence of the dictionary where the data lie; whitening with the
    weighted Gram matrix would discard the functions supported on the barrier, where pi is small. The generalized
    eigenproblem D v = lam G v is then solved in that subspace. Without unbiased pairs there is no lag matrix, and
    lam_lag is not defined."""
    def __init__(self, dic, X, w, tol=1e-8, chunk=5000):
        from scipy.linalg import eigh as geigh
        J = dic.size(); Gs = np.zeros((J, J)); G = np.zeros((J, J)); D = np.zeros((J, J)); w = np.asarray(w, float) / np.sum(w)
        for a in range(0, len(X), chunk):
            P, dP = dic.eval(X[a:a + chunk]); ww = w[a:a + chunk]
            Gs += P.T @ P; G += (P * ww[:, None]).T @ P; D += np.einsum('m,mjd,mkd->jk', ww, dP, dP, optimize=True)
        Gs /= len(X)
        sg, U = np.linalg.eigh(Gs); keep = sg > tol * sg.max(); W = U[:, keep] / np.sqrt(sg[keep])
        A, B = W.T @ D @ W, W.T @ G @ W
        lw, Z = geigh(0.5 * (A + A.T), 0.5 * (B + B.T)); V = W @ Z; o = np.argsort(lw); lam, V = lw[o], V[:, o]; lam[0] = 0.0
        nrm = np.sqrt(np.einsum('jk,jk->k', V, G @ V)); V = V / nrm; V[:, 0] *= np.sign(G[0] @ V[:, 0])
        self.dic, self.V, self.lam, self.kept, self.G = dic, V, lam, int(keep.sum()), G
        self.lam_lag = np.full_like(lam, np.nan)

# ----------------------------------------------------------------------------- 1D finite differences
def fd_1d(Vfun, N=1401, L=3.5):
    """Grid eigenpairs of L = -d^2/dx^2 + V' d/dx on [-L, L] (Neumann), orthonormal in L^2(pi)."""
    xg = np.linspace(-L, L, N); h = xg[1] - xg[0]
    pi = np.exp(-(Vfun(xg) - Vfun(xg).min())); pi /= np.sum(pi) * h
    pih = np.sqrt(pi[:-1] * pi[1:])
    A = np.zeros((N, N)); i = np.arange(N - 1)
    A[i, i] += pih / h; A[i + 1, i + 1] += pih / h; A[i, i + 1] -= pih / h; A[i + 1, i] -= pih / h
    lam, Phi = eigh(A, np.diag(pi * h)); lam[0] = 0.0; Phi[:, 0] = 1.0
    Phi = Phi / np.sqrt(np.sum(Phi ** 2 * (pi * h)[:, None], axis=0)); dPhi = np.gradient(Phi, h, axis=0)
    cdf = np.cumsum(pi) * h; cdf /= cdf[-1]
    return dict(xg=xg, h=h, pi=pi, lam=lam, Phi=Phi, dPhi=dPhi, cdf=cdf)


def fd_field_1d(G, weights):
    """rho, grad rho on the grid eigenbasis with mode weights (len r+1)."""
    xg, Phi, dPhi = G['xg'], G['Phi'], G['dPhi']; r1 = len(weights)
    rho_g, drho_g = Phi[:, :r1] @ weights, dPhi[:, :r1] @ weights
    def f(Y):
        y = Y[:, 0]; return np.interp(y, xg, rho_g), np.interp(y, xg, drho_g)[:, None]
    return f


def fd_modes_1d(G, Y, idx):
    y = np.atleast_2d(Y)[:, 0]
    P = np.stack([np.interp(y, G['xg'], G['Phi'][:, k]) for k in idx], 1)
    dP = np.stack([np.interp(y, G['xg'], G['dPhi'][:, k]) for k in idx], 1)[:, :, None]
    return P, dP


# ----------------------------------------------------------------------------- 3D finite differences
def fd_nd(Vfun, box, n, kmax=40):
    """Grid eigenpairs of the generator in d dimensions (tensor grid with n points per axis)."""
    box = np.asarray(box, float); d = box.shape[0]
    axes = [np.linspace(box[i, 0], box[i, 1], n) for i in range(d)]; hs = [a[1] - a[0] for a in axes]
    mesh = np.meshgrid(*axes, indexing='ij'); Vg = Vfun(np.stack([m.ravel() for m in mesh], 1)).reshape(mesh[0].shape)
    w = np.exp(-(Vg - Vg.min())); vol = np.prod(hs); w /= w.sum() * vol; N = w.size; idx = np.arange(N).reshape(w.shape)
    rows, cols, vals = [], [], []
    for ax in range(d):
        sl_a = [slice(None)] * d; sl_b = [slice(None)] * d; sl_a[ax] = slice(1, None); sl_b[ax] = slice(None, -1)
        we = 0.5 * (w[tuple(sl_a)] + w[tuple(sl_b)]) * vol / hs[ax] ** 2
        i, j = idx[tuple(sl_a)].ravel(), idx[tuple(sl_b)].ravel(); c = we.ravel()
        rows += [i, j, i, j]; cols += [i, j, j, i]; vals += [c, c, -c, -c]
    K = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
    Mm = sp.diags((w * vol).ravel())
    lam, U = spla.eigsh(K, k=kmax + 1, M=Mm, sigma=-1e-3, which='LM'); o = np.argsort(lam); lam, U = lam[o], U[:, o]; lam[0] = 0.0
    U = U / np.sqrt(np.einsum('ij,i,ij->j', U, (w * vol).ravel(), U)); U[:, 0] *= np.sign(U[:, 0].mean())
    return dict(axes=axes, w=w, lam=lam, U=U.reshape(w.shape + (kmax + 1,)), vol=vol)


def fd_modes_nd(G, Y, idx):
    """Trilinear interpolation of grid eigenfunctions and their gradients at the points Y."""
    from scipy.interpolate import RegularGridInterpolator
    axes = G['axes']; U = G['U']; d = len(axes)
    P = np.stack([RegularGridInterpolator(axes, U[..., k], bounds_error=False, fill_value=None)(Y) for k in idx], 1)
    dP = np.zeros((len(Y), len(idx), d))
    for k_i, k in enumerate(idx):
        grads = np.gradient(U[..., k], *[a[1] - a[0] for a in axes])
        for ax in range(d):
            dP[:, k_i, ax] = RegularGridInterpolator(axes, grads[ax], bounds_error=False, fill_value=None)(Y)
    return P, dP


# ----------------------------------------------------------------------------- transport
def transport_bkt(X0, lam, modes, r, T, dt, box=None, eps0=1e-3, vmax=20.0, coefficients=None, field=None, steps_log=None):
    """BKT with RK4. `modes(Y, idx)` returns (P (M, r+1), dP (M, r+1, d)); if `field(coef)` is given
    (dictionary-coefficient form, faster) it is used for the velocity instead.
    Returns the particles and diagnostics: fraction of particles whose path met the threshold or the bound."""
    X = X0.copy(); M, d = X.shape; idx = np.arange(r + 1)
    if coefficients is None:
        P0, _ = modes(X0, idx); c0 = P0.mean(0); c0[0] = 1.0
    else:
        c0 = np.asarray(coefficients, float)
    lam_s = np.asarray(lam[idx], float)
    floor = np.zeros(M, bool); cap = np.zeros(M, bool); neg = np.zeros(M, bool)
    def vel(Y, t):
        w = np.exp(-lam_s * t) * c0
        if field is not None:
            rho, grad = field(w)
        else:
            P, dP = modes(Y, idx); rho = P @ w; grad = np.einsum('k,mkd->md', w, dP)
        neg[:] |= rho <= 0; floor[:] |= rho < eps0
        v = -grad / np.maximum(rho, eps0)[:, None]; nv = np.linalg.norm(v, axis=1, keepdims=True)
        cap[:] |= nv[:, 0] > vmax
        return v * np.minimum(1.0, vmax / np.maximum(nv, 1e-12))
    proj = (lambda Y: np.clip(Y, box[:, 0], box[:, 1])) if box is not None else (lambda Y: Y)
    nsteps = int(round(T / dt))
    for i in range(nsteps):
        t = i * dt; k1 = vel(X, t); k2 = vel(proj(X + .5 * dt * k1), t + .5 * dt); k3 = vel(proj(X + .5 * dt * k2), t + .5 * dt); k4 = vel(proj(X + dt * k3), t + dt)
        X = proj(X + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
    diag = dict(floor_fraction=float(floor.mean()), cap_fraction=float(cap.mean()), negative_fraction=float(neg.mean()),
                safeguard_fraction=float((floor | cap).mean()), steps=nsteps, coefficients=c0)
    return X, diag


def transport_lawgd(X0, lam, modes, r, T, dt, box=None, vmax=20.0, checkpoints=None, metric=None):
    """Laplacian-adjusted Wasserstein gradient descent with the same eigenpairs:
    dx_i/dt = -sum_k lam_k^{-1} m_k(t) grad phi_k(x_i), m_k(t) = M^{-1} sum_j phi_k(x_j(t)), RK4, same bound and box."""
    X = X0.copy(); idx = np.arange(1, r + 1); inv = 1.0 / np.asarray(lam[idx], float)
    cap = np.zeros(len(X0), bool)
    def vel(Y):
        P, dP = modes(Y, idx); m = P.mean(0)
        v = -np.einsum('k,mkd->md', inv * m, dP); nv = np.linalg.norm(v, axis=1, keepdims=True)
        cap[:] |= nv[:, 0] > vmax
        return v * np.minimum(1.0, vmax / np.maximum(nv, 1e-12))
    proj = (lambda Y: np.clip(Y, box[:, 0], box[:, 1])) if box is not None else (lambda Y: Y)
    out = []; nsteps = int(round(T / dt)); cps = sorted(checkpoints or [])
    for i in range(nsteps):
        k1 = vel(X); k2 = vel(proj(X + .5 * dt * k1)); k3 = vel(proj(X + .5 * dt * k2)); k4 = vel(proj(X + dt * k3))
        X = proj(X + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
        t = (i + 1) * dt
        while cps and t >= cps[0] - 1e-9:
            out.append((cps.pop(0), metric(X) if metric else None))
    while cps: out.append((cps.pop(0), metric(X) if metric else None))   # checkpoints at the horizon missed by rounding
    return X, dict(cap_fraction=float(cap.mean()), steps=nsteps, checkpoints=out)


def transport_bkt_checkpoints(X0, lam, modes, r, T, dt, checkpoints, metric, box=None, eps0=1e-3, vmax=20.0):
    """BKT with the error recorded at checkpoints (same integrator as transport_bkt)."""
    X = X0.copy(); idx = np.arange(r + 1); P0, _ = modes(X0, idx); c0 = P0.mean(0); c0[0] = 1.0; lam_s = lam[idx]
    cap = np.zeros(len(X0), bool); floor = np.zeros(len(X0), bool)
    def vel(Y, t):
        w = np.exp(-lam_s * t) * c0; P, dP = modes(Y, idx); rho = P @ w; grad = np.einsum('k,mkd->md', w, dP)
        floor[:] |= rho < eps0; v = -grad / np.maximum(rho, eps0)[:, None]; nv = np.linalg.norm(v, axis=1, keepdims=True)
        cap[:] |= nv[:, 0] > vmax; return v * np.minimum(1.0, vmax / np.maximum(nv, 1e-12))
    proj = (lambda Y: np.clip(Y, box[:, 0], box[:, 1])) if box is not None else (lambda Y: Y)
    out = []; nsteps = int(round(T / dt)); cps = sorted(checkpoints)
    for i in range(nsteps):
        t = i * dt; k1 = vel(X, t); k2 = vel(proj(X + .5 * dt * k1), t + .5 * dt); k3 = vel(proj(X + .5 * dt * k2), t + .5 * dt); k4 = vel(proj(X + dt * k3), t + dt)
        X = proj(X + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)); t = (i + 1) * dt
        while cps and t >= cps[0] - 1e-9:
            out.append((cps.pop(0), metric(X)))
    while cps: out.append((cps.pop(0), metric(X)))
    return X, dict(cap_fraction=float(cap.mean()), floor_fraction=float(floor.mean()), safeguard_fraction=float((cap | floor).mean()), steps=nsteps, checkpoints=out)


# ----------------------------------------------------------------------------- sources and metrics
def bump_sampler(center, width, M, rng):
    u = np.linspace(center - width, center + width, 4001)
    dens = np.cos(np.pi * (u - center) / (2 * width)) ** 2; F = np.cumsum(dens); F /= F[-1]
    return np.interp(rng.random(M), F, u)


def w2_1d(X, cdf, xg):
    x = np.sort(np.ravel(X)); q = np.interp((np.arange(len(x)) + 0.5) / len(x), cdf, xg)
    return float(np.sqrt(np.mean((x - q) ** 2)))


def quantile_sample_1d(cdf, xg, M, rng):
    return np.interp(rng.random(M), cdf, xg)[:, None]


def sliced_w2(X, Y, seed=0, n=64):
    g = np.random.default_rng(seed); th = g.standard_normal((n, X.shape[1])); th /= np.linalg.norm(th, axis=1, keepdims=True)
    m = min(len(X), len(Y)); return float(np.sqrt(np.mean([np.mean((np.sort(X @ u)[:m] - np.sort(Y @ u)[:m]) ** 2) for u in th])))


def basin_masses_sign(X):
    """Masses of the 2^d orthants (wells of a product of double wells)."""
    d = X.shape[1]; code = ((X > 0).astype(int) * (2 ** np.arange(d))).sum(1)
    return np.bincount(code, minlength=2 ** d) / len(X)


def mean_sd(v):
    v = np.asarray(v, float); return float(v.mean()), (float(v.std(ddof=1)) if len(v) > 1 else 0.0)


def pm(v, digits=4):
    m, s = mean_sd(v); return f"{m:.{digits}f} ± {s:.{digits}f}"


# ----------------------------------------------------------------------------- adaptive transport in normalized time
def transport_adaptive(X0, lam, modes, r, lam1, s_max=8.0, box=None, eps0=1e-3, vmax=20.0, coefficients=None,
                       rtol=1e-6, atol=1e-8, max_step=0.05, method='DOP853', checkpoints=None, metric=None):
    """BKT integrated in the normalized time s = lam1 t with an adaptive Runge-Kutta method (DOP853),
    as in the alanine experiment. Returns particles, diagnostics (nfev, safeguard fractions) and checkpoint values."""
    from scipy.integrate import solve_ivp
    X0 = np.asarray(X0, float); M, d = X0.shape; idx = np.arange(r + 1)
    if coefficients is None:
        P0, _ = modes(X0, idx); c0 = P0.mean(0); c0[0] = 1.0
    else:
        c0 = np.asarray(coefficients, float)
    lam_s = np.asarray(lam[idx], float); floor = np.zeros(M, bool); cap = np.zeros(M, bool); nfev = [0]
    def rhs(s, flat):
        Y = flat.reshape(M, d); t = s / lam1; w = np.exp(-lam_s * t) * c0
        P, dP = modes(Y, idx); rho = P @ w; grad = np.einsum('k,mkd->md', w, dP)
        floor[:] |= rho < eps0; v = -grad / np.maximum(rho, eps0)[:, None]; nv = np.linalg.norm(v, axis=1, keepdims=True)
        cap[:] |= nv[:, 0] > vmax; v = v * np.minimum(1.0, vmax / np.maximum(nv, 1e-12))
        if box is not None:   # no outward velocity at the walls of the box
            v = np.where((Y <= box[:, 0]) & (v < 0), 0.0, v); v = np.where((Y >= box[:, 1]) & (v > 0), 0.0, v)
        nfev[0] += 1
        return (v / lam1).ravel()
    t_eval = sorted(checkpoints) if checkpoints else None
    sol = solve_ivp(rhs, (0.0, s_max), X0.ravel(), method=method, rtol=rtol, atol=atol, max_step=max_step, t_eval=t_eval)
    if not sol.success: raise RuntimeError(sol.message)
    X = sol.y[:, -1].reshape(M, d)
    if box is not None: X = np.clip(X, box[:, 0], box[:, 1])
    cps = [(float(s), metric(sol.y[:, i].reshape(M, d))) for i, s in enumerate(sol.t)] if (metric and t_eval) else []
    return X, dict(nfev=nfev[0], nsteps=len(sol.t) if t_eval is None else None, floor_fraction=float(floor.mean()),
                   cap_fraction=float(cap.mean()), safeguard_fraction=float((floor | cap).mean()), coefficients=c0, checkpoints=cps)


# ----------------------------------------------------------------------------- per-particle adaptive integration (physical time)
_DP = dict(
    c=np.array([0, 1/5, 3/10, 4/5, 8/9, 1.0, 1.0]),
    a=[[], [1/5], [3/40, 9/40], [44/45, -56/15, 32/9], [19372/6561, -25360/2187, 64448/6561, -212/729],
       [9017/3168, -355/33, 46732/5247, 49/176, -5103/18656], [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84]],
    b5=np.array([35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0]),
    b4=np.array([5179/57600, 0, 7571/16695, 393/640, -92097/339200, 187/2100, 1/40]))


def transport_per_particle(X0, lam, modes, r, T, box=None, eps0=1e-3, vmax=20.0, coefficients=None,
                           rtol=1e-6, atol=1e-9, h0=None, hmax=None, max_iter=200000):
    """BKT in physical time with the Dormand-Prince 5(4) pair and an independent adaptive step for each
    particle, which the absence of interaction allows. A particle crossing a barrier takes small steps
    while the others keep large ones. Returns particles, and diagnostics with the number of accepted and
    rejected steps per particle."""
    X = np.asarray(X0, float).copy(); M, d = X.shape; idx = np.arange(r + 1)
    if coefficients is None:
        P0, _ = modes(X0, idx); c0 = P0.mean(0); c0[0] = 1.0
    else:
        c0 = np.asarray(coefficients, float)
    lam_s = np.asarray(lam[idx], float); floor = np.zeros(M, bool); cap = np.zeros(M, bool)
    def vel(Y, t):   # Y (m, d), t (m,)
        W = np.exp(-np.outer(t, lam_s)) * c0; P, dP = modes(Y, idx); rho = (P * W).sum(1); grad = np.einsum('mk,mkd->md', W, dP)
        fl = rho < eps0; v = -grad / np.maximum(rho, eps0)[:, None]; nv = np.linalg.norm(v, axis=1, keepdims=True); cp = nv[:, 0] > vmax
        v = v * np.minimum(1.0, vmax / np.maximum(nv, 1e-12))
        if box is not None:
            v = np.where((Y <= box[:, 0]) & (v < 0), 0.0, v); v = np.where((Y >= box[:, 1]) & (v > 0), 0.0, v)
        return v, fl, cp
    t = np.zeros(M); h = np.full(M, (T * 1e-4) if h0 is None else h0); hmax = T if hmax is None else hmax
    accepted = np.zeros(M, int); rejected = np.zeros(M, int); active = np.ones(M, bool)
    c, a, b5, b4 = _DP['c'], _DP['a'], _DP['b5'], _DP['b4']; it = 0
    while active.any() and it < max_iter:
        it += 1; ia = np.flatnonzero(active); x = X[ia]; ta = t[ia]; ha = np.minimum(h[ia], T - ta)
        k = []
        for s in range(7):
            xs = x + ha[:, None] * sum(a[s][j] * k[j] for j in range(s)) if s else x
            v, fl, cp = vel(xs, ta + c[s] * ha); k.append(v)
            if s == 0: floor[ia] |= fl; cap[ia] |= cp
        x5 = x + ha[:, None] * sum(b5[j] * k[j] for j in range(7)); x4 = x + ha[:, None] * sum(b4[j] * k[j] for j in range(7))
        sc = atol + rtol * np.maximum(np.abs(x), np.abs(x5)); err = np.max(np.abs(x5 - x4) / sc, axis=1)
        ok = err <= 1.0; fac = 0.9 * np.power(np.maximum(err, 1e-16), -0.2); fac = np.clip(fac, 0.2, 5.0)
        X[ia[ok]] = x5[ok]; t[ia[ok]] = ta[ok] + ha[ok]; accepted[ia[ok]] += 1; rejected[ia[~ok]] += 1
        h[ia] = np.minimum(ha * fac, hmax)
        active[ia[ok]] = t[ia[ok]] < T * (1 - 1e-12)
    if box is not None: X = np.clip(X, box[:, 0], box[:, 1])
    return X, dict(accepted=accepted, rejected=rejected, mean_steps=float(accepted.mean()), max_steps=int(accepted.max()),
                   iterations=it, finished=bool(not active.any()), unfinished_fraction=float(active.mean()), floor_fraction=float(floor.mean()), cap_fraction=float(cap.mean()),
                   safeguard_fraction=float((floor | cap).mean()), coefficients=c0)


# ----------------------------------------------------------------------------- fast transports for dictionary-based eigenpairs
# `est` is any object with est.V (J x K eigenvector coefficients), est.lam (K,) and est.dic.eval(Y) -> (P (m,J), dP (m,J,d)),
# e.g. GEDMD above or RREstimate of the paper's notebook. Mode sums are contracted with the eigenvectors before the
# dictionary is evaluated, as in the paper's implementation, so each velocity costs one dictionary evaluation.
def _project(box):
    return (lambda Y: np.clip(Y, box[:, 0], box[:, 1])) if box is not None else (lambda Y: Y)


def bkt_fast(est, X0, r, T, dt, box=None, eps0=1e-3, vmax=20.0, coef_source=None, checkpoints=(), metric=None):
    """BKT with the RK4 scheme of the paper. Checkpoints are physical times. Returns particles and diagnostics
    (per-particle safeguard masks summarized as fractions, checkpoint values, the coefficients)."""
    idx = np.arange(r + 1); Vr = est.V[:, idx]; lam = np.asarray(est.lam[idx], float)
    src = X0 if coef_source is None else coef_source
    c0 = (est.dic.eval(src)[0] @ Vr).mean(0); c0[0] = 1.0
    X = np.array(X0, float); M = len(X); floor = np.zeros(M, bool); cap = np.zeros(M, bool); proj = _project(box)
    def vel(Y, t):
        agg = Vr @ (np.exp(-lam * t) * c0); P, dP = est.dic.eval(Y); rho = P @ agg; grad = np.einsum('mjd,j->md', dP, agg, optimize=True)
        floor[:] |= rho < eps0; v = -grad / np.maximum(rho, eps0)[:, None]; nv = np.linalg.norm(v, axis=1, keepdims=True); cap[:] |= nv[:, 0] > vmax
        return v * np.minimum(1.0, vmax / np.maximum(nv, 1e-12))
    nsteps = int(round(T / dt)); want = {int(round(c / dt)): c for c in checkpoints}; out = []
    for i in range(nsteps):
        t = i * dt; k1 = vel(X, t); k2 = vel(proj(X + .5 * dt * k1), t + .5 * dt); k3 = vel(proj(X + .5 * dt * k2), t + .5 * dt); k4 = vel(proj(X + dt * k3), t + dt)
        X = proj(X + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
        if metric is not None and (i + 1) in want: out.append((want[i + 1], metric(X)))
    return X, dict(steps=nsteps, floor_fraction=float(floor.mean()), cap_fraction=float(cap.mean()),
                   safeguard_fraction=float((floor | cap).mean()), coefficients=c0, checkpoints=out)


def lawgd_fast(est, X0, r, S, ds, box=None, vmax=np.inf, checkpoints=(), metric=None):
    """LAWGD (Chewi et al. 2020) with the same eigenpairs: dx/ds = -sum_k lam_k^{-1} m_k(s) grad phi_k(x),
    m_k(s) = mean of phi_k over the current particles. With this normalization every mode of the linearized
    dynamics decays like e^{-s}, the slowest mode of the KL flow decays like e^{-lam_1 t}, so s is comparable with
    lam_1 t. RK4 with step ds, the same projection; vmax applies in the time s."""
    idx = np.arange(1, r + 1); Vr = est.V[:, idx]; inv = 1.0 / np.asarray(est.lam[idx], float)
    X = np.array(X0, float); M = len(X); cap = np.zeros(M, bool); proj = _project(box)
    def vel(Y):
        P, dP = est.dic.eval(Y); m = P.mean(0) @ Vr; agg = Vr @ (inv * m)
        v = -np.einsum('mjd,j->md', dP, agg, optimize=True); nv = np.linalg.norm(v, axis=1, keepdims=True); cap[:] |= nv[:, 0] > vmax
        return v * np.minimum(1.0, vmax / np.maximum(nv, 1e-12))
    nsteps = int(round(S / ds)); want = {int(round(c / ds)): c for c in checkpoints}; out = []
    for i in range(nsteps):
        k1 = vel(X); k2 = vel(proj(X + .5 * ds * k1)); k3 = vel(proj(X + .5 * ds * k2)); k4 = vel(proj(X + ds * k3))
        X = proj(X + ds / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
        if metric is not None and (i + 1) in want: out.append((want[i + 1], metric(X)))
    return X, dict(steps=nsteps, cap_fraction=float(cap.mean()), checkpoints=out)


def modes_from_est(est):
    """(P, dP) of the eigenfunctions with indices idx, shapes (m, len(idx)) and (m, len(idx), d)."""
    def modes(Y, idx):
        P, dP = est.dic.eval(np.atleast_2d(Y)); Vr = est.V[:, idx]
        return P @ Vr, np.einsum('mjd,jk->mkd', dP, Vr, optimize=True)
    return modes


def transport_pp(X0, lam, modes, r, T, box=None, eps0=1e-3, vmax=20.0, coefficients=None, rtol=1e-6, atol=1e-9,
                 max_iter=3000, h0=None):
    """Per-particle adaptive Dormand-Prince 5(4) in physical time (see transport_per_particle), with an iteration cap.
    Particles not finished after max_iter iterations are left where they are and counted in 'unfinished_fraction';
    in the runs reported this happens only where the safeguarded field has a sink at a negative minimum of the
    truncated ratio, where the particles no longer move."""
    X, d = transport_per_particle(X0, lam, modes, r, T, box=box, eps0=eps0, vmax=vmax, coefficients=coefficients,
                                  rtol=rtol, atol=atol, h0=h0, max_iter=max_iter)
    return X, d


# ----------------------------------------------------------------------------- tensor-structured evaluation
class TensorField:
    """Values and gradients of sum_j a_j psi_j for a TensorRBF dictionary (constant plus tensor Gaussians),
    computed from the one-dimensional factors instead of the M x J dictionary matrix. The arithmetic is that of
    dic.eval(Y) contracted with a, in a different order (O(M n^d) per contraction, no M x J x d array)."""
    def __init__(self, dic):
        self.dic, self.d, self.n = dic, dic.d, len(dic.cen[0])
    def factors(self, Y):
        g, dg = [], []
        for i in range(self.d):
            z = (Y[:, i][:, None] - self.dic.cen[i][None, :]) / self.dic.wid[i]; e = np.exp(-0.5 * z ** 2)
            g.append(e); dg.append(-z / self.dic.wid[i] * e)
        return g, dg
    def _contract(self, A, fs):
        T = np.tensordot(fs[-1], A, axes=([1], [self.d - 1]))          # (M, n, ..., n), d-1 trailing axes
        for i in range(self.d - 2, -1, -1):
            T = np.einsum('m...a,ma->m...', T, fs[i])
        return T
    def field(self, Y, a):
        """rho = sum_j a_j psi_j(Y) and its gradient (M, d)."""
        Y = np.atleast_2d(Y); A = np.asarray(a[1:]).reshape((self.n,) * self.d); g, dg = self.factors(Y)
        rho = a[0] + self._contract(A, g)
        grad = np.stack([self._contract(A, [dg[i] if i == k else g[i] for i in range(self.d)]) for k in range(self.d)], 1)
        return rho, grad
    def mean_psi(self, Y):
        """Average over the points Y of the dictionary vector (J,)."""
        Y = np.atleast_2d(Y); M = len(Y); g, _ = self.factors(Y); P = g[0]
        for i in range(1, self.d):
            P = (P[:, :, None] * g[i][:, None, :]).reshape(M, -1)
        return np.concatenate([[1.0], P.mean(0)])


def bkt_tensor(est, X0, r, T, dt, box=None, eps0=1e-3, vmax=20.0, coef_source=None, checkpoints=(), metric=None):
    """bkt_fast with the velocity evaluated through TensorField (same scheme, same safeguards)."""
    tf = TensorField(est.dic); idx = np.arange(r + 1); Vr = est.V[:, idx]; lam = np.asarray(est.lam[idx], float)
    src = X0 if coef_source is None else coef_source
    c0 = tf.mean_psi(src) @ Vr; c0[0] = 1.0
    X = np.array(X0, float); M = len(X); floor = np.zeros(M, bool); cap = np.zeros(M, bool); proj = _project(box)
    def vel(Y, t):
        rho, grad = tf.field(Y, Vr @ (np.exp(-lam * t) * c0))
        floor[:] |= rho < eps0; v = -grad / np.maximum(rho, eps0)[:, None]; nv = np.linalg.norm(v, axis=1, keepdims=True); cap[:] |= nv[:, 0] > vmax
        return v * np.minimum(1.0, vmax / np.maximum(nv, 1e-12))
    nsteps = int(round(T / dt)); want = {int(round(c / dt)): c for c in checkpoints}; out = []
    for i in range(nsteps):
        t = i * dt; k1 = vel(X, t); k2 = vel(proj(X + .5 * dt * k1), t + .5 * dt); k3 = vel(proj(X + .5 * dt * k2), t + .5 * dt); k4 = vel(proj(X + dt * k3), t + dt)
        X = proj(X + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
        if metric is not None and (i + 1) in want: out.append((want[i + 1], metric(X)))
    return X, dict(steps=nsteps, floor_fraction=float(floor.mean()), cap_fraction=float(cap.mean()),
                   safeguard_fraction=float((floor | cap).mean()), coefficients=c0, checkpoints=out)


def lawgd_tensor(est, X0, r, S, ds, box=None, vmax=np.inf, checkpoints=(), metric=None):
    """lawgd_fast with the velocity evaluated through TensorField."""
    tf = TensorField(est.dic); idx = np.arange(1, r + 1); Vr = est.V[:, idx]; inv = 1.0 / np.asarray(est.lam[idx], float)
    X = np.array(X0, float); M = len(X); cap = np.zeros(M, bool); proj = _project(box)
    def vel(Y):
        m = tf.mean_psi(Y) @ Vr; a = Vr @ (inv * m); _, grad = tf.field(Y, a)
        v = -grad; nv = np.linalg.norm(v, axis=1, keepdims=True); cap[:] |= nv[:, 0] > vmax
        return v * np.minimum(1.0, vmax / np.maximum(nv, 1e-12))
    nsteps = int(round(S / ds)); want = {int(round(c / ds)): c for c in checkpoints}; out = []
    for i in range(nsteps):
        k1 = vel(X); k2 = vel(proj(X + .5 * ds * k1)); k3 = vel(proj(X + .5 * ds * k2)); k4 = vel(proj(X + ds * k3))
        X = proj(X + ds / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
        if metric is not None and (i + 1) in want: out.append((want[i + 1], metric(X)))
    return X, dict(steps=nsteps, cap_fraction=float(cap.mean()), checkpoints=out)
