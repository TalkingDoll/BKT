"""Coupled three-dimensional double well with jointly estimated eigenpairs.

V(x) = sum_i (x_i^2-1)^2 + beta/2 sum_i (x_{i+1}-x_i)^2 on [-2.8, 2.8]^3, beta = 0.5: eight wells, seven slow
modes, eigenfunctions not separable. Source: the target restricted smoothly to the well (+,+,+), density
proportional to pi(x) prod_i s(4 x_i) with s the logistic function (ratio to pi bounded by 1/Z, about 5);
all three coordinates are out of equilibrium and mass must reach all eight wells. Data: 2e5 pairs (500 chains,
burn-in 20, lag 0.1, Euler 2e-3), seeds 100+s. Koopman (RBF): constant plus 8^3 tensor Gaussians (J = 513),
width 7.5% of the box, whitening 1e-8. FD control: 41^3 grid. BKT: RK4 step 0.05, horizon 8/lambda_1 of the
spectrum used, r in {8, 16, 32, 64}, M = 2000, regime (S). LAWGD with the Koopman eigenpairs, the same steps.
The velocity of BKT and LAWGD is evaluated through the tensor structure of the dictionary (diffusion_lib.TensorField),
which gives the same values as the dictionary matrix to rounding (seeds 0-2 were run with the dictionary matrix).
Error: sliced W2 (64 directions) against a target sample of seed 7; reference: 10 pairs of independent target
samples. Orthant (well) masses against those of the FD density.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'data'); os.makedirs(RES, exist_ok=True)
sys.path.insert(0, HERE)
import json, sys, time, os
import numpy as np
from scipy.ndimage import map_coordinates
import diffusion_lib as R

OUT = os.path.join(RES, 'coupled_3d.json')
beta, N, M, d = 0.5, 200000, 2000, 3
RANKS = [8, 16, 32, 64]
box = np.array([[-2.8, 2.8]] * d)
def V3(X): return ((X ** 2 - 1) ** 2).sum(1) + beta / 2 * ((X[:, 1:] - X[:, :-1]) ** 2).sum(1)
def grad(X):
    G = 4 * X * (X ** 2 - 1); Dd = X[:, 1:] - X[:, :-1]; G[:, :-1] -= beta * Dd; G[:, 1:] += beta * Dd; return G


def stationary_samples(M, rng, burn=40.0, dt=2e-3):
    x = rng.uniform(box[:, 0] * 0.5, box[:, 1] * 0.5, size=(M, d))
    for _ in range(int(round(burn / dt))):
        x = np.clip(x - grad(x) * dt + np.sqrt(2 * dt) * rng.standard_normal(x.shape), box[:, 0], box[:, 1])
    return x


def one_well_source(M, rng):
    out = np.empty((0, d))
    while len(out) < M:
        y = stationary_samples(12000, rng); acc = rng.random(len(y)) < np.prod(1 / (1 + np.exp(-4 * y)), axis=1)
        out = np.vstack([out, y[acc]])
    return out[:M]


# ---------------------------------------------------------------- FD spectrum on 41^3 (computed once, reused)
if os.path.exists(os.path.join(RES, 'coupled_3d_fd_grid.npz')):
    z = np.load(os.path.join(RES, 'coupled_3d_fd_grid.npz')); lam_fd = z['lam']; U = z['U']; axes = list(z['axes'])
else:
    Gfd = R.fd_nd(V3, box, 41, kmax=64); lam_fd, U, axes = Gfd['lam'], Gfd['U'], Gfd['axes']
    np.savez(os.path.join(RES, 'coupled_3d_fd_grid.npz'), lam=lam_fd, U=U, axes=np.array(axes))
h = np.array([a[1] - a[0] for a in axes]); lo = np.array([a[0] for a in axes])
dU = [np.gradient(U, h[ax], axis=ax) for ax in range(d)]
w_grid = None


def fd_field(Y, w):
    """rho and grad rho of sum_k w_k phi_k (FD eigenfunctions), trilinear interpolation of contracted grids."""
    r1 = len(w); coords = ((Y - lo) / h).T
    rho = map_coordinates(U[..., :r1] @ w, coords, order=1, mode='nearest')
    g = np.stack([map_coordinates(dU[ax][..., :r1] @ w, coords, order=1, mode='nearest') for ax in range(d)], 1)
    return rho, g


def fd_coefficients(X0, r):
    coords = ((X0 - lo) / h).T
    return np.array([1.0] + [map_coordinates(U[..., k], coords, order=1, mode='nearest').mean() for k in range(1, r + 1)])


def bkt_field_rk4(field, c0, lam, T, dt, X0, eps0=1e-3, vmax=20.0):
    X = X0.copy(); floor = np.zeros(len(X), bool); cap = np.zeros(len(X), bool); proj = lambda Y: np.clip(Y, box[:, 0], box[:, 1])
    def vel(Y, t):
        rho, g = field(Y, np.exp(-lam * t) * c0); floor[:] |= rho < eps0
        v = -g / np.maximum(rho, eps0)[:, None]; nv = np.linalg.norm(v, axis=1, keepdims=True); cap[:] |= nv[:, 0] > vmax
        return v * np.minimum(1.0, vmax / np.maximum(nv, 1e-12))
    for i in range(int(round(T / dt))):
        t = i * dt; k1 = vel(X, t); k2 = vel(proj(X + .5 * dt * k1), t + .5 * dt); k3 = vel(proj(X + .5 * dt * k2), t + .5 * dt); k4 = vel(proj(X + dt * k3), t + dt)
        X = proj(X + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
    return X, float((floor | cap).mean())


# masses of the eight wells under the FD density; a grid point on a boundary x_i = 0 is shared equally by both sides
mesh = np.meshgrid(*axes, indexing='ij'); pts = np.stack([m.ravel() for m in mesh], 1); wts = np.exp(-(V3(pts) - V3(pts).min()))
right = np.where(np.abs(pts) < 1e-9, 0.5, (pts > 0).astype(float))
fd_masses = np.array([(wts * np.prod([right[:, i] if (w >> i) & 1 else 1 - right[:, i] for i in range(d)], axis=0)).sum() for w in range(2 ** d)]); fd_masses /= fd_masses.sum()

state = json.load(open(OUT)) if os.path.exists(OUT) else dict(rows=[])
t_start = time.time()
if 'reference' not in state:
    Y1 = stationary_samples(M, np.random.default_rng(7)); rr_ = np.random.default_rng(310000)
    ref = [R.sliced_w2(stationary_samples(M, rr_), stationary_samples(M, rr_)) for _ in range(10)]
    np.save(os.path.join(RES, 'coupled_3d_target.npy'), Y1)
    state.update(reference=dict(mean=float(np.mean(ref)), sd=float(np.std(ref, ddof=1))), fd=dict(lam=lam_fd[:9].tolist(), masses=fd_masses.tolist()),
                 target_masses=R.basin_masses_sign(Y1).tolist())
    json.dump(state, open(OUT, 'w'), indent=1)
Y1 = np.load(os.path.join(RES, 'coupled_3d_target.npy')); metric = lambda Z: R.sliced_w2(Z, Y1)
print(f"reference {state['reference']['mean']:.4f} +- {state['reference']['sd']:.4f}; FD lam {np.round(lam_fd[1:9], 4)}; FD masses {np.round(fd_masses, 3)} | {time.time()-t_start:.0f}s", flush=True)
done = {x['seed'] for x in state['rows']}
tv = lambda m: float(0.5 * np.abs(np.asarray(m) - fd_masses).sum())
for seed in range(10):
    if seed in done: continue
    rng = np.random.default_rng(100 + seed); X, Y = R.simulate_chains(grad, box, N, rng); Xd, Yd = X.reshape(-1, d), Y.reshape(-1, d)
    t0 = time.time(); est = R.GEDMD(R.TensorRBF(box, 8, wfrac=0.075), Xd, Yd, tol=1e-8); t_fit = time.time() - t0
    X0 = one_well_source(M, np.random.default_rng(500 + seed))
    row = dict(seed=seed, J=est.dic.size(), kept=est.kept, lam_est=est.lam[1:9].tolist(), fit_seconds=t_fit, source_masses=R.basin_masses_sign(X0).tolist(),
               source_w2=metric(X0), koopman={}, fd={}, lawgd={})
    for r in RANKS:
        rr = min(r, est.kept - 1)
        t0 = time.time(); Xk, dk = R.bkt_tensor(est, X0, rr, 8 / est.lam[1], 0.05, box=box); tk = time.time() - t0
        row['koopman'][str(r)] = dict(w2=metric(Xk), masses=R.basin_masses_sign(Xk).tolist(), tv=tv(R.basin_masses_sign(Xk)), safeguard=dk['safeguard_fraction'],
                                      dis_mean=float(np.mean([est.disagreement(k) for k in range(1, rr + 1)])), seconds=tk)
        t0 = time.time(); Xf, sgf = bkt_field_rk4(fd_field, fd_coefficients(X0, r), lam_fd[:r + 1], 8 / lam_fd[1], 0.05, X0); tf = time.time() - t0
        row['fd'][str(r)] = dict(w2=metric(Xf), masses=R.basin_masses_sign(Xf).tolist(), tv=tv(R.basin_masses_sign(Xf)), safeguard=sgf, seconds=tf)
        steps = int(round((8 / est.lam[1]) / 0.05))
        t0 = time.time(); Xl, dl = R.lawgd_tensor(est, X0, rr, 8.0, 8.0 / steps, box=box, vmax=20.0 / est.lam[1]); tl = time.time() - t0
        row['lawgd'][str(r)] = dict(w2=metric(Xl), masses=R.basin_masses_sign(Xl).tolist(), tv=tv(R.basin_masses_sign(Xl)), seconds=tl)
        print(f"seed={seed} r={r:2d} | FD W2 {row['fd'][str(r)]['w2']:.4f} TV {row['fd'][str(r)]['tv']:.3f} | Koopman W2 {row['koopman'][str(r)]['w2']:.4f} TV {row['koopman'][str(r)]['tv']:.3f} "
              f"sg {dk['safeguard_fraction']:.3f} dis {row['koopman'][str(r)]['dis_mean']:.3f} ({tk:.0f}s) | LAWGD W2 {row['lawgd'][str(r)]['w2']:.4f} TV {row['lawgd'][str(r)]['tv']:.3f} ({tl:.0f}s) "
              f"| ref {state['reference']['mean']:.4f} | {time.time()-t_start:.0f}s", flush=True)
    state['rows'].append(row); json.dump(state, open(OUT, 'w'), indent=1)
print('done', time.time() - t_start)
