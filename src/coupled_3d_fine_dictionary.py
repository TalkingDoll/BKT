"""The coupled three-dimensional double well of coupled_3d.py with a finer joint dictionary.

Same system, data (seeds 100+s), sources (seeds 500+s), target sample and metric as coupled_3d.py. The dictionary is
the constant plus 12^3 tensor Gaussians (J = 1729), the per-axis resolution of the two-dimensional experiments
(12 Gaussians per axis, width 7.5% of the box), whitening 1e-8. BKT and LAWGD at r in {8, 16, 32, 64} with the
same steps as in coupled_3d.py, with the velocity evaluated through the tensor structure of the dictionary (TensorField). Records the estimated eigenvalues, the number of retained functions, the time of the fit and of
the transport, the sliced W2 error and the orthant masses.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'data'); os.makedirs(RES, exist_ok=True)
sys.path.insert(0, HERE)
import json, time, os
import numpy as np
import diffusion_lib as R

OUT = os.path.join(RES, 'coupled_3d_fine_dictionary.json')
beta, N, M, d = 0.5, 200000, 2000, 3
RANKS = [8, 16, 32, 64]
box = np.array([[-2.8, 2.8]] * d)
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


coarse = json.load(open(os.path.join(RES, 'coupled_3d.json'))); fd_masses = np.array(coarse['fd']['masses'])
Y1 = np.load(os.path.join(RES, 'coupled_3d_target.npy')); metric = lambda Z: R.sliced_w2(Z, Y1)
tv = lambda m: float(0.5 * np.abs(np.asarray(m) - fd_masses).sum())
state = json.load(open(OUT)) if os.path.exists(OUT) else dict(rows=[])
done = {x['seed'] for x in state['rows']}
t_start = time.time()
for seed in range(10):
    if seed in done: continue
    rng = np.random.default_rng(100 + seed); X, Y = R.simulate_chains(grad, box, N, rng); Xd, Yd = X.reshape(-1, d), Y.reshape(-1, d)
    t0 = time.time(); est = R.GEDMD(R.TensorRBF(box, 12, wfrac=0.075), Xd, Yd, tol=1e-8); t_fit = time.time() - t0
    X0 = one_well_source(M, np.random.default_rng(500 + seed))
    row = dict(seed=seed, data_masses=R.basin_masses_sign(Xd).tolist(), data_masses_first=R.basin_masses_sign(X[:X.shape[0] // 2].reshape(-1, d)).tolist(),
               data_masses_second=R.basin_masses_sign(X[X.shape[0] // 2:].reshape(-1, d)).tolist(), source_masses=R.basin_masses_sign(X0).tolist(), J=est.dic.size(), kept=est.kept, lam_est=est.lam[1:9].tolist(), lam_lag=est.lam_lag[1:9].tolist(), dis_first7=[est.disagreement(k) for k in range(1, 8)], fit_seconds=t_fit, koopman={}, lawgd={})
    for r in RANKS:
        rr = min(r, est.kept - 1); steps = int(round((8 / est.lam[1]) / 0.05))
        t0 = time.time(); Xk, dk = R.bkt_tensor(est, X0, rr, 8 / est.lam[1], 0.05, box=box); tk = time.time() - t0
        row['koopman'][str(r)] = dict(w2=metric(Xk), masses=R.basin_masses_sign(Xk).tolist(), tv=tv(R.basin_masses_sign(Xk)), safeguard=dk['safeguard_fraction'],
                                      dis_mean=float(np.mean([est.disagreement(k) for k in range(1, rr + 1)])), seconds=tk, steps=steps)
        t0 = time.time(); Xl, dl = R.lawgd_tensor(est, X0, rr, 8.0, 8.0 / steps, box=box, vmax=20.0 / est.lam[1]); tl = time.time() - t0
        row['lawgd'][str(r)] = dict(w2=metric(Xl), masses=R.basin_masses_sign(Xl).tolist(), tv=tv(R.basin_masses_sign(Xl)), seconds=tl, steps=steps)
        print(f"seed={seed} J={row['J']} kept={est.kept} r={r:2d} lam1 {est.lam[1]:.4f} (FD {coarse['fd']['lam'][1]:.4f}) | BKT W2 {row['koopman'][str(r)]['w2']:.4f} "
              f"TV {row['koopman'][str(r)]['tv']:.3f} sg {dk['safeguard_fraction']:.3f} ({tk:.0f}s) | LAWGD W2 {row['lawgd'][str(r)]['w2']:.4f} TV {row['lawgd'][str(r)]['tv']:.3f} ({tl:.0f}s) "
              f"| fit {t_fit:.0f}s | {time.time()-t_start:.0f}s", flush=True)
    state['rows'].append(row); json.dump(state, open(OUT, 'w'), indent=1)
print('done', time.time() - t_start)
