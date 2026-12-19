"""Barrier-height scan in one dimension, V = a (x^2-1)^2, with trajectory data.

Source: the target restricted smoothly to the right well, density proportional to pi(x) s(4x), s the logistic
function; its ratio to pi is s(4x)/Z <= 2, bounded and smooth for every a, so that a failure is not due to the
truncation. Data: the paper's protocol (2e5 pairs, 500 chains, burn-in 20, lag 0.1, Euler 2e-3). Two chain
initializations: 'both' (uniform in [-1.4, 1.4]) and 'right' (uniform in [0.5, 1.5]); independent random streams.
Eigenpairs: FD on a grid (accurate spectrum, control) and reversible gEDMD with two dictionaries,
'fixed' (80 Gaussians on [-2.8, 2.8], width 0.14, as in the paper's product experiments) and
'adapted' (120 Gaussians on [-L, L], L where a(L^2-1)^2 = 12, width twice the spacing); whitening 1e-10.
BKT: r = 16, M = 2000, regime (S), horizon 8/lambda_1 of the spectrum used, per-particle adaptive Dormand-Prince
in physical time (at most 4000 iterations). Ten realizations.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'data'); os.makedirs(RES, exist_ok=True)
sys.path.insert(0, HERE)
import json, sys, time, os
import numpy as np
import diffusion_lib as R

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(RES, 'barrier_scan.json')
AS = [1, 2, 3, 4, 6, 8, 10, 12]
N, M, r, KAPPA, MAXIT = 200000, 2000, 16, 4.0, 4000
box = np.array([[-2.8, 2.8]])
results = json.load(open(OUT)) if os.path.exists(OUT) else []
done = {(x['a'], x['init'], x['seed']) for x in results}
t_start = time.time()
for a in AS:
    V = lambda x, a=a: a * (x ** 2 - 1) ** 2
    grad = lambda X, a=a: 4 * a * X * (X ** 2 - 1)
    Lg = float(np.sqrt(1 + np.sqrt(40 / a))); G = R.fd_1d(V, N=2001, L=Lg); lam_fd = float(G['lam'][1])
    fd_modes = lambda Y, idx, G=G: R.fd_modes_1d(G, Y, idx)
    # fine grid for exact sampling of the source and of the target
    xf = np.linspace(-Lg, Lg, 400001); pf = np.exp(-V(xf)); pf /= pf.sum()
    cdf_t = np.cumsum(pf); cdf_t /= cdf_t[-1]
    ps = pf / (1 + np.exp(-KAPPA * xf)); cdf_s = np.cumsum(ps); cdf_s /= cdf_s[-1]
    rng_ref = np.random.default_rng(1000 + a)
    ref = [R.w2_1d(np.interp(rng_ref.random(M), cdf_t, xf), cdf_t, xf) for _ in range(10)]
    Lb = float(np.sqrt(1 + np.sqrt(12 / a)))
    dics = {'fixed': lambda: R.TensorRBF(box, 80, width=0.14),
            'adapted': lambda: R.TensorRBF(np.array([[-Lb, Lb]]), 120, width=2 * (2 * Lb / 119))}
    print(f"a={a}: lambda_1 FD {lam_fd:.4e}, lambda_2 {G['lam'][2]:.3f}, reference {np.mean(ref):.4f} +- {np.std(ref, ddof=1):.4f}, adapted box {Lb:.2f}", flush=True)
    for init_name, base in (('both', 100), ('right', 300)):
        init = None if init_name == 'both' else (lambda chains, rng: rng.uniform(0.5, 1.5, size=(chains, 1)))
        for seed in range(10):
            if (a, init_name, seed) in done: continue
            rng = np.random.default_rng(base + seed)
            X, Y = R.simulate_chains(grad, box, N, rng, init=init); Xd, Yd = X.reshape(-1, 1), Y.reshape(-1, 1)
            X0 = np.interp(rng.random(M), cdf_s, xf)[:, None]
            row = dict(a=a, init=init_name, seed=seed, lam1_fd=lam_fd, transitions=R.count_transitions(X),
                       layer_samples=int((np.abs(Xd[:, 0]) < 0.3).sum()), data_left_fraction=float((Xd[:, 0] < 0).mean()),
                       reference_mean=float(np.mean(ref)), reference_sd=float(np.std(ref, ddof=1)), source_left=float((X0[:, 0] < 0).mean()))
            t0 = time.time(); Xf, df = R.transport_pp(X0, G['lam'], fd_modes, r, 8 / lam_fd, box=box, max_iter=MAXIT)
            row['fd'] = dict(w2=R.w2_1d(Xf, cdf_t, xf), left=float((Xf[:, 0] < 0).mean()), safeguard=df['safeguard_fraction'],
                             unfinished=df['unfinished_fraction'], mean_steps=df['mean_steps'], seconds=time.time() - t0)
            for dname, mk in dics.items():
                est = R.GEDMD(mk(), Xd, Yd, tol=1e-10)
                rr = min(r, est.kept - 1)
                t0 = time.time(); Xt, dg = R.transport_pp(X0, est.lam, R.modes_from_est(est), rr, 8 / est.lam[1], box=box, max_iter=MAXIT)
                row[dname] = dict(lam1=float(est.lam[1]), lam1_lag=float(est.lam_lag[1]), rel=float(est.lam[1] / lam_fd - 1),
                                  dis1=est.disagreement(1), dis_mean=float(np.mean([est.disagreement(k) for k in range(1, rr + 1)])),
                                  kept=est.kept, w2=R.w2_1d(Xt, cdf_t, xf), left=float((Xt[:, 0] < 0).mean()),
                                  safeguard=dg['safeguard_fraction'], unfinished=dg['unfinished_fraction'], mean_steps=dg['mean_steps'],
                                  seconds=time.time() - t0)
            results.append(row); json.dump(results, open(OUT, 'w'), indent=1)
            fx, ad = row['fixed'], row['adapted']
            print(f"a={a:2d} {init_name:5s} s={seed} trans {row['transitions']:5d} layer {row['layer_samples']:5d} dataL {row['data_left_fraction']:.3f} | "
                  f"FD W2 {row['fd']['w2']:.4f} L {row['fd']['left']:.3f} sg {row['fd']['safeguard']:.3f} st {row['fd']['mean_steps']:.0f} | "
                  f"fixed rel {fx['rel']:+.3f} dis {fx['dis1']:.3f} W2 {fx['w2']:.4f} L {fx['left']:.3f} sg {fx['safeguard']:.3f} uf {fx['unfinished']:.2f} | "
                  f"adapt rel {ad['rel']:+.3f} dis {ad['dis1']:.3f} W2 {ad['w2']:.4f} L {ad['left']:.3f} sg {ad['safeguard']:.3f} uf {ad['unfinished']:.2f} | ref {np.mean(ref):.4f} | {time.time()-t_start:.0f}s", flush=True)
print('done', time.time() - t_start)
