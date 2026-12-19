"""The barrier-height scan of barrier_scan.py with data from a biased simulation, reweighted.

Same system, source, BKT settings and metric as barrier_scan.py: V = a (x^2-1)^2, source equal to the target restricted
smoothly to the right well, the 'adapted' dictionary (120 Gaussians on [-L, L], L where V = 12, width twice the
spacing), r = 16, M = 2000, regime (S), horizon 8/lambda_1 of the spectrum used, per-particle adaptive Dormand-Prince
(at most 4000 iterations), the same reference (independent target samples, seed 1000 + a). For each a and realization:
  U    trajectory data of the unbiased dynamics, chains in both wells (the data of barrier_scan.py, seeds 100 + s), reversible
       gEDMD with whitening tolerance 1e-14;
  B    2e5 states from 500 chains of the dynamics with the biased potential V_b, equal to V outside (-1, 1) and to
       h (x^2-1)^2 inside, h = 2 (the barrier lowered to twice the temperature; seeds 700 + s); the Gram and
       Dirichlet matrices are averages over pi and are estimated with the importance weights w = exp(-(V - V_b))
       (WeightedGEDMD); tolerance 1e-14;
  BF   the eigenpairs of B with lambda_1 replaced by its FD value;
  FB   the FD eigenpairs with lambda_1 replaced by the estimate of B;
  F    the FD eigenpairs.
The arms B, BF, FB and F transport the same particles, so that BF and FB separate the error of the estimated
eigenfunctions from that of the estimated eigenvalue. The lag consistency check is not available for biased data.
lambda_1 for comparison: FD.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'data'); os.makedirs(RES, exist_ok=True)
sys.path.insert(0, HERE)
import json, time
import numpy as np
import diffusion_lib as R

OUT = os.path.join(RES, 'biased_barrier_scan.json')
AS = [int(a) for a in sys.argv[1:]] or [6, 8, 10]
N, M, r, KAPPA, MAXIT, H = 200000, 2000, 16, 4.0, 4000, 2.0
ARMS = ('U', 'B', 'BF', 'FB', 'F')
box = np.array([[-2.8, 2.8]])
results = json.load(open(OUT)) if os.path.exists(OUT) else []
rows = {(x['a'], x['seed']): x for x in results}
t_start = time.time()


for a in AS:
    V = lambda x, a=a: a * (x ** 2 - 1) ** 2
    dV = lambda x, a=a: 4 * a * x * (x ** 2 - 1)
    Vb = lambda x, a=a: np.where(np.abs(x) < 1, H, a) * (x ** 2 - 1) ** 2
    grad_b = lambda X, a=a: np.where(np.abs(X) < 1, H, a) * 4 * X * (X ** 2 - 1)
    Lg = float(np.sqrt(1 + np.sqrt(40 / a))); G = R.fd_1d(V, N=2001, L=Lg); lam1 = float(G['lam'][1])
    fd_modes = lambda Y, idx, G=G: R.fd_modes_1d(G, Y, idx)
    xf = np.linspace(-Lg, Lg, 400001); pf = np.exp(-V(xf)); pf /= pf.sum()
    cdf_t = np.cumsum(pf); cdf_t /= cdf_t[-1]
    ps = pf / (1 + np.exp(-KAPPA * xf)); cdf_s = np.cumsum(ps); cdf_s /= cdf_s[-1]
    rng_ref = np.random.default_rng(1000 + a)
    ref = [R.w2_1d(np.interp(rng_ref.random(M), cdf_t, xf), cdf_t, xf) for _ in range(10)]
    Lb = float(np.sqrt(1 + np.sqrt(12 / a)))
    dic = lambda: R.TensorRBF(np.array([[-Lb, Lb]]), 120, width=2 * (2 * Lb / 119))
    print(f"a={a}: lambda_1 {lam1:.4e}, reference {np.mean(ref):.4f} +- {np.std(ref, ddof=1):.4f}", flush=True)
    for seed in range(10):
        row = rows.get((a, seed))
        if row is None:
            row = dict(a=a, seed=seed, lam1=lam1, bias_height=H, reference_mean=float(np.mean(ref)), reference_sd=float(np.std(ref, ddof=1)))
            results.append(row); rows[(a, seed)] = row
        if all(k in row for k in ARMS): continue

        def run(key, lam, modes, rr, X0, extra):
            """BKT with the eigenvalues `lam` and the eigenfunctions `modes`, rank rr, horizon 8/lam[1]."""
            t0 = time.time(); Xt, dg = R.transport_pp(X0, lam, modes, rr, 8 / lam[1], box=box, max_iter=MAXIT)
            row[key] = dict(extra, lam1_est=float(lam[1]), ratio=float(lam[1] / lam1), w2=R.w2_1d(Xt, cdf_t, xf),
                            left=float((Xt[:, 0] < 0).mean()), safeguard=dg['safeguard_fraction'], unfinished=dg['unfinished_fraction'],
                            mean_steps=dg['mean_steps'], seconds=time.time() - t0)

        if 'U' not in row:   # the unbiased trajectory data of barrier_scan.py (same random stream, so the same data and source)
            rng = np.random.default_rng(100 + seed)
            X, Y = R.simulate_chains(lambda X: dV(X), box, N, rng); Xd, Yd = X.reshape(-1, 1), Y.reshape(-1, 1)
            X0 = np.interp(rng.random(M), cdf_s, xf)[:, None]
            est = R.GEDMD(dic(), Xd, Yd, tol=1e-14)
            run('U', est.lam, R.modes_from_est(est), min(r, est.kept - 1), X0,
                dict(transitions=R.count_transitions(X), layer_samples=int((np.abs(Xd[:, 0]) < 0.3).sum()), data_left=float((Xd[:, 0] < 0).mean()), kept=est.kept))
        # data of the biased dynamics, reweighted, and the three controls on the same particles
        rng = np.random.default_rng(700 + seed)
        X, _ = R.simulate_chains(grad_b, box, N, rng); Xd = X.reshape(-1, 1)
        w = np.exp(-(V(Xd[:, 0]) - Vb(Xd[:, 0])))
        X0 = np.interp(rng.random(M), cdf_s, xf)[:, None]
        est = R.WeightedGEDMD(dic(), Xd, w, tol=1e-14); rr = min(r, est.kept - 1); est_modes = R.modes_from_est(est)
        if 'B' not in row:
            h = X.shape[0] // 2; wt = w.reshape(X.shape[0], X.shape[1]); left = X[:, :, 0] < 0
            lf = lambda sl: float((wt[sl] * left[sl]).sum() / wt[sl].sum())
            run('B', est.lam, est_modes, rr, X0,
                dict(transitions=R.count_transitions(X), layer_samples=int((np.abs(Xd[:, 0]) < 0.3).sum()), ess=float(w.sum() ** 2 / (w ** 2).sum()),
                     data_left=lf(slice(None)), drift=lf(slice(h, None)) - lf(slice(0, h)), kept=est.kept))
        lam_fd = np.array(G['lam'][:r + 1], float)
        lam_bf = est.lam.copy(); lam_bf[1] = lam1; lam_fb = lam_fd.copy(); lam_fb[1] = est.lam[1]
        if 'BF' not in row: run('BF', lam_bf, est_modes, rr, X0, {})
        if 'FB' not in row: run('FB', lam_fb, fd_modes, r, X0, {})
        if 'F' not in row: run('F', lam_fd, fd_modes, r, X0, {})
        json.dump(results, open(OUT, 'w'), indent=1)
        print(f"a={a:2d} s={seed} | U trans {row['U']['transitions']:5d} ratio {row['U']['ratio']:.3f} | B trans {row['B']['transitions']:5d} ratio {row['B']['ratio']:.3f} | "
              + ' | '.join(f"{k} W2 {row[k]['w2']:.3f} L {row[k]['left']:.3f}" for k in ARMS) + f" | ref {np.mean(ref):.4f} | {time.time() - t_start:.0f}s", flush=True)
print('done', time.time() - t_start)
