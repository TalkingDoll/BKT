"""LAWGD against BKT with the same estimated eigenpairs, in the exact protocol of Table 1.

Uses the paper's code (bktlib = cells 1-4 of BKT_experiments.ipynb) for the potentials, the trajectory data
(training_data, seeds 100+s), the reversible gEDMD (RREstimate, Koopman (RBF): J = 145, r = 64), the target
sample (stationary_samples with seed 7), the sources (seeds 500+s) and the metric (sliced W2, 64 directions of
seed 0). BKT: RK4 with the step of Table 1 (0.05 for the double wells, 0.02 for the four wells) and the horizon
8/lambda_1 of the FD spectrum (rounded to the step for the double wells, as in the paper). LAWGD: the same
eigenpairs, the same initial particles, velocity -sum_k lam_k^{-1} m_k grad phi_k with the moments re-estimated at
every stage, the same number of RK4 steps over s in [0, 8], the same velocity bound (20 in physical time, i.e.
20/lambda_1 in s) and the same box. Checkpoints s = lambda_1 t in {0.1, 0.5, 1, 2, 4, 8}.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'data'); os.makedirs(RES, exist_ok=True)
sys.path.insert(0, HERE)
import json, sys, time, os
import numpy as np
import bktlib as B
import diffusion_lib as R

OUT = os.path.join(RES, 'lawgd_comparison.json')
CHECK = (0.1, 0.5, 1.0, 2.0, 4.0, 8.0)
M = 2000


def bump_source(seed, both):
    rng = np.random.default_rng(seed)
    grid = np.linspace(0.4, 1.6, 4001); dens = np.cos(np.pi * (grid - 1) / 1.2) ** 2; cdf = np.cumsum(dens); cdf /= cdf[-1]; cdf[0] = 0.0
    if both:   # four wells: bump(1, 0.6) in both coordinates (protocol_synthetic.regular_stage)
        return np.column_stack([B.bump_sampler(1., .6, M, rng) for _ in range(2)])
    return np.column_stack([np.interp(rng.random(M), cdf, grid), np.sqrt(0.3) * rng.standard_normal(M)])   # new_source


results = json.load(open(OUT)) if os.path.exists(OUT) else []
done = {(r_['system'], r_['seed']) for r_ in results}
t_start = time.time()
systems = [('A2_beta0.0', 'A', 0.0), ('A2_beta0.25', 'A', 0.25), ('A2_beta0.5', 'A', 0.5), ('A2_beta1.0', 'A', 1.0), ('B_quartic4', 'quartic4', 0.0)]
for name, kind, beta in systems:
    pot = B.Potential(kind, d=2, beta=beta)
    ex = B.exact_2d(pot, n=201, kmax=129); lam1_fd = float(ex['lam'][1])
    dt = 0.05 if kind == 'A' else 0.02
    T = round((8. / lam1_fd) / dt) * dt if kind == 'A' else 8. / lam1_fd
    target = B.stationary_samples(pot, M, np.random.default_rng(7))
    metric = lambda Z, target=target: B.sliced_w2(Z, target)
    ref = B.reference_for_potential(pot, M, name)
    print(name, 'lambda_1 FD', lam1_fd, 'T', T, 'reference', {k: ref[k] for k in ref if k in ('mean', 'std', 'metrics')} if isinstance(ref, dict) else ref, flush=True)
    for seed in range(10):
        if (name, seed) in done: continue
        est = B.fit_for(pot, 'rbf', 200000, seed)
        X0 = bump_source(500 + seed, both=(kind != 'A'))
        box = pot.box if not pot.full_plane else None
        t0 = time.time(); Xb, db = R.bkt_fast(est, X0, 64, T, dt, box=box, checkpoints=[c / lam1_fd for c in CHECK], metric=metric); tb = time.time() - t0
        nsteps = int(round(T / dt)); ds = 8.0 / nsteps
        t0 = time.time(); Xl, dl = R.lawgd_fast(est, X0, 64, 8.0, ds, box=box, vmax=20.0 / lam1_fd, checkpoints=CHECK, metric=metric); tl = time.time() - t0
        row = dict(system=name, seed=seed, lam1_fd=lam1_fd, lam1_est=float(est.lam[1]), T=T, dt=dt, steps=nsteps,
                   bkt=dict(final=metric(Xb), checkpoints=[[float(c), float(v)] for c, v in db['checkpoints']], seconds=tb, safeguard=db['safeguard_fraction'],
                            masses=B.well_masses(Xb, pot).tolist()),
                   lawgd=dict(final=metric(Xl), checkpoints=[[float(c), float(v)] for c, v in dl['checkpoints']], seconds=tl, cap=dl['cap_fraction'],
                              masses=B.well_masses(Xl, pot).tolist()),
                   target_masses=B.well_masses(target, pot).tolist(), reference=ref)
        results.append(row); json.dump(results, open(OUT, 'w'), indent=1, default=float)
        cb = ' '.join(f"{v:.3f}" for _, v in db['checkpoints']); cl = ' '.join(f"{v:.3f}" for _, v in dl['checkpoints'])
        print(f"{name} seed={seed} | BKT [{cb}] {tb:.1f}s sg {db['safeguard_fraction']:.3f} | LAWGD [{cl}] {tl:.1f}s | {time.time()-t_start:.0f}s", flush=True)
print('done', time.time() - t_start)
