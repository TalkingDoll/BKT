"""Stationarity diagnostic for the barrier-height scan: left-well occupancy in the first and second halves of the
trajectory data (same random streams as barrier_scan.py, so the trajectories are identical)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'data'); os.makedirs(RES, exist_ok=True)
sys.path.insert(0, HERE)
import json, numpy as np, diffusion_lib as R
box = np.array([[-2.8, 2.8]]); out = []
for a in (1, 2, 3, 4, 6, 8, 10, 12):
    grad = lambda X, a=a: 4 * a * X * (X ** 2 - 1)
    for init_name, base in (('both', 100), ('right', 300)):
        init = None if init_name == 'both' else (lambda chains, rng: rng.uniform(0.5, 1.5, size=(chains, 1)))
        for seed in range(10):
            rng = np.random.default_rng(base + seed); X, Y = R.simulate_chains(grad, box, 200000, rng, init=init)
            h = X.shape[0] // 2; first = float((X[:h, :, 0] < 0).mean()); second = float((X[h:, :, 0] < 0).mean())
            out.append(dict(a=a, init=init_name, seed=seed, left_first=first, left_second=second, drift=second - first))
    print(a, flush=True)
json.dump(out, open(os.path.join(RES, 'barrier_stationarity.json'), 'w'), indent=1)
