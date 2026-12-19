"""Two well-separated Gaussian mixtures in one dimension, with barriers of 33 and 34 kT.

Targets: (i)  1/2 N(0.9, s2) + 1/2 N(-0.9, s2), source N(0.9, s2)        [mode discovery]
         (ii) 10/11 N(-0.9, s2) + 1/11 N(0.9, s2), source 1/2-1/2        [weight equilibration]
with s2 = 0.012.
Part A. Estimated eigenpairs: n = 2e5 exact samples of the target (plus lag-0.1 pairs simulated from them for
        the consistency diagnostic), 80 Gaussians of width 0.14 on [-1.8, 1.8], regime (S), r = 16, BKT with the
        per-particle adaptive integrator to T = 8 / lambda_hat_1, stopped after 4000 iterations (the fraction of
        unfinished particles is recorded; they sit at sinks of the safeguarded field).
Part B. Exact eigenfunction (two-state committor form), eigenvalue lambda_hat_1 = kappa lambda_1 (lambda_1 by
        the two-state formula), r = 1, T = 8 / lambda_hat_1, kappa in {1e-2, 1e-1, 1, 10, 1e2, 1e6}: the effect
        of an eigenvalue error alone (Remark on eigenvalue errors).
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'data'); os.makedirs(RES, exist_ok=True)
sys.path.insert(0, HERE)
import json, os, sys, time
import numpy as np
from scipy import integrate
import diffusion_lib as R

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(RES, 'gaussian_mixtures.json')
M, N = 2000, 200000
box = np.array([[-1.8, 1.8]])
XG = np.linspace(-1.8, 1.8, 36001)


def mixture(ws, ms, s2):
    p = lambda x: sum(w * np.exp(-(x - m) ** 2 / (2 * s2)) / np.sqrt(2 * np.pi * s2) for w, m in zip(ws, ms))
    grad = lambda x: sum(w * np.exp(-(x - m) ** 2 / (2 * s2)) / np.sqrt(2 * np.pi * s2) * (-(x - m) / s2) for w, m in zip(ws, ms))
    gradV = lambda X: -grad(X) / p(X)            # V = -log p
    return p, gradV


def two_state(p, ws, ms):
    """Barrier, lambda_1, MFPTs and the committor eigenfunction of a two-well density p on the grid."""
    px = p(XG); mask = (XG > min(ms) + 0.05) & (XG < max(ms) - 0.05); xs = XG[mask][np.argmin(px[mask])]
    dV = float(np.log(px.max() / p(xs)))
    I, _ = integrate.quad(lambda y: 1.0 / p(y), min(ms), max(ms), limit=500, points=[xs])
    wL = ws[int(np.argmin(ms))]; wR = ws[int(np.argmax(ms))]; lam1 = (1 / wL + 1 / wR) / I
    # committor to the right well: q(x) = int_{xL}^{x} 1/p / int_{xL}^{xR} 1/p (log-sum-exp free: 1/p stays < 1e300)
    inv = 1.0 / px; cum = integrate.cumulative_trapezoid(inv, XG, initial=0.0)
    iL, iR = np.searchsorted(XG, min(ms)), np.searchsorted(XG, max(ms))
    q = np.clip((cum - cum[iL]) / (cum[iR] - cum[iL]), 0, 1)
    phi1 = (q - wR) / np.sqrt(wL * wR)
    # one Picard iteration of the eigenvalue equation (pi phi')' = -lam pi phi: corrects the tails,
    # where the committor form has phi' ~ 1/pi instead of phi' ~ Pi_well/pi
    for _ in range(2):
        Psi = -integrate.cumulative_trapezoid(px * phi1, XG, initial=0.0); dphi1 = lam1 * Psi / px
        phi1 = integrate.cumulative_trapezoid(dphi1, XG, initial=0.0); dx = XG[1] - XG[0]
        phi1 = phi1 - np.sum(px * phi1) * dx; phi1 = phi1 / np.sqrt(np.sum(px * phi1 ** 2) * dx)
        Psi = -integrate.cumulative_trapezoid(px * phi1, XG, initial=0.0); dphi1 = lam1 * Psi / px
    if phi1[-1] < 0: phi1, dphi1 = -phi1, -dphi1
    cdf = np.cumsum(px); cdf /= cdf[-1]
    return dict(saddle=float(xs), barrier=dV, lam1=lam1, mfpt_RL=wR * I, mfpt_LR=wL * I, phi1=phi1, dphi1=dphi1, cdf=cdf,
                layer_mass=float(px[np.abs(XG) < 0.3].sum() * (XG[1] - XG[0])))


def sample_mixture(ws, ms, s2, n, rng):
    comp = rng.choice(len(ws), size=n, p=ws); return (np.asarray(ms)[comp] + np.sqrt(s2) * rng.standard_normal(n))[:, None]


def lag_pairs(X, gradV, rng, tau=0.1, dt=2e-3):
    Y = X.copy()
    for _ in range(int(round(tau / dt))):
        Y = Y - gradV(Y) * dt + np.sqrt(2 * dt) * rng.standard_normal(Y.shape)
    return np.clip(Y, box[:, 0], box[:, 1])


def exact_modes(ts):
    def modes(Y, idx):
        y = np.atleast_2d(Y)[:, 0]; P = np.stack([np.ones_like(y), np.interp(y, XG, ts['phi1'])], 1)
        dP = np.stack([np.zeros_like(y), np.interp(y, XG, ts['dphi1'])], 1)[:, :, None]
        return P[:, idx], dP[:, idx]
    return modes


S2, MAXIT = 0.012, 4000
results = json.load(open(OUT)) if os.path.exists(OUT) else dict(partA=[], partB=[])
have = {(r_['case'], r_['seed']) for r_ in results['partA']}
haveB = {(r_['case'], r_['kappa'], r_['seed']) for r_ in results['partB']}
t0 = time.time()
cases = {'discovery': dict(ws=[0.5, 0.5], ms=[0.9, -0.9], src=lambda rng, s2: sample_mixture([1.0], [0.9], s2, M, rng)),
         'equilibration': dict(ws=[1 / 11, 10 / 11], ms=[0.9, -0.9], src=lambda rng, s2: sample_mixture([0.5, 0.5], [0.9, -0.9], s2, M, rng))}

# ---------------------------------------------------------------- Part A: estimated eigenpairs
for name, case in cases.items():
    s2 = S2; p, gradV = mixture(case['ws'], case['ms'], s2); ts = two_state(p, case['ws'], case['ms'])
    target_left = case['ws'][int(np.argmin(case['ms']))]
    for seed in range(3):
        if (name, seed) in have: continue
        rng = np.random.default_rng(seed)
        Xd = sample_mixture(case['ws'], case['ms'], s2, N, rng); Yd = lag_pairs(Xd, gradV, rng)
        ref = [R.w2_1d(np.interp(rng.random(M), ts['cdf'], XG), ts['cdf'], XG) for _ in range(10)]
        X0 = case['src'](rng, s2)
        common = dict(case=name, s2=s2, seed=seed, barrier=ts['barrier'], lam1_two_state=ts['lam1'], target_left=target_left,
                      source_left=float((X0[:, 0] < 0).mean()), reference_mean=float(np.mean(ref)), reference_sd=float(np.std(ref, ddof=1)),
                      layer_samples=int((np.abs(Xd[:, 0]) < 0.3).sum()), layer_mass=ts['layer_mass'])
        est = R.GEDMD(R.TensorRBF(box, 80, width=0.14), Xd, Yd, tol=1e-10)
        Xt, dg = R.transport_per_particle(X0, est.lam, est.modes, 16, 8 / est.lam[1], box=box, max_iter=MAXIT)
        results['partA'].append(dict(common, width=0.14, r=16, lam1_est=float(est.lam[1]), ratio=float(est.lam[1] / ts['lam1']), lam1_lag=float(est.lam_lag[1]),
                                     disagreement1=est.disagreement(1), w2=R.w2_1d(Xt, ts['cdf'], XG), left=float((Xt[:, 0] < 0).mean()),
                                     safeguard=dg['safeguard_fraction'], floor=dg['floor_fraction'], cap=dg['cap_fraction'],
                                     mean_steps=dg['mean_steps'], unfinished=dg['unfinished_fraction']))
        x = results['partA'][-1]
        print(f"A {name:13s} seed={seed} | barrier {ts['barrier']:5.1f} lam1 {ts['lam1']:.2e} est {est.lam[1]:.2e} ratio {x['ratio']:.2e} dis {x['disagreement1']:.2f} layer {x['layer_samples']} | "
              f"W2 {x['w2']:.4f} left {x['left']:.3f} (target {target_left:.3f}) sg {x['safeguard']:.3f} steps {x['mean_steps']:.0f} uf {x['unfinished']:.2f} | {time.time()-t0:.0f}s", flush=True)
        json.dump(results, open(OUT, 'w'), indent=1)

# ---------------------------------------------------------------- Part B: exact eigenfunction, wrong eigenvalue
for name, case in cases.items():
    s2 = S2; p, gradV = mixture(case['ws'], case['ms'], s2); ts = two_state(p, case['ws'], case['ms'])
    target_left = case['ws'][int(np.argmin(case['ms']))]
    for seed in range(3):
        rng = np.random.default_rng(10 + seed); X0 = case['src'](rng, s2)
        for kappa in [1e-2, 1e-1, 1.0, 10.0, 1e2, 1e6]:
            if (name, kappa, seed) in haveB: continue
            lam = np.array([0.0, kappa * ts['lam1']])
            Xt, dg = R.transport_per_particle(X0, lam, exact_modes(ts), 1, 8 / lam[1], box=box, max_iter=MAXIT)
            row = dict(case=name, seed=seed, kappa=kappa, lam1=ts['lam1'], barrier=ts['barrier'], w2=R.w2_1d(Xt, ts['cdf'], XG), left=float((Xt[:, 0] < 0).mean()),
                       target_left=target_left, source_left=float((X0[:, 0] < 0).mean()), safeguard=dg['safeguard_fraction'], floor=dg['floor_fraction'],
                       cap=dg['cap_fraction'], mean_steps=dg['mean_steps'], max_steps=dg['max_steps'], unfinished=dg['unfinished_fraction'],
                       c1=float(dg['coefficients'][1]))
            results['partB'].append(row)
            print(f"B {name:13s} seed={seed} kappa={kappa:.0e} | W2 {row['w2']:.4f} left {row['left']:.3f} (target {target_left:.3f}) sg {row['safeguard']:.3f} "
                  f"steps {row['mean_steps']:.0f}/{row['max_steps']} uf {row['unfinished']:.2f} | {time.time()-t0:.0f}s", flush=True)
        json.dump(results, open(OUT, 'w'), indent=1)
print('done', time.time() - t0)
