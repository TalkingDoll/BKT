"""ERA5 reanalysis: BKT on daily winter anomalies of 500 hPa height and of total column water vapour.

The coordinates are treated one by one, as in the 10D and 50D product experiments: one reversible gEDMD estimate
(constant + Gaussians) per coordinate, with which BKT and LAWGD transport that coordinate.
The winters are split at random into a training half and a test half. The seasonal cycle, the trend, the EOFs and
the scaling are estimated from the training winters only; the test days are only projected. All errors are
distances to the test days. The settings are in configs/era5/config.json.

usage, from the project root:
    python -B src/era5_experiment.py                  all runs of the configuration that are not yet in data/era5.json
    python -B src/era5_experiment.py z500_eatl_d10    one run
    python -B src/era5_experiment.py z500_eatl_d10 --out check.json     write to another file (nothing is skipped)

The inputs data/era5_*.npz are in the Drive folder of the README; src/era5_data.py rebuilds them from the public
WeatherBench2 copy of ERA5."""
import os
for _k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'): os.environ[_k] = '1'
import sys, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import diffusion_lib as R

ROOT = os.path.join(HERE, '..'); DATA = os.path.join(ROOT, 'data'); RESULT = os.path.join(DATA, 'era5.json')
CONFIG = json.load(open(os.path.join(ROOT, 'configs', 'era5', 'config.json')))


# ----------------------------------------------------------------------------- inputs and coordinates
def load_input(name):
    """Daily NDJFM fields F (days x cells), regression matrix A of the seasonal cycle and trend, area weights W
    (None for the lattice of single cells) and the winter label of each day."""
    path = os.path.join(DATA, CONFIG['inputs'][name]['file'])
    if not os.path.exists(path):
        raise SystemExit(f'{path} is missing: download it from the Drive folder of the README, or run src/era5_data.py')
    z = np.load(path)
    return z['F'].astype(np.float64), z['A'], (z['W'] if 'W' in z.files else None), z['winter']


def split_winters(winter, rng):
    u = np.unique(winter); p = rng.permutation(u); return [np.isin(winter, np.sort(p[k::2])) for k in range(2)]


def coordinates(F, A, W, tr, d):
    """Standardized coordinates of all days, with every estimate taken from the training days `tr`: least-squares
    seasonal cycle and trend, then either the first d EOFs of the weighted anomalies (fields) or the first d cells
    themselves (lattice), divided by the training standard deviation. Also returns the explained variance."""
    coef, *_ = np.linalg.lstsq(A[tr], F[tr], rcond=None); X = F - A @ coef
    if W is None:
        X = X - X[tr].mean(0); return X[:, :d] / X[tr][:, :d].std(0), 1.0
    X = X * W; X = X - X[tr].mean(0); U, s, Vt = np.linalg.svd(X[tr], full_matrices=False)
    Vt = Vt * np.sign(Vt[np.arange(len(Vt)), np.abs(Vt).argmax(1)])[:, None]         # sign of each EOF: its largest loading is positive
    P = X @ Vt[:d].T; return P / P[tr].std(0), float((s[:d] ** 2).sum() / (s ** 2).sum())


def box_and_fits(Xtr, cfg, coords=None):
    """Box of each coordinate (training range without the `trim` most extreme values on each side) and the
    reversible gEDMD estimate of each coordinate in `coords` (all by default). With clip_training the training
    samples outside the box are moved to its edge before the fit, as the particles are during the transport."""
    Xs = np.sort(Xtr, 0); lo, hi = Xs[cfg['trim']], Xs[-1 - cfg['trim']]; est = {}
    for i in (range(Xtr.shape[1]) if coords is None else coords):
        x = Xtr[:, i:i + 1]
        if cfg['clip_training']: x = np.clip(x, lo[i], hi[i])
        est[i] = R.GEDMD(R.TensorRBF(np.array([[lo[i], hi[i]]]), cfg['n'], wfrac=cfg['wfrac']), x, x, tol=cfg['tol'])
    return lo, hi, est


# ----------------------------------------------------------------------------- error metrics (samples of unequal size)
def directions(d, n=64, seed=0):
    th = np.random.default_rng(seed).standard_normal((n, d)); return th / np.linalg.norm(th, axis=1, keepdims=True)


def _w2sq_sorted(a, b):
    """Squared W2 between the empirical laws of sorted columns, by exact integration of the quantile functions."""
    if len(a) == len(b): return np.mean((a - b) ** 2, axis=0)
    q = np.unique(np.r_[np.arange(len(a) + 1) / len(a), np.arange(len(b) + 1) / len(b)]); mid = (q[1:] + q[:-1]) / 2
    ia = np.minimum((mid * len(a)).astype(int), len(a) - 1); ib = np.minimum((mid * len(b)).astype(int), len(b) - 1)
    return np.sum((a[ia] - b[ib]) ** 2 * np.diff(q)[:, None], axis=0)


def sw2(X, Y, th):
    return float(np.sqrt(np.mean(_w2sq_sorted(np.sort(X @ th.T, axis=0), np.sort(Y @ th.T, axis=0)))))


def marg_w2(X, Y):
    return np.sqrt(_w2sq_sorted(np.sort(X, axis=0), np.sort(Y, axis=0)))


def energy(X, Y, m=1500, seed=0):
    from scipy.spatial.distance import cdist
    g = np.random.default_rng(seed); m = min(m, len(X), len(Y))
    A = X[g.choice(len(X), m, replace=False)]; B = Y[g.choice(len(Y), m, replace=False)]
    return float(2 * cdist(A, B).mean() - cdist(A, A).mean() - cdist(B, B).mean())


def negcount_tv(X, Y):
    """Total variation between the laws of the number of negative coordinates: sensitive to the shape of the marginals."""
    d = X.shape[1]; a = np.bincount((X < 0).sum(1), minlength=d + 1) / len(X); b = np.bincount((Y < 0).sum(1), minlength=d + 1) / len(Y)
    return float(0.5 * np.abs(a - b).sum())


def all_metrics(X, Y, th):
    """sw2: sliced W2; worst_marg, mean_marg: largest and root-mean-square W2 of the coordinates; energy distance; negtv."""
    mw = marg_w2(X, Y)
    return dict(sw2=sw2(X, Y, th), worst_marg=float(mw.max()), mean_marg=float(np.sqrt(np.mean(mw ** 2))), energy=energy(X, Y), negtv=negcount_tv(X, Y))


# ----------------------------------------------------------------------------- transports of one coordinate
# Same scheme as diffusion_lib.bkt_fast / lawgd_fast with a 1D TensorRBF dictionary: RK4, ratio floor, speed bound,
# projection of the stages on the box.
def _feats(y, cen, wid):
    z = (y[:, None] - cen[None, :]) / wid; e = np.exp(-0.5 * z * z); return e, -(z / wid) * e


def bkt_1d(est, x0, r, T, dt, lo, hi, eps0=1e-3, vmax=20.0, steps_out=()):
    cen, wid = est.dic.cen[0], est.dic.wid[0]; r = min(r, est.kept - 1); Vr = est.V[:, :r + 1]; lam = est.lam[:r + 1]
    e0, _ = _feats(x0, cen, wid); c0 = Vr[0] + e0.mean(0) @ Vr[1:]; c0[0] = 1.0
    flag = np.zeros((2, len(x0)), bool)
    def vel(y, t):
        a = Vr @ (np.exp(-lam * t) * c0); e, de = _feats(y, cen, wid); rho = a[0] + e @ a[1:]; v = -(de @ a[1:]) / np.maximum(rho, eps0)
        flag[0] |= rho < eps0; flag[1] |= np.abs(v) > vmax
        return np.clip(v, -vmax, vmax)
    x = x0.copy(); out = {}; n = int(round(T / dt)); P = lambda y: np.clip(y, lo, hi)
    for i in range(n):
        t = i * dt; k1 = vel(x, t); k2 = vel(P(x + .5 * dt * k1), t + .5 * dt); k3 = vel(P(x + .5 * dt * k2), t + .5 * dt); k4 = vel(P(x + dt * k3), t + dt)
        x = P(x + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
        if (i + 1) in steps_out: out[i + 1] = x.copy()
    return x, out, flag


def lawgd_1d(est, x0, r, S, ds, lo, hi, vmax=np.inf, steps_out=()):
    cen, wid = est.dic.cen[0], est.dic.wid[0]; r = min(r, est.kept - 1); Vr = est.V[:, 1:r + 1]; inv = 1.0 / est.lam[1:r + 1]
    def vel(y):
        e, de = _feats(y, cen, wid); m = Vr[0] + e.mean(0) @ Vr[1:]; a = Vr @ (inv * m)
        return np.clip(-(de @ a[1:]), -vmax, vmax)
    x = x0.copy(); out = {}; n = int(round(S / ds)); P = lambda y: np.clip(y, lo, hi)
    for i in range(n):
        k1 = vel(x); k2 = vel(P(x + .5 * ds * k1)); k3 = vel(P(x + .5 * ds * k2)); k4 = vel(P(x + ds * k3))
        x = P(x + ds / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
        if (i + 1) in steps_out: out[i + 1] = x.copy()
    return x, out


def kde_flow_1d(x0, xtr, T, dt, h, lo, hi, vmax=20.0, steps_out=(), ngrid=2048):
    """dx/dt = d/dx log pi_h - d/dx log q_h in 1D; both Gaussian KDEs (bandwidth h) are evaluated on a grid by linear
    binning and convolution, and the velocity is interpolated linearly."""
    a, b = lo - 6 * h, hi + 6 * h; grid = np.linspace(a, b, ngrid); dx = grid[1] - grid[0]
    k = np.arange(-int(np.ceil(5 * h / dx)), int(np.ceil(5 * h / dx)) + 1) * dx; ker = np.exp(-0.5 * (k / h) ** 2); ker /= ker.sum()
    def logdens(y):
        u = (np.clip(y, a, b) - a) / dx; i = np.minimum(u.astype(int), ngrid - 2); f = u - i
        w = np.bincount(i, 1 - f, ngrid) + np.bincount(i + 1, f, ngrid); return np.log(np.maximum(np.convolve(w / len(y), ker, mode='same'), 1e-300))
    st = np.gradient(logdens(xtr), dx)
    def vel(y):
        return np.clip(np.interp(y, grid, st - np.gradient(logdens(y), dx)), -vmax, vmax)
    x = x0.copy(); out = {}; n = int(round(T / dt))
    for i in range(n):
        k1 = vel(x); k2 = vel(x + .5 * dt * k1); k3 = vel(x + .5 * dt * k2); k4 = vel(x + dt * k3); x = x + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if (i + 1) in steps_out: out[i + 1] = x.copy()
    return x, out


# ----------------------------------------------------------------------------- samples without transport
def gaussian_fit(Xtr, M, rng):
    mu = Xtr.mean(0); C = np.atleast_2d(np.cov(Xtr.T)); L = np.linalg.cholesky(C + 1e-12 * np.eye(len(mu)))
    return mu + rng.standard_normal((M, len(mu))) @ L.T


def lim_sample(Xtr, winter_tr, X0, rng, tau=1):
    """Linear inverse model (LIM; Penland and Sardeshmukh, 1995) dx = B(x - mu) dt + noise, fitted to the training days:
    G = C(tau) C(0)^-1 = expm(B tau) from the covariances at lag 0 and lag tau days, with pairs of days of the same
    winter, and the noise covariance from the fluctuation-dissipation relation, so that C(0) is the stationary
    covariance. The particles X0 are moved with the exact transition over steps of tau days,
    x <- mu + G (x - mu) + eta, cov(eta) = C(0) - G C(0) G^T, for ten e-folding times of the slowest mode.
    Unlike BKT and LAWGD, the LIM uses the time order of the days."""
    mu = Xtr.mean(0); Y = Xtr - mu; pair = np.flatnonzero(winter_tr[tau:] == winter_tr[:-tau])
    C0 = Y.T @ Y / len(Y); Ct = Y[pair + tau].T @ Y[pair] / len(pair); G = Ct @ np.linalg.inv(C0)
    N = C0 - G @ C0 @ G.T; N = (N + N.T) / 2; nmin = float(np.linalg.eigvalsh(N).min())
    L = np.linalg.cholesky(N + 1e-12 * np.eye(len(mu))); g = float(np.abs(np.linalg.eigvals(G)).max()); steps = int(np.ceil(10 / -np.log(g)))
    X = np.array(X0, float)
    for _ in range(steps): X = mu + (X - mu) @ G.T + rng.standard_normal(X.shape) @ L.T
    return X, dict(efold_days=float(-tau / np.log(g)), noise_eig_min=nmin, steps=steps)


def silverman(X):
    n, d = X.shape; return float((4.0 / (d + 2)) ** (1.0 / (d + 4)) * n ** (-1.0 / (d + 4)))


def kde_sample(Xtr, M, rng):
    """Draws from the Gaussian KDE of the training days; bandwidth: Silverman's rule times the standard deviation of each coordinate."""
    return Xtr[rng.integers(0, len(Xtr), M)] + silverman(Xtr) * Xtr.std(0) * rng.standard_normal((M, Xtr.shape[1]))


# ----------------------------------------------------------------------------- one split of the winters
def run_split(job):
    seed, F, A, W, winter, d, cfg = job; rng = np.random.default_rng(cfg['seed0'] + seed); tic = time.time()
    tr, te = split_winters(winter, rng); P, ev = coordinates(F, A, W, tr, d); Xtr, Xte = P[tr], P[te]
    M = cfg['M']; th = directions(d, cfg['directions']); S = list(cfg['S'])
    lo, hi, est = box_and_fits(Xtr, cfg); est = [est[i] for i in range(d)]
    lam1 = np.array([e.lam[1] for e in est]); l1 = float(lam1.min()); T = 8.0 / l1; dt = cfg['dt']; ns = int(round(T / dt))
    stepB = {int(round(s / l1 / dt)): s for s in S}; stepL = {int(round(s / 8.0 * ns)): s for s in S}
    X0 = np.clip(cfg['src_mean'] + cfg['src_sd'] * rng.standard_normal((M, d)), lo, hi)       # source, projected on the box
    ref = Xtr[rng.choice(len(Xtr), M, replace=False)]                                         # reference: M training days
    res = dict(seed=seed, d=d, ntrain=int(len(Xtr)), ntest=int(len(Xte)), lam1_min=l1, lam1_max=float(lam1.max()), T=T, steps=ns)
    res.update(kept=[int(e.kept) for e in est], source=all_metrics(X0, Xte, th), reference=all_metrics(ref, Xte, th), train_full=all_metrics(Xtr, Xte, th))
    # BKT and LAWGD with the same eigenpairs, coordinate by coordinate; LAWGD runs to s = 8 in the same number of steps
    Xb = np.empty((M, d)); Xl = np.empty((M, d)); cb = {s: np.empty((M, d)) for s in S}; cl = {s: np.empty((M, d)) for s in S}; fl = np.zeros((2, M), bool)
    for i, e in enumerate(est):
        x, out, f = bkt_1d(e, X0[:, i], cfg['r'], T, dt, lo[i], hi[i], steps_out=stepB); Xb[:, i] = x; fl |= f
        for k, s in stepB.items(): cb[s][:, i] = out[k] if k in out else x
        x, out = lawgd_1d(e, X0[:, i], cfg['r'], 8.0, 8.0 / ns, lo[i], hi[i], vmax=20.0 / e.lam[1], steps_out=stepL); Xl[:, i] = x
        for k, s in stepL.items(): cl[s][:, i] = out[k] if k in out else x
    res['BKT'] = all_metrics(Xb, Xte, th); res['LAWGD'] = all_metrics(Xl, Xte, th)
    res['BKT_curve'] = {str(s): sw2(cb[s], Xte, th) for s in S}; res['LAWGD_curve'] = {str(s): sw2(cl[s], Xte, th) for s in S}
    res['BKT_floor'] = float(fl[0].mean()); res['BKT_cap'] = float(fl[1].mean()); res['BKT_vs_train'] = sw2(Xb, Xtr, th)
    # KDE particle flow, coordinate by coordinate
    Xk = np.empty((M, d)); ck = {s: np.empty((M, d)) for s in S}; sd = Xtr.std(0); h1 = 1.06 * M ** -0.2
    for i in range(d):
        x, out = kde_flow_1d(X0[:, i], Xtr[:, i], T, dt, h1 * sd[i], lo[i], hi[i], steps_out=stepB); Xk[:, i] = x
        for k, s in stepB.items(): ck[s][:, i] = out[k] if k in out else x
    res['KDE1D'] = all_metrics(Xk, Xte, th); res['KDE1D_curve'] = {str(s): sw2(ck[s], Xte, th) for s in S}
    # samples that involve no transport: Gaussian with the training mean and covariance, KDE draws, training columns shuffled independently
    g = np.random.default_rng(10_000 + seed)
    res['Gaussian'] = all_metrics(gaussian_fit(Xtr, M, g), Xte, th); res['KDEsample'] = all_metrics(kde_sample(Xtr, M, g), Xte, th)
    res['ProductShuffle'] = all_metrics(np.column_stack([Xtr[g.choice(len(Xtr), M, replace=False), i] for i in range(d)]), Xte, th)
    Xm, info = lim_sample(Xtr, winter[tr], X0, np.random.default_rng(20_000 + seed)); res['LIM'] = all_metrics(Xm, Xte, th); res['LIM_info'] = info
    C = np.corrcoef(Xte.T); off = np.abs(C[np.triu_indices(d, 1)])                             # the test coordinates, for the record
    res['strict'] = dict(test_sd_min=float(Xte.std(0).min()), test_sd_max=float(Xte.std(0).max()), test_mean_absmax=float(np.abs(Xte.mean(0)).max()),
                         test_corr_absmax=float(off.max()), test_corr_absmed=float(np.median(off)), ev=ev)
    res['seconds'] = time.time() - tic
    return res


def run_config(name):
    run = CONFIG['runs'][name]; cfg = dict(CONFIG['protocol']); cfg.update({k: v for k, v in run.items() if k not in ('input', 'd')})
    return run, cfg


def main():
    args = sys.argv[1:]; out = RESULT
    if '--out' in args: i = args.index('--out'); out = args[i + 1]; del args[i:i + 2]
    names = args or list(CONFIG['runs']); store = json.load(open(out)) if os.path.exists(out) else {}
    import multiprocessing as mp
    for name in names:
        if name in store: print(name, 'is in', out, '(delete the entry to run it again)'); continue
        run, cfg = run_config(name); F, A, W, winter = load_input(run['input'])
        with mp.Pool(cfg['procs']) as pool: rows = pool.map(run_split, [(s, F, A, W, winter, run['d'], cfg) for s in range(cfg['splits'])])
        store[name] = dict(input=run['input'], d=run['d'], config=cfg, rows=rows)
        with open(out, 'w') as f: json.dump(store, f, indent=1)
        ref = np.array([r['reference']['sw2'] for r in rows])
        print(f'{name}: {len(rows)} splits, lambda_1 {min(r["lam1_min"] for r in rows):.3f}..{max(r["lam1_max"] for r in rows):.3f}, {np.mean([r["seconds"] for r in rows]):.0f} s per split')
        for m in ('reference', 'BKT', 'LAWGD', 'LIM'):
            if m in rows[0]: v = np.array([r[m]['sw2'] for r in rows]); print(f'  {m:10s} SW2 {v.mean():.4f} ± {v.std(ddof=1):.4f}   ratio to reference {np.mean(v / ref):.2f}')


if __name__ == '__main__':
    main()
