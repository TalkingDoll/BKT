# Fixed manuscript settings and verified data archives
import sys, os, time, json, math
# Keep numerical outputs and cache together, outside the source files.
from pathlib import Path
_here = Path.cwd().resolve()
PROJECT_DIR = _here.parent if _here.name == 'outputs' and (_here.parent / 'BKT_experiments.ipynb').exists() else _here
import sys
sys.path.insert(0, str(PROJECT_DIR / "src"))
try:
    from experiment_store import activate_notebook_store
    activate_notebook_store()
except Exception as _e:
    print('store not activated:', _e)
OUTPUT_DIR = PROJECT_DIR / 'outputs'
OUTPUT_DIR.mkdir(exist_ok=True)
os.chdir(OUTPUT_DIR)
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'
import numpy as np
import matplotlib; import matplotlib.pyplot as plt
QUICK = False   # Full experiment budgets
if QUICK: NPAIR, M2D, M10D, SEEDS_MAIN, SEEDS_SEC, SEEDS_10D, DT = 3000, 120, 60, 1, 1, 1, 0.1   # small sizes for a quick check of the code (a few minutes)
else:     NPAIR, M2D, M10D, SEEDS_MAIN, SEEDS_SEC, SEEDS_10D, DT = 200000, 2000, 1000, 10, 10, 10, 0.05
DT_A2 = 0.05  # transport step for all 2D A double-well experiments
TUNE = {'wfrac': 0.075, 'rbf_n1d': 30, 'poly_p1d': 20, 'poly_p2d': 16}   # fixed dictionary settings
# Existing 10D defaults remain n=8 (657 functions), p=3 (286 functions).
R10 = 16  # nonconstant modes in the 10D experiments
# Appendix sensitivity experiments.
TRAINING_BUDGETS = [10000, 100000, 200000]
FIXED_TRAINING_PAIRS = {'A2_beta0.0':200000, 'A2_beta0.25':200000, 'A2_beta0.5':200000, 'A2_beta1.0':200000, 'B_quartic4':200000, 'B_poly9':200000, 'A10_beta0.0':100000}
APPENDIX_SYSTEMS = {}
MAIN_SYSTEMS = {f'A2_beta{b}' for b in [0.,.25,.5,1.]} | {'B_quartic4','B_poly9','A10_beta0.0'}
REFERENCE_REPEATS = 10
CACHE_ENABLED = True

# Embedded persistent cache: no local Python modules are required.
"""Content-addressed numerical cache. Arrays only; never loads pickled code.

Callers must include numerical parameters and implementation/dependency hashes.
Cache hits return fresh arrays, so subsequent in-place edits cannot poison disk.
"""
from pathlib import Path
from collections import Counter
from functools import wraps
import hashlib
import json
import os
import sys
import tempfile
import types
import zipfile
import numpy as np
import scipy

CACHE_DIR = Path('cache/numerics')
STATS = Counter()


def _identity(value):
    if isinstance(value, np.ndarray):
        a = np.ascontiguousarray(value)
        return {'array': hashlib.sha256(a.tobytes()).hexdigest(),
                'shape': a.shape, 'dtype': a.dtype.str}
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, dict):
        return {str(k): _identity(v) for k, v in sorted(value.items(), key=lambda p: str(p[0]))}
    if isinstance(value, (list, tuple)):
        return [_identity(v) for v in value]
    if isinstance(value, types.CodeType):
        return {'bytecode': value.co_code.hex(), 'consts': _identity(value.co_consts),
                'names': value.co_names, 'vars': value.co_varnames,
                'freevars': value.co_freevars, 'cellvars': value.co_cellvars}
    if isinstance(value, bytes):
        return {'bytes': value.hex()}
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    raise TypeError(f'Unsupported cache key: {type(value).__name__}')


def digest(value):
    return hashlib.sha256(json.dumps(_identity(value), sort_keys=True,
                                     separators=(',', ':')).encode()).hexdigest()


def code_hash(*functions):
    """Ignores notebook execution counts/filenames; includes defaults and code."""
    parts = []
    for fn in functions:
        fn = getattr(fn, '__wrapped__', fn)
        parts.append((fn.__code__, fn.__defaults__, fn.__kwdefaults__))
    return digest(parts)


def class_hash(cls):
    functions = []
    for _, value in sorted(vars(cls).items()):
        if isinstance(value, (staticmethod, classmethod)):
            value = value.__func__
        if isinstance(value, types.FunctionType):
            functions.append(value)
    return code_hash(*functions)


def _pack(value, arrays):
    if isinstance(value, np.ndarray):
        if value.dtype.hasobject:
            raise TypeError('Object arrays are not supported')
        key = f'a{len(arrays)}'; arrays[key] = value
        return {'array': key}
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, dict):
        return {'dict': [[k, _pack(v, arrays)] for k, v in value.items()]}
    if isinstance(value, (tuple, list)):
        return {'tuple' if isinstance(value, tuple) else 'list': [_pack(v, arrays) for v in value]}
    if value is None or isinstance(value, (str, int, float, bool)):
        return {'scalar': value}
    raise TypeError(f'Unsupported cache value: {type(value).__name__}')


def _unpack(tree, arrays):
    if 'array' in tree: return arrays[tree['array']].copy()
    if 'dict' in tree: return {k: _unpack(v, arrays) for k, v in tree['dict']}
    if 'tuple' in tree: return tuple(_unpack(v, arrays) for v in tree['tuple'])
    if 'list' in tree: return [_unpack(v, arrays) for v in tree['list']]
    return tree['scalar']


def cached_arrays(name, key, compute):
    if not CACHE_ENABLED:
        STATS[f'{name}:disabled'] += 1
        return compute()
    config = {'format': 1, 'python': sys.version_info[:2], 'numpy': np.__version__,
              'scipy': scipy.__version__, 'parameters': key}
    folder = CACHE_DIR / name
    path = folder / (digest(config) + '.npz')
    if path.exists():
        try:
            with np.load(path, allow_pickle=False) as data:
                result = _unpack(json.loads(str(data['metadata'])), data)
            STATS[f'{name}:hit'] += 1
            return result
        except (ValueError, OSError, KeyError, EOFError, zipfile.BadZipFile):
            STATS[f'{name}:invalid'] += 1
    result = compute()
    arrays = {}; tree = _pack(result, arrays)
    arrays['metadata'] = np.array(json.dumps(tree))
    arrays['config'] = np.array(json.dumps(_identity(config), sort_keys=True))
    folder.mkdir(parents=True, exist_ok=True)
    # Unique temporary file and atomic replacement also allow concurrent readers.
    with tempfile.NamedTemporaryFile(dir=folder, suffix='.npz', delete=False) as f:
        temporary = Path(f.name)
        np.savez_compressed(f, **arrays)
    os.replace(temporary, path)
    STATS[f'{name}:miss'] += 1
    return result


def cache_grid_1d(fn):
    @wraps(fn)
    def wrapped(Vfun, N=1401, L=3.5):
        grid = np.linspace(-L, L, N)
        values = np.asarray(Vfun(grid))
        return cached_arrays('grid_1d', dict(N=N, L=L, potential=values, code=code_hash(fn)),
                             lambda: fn(Vfun, N=N, L=L))
    return wrapped


os.makedirs('figures', exist_ok=True); os.makedirs('tables', exist_ok=True)

def section(cell, title, notes=''):
    """Print a short experiment heading without creating a duplicate log"""
    print('\n' + '=' * 100 + f'\n[code cell {cell}] {title}\n' + (notes + '\n' if notes else '') + '-' * 100)
section(1, 'Settings', f'QUICK={QUICK}; pairs per data set {NPAIR}; particles M={M2D} (2D), {M10D} (10D); seeds {SEEDS_MAIN}/{SEEDS_SEC}/{SEEDS_10D} (main/secondary/10D cells); transport step {DT} (2D A: {DT_A2}); dictionaries {TUNE}')

# Enforce the declared thread setting even in an already initialized kernel.
os.environ['BLIS_NUM_THREADS'] = '1'
from threadpoolctl import threadpool_limits
_NOTEBOOK_THREAD_LIMITS = threadpool_limits(limits=1)


# code cell 2: one-dimensional helpers (grid eigenpairs of the double well, bump source, transport in one dimension)
"""One-dimensional helpers: grid eigenpairs of the double well, bump source, support for separable multidimensional products."""
import numpy as np
from scipy.linalg import eigh
from scipy.stats import norm

# ---------------- Hermite (OU) basis ----------------
def hermite_basis(x, r):
    x = np.asarray(x, float)
    P = np.zeros((r + 1, x.size)); dP = np.zeros((r + 1, x.size))
    P[0] = 1.0
    if r >= 1: P[1] = x
    for k in range(1, r):
        P[k + 1] = (x * P[k] - np.sqrt(k) * P[k - 1]) / np.sqrt(k + 1)
    for k in range(1, r + 1):
        dP[k] = np.sqrt(k) * P[k - 1]
    return P, dP


# ---------------- 1D generator on a grid (Dirichlet form) ----------------
@cache_grid_1d
def setup_1d(Vfun, N=1401, L=3.5):
    xg = np.linspace(-L, L, N); h = xg[1] - xg[0]
    pi = np.exp(-Vfun(xg)); pi /= np.sum(pi) * h
    pih = np.sqrt(pi[:-1] * pi[1:])
    A = np.zeros((N, N)); i = np.arange(N - 1)
    A[i, i] += pih / h; A[i + 1, i + 1] += pih / h; A[i, i + 1] -= pih / h; A[i + 1, i] -= pih / h
    lam, Phi = eigh(A, np.diag(pi * h))
    lam[0] = 0.0; Phi[:, 0] = 1.0
    Phi = Phi / np.sqrt(np.sum(Phi**2 * (pi * h)[:, None], axis=0))
    dPhi = np.gradient(Phi, h, axis=0)
    cdf = np.cumsum(pi) * h; cdf /= cdf[-1]
    return dict(xg=xg, h=h, pi=pi, lam=lam, Phi=Phi, dPhi=dPhi, cdf=cdf)

def grid_basis_factory(G):
    xg, Phi, dPhi = G['xg'], G['Phi'], G['dPhi']; h = xg[1] - xg[0]
    def basis(x, r):
        idx = np.clip(np.searchsorted(xg, x), 1, len(xg) - 1)
        w = np.clip((x - xg[idx - 1]) / h, 0, 1)[:, None]
        P = (Phi[idx - 1, :r + 1] * (1 - w) + Phi[idx, :r + 1] * w).T
        dP = (dPhi[idx - 1, :r + 1] * (1 - w) + dPhi[idx, :r + 1] * w).T
        return P, dP
    def weighted(x, weights):
        # Interpolation is linear in the grid values; sum modes on the grid first.
        size = len(weights)
        return (np.interp(x, xg, Phi[:, :size] @ weights),
                np.interp(x, xg, dPhi[:, :size] @ weights))
    basis.weighted = weighted
    return basis

def bump_sampler(center, width, M, rng):
    u = np.linspace(center - width, center + width, 4001)
    dens = np.cos(np.pi * (u - center) / (2 * width))**2; F = np.cumsum(dens); F /= F[-1]
    return np.interp(rng.random(M), F, u)

# ---------------- metrics ----------------
def w2_gauss(X):
    M = len(X); q = norm.ppf((np.arange(M) + 0.5) / M)
    return np.sqrt(np.mean((np.sort(X) - q)**2))

def w2_grid(X, G):
    M = len(X); q = np.interp((np.arange(M) + 0.5) / M, G['cdf'], G['xg'])
    return np.sqrt(np.mean((np.sort(X) - q)**2))



# code cell 3: common code of the reconstructed experiments: potentials, data, dictionaries (RBF / Legendre), reversible gEDMD estimator, exact 1D and 2D eigenpairs, transport, metrics
"""Common protocol for the reconstructed experiments (one code path).
Potentials: 'A' (double well in x1 + harmonic coordinates, nearest-neighbour coupling beta),
'quartic4', 'poly9' (full-plane separable polynomial multiwells). Dictionaries: 'rbf' and 'poly' (tensor Legendre).
Estimator: reversible gEDMD on the Dirichlet form (RR) with whitening; VAC lag eigenvalue for the disagreement diagnostic.
Exact eigenpairs: 1D grid (setup_1d) and 2D grid (sparse generalised eigenproblem of the Dirichlet form, Neumann)."""
import numpy as np, itertools, time
import scipy.sparse as sp, scipy.sparse.linalg as spla
from scipy.interpolate import RegularGridInterpolator
from numpy.polynomial import legendre as L
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq
from functools import lru_cache

DTSIM, TAU = 2e-3, 0.1

# ------------------------------------------------------------------ potentials ------------------------------------------------------------------
class Potential:
    def __init__(self, kind, d=1, beta=0.0, k=2):
        self.kind, self.d, self.beta = kind, d, beta
        self.full_plane = kind in ('quartic4', 'poly9')
        self.reflect_box = False
        if self.full_plane:
            self.d = 2
            self.k = {'quartic4': 2, 'poly9': 3}[kind]
            self.centres = {2: np.array([-1., 1.]), 3: np.array([-1., 0., 1.])}[self.k]
            self.saddles = {2: np.array([0.]), 3: np.array([-1., 1.]) / np.sqrt(3)}[self.k]
            # This bulk sets grid/dictionary resolution, not the state space.
            bulk = brentq(lambda x: self.V1(x) - 30., self.centres[-1], 4.)
            self.box = np.array([[-bulk, bulk]] * 2)
        elif kind == 'A':
            self.k = k
            self.box = np.array([[-2.8, 2.8]] + [[-2.5, 2.5]] * (d - 1))
        else:
            raise ValueError(f'Unknown potential: {kind}')

    def V1(self, x):
        x = np.asarray(x)
        if self.kind == 'poly9': return (27. / 4.) * x**2 * (x**2 - 1)**2
        return (x**2 - 1)**2

    def grad1(self, x):
        if self.kind == 'poly9': return (27. / 2.) * x * (x**2 - 1) * (3 * x**2 - 1)
        return 4*x*(x**2 - 1)

    def hess1(self, x):
        if self.kind == 'poly9': return (27. / 2.) * (15*x**4 - 12*x**2 + 1)
        return 12*x**2 - 4

    def grad(self, X):
        if self.full_plane: return self.grad1(X)
        if self.kind == 'A':
            G = 2.0 * X.copy(); G[:, 0] = 4 * X[:, 0] * (X[:, 0]**2 - 1)
        else: G = 4 * X * (X**2 - 1)
        if self.beta > 0 and X.shape[1] > 1:
            D = X[:, 1:] - X[:, :-1]; G[:, :-1] -= self.beta * D; G[:, 1:] += self.beta * D
        return G

    def wells(self):
        c = self.centres if self.full_plane else np.array([-1., 1.])
        return np.array(list(itertools.product(c, c)))

    def reflect(self, X):
        # Full-plane B experiments never clip or reflect particles.
        if self.full_plane: return X
        return np.clip(X, self.box[:, 0], self.box[:, 1])

    def diffusion_step(self, X, rng, dt):
        if not self.full_plane:
            return self.reflect(X - self.grad(X)*dt + np.sqrt(2*dt)*rng.standard_normal(X.shape))
        # Drift-implicit Euler avoids explicit Euler explosions for superlinear
        # polynomial drift. It approximates the continuous diffusion (O(dt) bias).
        rhs = X + np.sqrt(2*dt)*rng.standard_normal(X.shape)
        Z = rhs.copy()
        for _ in range(30):
            delta = (Z + dt*self.grad1(Z) - rhs) / (1 + dt*self.hess1(Z))
            Z -= delta
            if np.max(np.abs(delta)) < 1e-12: break
        if not np.all(np.isfinite(Z)) or np.max(np.abs(Z + dt*self.grad1(Z) - rhs)) > 1e-9:
            raise RuntimeError('Implicit diffusion step did not converge; reduce dt_sim.')
        return Z


def _polynomial_target(kind, n=40001, tail_energy=40.):
    """Numerical full-line pi and saddle-basin masses, tensorised in 2D.
    Increase n and tail_energy to check quadrature and tail truncation errors.
    """
    pot = Potential(kind)
    bound = brentq(lambda x: pot.V1(x) - tail_energy, pot.centres[-1], 4.)
    x = np.linspace(-bound, bound, n); density = np.exp(-pot.V1(x))
    cdf = cumulative_trapezoid(density, x, initial=0); Z = cdf[-1]; cdf /= Z
    masses = np.diff(np.r_[0., np.interp(pot.saddles, x, cdf), 1.])
    return dict(x=x, cdf=cdf, Z=float(Z), mass1d=masses,
                mass2d=np.outer(masses, masses).ravel(),
                nearest_mass1d=np.diff(np.r_[0., np.interp((pot.centres[:-1]+pot.centres[1:])/2, x, cdf), 1.]),
                saddles=pot.saddles, barriers=pot.V1(pot.saddles),
                curvature=pot.hess1(pot.centres), bound=float(bound))


# Verified compatibility for the exact branch-removal edit below. Further
# edits to Potential receive a new version automatically.
_POTENTIAL_CACHE_COMPATIBILITY = {'25bb61c9d1ea502849831cfc6adb55862de649e7301af89550709dd85b3a8d04': 'a6fc5c3e8d7319e88fcf38c1465fb49d39224c7e37813fd30539591c0c5f6487'}

def potential_cache_version():
    actual = class_hash(Potential)
    return _POTENTIAL_CACHE_COMPATIBILITY.get(actual, actual)

def potential_key(pot):
    return dict(parameters=vars(pot), implementation=potential_cache_version())

def polynomial_target(kind, n=40001, tail_energy=40.):
    return cached_arrays('polynomial_target',
        dict(kind=kind, n=n, tail_energy=tail_energy,
             code=code_hash(_polynomial_target), potential=potential_cache_version()),
        lambda: _polynomial_target(kind, n, tail_energy))


def _simulate_pairs(pot, n, rng, chains=500, burn=20.0, init=None, dt_sim=None):
    d = pot.d; x = init(chains, rng) if init is not None else rng.uniform(pot.box[:, 0] * 0.5, pot.box[:, 1] * 0.5, size=(chains, d))
    dt_sim = DTSIM if dt_sim is None else dt_sim
    sub = max(1, int(round(TAU / dt_sim))); dt_sim = TAU / sub
    step = lambda x: pot.diffusion_step(x, rng, dt_sim)
    for _ in range(int(round(burn / dt_sim))): x = step(x)
    sub = int(round(TAU / dt_sim)); st = int(np.ceil(n / chains)); X = np.empty((st, chains, d)); Y = np.empty_like(X)
    for s in range(st):
        X[s] = x
        for _ in range(sub): x = step(x)
        Y[s] = x
    return X.reshape(-1, d)[:n], Y.reshape(-1, d)[:n]

def simulate_pairs(pot, n, rng, chains=500, burn=20.0, init=None, dt_sim=None):
    # Arbitrary initializer closures are intentionally not cached.
    if init is not None:
        return _simulate_pairs(pot, n, rng, chains, burn, init, dt_sim)
    key = dict(potential=potential_key(pot), n=n, chains=chains, burn=burn,
               dt_sim=DTSIM if dt_sim is None else dt_sim, tau=TAU,
               rng=rng.bit_generator.state, code=code_hash(_simulate_pairs))
    def compute():
        X, Y = _simulate_pairs(pot, n, rng, chains, burn, None, dt_sim)
        return dict(X=X, Y=Y, rng_after=rng.bit_generator.state)
    result = cached_arrays('trajectory_pairs', key, compute)
    # Consuming cached data advances the RNG exactly as a fresh simulation would.
    rng.bit_generator.state = result['rng_after']
    return result['X'], result['Y']


def stationary_samples(pot, M, rng, burn=40.0, thin=2.0):
    """B: independent grid-inverse-CDF target draws; A: long-run diffusion draws."""
    if pot.full_plane:
        target = polynomial_target(pot.kind)
        return np.interp(rng.random((M, pot.d)), target['cdf'], target['x'])
    X, _ = simulate_pairs(pot, M, rng, chains=M, burn=burn); return X

# ------------------------------------------------------------------ dictionaries ------------------------------------------------------------------
class Dictionary:
    """rbf: per-coordinate Gaussians (d=1), tensor grid (d=2), per-coordinate + neighbour-pair products (d>=3).
       poly: tensor Legendre polynomials of total degree <= p on the box rescaled to [-1,1]^d."""
    def __init__(self, kind, pot, n=12, ratio=None, p=12, wfrac=0.075):
        self.kind, self.pot, self.d = kind, pot, pot.d; box = pot.box
        if kind == 'rbf':
            self.cen = [np.linspace(box[i, 0], box[i, 1], n) for i in range(self.d)]
            self.wid = [(ratio * (self.cen[i][1] - self.cen[i][0])) if ratio is not None else wfrac * (box[i, 1] - box[i, 0]) for i in range(self.d)]
            if self.d == 2: self.pairs = None
            elif self.d >= 3: self.pairs = [(i, i + 1) for i in range(self.d - 1)]
        else:
            self.p = p; self.idx = [m for m in itertools.product(range(p + 1), repeat=self.d) if sum(m) <= p] if self.d <= 2 else \
                       [m for m in self._multi(self.d, p)]
    @staticmethod
    def _multi(d, p):
        out = []
        def rec(prefix, remaining, pos):
            if pos == d: out.append(tuple(prefix)); return
            for a in range(remaining + 1): rec(prefix + [a], remaining - a, pos + 1)
        rec([], p, 0); return out
    def size(self):
        if self.kind == 'poly': return len(self.idx)
        n = len(self.cen[0])
        return 1 + n if self.d == 1 else (1 + n * n if self.d == 2 else 1 + self.d * n + len(self.pairs) * n * n)
    def eval(self, X):
        """returns Psi (M,J) and dPsi (M,J,d)"""
        M, d = X.shape
        if self.kind == 'rbf':
            g = []; dg = []
            for i in range(d):
                z = (X[:, i][:, None] - self.cen[i][None, :]) / self.wid[i]; e = np.exp(-0.5 * z**2); g.append(e); dg.append(-z / self.wid[i] * e)
            if d == 1:
                Psi = np.hstack([np.ones((M, 1)), g[0]]); dPsi = np.hstack([np.zeros((M, 1)), dg[0]])[:, :, None]; return Psi, dPsi
            if d == 2:
                Psi = np.einsum('ma,mb->mab', g[0], g[1]).reshape(M, -1); dPx = np.einsum('ma,mb->mab', dg[0], g[1]).reshape(M, -1); dPy = np.einsum('ma,mb->mab', g[0], dg[1]).reshape(M, -1)
                return np.hstack([np.ones((M, 1)), Psi]), np.concatenate([np.zeros((M, 1, 2)), np.stack([dPx, dPy], 2)], 1)
            cols = [np.ones((M, 1))]; grads = [np.zeros((M, 1, d))]
            for i in range(d):
                cols.append(g[i]); G = np.zeros((M, g[i].shape[1], d)); G[:, :, i] = dg[i]; grads.append(G)
            for (i, j) in self.pairs:
                prod = np.einsum('ma,mb->mab', g[i], g[j]).reshape(M, -1); cols.append(prod)
                G = np.zeros((M, prod.shape[1], d)); G[:, :, i] = np.einsum('ma,mb->mab', dg[i], g[j]).reshape(M, -1); G[:, :, j] = np.einsum('ma,mb->mab', g[i], dg[j]).reshape(M, -1); grads.append(G)
            return np.hstack(cols), np.concatenate(grads, 1)
        # Legendre
        box = self.pot.box; Z = 2 * (X - box[:, 0]) / (box[:, 1] - box[:, 0]) - 1; scale = 2 / (box[:, 1] - box[:, 0])
        Pv = []; Pd = []
        for i in range(d):
            V = L.legvander(Z[:, i] if self.pot.full_plane else np.clip(Z[:, i], -1, 1), self.p); D = np.zeros_like(V)
            for k in range(1, self.p + 1): D[:, k] = L.legval(Z[:, i] if self.pot.full_plane else np.clip(Z[:, i], -1, 1), L.legder(np.eye(self.p + 1)[k]))
            Pv.append(V); Pd.append(D * scale[i])
        J = len(self.idx); Psi = np.ones((M, J)); dPsi = np.zeros((M, J, d))
        for j, m in enumerate(self.idx):
            for i in range(d): Psi[:, j] *= Pv[i][:, m[i]]
            for i in range(d):
                t = Pd[i][:, m[i]].copy()
                for l in range(d):
                    if l != i: t *= Pv[l][:, m[l]]
                dPsi[:, j, i] = t
        return Psi, dPsi

# ------------------------------------------------------------------ estimator ------------------------------------------------------------------
class RREstimate:
    def __init__(self, dic, Xd, Yd, tol=1e-8, chunk=5000, r_max=200, align=None):
        J = dic.size(); Gm = np.zeros((J, J)); Dm = np.zeros((J, J)); Am = np.zeros((J, J))
        for a in range(0, len(Xd), chunk):
            P, dP = dic.eval(Xd[a:a + chunk]); Q, _ = dic.eval(Yd[a:a + chunk]); Gm += P.T @ P; Am += P.T @ Q; Dm += np.einsum('mjd,mkd->jk', dP, dP, optimize=True)
        n = len(Xd); Gm /= n; Dm /= n; Am /= n
        sg, U = np.linalg.eigh(Gm); keep = sg > tol * sg.max(); W = U[:, keep] / np.sqrt(sg[keep])
        lw, Z = np.linalg.eigh(W.T @ Dm @ W); V = W @ Z; o = np.argsort(lw); lam, V = lw[o], V[:, o]; lam[0] = 0.0
        nrm = np.sqrt(np.einsum('jk,jk->k', V, Gm @ V)); V = V / nrm; V[:, 0] *= np.sign((Gm[0] @ V[:, 0]))
        self.dic, self.V, self.lam, self.kept, self.Gm, self.Am = dic, V, lam, int(keep.sum()), Gm, Am
        self.r_max = min(r_max, V.shape[1] - 1)
        ray = np.einsum('jk,jk->k', V, Am @ V) / np.einsum('jk,jk->k', V, Gm @ V); self.lam_lag = -np.log(np.clip(ray, 1e-12, None)) / TAU
        if align is not None:   # align signs with exact eigenfunctions evaluated on data
            Pex = align(Xd[:min(20000, n)]); P, _ = dic.eval(Xd[:min(20000, n)]); Ph = P @ V[:, :Pex.shape[0]]
            s = np.sign((Ph * Pex.T).sum(0)); s[s == 0] = 1; V[:, :Pex.shape[0]] *= s
    def basis(self, X, r):
        Vr = self.V[:, r] if isinstance(r, np.ndarray) else self.V[:, :r + 1]
        P, dP = self.dic.eval(X); return (P @ Vr).T, np.einsum('mjd,jk->kmd', dP, Vr)
    def disagreement(self, k): return abs(self.lam[k] - self.lam_lag[k]) / max(self.lam[k], 1e-12)

# Persist fitted eigenpairs/matrices separately from transport rank and horizon.
_rr_init = RREstimate.__init__
def _cached_rr_init(self, dic, Xd, Yd, tol=1e-8, chunk=5000, r_max=200, align=None):
    parameters = {k: v for k, v in vars(dic).items() if k != 'pot'}
    key = dict(dictionary=parameters, potential=potential_key(dic.pot),
        X=Xd, Y=Yd, tol=tol, chunk=chunk, tau=TAU,
        alignment=None if align is None else align(Xd[:min(20000, len(Xd))]),
        code=code_hash(_rr_init), dictionary_code=class_hash(Dictionary))
    def compute():
        fitted = object.__new__(RREstimate)
        _rr_init(fitted, dic, Xd, Yd, tol=tol, chunk=chunk, r_max=r_max, align=align)
        return {k: v for k, v in vars(fitted).items() if k not in ('dic', 'r_max')}
    self.__dict__.update(cached_arrays('rr_eigenpairs', key, compute))
    self.dic = dic
    self.r_max = min(r_max, self.V.shape[1] - 1)
RREstimate.__init__ = _cached_rr_init

# ------------------------------------------------------------------ exact eigenpairs ------------------------------------------------------------------
def exact_1d(kind='dw'):
    G = setup_1d(lambda x: (x**2 - 1)**2); return G

def _exact_2d_arrays(pot, n=201, kmax=40):
    """Grid eigenproblem. For full-plane B, Neumann endpoints approximate negligible tails at V1=30; they are not physical reflecting walls."""
    (ax, bx), (ay, by) = pot.box; xs = np.linspace(ax, bx, n); ys = np.linspace(ay, by, n); hx, hy = xs[1] - xs[0], ys[1] - ys[0]
    XX, YY = np.meshgrid(xs, ys, indexing='ij')
    if pot.full_plane: Vg = pot.V1(XX) + pot.V1(YY)
    else: Vg = (XX**2 - 1)**2 + YY**2 + 0.5 * pot.beta * (YY - XX)**2
    w = np.exp(-(Vg - Vg.min())); w /= w.sum() * hx * hy; N = n * n; idx = np.arange(N).reshape(n, n)
    rows, cols, vals = [], [], []
    def add(i, j, c):
        rows.extend([i, j, i, j]); cols.extend([i, j, j, i]); vals.extend([c, c, -c, -c])
    we = 0.5 * (w[1:, :] + w[:-1, :]) * hx * hy / hx**2; i, j = idx[1:, :].ravel(), idx[:-1, :].ravel(); add(i, j, we.ravel())
    we = 0.5 * (w[:, 1:] + w[:, :-1]) * hx * hy / hy**2; i, j = idx[:, 1:].ravel(), idx[:, :-1].ravel(); add(i, j, we.ravel())
    K = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N)); Mm = sp.diags((w * hx * hy).ravel())
    lam, U = spla.eigsh(K, k=kmax + 1, M=Mm, sigma=-1e-3, which='LM'); o = np.argsort(lam); lam, U = lam[o], U[:, o]; lam[0] = 0.0
    U = U / np.sqrt(np.einsum('ij,i,ij->j', U, (w * hx * hy).ravel(), U)); U[:, 0] *= np.sign(U[:, 0].mean())
    Phi = U.reshape(n, n, -1); dPx = np.gradient(Phi, hx, axis=0); dPy = np.gradient(Phi, hy, axis=1)
    return dict(lam=lam, w=w, xs=xs, ys=ys, Phi=Phi, dPx=dPx, dPy=dPy, hx=hx, hy=hy)

def exact_2d(pot, n=201, kmax=40):
    data = cached_arrays('grid_2d',
        dict(potential=potential_key(pot), n=n, kmax=kmax, code=code_hash(_exact_2d_arrays)),
        lambda: _exact_2d_arrays(pot, n, kmax))
    xs, ys, Phi, dPx, dPy = (data[k] for k in ['xs', 'ys', 'Phi', 'dPx', 'dPy'])
    fP = RegularGridInterpolator((xs, ys), Phi, bounds_error=False, fill_value=None); fx = RegularGridInterpolator((xs, ys), dPx, bounds_error=False, fill_value=None); fy = RegularGridInterpolator((xs, ys), dPy, bounds_error=False, fill_value=None)
    def basis(X, r):
        # Bilinear interpolation commutes with selecting spectral columns.
        # Evaluate only requested modes; preserve linear extrapolation outside
        # the numerical bulk for full-plane polynomial targets.
        idx = r if isinstance(r, np.ndarray) else np.arange(r + 1)
        if len(idx) > 96:
            return fP(X)[:, idx].T, np.stack([fx(X)[:, idx], fy(X)[:, idx]], 2).transpose(1, 0, 2)
        ix = np.clip(np.searchsorted(xs, X[:, 0])-1, 0, len(xs)-2)
        iy = np.clip(np.searchsorted(ys, X[:, 1])-1, 0, len(ys)-2)
        tx = (X[:, 0]-xs[ix])/(xs[ix+1]-xs[ix])
        ty = (X[:, 1]-ys[iy])/(ys[iy+1]-ys[iy])
        P = np.zeros((len(X),len(idx)))
        G = np.zeros((len(idx),len(X),2))
        for a in (0,1):
            for b in (0,1):
                factor = (tx if a else 1-tx)*(ty if b else 1-ty)
                take = ((ix+a)[:,None],(iy+b)[:,None],idx)
                P += factor[:,None]*Phi[take]
                G[:,:,0] += (factor[:,None]*dPx[take]).T
                G[:,:,1] += (factor[:,None]*dPy[take]).T
        return np.ascontiguousarray(P.T), G

    def align_fn(X): return fP(X)[:, :5].T
    return dict(data, basis=basis, align=align_fn)

def energy_errors_2d(est, ex, Xs, kmax=4):
    """energy-norm errors ||grad(phi_hat_k - phi_k)||_{L2(pi)} by Monte Carlo over stationary samples Xs"""
    _, dPh = est.basis(Xs, kmax); _, dPe = ex['basis'](Xs, kmax)
    return np.sqrt(((dPh - dPe)**2).sum(-1).mean(1))[1:]

# ------------------------------------------------------------------ transport ------------------------------------------------------------------
def transport(X0, lam, basis, r, T, dt, pot, eps0=1e-3, vmax=20.0, r0=0, R=None, selection_source=None, diagnostics=None):
    """R = None: the first r modes in eigenvalue order. R > r: the r modes with the largest source coefficients among the first R (selection by coefficient); only the selected modes are evaluated along the transport."""
    from protocol_common import PathMasks, selection_moments
    watch = PathMasks(len(X0)) if diagnostics is not None else None
    X = X0.copy()
    if R is None: idx = np.arange(r + 1)
    else:
        cand = np.asarray(R) if isinstance(R, np.ndarray) else np.arange(1, R + 1)     # candidate mode indices (R = int: 1..R)
        if selection_source is None:
            P0, _ = basis(X0, cand); cC = P0.mean(1)
        else:
            cC = selection_moments(basis, selection_source, cand)
        idx = np.concatenate([[0], cand[np.argsort(-np.abs(cC))[:r]]])
    P0, _ = basis(X0, idx); c0 = P0.mean(1); c0[0] = 1.0; lam_s = lam[idx]
    def vel(Y, t):
        w = np.exp(-lam_s * t) * c0
        fitted = getattr(basis, '__self__', None)
        if isinstance(fitted, RREstimate) and r0 == 0:
            # Linear spectral sums commute with dictionary evaluation. Avoid
            # materializing one gradient array for every retained eigenmode.
            coefficients = fitted.V[:, idx] @ w
            P, dP = fitted.dic.eval(Y)
            rho = P @ coefficients
            gradient = np.einsum('mjd,j->md', dP, coefficients)
        else:
            P, dP = basis(Y, idx)
            if r0 > 0: w[1:r0 + 1] = P[1:r0 + 1].mean(1)
            rho = w @ P
            gradient = np.einsum('k,kmd->md', w, dP)
        v = -gradient / np.maximum(rho, eps0)[:, None]
        nv = np.linalg.norm(v, axis=1, keepdims=True)
        if watch is not None: watch.velocity(rho,nv[:,0],eps0,vmax)
        return v * np.minimum(1.0, vmax / np.maximum(nv, 1e-12))
    def project(Y):
        result=pot.reflect(Y)
        if watch is not None:watch.projection(Y,result)
        return result
    for i in range(int(round(T / dt))):
        t = i * dt; k1 = vel(X, t); k2 = vel(project(X + .5 * dt * k1), t + .5 * dt); k3 = vel(project(X + .5 * dt * k2), t + .5 * dt); k4 = vel(project(X + dt * k3), t + dt)
        X = project(X + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
    if diagnostics is not None:
        diagnostics.update(watch.result(),selected_indices=idx.tolist(),initial_coefficients=c0.tolist(),
                           selection_sample_count=len(selection_source) if selection_source is not None else len(X0))
    return X

# ------------------------------------------------------------------ metrics ------------------------------------------------------------------
def sliced_w2(X, Y, seed=0, n=64):
    g = np.random.default_rng(seed); th = g.standard_normal((n, X.shape[1])); th /= np.linalg.norm(th, axis=1, keepdims=True)
    m = min(len(X), len(Y)); return float(np.sqrt(np.mean([np.mean((np.sort(X @ u)[:m] - np.sort(Y @ u)[:m])**2) for u in th])))
def energy_dist(X, Y, seed=0, m=1500):
    g = np.random.default_rng(seed); m = min(m, len(X), len(Y)); A, B = X[g.choice(len(X), m, replace=False)], Y[g.choice(len(Y), m, replace=False)]
    dd = lambda U, V: np.sqrt(((U[:, None, :] - V[None, :, :])**2).sum(-1)).mean(); return float(2 * dd(A, B) - dd(A, A) - dd(B, B))
def marg_w2(X, Y):
    m = min(len(X), len(Y)); return np.array([np.sqrt(np.mean((np.sort(X[:, i])[:m] - np.sort(Y[:, i])[:m])**2)) for i in range(X.shape[1])])
def well_masses(X, pot):
    if pot.full_plane:
        bins = np.searchsorted(pot.saddles, X[:, :2], side='right')
        return np.bincount(bins[:, 0]*pot.k + bins[:, 1], minlength=pot.k**2) / len(X)
    W = pot.wells(); idx = np.argmin(((X[:, None, :2] - W[None, :, :])**2).sum(-1), axis=1); return np.bincount(idx, minlength=len(W)) / len(X)
def w2_1d_exact(X, cdf, xg): return float(np.sqrt(np.mean((np.sort(X) - np.interp((np.arange(len(X)) + 0.5) / len(X), cdf, xg))**2)))


# Shared reference statistics and paired evaluation.
from scipy.spatial.distance import cdist

def energy_dist(X, Y, seed=0, m=1500):
    g = np.random.default_rng(seed); m = min(m, len(X), len(Y))
    A = X[g.choice(len(X), m, replace=False)]
    B = Y[g.choice(len(Y), m, replace=False)]
    return float(2*cdist(A, B).mean()-cdist(A, A).mean()-cdist(B, B).mean())

def particle_metrics(X, Y):
    if not np.isfinite(X).all(): raise FloatingPointError('Nonfinite transported particles')
    mm = marg_w2(X, Y)
    return dict(sw=float(sliced_w2(X, Y)), energy=energy_dist(X, Y),
                max_marginal=float(mm.max()), marginal_w2=mm.tolist())

def summarize(values):
    a = np.asarray(values, dtype=float)
    return dict(mean=np.mean(a, axis=0).tolist(),
                std=np.std(a, axis=0, ddof=1).tolist() if len(a)>1 else None,
                values=a.tolist())

REFERENCE_RESULTS = json.loads(Path('reference_statistics.json').read_text()) if Path('reference_statistics.json').exists() else {}

def reference_statistics(name, sampler_key, draw, M, gaussian=False, product=False):
    """Ten independent clouds (OU) or cloud pairs; fixed metric directions."""
    seeds = [[310000+2*b, 310001+2*b] for b in range(REFERENCE_REPEATS)]
    key = dict(sampler=sampler_key, M=M, gaussian=gaussian, product=product,
               repeats=REFERENCE_REPEATS, seeds=seeds, ddof=1,
               projection_seed=0, projections=64, energy_seed=0, energy_M=1500,
               code=code_hash(particle_metrics, energy_dist, sliced_w2, marg_w2, w2_gauss))
    def compute():
        rows = []
        for b, (s1,s2) in enumerate(seeds):
            A = draw(M, np.random.default_rng(s1))
            if gaussian:
                row = dict(w2=float(w2_gauss(A)))
            else:
                B = draw(M, np.random.default_rng(s2))
                row = particle_metrics(A, B)
                if product:
                    ca = np.bincount((A<0).sum(1), minlength=A.shape[1]+1)/M
                    cb = np.bincount((B<0).sum(1), minlength=B.shape[1]+1)/M
                    row['negative_count_tv'] = float(.5*np.abs(ca-cb).sum())
            rows.append(row)
            print(f'  reference {name}: {b+1}/{REFERENCE_REPEATS}', flush=True)
        return dict(repetitions=REFERENCE_REPEATS, seeds=seeds, ddof=1,
                    metrics={k:summarize([v[k] for v in rows]) for k in rows[0]},
                    configuration=_identity(key))
    value = cached_arrays('reference_statistics', key, compute)
    REFERENCE_RESULTS[name] = value
    Path('reference_statistics.json').write_text(json.dumps(REFERENCE_RESULTS, indent=2), encoding='utf-8')
    return value

def reference_for_potential(pot, M, name):
    return reference_statistics(name, dict(potential=potential_key(pot),
        sampler=code_hash(stationary_samples, _simulate_pairs, _polynomial_target),
        dt_sim=DTSIM, tau=TAU, burn=40.),
        lambda count, rng: stationary_samples(pot, count, rng), M)

def save_json(name, value):
    # Supplementary results are independent entries, outside the main loop.
    path = Path(name)
    if path.name == 'results.json' and isinstance(value, dict) and path.exists():
        existing = json.loads(path.read_text(encoding='utf-8'))
        supplementary = {key: item for key, item in existing.items()
                         if key not in value and (key in ('comparison', 'sample_size_table')
                                                  or key.startswith('A2v2_beta'))}
        value = dict(supplementary, **value)
    path.write_text(json.dumps(value, indent=2, allow_nan=False), encoding='utf-8')


# code cell 4: Fixed double/multiwell experiments and appendix sensitivity studies
section(4, 'Double/multiwell sampling: fixed manuscript protocol',
        'RBF is the main learned method; Legendre is an appendix comparison. References: 10 independent repetitions, mean +/- sample SD.')
CONFIG = dict(version='manuscript-fixed-v1', quick=QUICK, frozen_n=FIXED_TRAINING_PAIRS,
              budgets=TRAINING_BUDGETS, M2D=M2D, M10D=M10D,
              seeds=[SEEDS_MAIN,SEEDS_SEC,SEEDS_10D], dt_a=DT_A2, dt_b=.02,
              tune=TUNE, r10=R10, references=REFERENCE_REPEATS,
              code=code_hash(transport, _rr_init, _simulate_pairs, _exact_2d_arrays),
              potential=potential_cache_version(), dictionary=class_hash(Dictionary))
R = dict(_config=CONFIG)
if Path('results.json').exists():
    previous = json.loads(Path('results.json').read_text())
    if previous.get('_config') == CONFIG:
        R = {name:case for name,case in previous.items() if name=='_config' or name in MAIN_SYSTEMS}

for name,case in R.items():
    if not name.startswith('_'):
        case['presentation']='appendix limitation' if name in APPENDIX_SYSTEMS else 'main'

def source_A(pot, M, rng):
    return np.column_stack([bump_sampler(1.,.6,M,rng)] +
        [rng.standard_normal(M)/np.sqrt(2) for _ in range(pot.d-1)])

def make_dict(kind, pot, size=None):
    if kind=='rbf':
        n = size or (TUNE.get('rbf_n2d',12) if pot.d==2 else TUNE.get('rbf_n10d',8))
        return Dictionary(kind,pot,n=n,wfrac=TUNE['wfrac'])
    p = size or (TUNE['poly_p2d'] if pot.d==2 else TUNE.get('poly_p10d',3))
    return Dictionary('poly',pot,p=p)

def training_data(pot, seed):
    # Fixed maximal trajectory; all smaller budgets are exact prefixes.
    return simulate_pairs(pot, max(TRAINING_BUDGETS), np.random.default_rng(100+seed))

def fit_for(pot, kind, n, seed, align=None, size=None):
    Xd,Yd = training_data(pot,seed)
    dic = make_dict(kind,pot,size)
    chunk = 500 if pot.d==10 and kind=='poly' and dic.size()>500 else 2000 if pot.d==10 else 5000
    return RREstimate(dic, Xd[:n], Yd[:n], align=align, chunk=chunk)

def learned_transport(pot, est, X0, requested, dt, horizon=None, selection_source=None, diagnostics=None):
    cand = np.asarray([k for k in range(1,est.r_max+1) if est.disagreement(k)<.5],dtype=int) if pot.d==10 else None
    actual = min(requested, len(cand) if cand is not None else est.r_max)
    T = float(horizon if horizon is not None else 8./est.lam[1])
    if not np.isfinite(T) or T<=0: raise FloatingPointError('Invalid transport horizon')
    key = dict(potential=potential_key(pot), dictionary=vars(est.dic), X0=X0,
               V=est.V, lam=est.lam, candidates=cand, selection_source=selection_source, selection_rule=2, r=actual, T=T, dt=dt,
               code=code_hash(transport,Dictionary.eval,RREstimate.basis))
    key['dictionary'] = {k:v for k,v in vars(est.dic).items() if k!='pot'}
    def compute():
        info={}
        x=transport(X0,est.lam,est.basis,actual,T,dt,pot,R=cand,
                    selection_source=selection_source,diagnostics=info)
        return dict(final=x,diagnostics=info)
    result=cached_arrays('learned_transport',key,compute)
    X=result['final']
    if diagnostics is not None:diagnostics.update(result['diagnostics'])
    return X, actual, T

def evaluate_learned(pot, kind, n, seed, X0, Y, rank, dt, horizon=None, align=None, size=None):
    est = fit_for(pot,kind,n,seed,align,size)
    selection=source_A(pot,100000,np.random.default_rng(900+seed)) if pot.d==10 else None
    X,actual,T = learned_transport(pot,est,X0,rank,dt,horizon,selection_source=selection)
    row = dict(seed=seed, training_seed=100+seed, source_seed=500+seed,
               n_pairs=n,J=est.dic.size(),gram_rank=est.kept,r_requested=rank,
               r_used=actual,T=T,dt=dt,lambda1=float(est.lam[1]),
               finite=bool(np.isfinite(X).all()))
    if row['finite']:
        row.update(particle_metrics(X,Y))
        row['mass'] = well_masses(X,pot).tolist() if pot.d==2 else float((X[:,0]<0).mean())
    else:
        row.update(sw=None, failure='nonfinite output')
    return row



def summarize_method(rows):
    valid = all(v.get('sw') is not None and np.isfinite(v['sw']) for v in rows)
    return dict(rows=rows,sw=[v.get('sw') for v in rows],
                mean=float(np.mean([v['sw'] for v in rows])) if valid else None,
                std=float(np.std([v['sw'] for v in rows],ddof=1)) if valid and len(rows)>1 else None,
                all_finite=valid)

def run_system(pot,name,source,seeds):
    """Compatibility entry point to the fixed ten-realisation protocol runners."""
    if seeds!=10:raise ValueError('The fixed protocol requires ten realisations')
    from protocol_notebook import ensure_stages
    from protocol_publish import publish_regular,publish_a2
    global R
    stage='a2' if pot.kind=='A' and pot.d==2 else 'a10' if pot.d==10 else 'multi'
    ensure_stages(stage)
    R=json.loads(Path('results.json').read_text())
    if stage=='a2':publish_a2(R)
    else:publish_regular(R,stage)
    save_json('results.json',R)

# (pipeline calls removed for library use)
