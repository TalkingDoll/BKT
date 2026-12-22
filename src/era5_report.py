"""Tables and figures of the ERA5 experiment, from the stored results in data/era5.json.

    python -B src/era5_report.py

writes results/tables/era5_results.csv, era5_convergence.csv and era5_flow_time.csv and results/figures/fig_era5.pdf
and fig_era5_main.pdf (the compact figure of the main text).
Panel (a) uses the stored results only. Panel (b) shows the BKT and LAWGD particles of the first split at four flow
times, which are transported again here for the three grid cells shown (a few seconds); this needs the input
data/era5_tcwv_cells.npz."""
import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
RES = os.path.join(HERE, '..', 'data'); FIG = os.path.join(HERE, '..', 'results', 'figures'); TAB = os.path.join(HERE, '..', 'results', 'tables')

STYLE = {'font.size': 8, 'axes.titlesize': 8.5, 'axes.labelsize': 8, 'legend.fontsize': 7.5, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
         'figure.titlesize': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'axes.grid.axis': 'y',
         'grid.color': '0.9', 'grid.linewidth': 0.6, 'legend.frameon': False, 'lines.linewidth': 1.1, 'lines.markersize': 3,
         'errorbar.capsize': 1.8, 'pdf.fonttype': 42}
C = dict(bkt='#0072b2', lawgd='#d55e00', ref='0.35', band='0.9', data='0.8')
S_TABLE = ['0.1', '0.5', '1.0', '2.0', '4.0', '8.0']      # flow times of the convergence table; the figures use all recorded times
DATASETS = (('z500_eatl', 'Z500, Euro-Atlantic', (10, 20, 50)), ('tcwv_cells', 'TCWV, 50 grid cells', (50,)))
METHODS = (('reference', 'Reference (training days)'), ('BKT', 'BKT'), ('LAWGD', 'LAWGD'), ('LIM', 'LIM'),
           ('ProductShuffle', 'Training columns, shuffled independently'))
CURVES = (('BKT_curve', 'BKT', C['bkt'], 'o'), ('LAWGD_curve', 'LAWGD', C['lawgd'], 's'))


def load():
    return json.load(open(os.path.join(RES, 'era5.json')))


def pm(v, k=4):
    v = np.asarray(v, float); return f'{v.mean():.{k}f} ± {v.std(ddof=1):.{k}f}'


def tables(store=None, write=True):
    """Three tables as pandas data frames. Ratios are means over the splits of (method / reference of the same split).
    BKT and LAWGD transport the coordinates one by one. The flow-time table gives the time s at which the sliced W2
    first falls below 1.2 times the final value of BKT in the same split (see crossing_time)."""
    import pandas as pd
    store = load() if store is None else store; res, conv, flow = [], [], []
    for name, label, dims in DATASETS:
        for d in dims:
            R = store[f'{name}_d{d}']['rows']
            for m, mlabel in METHODS:
                ratio = lambda key: f"{np.mean([r[m][key] / r['reference'][key] for r in R]):.2f}"
                res.append({'data': label, 'd': d, 'method': mlabel, 'splits': len(R), 'SW2': pm([r[m]['sw2'] for r in R]), 'SW2 / reference': ratio('sw2'),
                            'rms marginal W2 / reference': ratio('mean_marg'), 'negative-count TV / reference': ratio('negtv')})
            for key, mlabel, *_ in CURVES:
                conv.append({'data': label, 'd': d, 'method': mlabel, 'splits': len(R), **{f's={float(s):g}': pm([r[key][s] for r in R], 3) for s in S_TABLE},
                             'reference': pm([r['reference']['sw2'] for r in R], 3)})
            tb, tl = (np.array([crossing_time(r, key) for r in R]) for key in ('BKT_curve', 'LAWGD_curve')); q = tl / tb
            flow.append({'data': label, 'd': d, 'splits': len(R), 's BKT': pm(tb, 2), 's LAWGD': pm(tl, 2), 'LAWGD / BKT': f'{q.mean():.2f}', 'smallest': f'{q.min():.2f}', 'largest': f'{q.max():.2f}'})
    out = {'era5_results.csv': pd.DataFrame(res), 'era5_convergence.csv': pd.DataFrame(conv), 'era5_flow_time.csv': pd.DataFrame(flow)}
    if write:
        os.makedirs(TAB, exist_ok=True)
        for f, df in out.items(): df.to_csv(os.path.join(TAB, f), index=False, lineterminator='\n')
    return out


def crossing_time(row, key, factor=1.2):
    """First flow time s at which the curve `key` of one split is at or below factor times the final sliced W2 of BKT
    in that split, by linear interpolation of log(error) against log(s) between the recorded times."""
    s = np.array(sorted(float(k) for k in row[key])); v = np.array([row[key][str(x)] for x in s]); level = factor * row['BKT_curve'][str(s[-1])]
    j = int(np.argmax(v <= level))
    if j == 0: return float(s[0])
    w = (np.log(v[j - 1]) - np.log(level)) / (np.log(v[j - 1]) - np.log(v[j])); return float(np.exp(np.log(s[j - 1]) + w * (np.log(s[j]) - np.log(s[j - 1]))))


# ----------------------------------------------------------------------------- figures
def convergence_panel(ax, store, name, d):
    R = store[f'{name}_d{d}']['rows']; ref = np.array([r['reference']['sw2'] for r in R]); x = sorted(float(s) for s in R[0]['BKT_curve'])
    ax.axhspan(ref.mean() - ref.std(ddof=1), ref.mean() + ref.std(ddof=1), color=C['band'], lw=0, zorder=0); ax.axhline(ref.mean(), color=C['ref'], ls=':', lw=0.9, zorder=1)
    for key, _, col, mk in CURVES[::-1]:
        v = np.array([[r[key][str(s)] for s in x] for r in R]); m, e = v.mean(0), v.std(0, ddof=1)
        ax.fill_between(x, m - e, m + e, color=col, alpha=0.2, lw=0); ax.plot(x, m, color=col)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel(r'Flow time $s=\hat\lambda_1 t$')


def curve_handles():
    return [Line2D([], [], color=col, label=label) for _, label, col, mk in CURVES] + [Line2D([], [], color=C['ref'], ls=':', label='Reference')]


def legend_below(fig, handles, ncol, y=0.0):
    fig.legend(handles=handles, loc='lower center', ncol=ncol, bbox_to_anchor=(0.5, y), handlelength=1.8, columnspacing=1.2, handletextpad=0.5)


TIMES = (0.1, 1.0, 2.0, 8.0)      # flow times of panel (b): early, BKT close, BKT converged but LAWGD not, both converged


def first_split_tcwv(store, ncells=3):
    """Split 0 of the water vapour run: training and test values, the BKT and LAWGD particles at the flow times TIMES
    and the LIM particles at stationarity, for the `ncells` grid cells with the most skewed training values."""
    import era5_experiment as E
    from scipy import stats
    run, cfg = E.run_config('tcwv_cells_d50'); row = store['tcwv_cells_d50']['rows'][0]; F, A, W, winter = E.load_input(run['input']); d = run['d']
    rng = np.random.default_rng(cfg['seed0']); tr, te = E.split_winters(winter, rng); P, _ = E.coordinates(F, A, W, tr, d); Xtr, Xte = P[tr], P[te]
    cells = [int(i) for i in np.argsort(-np.abs(stats.skew(Xtr, axis=0)))[:ncells]]; lo, hi, est = E.box_and_fits(Xtr, cfg, cells)
    X0 = np.clip(cfg['src_mean'] + cfg['src_sd'] * rng.standard_normal((cfg['M'], d)), lo, hi)       # the source particles of the stored run
    dt, ns = cfg['dt'], row['steps']; kb = {int(round(s / row['lam1_min'] / dt)): s for s in TIMES}; kl = {int(round(s / 8.0 * ns)): s for s in TIMES}   # as in the stored run
    Xb, Xl = {}, {}
    for i in cells:
        _, out, _ = E.bkt_1d(est[i], X0[:, i], cfg['r'], max(kb) * dt, dt, lo[i], hi[i], steps_out=kb); Xb[i] = {kb[k]: out[k] for k in kb}
        _, out = E.lawgd_1d(est[i], X0[:, i], cfg['r'], max(kl) * 8.0 / ns, 8.0 / ns, lo[i], hi[i], vmax=20.0 / est[i].lam[1], steps_out=kl); Xl[i] = {kl[k]: out[k] for k in kl}
    Xm, _ = E.lim_sample(Xtr, winter[tr], X0, np.random.default_rng(20_000 + row['seed']))
    return cells, Xtr, Xte, Xb, Xl, Xm


PANELS = (('z500_eatl', 10, 'Z500, $d=10$'), ('z500_eatl', 20, 'Z500, $d=20$'), ('z500_eatl', 50, 'Z500, $d=50$'), ('tcwv_cells', 50, 'TCWV, $d=50$'))


def fig_era5(store):
    """(a) Sliced W2 to the test days against the flow time s: mean and standard deviation over ten splits of the
    winters, with the reference band. (b) TCWV at the three grid cells with the most skewed training values, split 0:
    densities of the test days (ground truth), of the BKT and LAWGD particles at the flow times TIMES and of the LIM at
    stationarity (last column; the LIM evolves in days, not in s). Densities are Gaussian kernel density estimates with
    half of Scott's bandwidth."""
    from scipy.stats import gaussian_kde
    cells, Xtr, Xte, Xb, Xl, Xm = first_split_tcwv(store)
    z = np.load(os.path.join(RES, 'era5_tcwv_cells.npz')); lon = np.repeat(z['lon'][np.arange(0, 64, 6)[:10]], 5); lat = np.tile(z['lat'][[9, 12, 15, 18, 21]], 10)
    fig = plt.figure(figsize=(7.0, 6.9)); top, bottom = fig.subfigures(2, 1, height_ratios=[0.92, 2.15], hspace=0.0)
    ax_a = top.subplots(1, 4, sharey=True)
    for ax, (name, d, title) in zip(ax_a, PANELS):
        convergence_panel(ax, store, name, d); ax.set_title(title)
    ax_a[0].set_ylabel(r'Sliced $W_2$')
    top.suptitle('(a) ERA5: 500 hPa height (Z500) and total column water vapour (TCWV)')
    legend_below(top, curve_handles(), 3)
    ax_b = bottom.subplots(len(cells), len(TIMES), sharex=True, sharey='row')
    grid = np.linspace(-3.0, 5.0, 400); dens = lambda x: gaussian_kde(x, bw_method=0.5 * len(x) ** -0.2)(grid)      # half of Scott's bandwidth
    for r, i in enumerate(cells):
        for k, s in enumerate(TIMES):
            ax = ax_b[r, k]
            ax.fill_between(grid, dens(Xte[:, i]), color=C['data'], lw=0)
            ax.plot(grid, dens(Xl[i][s]), color=C['lawgd']); ax.plot(grid, dens(Xb[i][s]), color=C['bkt'])
            if k == len(TIMES) - 1: ax.plot(grid, dens(Xm[:, i]), color='k')
            if r == 0: ax.set_title(f'$s={s:g}$')
            if r == len(cells) - 1: ax.set_xlabel('Standardized anomaly')
        ax_b[r, 0].set_ylabel(f"{abs(lat[i]):.0f}°{'N' if lat[i] >= 0 else 'S'}, {lon[i]:.0f}°E\nDensity")
    bottom.suptitle('(b) TCWV at three locations')
    legend_below(bottom, [Line2D([], [], color=C['bkt'], label='BKT'), Line2D([], [], color=C['lawgd'], label='LAWGD'),
                          Line2D([], [], color='k', label='LIM'), Patch(color=C['data'], label='Ground truth')], 4)
    top.subplots_adjust(left=0.1, right=0.98, top=0.8, bottom=0.37, wspace=0.12)
    bottom.subplots_adjust(left=0.1, right=0.98, top=0.9, bottom=0.14, wspace=0.12, hspace=0.18)
    fig.savefig(os.path.join(FIG, 'fig_era5.pdf')); plt.close(fig)


def fig_era5_main(store):
    """Compact figure of the main text, TCWV: sliced W2 against the flow time s (as in fig_era5 (a)), and the densities at
    s = 8 (LIM at stationarity) at the grid cell with the most skewed training values, split 0 (as in fig_era5 (b))."""
    from scipy.stats import gaussian_kde
    cells, Xtr, Xte, Xb, Xl, Xm = first_split_tcwv(store); i, s = cells[0], TIMES[-1]
    small = {'font.size': 6.5, 'axes.titlesize': 7, 'axes.labelsize': 6.5, 'legend.fontsize': 6, 'xtick.labelsize': 6, 'ytick.labelsize': 6}
    with plt.rc_context(small):
        fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(2.75, 1.36))
        name, d, _ = PANELS[-1]; convergence_panel(ax_a, store, name, d)
        ax_a.set_title(r'Sliced $W_2$'); ax_a.set_xlabel(r'Flow time $s=\hat\lambda_1 t$', labelpad=1)
        ax_a.set_yticks([0.1, 0.2, 0.4, 0.8], ['0.1', '0.2', '0.4', '0.8']); ax_a.minorticks_off(); ax_a.set_xticks([0.1, 1, 8], ['0.1', '1', '8'])
        grid = np.linspace(-3.0, 5.0, 400); dens = lambda x: gaussian_kde(x, bw_method=0.5 * len(x) ** -0.2)(grid)      # half of Scott's bandwidth
        ax_b.fill_between(grid, dens(Xte[:, i]), color=C['data'], lw=0)
        ax_b.plot(grid, dens(Xl[i][s]), color=C['lawgd']); ax_b.plot(grid, dens(Xb[i][s]), color=C['bkt']); ax_b.plot(grid, dens(Xm[:, i]), color='k')
        ax_b.set_title(f'Density at $s={s:g}$'); ax_b.set_xlabel('Standardized anomaly', labelpad=1)
        fig.legend(handles=[Line2D([], [], color=C['bkt'], label='BKT'), Line2D([], [], color=C['lawgd'], label='LAWGD'),
                            Line2D([], [], color='k', label='LIM'), Patch(color=C['data'], label='Ground truth')],
                   loc='lower center', ncol=4, handlelength=1.2, columnspacing=0.8, handletextpad=0.4, bbox_to_anchor=(0.5, -0.045))
        fig.subplots_adjust(left=0.115, right=0.985, top=0.865, bottom=0.40, wspace=0.27)
        fig.savefig(os.path.join(FIG, 'fig_era5_main.pdf')); plt.close(fig)


def main(png=False):
    """Write the tables and the PDFs (and PNG copies if png=True, for display in the notebook) and return the figure paths."""
    store = load(); tables(store); os.makedirs(FIG, exist_ok=True)
    with plt.style.context('default'), plt.rc_context(STYLE):       # independent of the settings of the calling session
        fig_era5(store); fig_era5_main(store)
    out = [os.path.join(FIG, f) for f in ('fig_era5.pdf', 'fig_era5_main.pdf')]
    if png:
        import subprocess
        for f in out:
            subprocess.run(['pdftoppm', '-r', '150', '-png', '-singlefile', f, f[:-4]], check=False)
        out = [f[:-4] + '.png' for f in out]
    return out


if __name__ == '__main__':
    print('\n'.join(main()))
