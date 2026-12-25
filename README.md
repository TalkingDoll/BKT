# Backward Kolmogorov Transport (BKT)

Code, notebook, figures and numerical results for
**Backward Kolmogorov Transport: Sampling Invariant Laws of Reversible
Diffusions from Trajectory Data**.

The experiments cover Ornstein-Uhlenbeck processes, double-well and multi-well
systems, separable high-dimensional products, the equal-data comparison, the
dihedral marginal of alanine dipeptide, high barriers, Gaussian mixtures, the
comparison with LAWGD, a coupled three-dimensional double well, the
asymptotic variances in the OU setting, and daily winter fields of
ERA5 (500 hPa height and total column water vapour).

## Overview

Sampling moves points from a simple distribution to a complex target distribution:

![Samples of a simple distribution are moved to a complex distribution](results/figures/overview_sampling.png)

In samplers with interacting particles, the velocity of each particle depends
on all the others and is recomputed at every step. In BKT the velocity field is
fixed in advance, and each particle follows its own path:

![Interacting particles and BKT](results/figures/overview_particles.png)

Both pictures are illustrations, not figures or results of the paper. In the
second one the motion across the barrier is computed with BKT for a
one-dimensional double well, and the other coordinate is schematic. They are
drawn by `src/overview_figures.py`.

## Repository contents

```text
BKT_experiments.ipynb   all experiments of the paper, with the cells that redraw every figure and table
src/                    Python code called by the notebook (experiments, plotting, data store)
configs/                configurations of the reported runs
results/
  figures/              every figure of the paper (PDF) and the two illustrations above (PNG)
  tables/               every table of the paper (CSV), and all_tables.md with the tables,
                        their interpretation and the reproduction commands
data/                   stored results; the large archives are downloaded from Google Drive
```

## Environment

Use Python 3.11 and install the recorded dependencies from the project root:

```sh
python -m pip install -r requirements.txt
```

Run the notebook and the scripts from the project root.

## Data

The data (about 4.2 GB) are stored on Google Drive:

**https://drive.google.com/drive/folders/1PGTUhENfelq-3Y2qn13_ycS9BDQHocyK**

Download the contents of the Drive folder into `data/`:

```text
data/
  alanine.zip       # public alanine dipeptide dihedral trajectories, fitted spectrum, BKT/LAWGD/KDE clouds
  double_well.zip   # simulated trajectory pairs, estimated eigenpairs, FD spectra, sources and endpoints
  ou.zip            # OU particle transports and reference samples
  shared.zip        # reference statistics shared by the experiments
  catalog.json      # file list, sizes and SHA-256 hashes of the archives
  era5_*.npz        # ERA5 inputs: daily winter fields of 500 hPa height and total column water vapour
  *.json, *.npy     # per-realisation records and the results of the barrier, mixture, LAWGD,
                    # coupled 3D, asymptotic-variance and ERA5 experiments (also in this repository)
```

Check the download against the catalog:

```sh
python -B src/experiment_store.py verify
```

The scripts unpack the archives into a temporary `outputs/` folder while they
run and repack them afterwards. Run one script at a time.

## Reproducing the figures and tables

See the first cell of [BKT_experiments.ipynb](BKT_experiments.ipynb).

## Figures

- [10D Ornstein-Uhlenbeck](results/figures/fig_ou10.pdf)
- [Double-well rank comparison](results/figures/fig_admissible_source_ranks.pdf)
- [Coefficient regimes](results/figures/fig_admissible_source_coefficients.pdf)
- [Equal-data comparison](results/figures/fig_data_comparison.pdf)
- [50D product](results/figures/fig_hd50_dictionaries.pdf)
- [Alanine distribution](results/figures/fig_alanine.pdf)
- [Alanine convergence](results/figures/fig_alanine_convergence.pdf)
- [BKT and LAWGD with the same eigenpairs](results/figures/fig_lawgd_double_wells.pdf)
- [ERA5](results/figures/fig_era5.pdf) and its [compact version](results/figures/fig_era5_main.pdf) in the main text

## Data attribution

The molecular experiment uses public alanine dipeptide trajectories documented
by [mdshare](https://markovmodel.github.io/mdshare/ALA2/). Dataset attribution
and licensing information are given in all_tables.md; the original dataset URL
is recorded in the alanine configuration.

The atmospheric experiment uses ERA5 (Hersbach et al., 2020) of
the Copernicus Climate Change Service, licensed under CC-BY 4.0, in the
5.625° copy of [WeatherBench 2](https://weatherbench2.readthedocs.io/)
(Rasp et al., 2024). The files `data/era5_*.npz` contain modified Copernicus
Climate Change Service information; neither the European Commission nor ECMWF
is responsible for any use that may be made of it. The source and the hashes
of the files are recorded in `configs/era5/config.json`.

## Citation

If you use this code or data, please cite:

```bibtex
@inproceedings{xu2027backward,
  title     = {Backward Kolmogorov Transport: Sampling Invariant Laws of Reversible Diffusions from Trajectory Data},
  author    = {Xu, Yuanchao and Ishikawa, Isao},
  booktitle = {International Conference on Learning Representations (ICLR)},
  year      = {2027}
}
```
