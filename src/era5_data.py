"""Builds the inputs of src/era5_experiment.py from the WeatherBench 2 copy of ERA5 (5.625 degrees, 6-hourly, 1959-2022).

Copy the two fields and the coordinates of the public bucket to a local folder (about 7.7 GB; needs gsutil and the
Python package zarr), then run this script from the project root:

    B=gs://weatherbench2/datasets/era5/1959-2022-6h-64x32_equiangular_conservative.zarr
    gsutil -m cp -r $B/.zgroup $B/.zattrs $B/.zmetadata $B/time $B/latitude $B/longitude $B/level \
                    $B/geopotential $B/total_column_water_vapour era5_zarr/
    python -B src/era5_data.py era5_zarr

It writes data/era5_z500_eatl.npz and data/era5_tcwv_cells.npz (the files of the Drive folder; their SHA-256 hashes
are in configs/era5/config.json): daily means of November to March of the winters 1959/60 to 2020/21 on the grid
cells of each input, the regression matrix of the seasonal cycle and the trend, the area weights and the winter
label of each day. ERA5 is distributed by the Copernicus Climate Change Service under CC-BY 4.0."""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', 'data')


def read(group, name, level=None):
    a = group[name]; n = a.shape[0]; out = np.empty((n,) + a.shape[-2:], np.float32); lev = group['level'][:]
    k = None if level is None else int(np.flatnonzero(lev == level)[0])
    for s in range(0, n, 100): out[s:s + 100] = a[s:s + 100] if k is None else a[s:s + 100, k]
    return out


def build(field6h, lat, lon, region):
    """field6h: (time, longitude, latitude), four values per day from 1959-01-01."""
    nd = field6h.shape[0] // 4; Z = field6h[:nd * 4].reshape(nd, 4, *field6h.shape[1:]).mean(1)
    day = np.datetime64('1959-01-01') + np.arange(nd).astype('timedelta64[D]')
    yr = day.astype('datetime64[Y]').astype(int) + 1970; mon = day.astype('datetime64[M]').astype(int) % 12 + 1; doy = (day - day.astype('datetime64[Y]')).astype(int)
    if region == 'eatl': lonm = (lon >= 270) | (lon <= 30); latm = (lat >= 20) & (lat <= 80)
    elif region == 'cells': lonm = np.isin(np.arange(64), np.arange(0, 64, 6)[:10]); latm = np.isin(np.arange(32), [9, 12, 15, 18, 21])
    else: raise ValueError(region)
    F = Z[:, lonm][:, :, latm]; nlon = F.shape[1]; F = F.reshape(nd, -1)
    # regression matrix: constant, linear trend, four annual harmonics, trend times the first harmonic
    tau = 2 * np.pi * (doy + 0.5) / 365.25; tt = (np.arange(nd) - nd / 2) / nd
    A = np.column_stack([np.ones(nd), tt] + [f(k * tau) for k in range(1, 5) for f in (np.cos, np.sin)] + [tt * f(tau) for f in (np.cos, np.sin)])
    winter = np.where(mon >= 7, yr + 1, yr); sel = np.isin(mon, [11, 12, 1, 2, 3]) & (winter >= 1960) & (winter <= 2021)
    out = dict(F=F[sel].astype(np.float32), A=A[sel], winter=winter[sel], lat=lat, lon=lon)
    if region != 'cells': out['W'] = np.tile(np.sqrt(np.cos(np.deg2rad(lat[latm]))), nlon)
    return out


def main():
    import zarr
    g = zarr.open_group(sys.argv[1], mode='r'); lat = g['latitude'][:]; lon = g['longitude'][:]; os.makedirs(DATA, exist_ok=True)
    for name, field, region in (('era5_z500_eatl', read(g, 'geopotential', 500) / 9.80665, 'eatl'), ('era5_tcwv_cells', read(g, 'total_column_water_vapour'), 'cells')):
        path = os.path.join(DATA, name + '.npz'); kw = build(field, lat, lon, region); np.savez_compressed(path, **kw)
        print(path, kw['F'].shape, f'{os.path.getsize(path) / 1e6:.1f} MB')


if __name__ == '__main__':
    main()
