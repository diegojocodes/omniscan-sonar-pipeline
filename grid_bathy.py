#!/usr/bin/env python3
"""Grid 3D soundings (parse3d_one.py npz) into a float32 depth GeoTIFF.
Points placed at bearing (hdg -90 for device 0 / +90 for device 1) at their
horizontal range. Mean depth per cell; cells with <2 soundings dropped.
Usage: grid_bathy.py out.tif res in1.npz [in2.npz ...]"""
import math, sys, time
import numpy as np
import pyproj, rasterio
from rasterio.transform import from_origin

t0 = time.time()
argv = sys.argv[1:]
max_turn = None  # deg per ping; ~20 pings/sec, so 0.3 ~= 6 deg/sec
if '--max-turn' in argv:
    i = argv.index('--max-turn')
    max_turn = float(argv[i + 1])
    del argv[i:i + 2]
min_speed = None  # meters per ping; ~20 pings/sec, so 0.04 ~= 0.8 m/s
if '--min-speed' in argv:
    i = argv.index('--min-speed')
    min_speed = float(argv[i + 1])
    del argv[i:i + 2]
out, res = argv[0], float(argv[1])


def straight_mask(hdg_deg, thresh):
    h = np.unwrap(np.radians(hdg_deg.astype(np.float64)))
    hs = np.convolve(h, np.ones(41) / 41.0, 'same')
    hs[:20] = hs[20]; hs[-20:] = hs[-21]
    rate = np.abs(np.gradient(hs)) * (180.0 / np.pi)
    return rate <= thresh


def moving_mask(lat_deg, lon_deg, thresh_m):
    my = 111320.0
    mx = my * np.cos(np.radians(np.mean(lat_deg)))
    x = lon_deg.astype(np.float64) * mx
    y = lat_deg.astype(np.float64) * my
    k = np.ones(41) / 41.0
    xs = np.convolve(x, k, 'same'); ys = np.convolve(y, k, 'same')
    for a in (xs, ys):
        a[:20] = a[20]; a[-20:] = a[-21]
    spd = np.hypot(np.gradient(xs), np.gradient(ys))
    return spd >= thresh_m


LAT=[]; LON=[]; HDG=[]; DEV=[]; PIDX=[]; DEP=[]; HOR=[]
base = 0
for f in argv[2:]:
    x = np.load(f)
    n = x['lat'].size
    m = np.ones(n, bool)
    if max_turn is not None:
        m &= straight_mask(x['hdg'], max_turn)
    if min_speed is not None:
        m &= moving_mask(x['lat'], x['lon'], min_speed)
    if max_turn is not None or min_speed is not None:
        print(f'{f}: dropped {(~m).sum()} of {n} ping-sets (turns/loiter)')
    keep_pt = m[x['pidx']]
    renum = np.cumsum(m) - 1
    LAT.append(x['lat'][m]); LON.append(x['lon'][m])
    HDG.append(x['hdg'][m]); DEV.append(x['dev'][m])
    PIDX.append(renum[x['pidx'][keep_pt]] + base)
    DEP.append(x['dep'][keep_pt]); HOR.append(x['hor'][keep_pt])
    base += int(m.sum())
lat = np.concatenate(LAT); lon = np.concatenate(LON)
hdg = np.concatenate(HDG); dev = np.concatenate(DEV)
pidx = np.concatenate(PIDX)
dep = np.concatenate(DEP); hor = np.concatenate(HOR)
del LAT, LON, HDG, DEV, PIDX, DEP, HOR
print(f'{lat.size} ping-sets, {dep.size/1e6:.1f}M points, load {time.time()-t0:.1f}s', flush=True)

lat0, lon0 = float(lat.mean()), float(lon.mean())
epsg = (32600 if lat0 >= 0 else 32700) + int((lon0 + 180) // 6) + 1
tf = pyproj.Transformer.from_crs('EPSG:4326', f'EPSG:{epsg}', always_xy=True)
X, Y = tf.transform(lon, lat)
side = np.where(dev == 0, -90.0, 90.0)
az = np.radians((hdg + side) % 360.0)
sin_a, cos_a = np.sin(az), np.cos(az)

gx = X[pidx] + hor * sin_a[pidx]
gy = Y[pidx] + hor * cos_a[pidx]
xs_min, xs_max = gx.min(), gx.max()
ys_min, ys_max = gy.min(), gy.max()
W = int(math.ceil((xs_max - xs_min) / res)) + 1
H = int(math.ceil((ys_max - ys_min) / res)) + 1
N = W * H
print(f'EPSG:{epsg} grid {W}x{H} ({N/1e6:.1f}M cells)', flush=True)

ix = ((gx - xs_min) / res).astype(np.int64)
iy = ((ys_max - gy) / res).astype(np.int64)
idx = np.clip(iy, 0, H-1) * W + np.clip(ix, 0, W-1)
ssum = np.bincount(idx, weights=dep, minlength=N)
scnt = np.bincount(idx, minlength=N)
print(f'binned {time.time()-t0:.1f}s', flush=True)

grid = np.full(N, np.nan, np.float32)
ok = scnt >= 2
grid[ok] = (ssum[ok] / scnt[ok]).astype(np.float32)
grid = grid.reshape(H, W)
v = grid[np.isfinite(grid)]
print(f'{v.size/1e6:.1f}M cells, depth {np.percentile(v,1):.1f}..{np.percentile(v,99):.1f} m')

with rasterio.open(out, 'w', driver='GTiff', height=H, width=W, count=1,
                   dtype='float32', crs=f'EPSG:{epsg}',
                   transform=from_origin(xs_min, ys_max, res, res),
                   nodata=float('nan'), compress='deflate', tiled=True) as dst:
    dst.write(grid, 1)
    dst.build_overviews([2, 4, 8, 16])
print(f'wrote {out} {time.time()-t0:.1f}s')
