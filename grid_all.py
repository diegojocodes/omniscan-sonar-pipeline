#!/usr/bin/env python3
"""Bin parsed ping samples (from parse_one.py .npz files) into a UTM grid.
Writes accumulator acc.npz (sum, count, georef metadata). Memory-safe batches.
Usage: grid_all.py out_acc.npz res p1.npz [p2.npz ...] [--stat mean|max]
  --stat max keeps the strongest return per cell: crisper sidescan texture,
  brighter targets and harder shadows (recommended for display mosaics)."""
import math, sys, time
import numpy as np
import pyproj

t0 = time.time()
argv = sys.argv[1:]
stat = 'mean'
max_turn = None  # deg per ping; ~20 pings/sec, so 0.3 ~= 6 deg/sec
if '--stat' in argv:
    i = argv.index('--stat')
    stat = argv[i + 1]
    del argv[i:i + 2]
if '--max-turn' in argv:
    i = argv.index('--max-turn')
    max_turn = float(argv[i + 1])
    del argv[i:i + 2]
min_speed = None  # meters per ping; ~20 pings/sec, so 0.04 ~= 0.8 m/s
if '--min-speed' in argv:
    i = argv.index('--min-speed')
    min_speed = float(argv[i + 1])
    del argv[i:i + 2]
assert stat in ('mean', 'max'), 'stat must be mean or max'
out, res = argv[0], float(argv[1])
files = argv[2:]
print(f'stat={stat} max_turn={max_turn}')


def straight_mask(hdg_deg, thresh):
    """True where the boat is going straight (rate of SMOOTHED heading <=
    thresh deg/ping). Smoothing heading first cancels wave-induced yaw
    oscillation while keeping sustained turns. Filters turn-fan pings."""
    h = np.unwrap(np.radians(hdg_deg.astype(np.float64)))
    k = np.ones(41) / 41.0
    hs = np.convolve(h, k, 'same')
    hs[:20] = hs[20]; hs[-20:] = hs[-21]  # kill edge artifacts
    rate = np.abs(np.gradient(hs)) * (180.0 / np.pi)
    return rate <= thresh


def moving_mask(lat_deg, lon_deg, thresh_m):
    """True where the boat is moving (smoothed speed >= thresh_m meters/ping).
    Drops slow pivots/loitering, where long-range pings sweep like a beacon."""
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

cols = {k: [] for k in ('lat','lon','hdg','tx','s_mm','l_mm','mn','mx','nres','pwr')}
for f in files:
    x = np.load(f)
    m = np.ones(x['lat'].size, bool)
    if max_turn is not None:
        m &= straight_mask(x['hdg'], max_turn)
    if min_speed is not None:
        m &= moving_mask(x['lat'], x['lon'], min_speed)
    if max_turn is not None or min_speed is not None:
        print(f'{f}: dropped {(~m).sum()} of {m.size} pings (turns/loiter)')
    for k in cols:
        if k == 'pwr':
            cols[k].append(x['pwr'][np.repeat(m, x['nres'])])
        else:
            cols[k].append(x[k][m])
lat = np.concatenate(cols['lat']); lon = np.concatenate(cols['lon'])
hdg = np.concatenate(cols['hdg']); tx = np.concatenate(cols['tx'])
s_m = np.concatenate(cols['s_mm']).astype(np.float64) / 1000.0
l_m = np.concatenate(cols['l_mm']).astype(np.float64) / 1000.0
mn = np.concatenate(cols['mn']); mx = np.concatenate(cols['mx'])
nres = np.concatenate(cols['nres'])
# pwr segments were filtered in the same ping order, so offsets are one cumsum
pwr = np.concatenate(cols['pwr'])
off = np.r_[0, np.cumsum(nres.astype(np.int64))[:-1]]
del cols
npings = lat.size
print(f'{npings} pings, {pwr.size} samples loaded {time.time()-t0:.1f}s', flush=True)

lat0, lon0 = float(lat.mean()), float(lon.mean())
zone = int((lon0 + 180) // 6) + 1
epsg = (32600 if lat0 >= 0 else 32700) + zone
tf = pyproj.Transformer.from_crs('EPSG:4326', f'EPSG:{epsg}', always_xy=True)
X, Y = tf.transform(lon, lat)
az = np.radians((hdg + tx) % 360.0)
rmax = s_m + l_m
xs_min = float((X - rmax).min()); xs_max = float((X + rmax).max())
ys_min = float((Y - rmax).min()); ys_max = float((Y + rmax).max())
W = int(math.ceil((xs_max - xs_min) / res)) + 1
H = int(math.ceil((ys_max - ys_min) / res)) + 1
N = W * H
print(f'EPSG:{epsg} grid {W}x{H} ({N/1e6:.1f}M cells)', flush=True)

ssum = np.full(N, -1e30, np.float32) if stat == 'max' else np.zeros(N, np.float32)
scnt = np.zeros(N, np.int32)
sin_a, cos_a = np.sin(az), np.cos(az)
scale = (mx - mn) / 65535.0

B = 4000
for b0 in range(0, npings, B):
    b1 = min(b0 + B, npings)
    ns = nres[b0:b1]
    tot = int(ns.sum())
    rep = np.repeat  # per-sample ping index
    pi = np.repeat(np.arange(b0, b1), ns)
    # sample index within ping
    si = np.arange(tot) - np.repeat(np.cumsum(ns) - ns, ns)
    r = s_m[pi] + (si + 0.5) * (l_m[pi] / ns[pi - b0])
    gx = X[pi] + r * sin_a[pi]
    gy = Y[pi] + r * cos_a[pi]
    seg = pwr[off[b0]:off[b0] + tot].astype(np.float32)
    db = mn[pi] + seg * scale[pi]
    ix = ((gx - xs_min) / res).astype(np.int64)
    iy = ((ys_max - gy) / res).astype(np.int64)
    ok = (ix >= 0) & (ix < W) & (iy >= 0) & (iy < H)
    idx = iy[ok] * W + ix[ok]
    if stat == 'max':
        np.maximum.at(ssum, idx, db[ok].astype(np.float32))
        scnt[idx] = 1
    else:
        ssum += np.bincount(idx, weights=db[ok], minlength=N).astype(np.float32)
        scnt += np.bincount(idx, minlength=N).astype(np.int32)
    if (b0 // B) % 10 == 0:
        print(f'  {b1}/{npings} {time.time()-t0:.1f}s', flush=True)

np.savez(out, ssum=ssum, scnt=scnt, W=W, H=H, res=res, epsg=epsg,
         xs_min=xs_min, ys_max=ys_max)
print(f'done {time.time()-t0:.1f}s -> {out}')
