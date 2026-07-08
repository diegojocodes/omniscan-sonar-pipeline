#!/usr/bin/env python3
"""Convert grid accumulator (acc.npz) to 8-bit GeoTIFF + PNG preview."""
import sys
import numpy as np
import rasterio
from rasterio.transform import from_origin

acc, tif, png = sys.argv[1], sys.argv[2], sys.argv[3]
a = np.load(acc)
ssum, scnt = a['ssum'], a['scnt']
W, H, res = int(a['W']), int(a['H']), float(a['res'])
epsg, xs_min, ys_max = int(a['epsg']), float(a['xs_min']), float(a['ys_max'])

filled = scnt > 0
mean = np.zeros(ssum.size, np.float32)
mean[filled] = ssum[filled] / scnt[filled]
lo, hi = np.percentile(mean[filled], [2, 98])
print(f'filled {filled.sum()/1e6:.1f}M cells, stretch {lo:.1f}..{hi:.1f} dB')
img = np.zeros(ssum.size, np.uint8)
img[filled] = np.clip((mean[filled] - lo) / (hi - lo) * 254 + 1, 1, 255).astype(np.uint8)
img = img.reshape(H, W)

# fill small gaps: empty cells take the mean of filled 3x3 neighbours (2 passes)
for _ in range(2):
    f = (img > 0).astype(np.float32)
    v = img.astype(np.float32)
    nsum = np.zeros_like(v); ncnt = np.zeros_like(v)
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            if dy == 0 and dx == 0:
                continue
            ys = slice(max(dy, 0), H + min(dy, 0)); yd = slice(max(-dy, 0), H + min(-dy, 0))
            xs = slice(max(dx, 0), W + min(dx, 0)); xd = slice(max(-dx, 0), W + min(-dx, 0))
            nsum[yd, xd] += v[ys, xs]; ncnt[yd, xd] += f[ys, xs]
    hole = (img == 0) & (ncnt >= 3)
    img[hole] = np.clip(nsum[hole] / ncnt[hole], 1, 255).astype(np.uint8)

with rasterio.open(tif, 'w', driver='GTiff', height=H, width=W, count=1,
                   dtype='uint8', crs=f'EPSG:{epsg}',
                   transform=from_origin(xs_min, ys_max, res, res),
                   nodata=0, compress='deflate', tiled=True) as dst:
    dst.write(img, 1)
    dst.build_overviews([2, 4, 8, 16])
print('wrote', tif)

try:
    from PIL import Image
    small = img[::3, ::3]
    Image.fromarray(small).save(png)
    print('wrote', png)
except Exception as e:
    print('png skipped:', e)
