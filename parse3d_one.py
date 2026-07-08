#!/usr/bin/env python3
"""Extract OS3D_POINT_SET (3104) 3D soundings from a SonarView .svlog/.svlz.

Per ping set: pairs latest GLOBAL_POSITION_INT (msg 150 JSON) and latest
ATTITUDE_REPORT (msg 504, per channel) in stream order. Converts each point
(angle, tof, pwr) to (depth_m, horiz_m) using the channel up-vector:
  dir_dev = (0, -sin a, -cos a);  depth = r*(sin a * up_y + cos a * up_z)
Filters points weaker than pwr_threshold_med. Saves compact npz.
Usage: parse3d_one.py in.svlog out.npz"""
import gzip, json, mmap, struct, sys, time
import numpy as np

t0 = time.time()
src, out = sys.argv[1], sys.argv[2]
if src.endswith('.svlz'):
    with gzip.open(src, 'rb') as f:
        data = f.read()
else:
    fh = open(src, 'rb')
    data = mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ)

pt_dt = np.dtype([('a', '<f4'), ('t', '<f4'), ('p', '<f4'), ('ty', 'u1'), ('x', 'V3')])

lat = lon = hdg = None
up = {}  # channel -> (up_y, up_z)
DEP=[]; HOR=[]; PIDX=[]
P_lat=[]; P_lon=[]; P_hdg=[]; P_dev=[]
npt_total = 0
off = 0; n = len(data)
while off + 10 <= n:
    if data[off:off+2] != b'BR':
        off = data.find(b'BR', off + 1)
        if off < 0: break
        continue
    plen, mid = struct.unpack_from('<HH', data, off + 2)
    end = off + 8 + plen
    if end + 2 > n: break
    if mid == 150:
        pay = data[off+8:end]
        if b'GLOBAL_POSITION_INT' in pay:
            try:
                m = json.loads(pay)['message']
                lat = m['lat']*1e-7; lon = m['lon']*1e-7; hdg = m['hdg']*0.01
            except Exception:
                pass
    elif mid == 504:
        ux, uy, uz = struct.unpack_from('<3f', data, off+8)
        ch = data[off+8+36]
        up[ch] = (uy, uz)
    elif mid == 3104 and lat is not None:
        base = off + 8
        npts, = struct.unpack_from('<H', data, base+8)
        sos, = struct.unpack_from('<f', data, base+4)
        ver = data[base+28]; dev = data[base+29]
        thr_med, = struct.unpack_from('<f', data, base+36)
        if ver != 1 or npts == 0 or plen < 80 + 16*npts:
            off = end + 2; continue
        pts = np.frombuffer(data, pt_dt, npts, base+80)
        uy, uz = up.get(dev, (None, None))
        if uy is None:
            off = end + 2; continue
        keep = pts['p'] >= thr_med
        if not keep.any():
            off = end + 2; continue
        a = pts['a'][keep].astype(np.float64)
        r = pts['t'][keep].astype(np.float64) * (sos * 0.5)
        vert = np.sin(a)*uy + np.cos(a)*uz
        dep = r * vert
        horiz = r * np.sqrt(np.clip(1 - vert*vert, 0, 1))
        good = (dep > 0.2) & (dep < 100) & (r > 0.5)
        DEP.append(dep[good].astype(np.float32))
        HOR.append(horiz[good].astype(np.float32))
        PIDX.append(np.full(int(good.sum()), len(P_lat), np.int32))
        P_lat.append(lat); P_lon.append(lon); P_hdg.append(hdg); P_dev.append(dev)
        npt_total += int(good.sum())
    off = end + 2

np.savez(out,
         dep=np.concatenate(DEP) if DEP else np.zeros(0, np.float32),
         hor=np.concatenate(HOR) if HOR else np.zeros(0, np.float32),
         pidx=np.concatenate(PIDX) if PIDX else np.zeros(0, np.int32),
         lat=np.array(P_lat), lon=np.array(P_lon),
         hdg=np.array(P_hdg, np.float32), dev=np.array(P_dev, np.uint8))
print(f'{len(P_lat)} ping-sets, {npt_total} accepted points, {time.time()-t0:.1f}s')
