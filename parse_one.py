#!/usr/bin/env python3
"""Parse one Cerulean SonarView .svlz/.svlog into compact .npz of pings+positions."""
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
print(f'opened {len(data)/1e6:.0f} MB in {time.time()-t0:.1f}s', flush=True)

lat = lon = hdg = None
P_lat=[]; P_lon=[]; P_hdg=[]; P_tx=[]; P_s=[]; P_l=[]; P_mn=[]; P_mx=[]; P_off=[]; P_n=[]
chunks=[]
tot=0
off=0; n=len(data)
find=data.find
while off + 10 <= n:
    if data[off:off+2] != b'BR':
        off = find(b'BR', off+1)
        if off < 0: break
        continue
    plen, mid = struct.unpack_from('<HH', data, off+2)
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
    elif mid == 2198 and lat is not None:
        s_mm, l_mm = struct.unpack_from('<II', data, off+12)
        nres = struct.unpack_from('<H', data, off+30)[0]
        mn = mx = 0.0
        mx, mn, tx = struct.unpack_from('<3f', data, off+44)  # max,min,tx_head @44,48,52
        if plen >= 52 + 2*nres and nres:
            P_lat.append(lat); P_lon.append(lon); P_hdg.append(hdg)
            P_tx.append(tx); P_s.append(s_mm); P_l.append(l_mm)
            P_mn.append(mn); P_mx.append(mx); P_off.append(tot); P_n.append(nres)
            chunks.append(data[off+8+52:off+8+52+2*nres])
            tot += nres
    off = end + 2

pwr = np.frombuffer(b''.join(chunks), '<u2')
np.savez(out,
         lat=np.array(P_lat), lon=np.array(P_lon), hdg=np.array(P_hdg, np.float32),
         tx=np.array(P_tx, np.float32), s_mm=np.array(P_s, np.uint32),
         l_mm=np.array(P_l, np.uint32), mn=np.array(P_mn, np.float32),
         mx=np.array(P_mx, np.float32), off=np.array(P_off, np.int64),
         nres=np.array(P_n, np.int32), pwr=pwr)
print(f'{len(P_lat)} pings, {tot} samples, done {time.time()-t0:.1f}s')
