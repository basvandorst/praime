"""Compute one j in c-chunks: python chunk35.py d spec j nchunks idx  -> appends partial sums to part_d{d}_{spec}_{j}.json"""
import sys, json, time, os
from lib35 import window_stats_d
d, spec, j, nch, idx = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
Q = 2 ** (d * j); lo = Q * idx // nch; hi = Q * (idx + 1) // nch
t0 = time.time()
N, PP, IRR, bad = window_stats_d(j, d, spec, lo, hi)
fn = f'part_d{d}_{spec}_{j}.json'
parts = json.load(open(fn)) if os.path.exists(fn) else {}
parts[str(idx)] = dict(lo=lo, hi=hi, N=N, PP=PP, IRR=IRR, bad=bad, sec=round(time.time() - t0, 1))
json.dump(parts, open(fn, 'w'))
print(d, spec, j, idx, N, PP, bad, round(time.time() - t0, 1), flush=True)
if len(parts) == nch:
    tot = dict(j=j, r=d * j, N=sum(p['N'] for p in parts.values()), PP=sum(p['PP'] for p in parts.values()),
               IRR=sum(p['IRR'] for p in parts.values()), bad=sum(p['bad'] for p in parts.values()), sec=sum(p['sec'] for p in parts.values()))
    sf = f'seq_d{d}_{spec}.json'; rows = json.load(open(sf))
    rows = [r for r in rows if r['j'] != j] + [tot]; rows.sort(key=lambda r: r['j']); json.dump(rows, open(sf, 'w'))
    print('TOTAL', tot, flush=True)
