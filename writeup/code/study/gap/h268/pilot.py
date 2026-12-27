"""Idea 45 pilot: tile the band with degree-2 pieces, measure per piece.
Exact integers for floors, divisibility and exception tests; float64 only
for the harmonic sums (error ~1e-16, far below the 1/2 exactness margin).
Usage: pilot.py Y out.json [xmax_cap]
"""
import sys, json
from math import gcd, pi
import numpy as np

def icbrt(n):
    if n < 0: raise ValueError
    r = int(round(n ** (1/3)))
    while r**3 > n: r -= 1
    while (r+1)**3 <= n: r += 1
    return r

def isqrt(n):
    r = int(n**0.5)
    while r*r > n: r -= 1
    while (r+1)**2 <= n: r += 1
    return r

def piece(Y, x0):
    """exact data for the degree-2 piece at x0"""
    ell = icbrt(x0**4 // Y)
    if ell < 2: ell = 2
    D = x0**3
    # r_t = N_t mod D exactly, N_t = Y*(x0^2 - x0 t + t^2)
    Ym = Y % D
    r = [0]*ell
    for t in range(ell):
        r[t] = (Ym * (x0*x0 - x0*t + t*t)) % D
    return ell, D, r

def harmonics(u, cap, blk=128):
    """c_m = sum_t sin(2 pi m u_t) for m=1..cap, blocked"""
    out = np.empty(cap+1)
    out[0] = 0.0
    tw = 2*np.pi*u
    for lo in range(1, cap+1, blk):
        hi = min(lo+blk, cap+1)
        ms = np.arange(lo, hi)[:, None]
        out[lo:hi] = np.sin(ms*tw[None, :]).sum(axis=1)
    return out

def measure(Y, x0):
    ell, D, r = piece(Y, x0)
    Psi = sum(r)/D - ell/2.0                      # exact up to the division
    u = np.array([ri/D for ri in r])
    cap = max(200, 6*ell)
    c = harmonics(u, cap)
    m = np.arange(1, cap+1)
    partial = -np.cumsum(c[1:]/(pi*m))            # Psi_M for M=1..cap
    err = np.abs(partial - Psi)
    bad = np.nonzero(err >= 0.5)[0]
    Mst = int(bad[-1] + 2) if len(bad) else 1     # least M with all M'>=M good
    reached = Mst <= cap
    # exact integer points and near-divisor exceptions at M = Mst
    nint = sum(1 for ri in r if ri == 0)
    exc_t = [t for t, ri in enumerate(r)
             if Mst * min(ri, D-ri) < D]
    err200 = float(err[199]) if cap >= 200 else None
    hist = [0]*10
    for t in exc_t: hist[min(9, (10*t)//ell)] += 1
    return dict(x0=x0, ell=ell, D=D, Mst=Mst, reached=bool(reached),
                cap=cap, Psi=Psi, n_int=nint, n_exc=len(exc_t),
                exc_hist=hist,
                exc_t_head=exc_t[:8],
                min_norm=min(min(ri, D-ri) for ri in r)/D,
                err200=err200, x0_div=(Y % x0 == 0))

def main():
    Y = int(sys.argv[1]); out = sys.argv[2]
    xmax = isqrt(Y)
    if len(sys.argv) > 3 and sys.argv[3] != '-': xmax = min(xmax, int(sys.argv[3]))
    x0 = icbrt(Y)
    if len(sys.argv) > 4: x0 = max(x0, int(sys.argv[4]))   # xmin: sub-range runs
    res = []
    while x0 <= xmax:
        d = measure(Y, x0)
        res.append(d)
        x0 += d['ell']
    json.dump(dict(Y=Y, xmax=xmax, pieces=res), open(out, 'w'))
    print("pieces", len(res), "ell range", res[0]['ell'], res[-1]['ell'])

main()
