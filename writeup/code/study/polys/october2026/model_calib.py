#!/usr/bin/env python3
"""Predict hits for specific (d, N, Bsup, rms) runs using the full-lattice model, for calibration."""
import sys; sys.path.insert(0,'/tmp/prime')
from model import model, D, primes_upto
from model_full import adm_full
import math
def predict(d,N,rms,P1=61,samples=4000):
    adm=1.0
    for p in primes_upto(min(P1,max(N,61))):
        if p<=7: adm*=adm_full(p,d,N)
        else: adm*=D(d,p) if p<=N else (1-1/p)**N   # p>N: window covers N of p residues... crude
    mm=model(d,N,rms,samples=samples)
    return dict(d=d,N=N,rms=rms,adm=adm,Nfull=mm['N'],Nadm=mm['N']*adm,size=mm['size'],E=mm['N']*adm*mm['size'])
if __name__=="__main__":
    cfgs=[(3,30,3e3),(3,30,1e4),(3,34,1e4),(3,34,3e4),(4,30,1e4),(4,34,3e4),(5,30,1e4),(5,34,3e4),(5,38,1e5),(6,30,1e4),(6,34,3e4),(6,38,1e5),(6,42,3e5)]
    print(f"{'d':>2} {'N':>3} {'rms':>7} {'adm':>9} {'N_full':>9} {'N_adm':>9} {'size':>9} {'E(N of N)':>9}")
    for d,N,rms in cfgs:
        r=predict(d,N,rms)
        print(f"{d:2d} {N:3d} {rms:7.0e} {r['adm']:9.2e} {r['Nfull']:9.2e} {r['Nadm']:9.2e} {r['size']:9.2e} {r['E']:9.2e}",flush=True)
