#!/usr/bin/env python3
"""h213 P8: the proved statements of 247 and 251 rechecked with the REPAIRED minimiser.
Lemma 3 (247): V_B(Y+1) - V_B(Y) >= -d_B(Y+1).   Wrap identity (251/249): per-x wraps over a
window = d_B of the window's integers.   Usage: lemmas.py Y0 NY X out.json"""
import sys, json
import numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h213')
import core

Y0, NY, X, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
xs, x2 = core.block(X)
V = np.empty(NY, dtype=np.int64)
dB = np.empty(NY, dtype=np.int64)
for i in range(NY):
    Y = Y0 + i
    a, k, g, alpha, _, _ = core.minim(Y, xs, x2)
    V[i] = int((alpha >= a).sum())
    dB[i] = int(np.sum(Y % xs == 0))
dV = np.diff(V)
viol = int(np.sum(dV < -dB[1:]))
sharp = int(np.sum(dV == -dB[1:]))
# wrap identity over windows of length H
H = 200
wr = np.array([int(np.sum((Y0 + t) % xs == 0)) for t in range(1, H + 1)]).sum()
idf = int(np.sum([np.floor((Y0 + H) / xs) - np.floor(Y0 / xs)]))
res = dict(Y0=Y0, NY=NY, X=X, V_mean=float(V.mean()),
           lemma3_violations=viol, lemma3_sharp_cases=sharp,
           dV_min=int(dV.min()), dV_max=int(dV.max()), dB_mean=float(dB.mean()),
           wrap_sum_window=int(wr), divisor_sum_window=int(idf),
           wrap_identity_holds=bool(wr == idf))
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps(res, indent=1))
