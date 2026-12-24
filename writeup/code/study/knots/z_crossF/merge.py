import numpy as np
A = np.load('fresh_p1.npz'); B = np.load('fresh_p2.npz'); out = {}
for k in A.files:
    if k in ('cross_u', 'Pu', 'cnt', 'Pw', 'wsum'): out[k] = A[k] + B[k]
    else: out[k] = A[k]
np.savez('fresh.npz', **out); print('merged; cnt total', out['cnt'].sum())
