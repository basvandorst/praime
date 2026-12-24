import numpy as np
A = np.load('fresh2_q1.npz'); B = np.load('fresh2_q2.npz'); out = {}
for k in A.files:
    if k in ('cross_u', 'Pu', 'cnt', 'Pw', 'wsum'): out[k] = A[k] + B[k]
    else: out[k] = A[k]
np.savez('fresh2.npz', **out); print('merged; cnt total', out['cnt'].sum())
