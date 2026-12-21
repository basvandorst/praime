import numpy as np, sys, math, runpy
sys.argv = ['rough26.py', '23', '8192', '524288', '8']
g = runpy.run_path('rough26.py')
ys, Ey, X, Y, Q = g['ys'], g['Ey'], g['X'], g['Y'], g['Q']
o = np.argsort(Ey)[::-1][:12]
print("top windows y (index), y/X, energy/far mean:", [(int(ys[i]), round(float(ys[i])/X, 2), round(float(Ey[i]/g['mean_far']), 1)) for i in o])
near = (ys < 4 * X) | (ys > Q - 4 * X) | (np.abs(ys - Y) < 4 * X)
print("mean over windows not within 4X of 0 or Y:", float(Ey[~near].mean()), "n", int((~near).sum()), "; within:", float(Ey[near].mean()), int(near.sum()))
