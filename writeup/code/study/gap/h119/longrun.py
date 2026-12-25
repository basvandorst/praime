# 30000 consecutive Y at 1e9 (Y^(1/3)=1000): window means and excursions for short windows
import numpy as np, json
exec(open('tails.py').read().split('Y0 = int')[0])
Y0=10**9; n=30000
V=np.array([hull_V(Y0+i) for i in range(n)],np.int32)
np.save('V_1e9_30000.npy',V)
print('done',V.mean(),V.std())
