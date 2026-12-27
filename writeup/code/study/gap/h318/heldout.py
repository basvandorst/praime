import sys, subprocess, math, json
import numpy as np
rng = np.random.default_rng(318)
Y = int(rng.integers(10**11, 2 * 10**11))
X = math.isqrt(Y); c = Y - X * X
print('held-out Y =', Y, ' c/x0 =', c / X, ' square?', X*X == Y)
json.dump({'Y': Y, 'c_over_x0': c / X}, open('heldout_Y.json', 'w'))
for s in ('main.py', 'ctrl.py'):
    subprocess.run([sys.executable, '-I', s, str(Y), '2000', 'held'], check=True,
                   stdout=open(f'held_{s}.out', 'w'))
