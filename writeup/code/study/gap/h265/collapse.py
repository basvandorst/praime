# Why the bits autocorrelate: Y//m^2 takes few distinct values. Exact integers.
import json
from math import isqrt
from collections import Counter
res = {}
for Y in [10**8, 10**10, 10**12, 10**14, 7*10**11+13, 3*10**13+1]:
    M = isqrt(Y//2)
    c = Counter(Y//(m*m) for m in range(1, M+1))
    distinct = len(c)
    odd = sum(1 for v in c.values() if v % 2 == 1)
    cube = round(Y**(1/3))
    res[str(Y)] = {'m_range': M, 'distinct_values': distinct, 'odd_multiplicity': odd,
                   'Y^(1/3)': cube, 'distinct/Y^(1/3)': round(distinct/cube, 4),
                   'odd/distinct': round(odd/distinct, 4),
                   'runs_predicted_=_distinct': distinct}
    # exact check at the small scale: transitions in m equal changes of Y//m^2 or parity moves
print(json.dumps(res, indent=1))
json.dump(res, open('collapse.json','w'), indent=1)
