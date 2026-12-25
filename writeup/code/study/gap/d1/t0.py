# identity check: explicit formula with Gaussian kernel vs direct prime-power sum
import numpy as np, math
from lib import *
# A_zeros returns  sum_n Lambda(n)/sqrt(n) * exp(-(log n-L)^2/(2 s^2)) / (s sqrt(2pi))   [unit-mass kernel]
for x, s in ((1000.5, 0.004), (10007.3, 0.0008), (30011.0, 0.0002)):
    T = 6.5/s
    print(x, s, "T", T, "zeros used", (Z<=T).sum(), A_zeros([x], T, s), A_direct([x], s))
