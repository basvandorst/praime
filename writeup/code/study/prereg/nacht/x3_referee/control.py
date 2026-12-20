import random
from fq import *
from core import *
import core
rng = random.Random(777)
for r in (1, 2):
    K = Field(r)
    irr = irreducibles(K, 5)
    bad = 0; n = 0; flip = 0
    for i in range(30):
        L = rand_poly(K, rng, rng.randint(4, 10))
        if not pderiv(L): continue
        C = Comp(K, L, irr)
        mod = C.modulus([2*inf['mu']-1 for inf in C.info])
        D = 1 + K.r + K.r*deg(mod)
        Fs = sample_F(C, rng, 3*D+30, 2*C.a+3)
        rows_rand = [(C.datavec(F, mod), rng.choice([1,-1])) for F in Fs]
        n += 1
        bad += 0 if consistent(rows_rand) else 1
        rows = [(C.datavec(F, mod), C.eps(F)) for F in Fs]
        j = rng.randrange(len(rows)); rows[j] = (rows[j][0], -rows[j][1])
        flip += 0 if consistent(rows) else 1
    print('q', K.q, 'random-sign data rejected', bad, '/', n, ' one flipped sign rejected', flip, '/', n)
