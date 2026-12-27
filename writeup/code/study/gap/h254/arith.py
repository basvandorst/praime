# h254 / idea 31: arithmetic checks P1-P6 (exact integers where possible).
import math, json
from sympy import mobius, primerange, divisor_count

def isqrt(n): return math.isqrt(n)

out = {}

# P1: hyperbola identity, exact integers
N = 3000
d_cum = [0]*(N+1)
for n in range(1, N+1):
    d_cum[n] = d_cum[n-1] + divisor_count(n)
f1 = [Y for Y in range(1, N+1)
      if d_cum[Y] != 2*sum(Y//x for x in range(1, isqrt(Y)+1)) - isqrt(Y)**2]
out['P1_failures'] = len(f1); out['P1_n'] = N

# P2: Mertens identity sum mu(n) floor(x/n) = 1
mu = [0]+[int(mobius(n)) for n in range(1, N+1)]
f2 = [x for x in range(1, N+1) if sum(mu[n]*(x//n) for n in range(1, x+1)) != 1]
out['P2_failures'] = len(f2); out['P2_n'] = N

# P3: sum_{p^k<=x} floor(x/p^k) log p  ==  log(x!)
M = 400
pk = []
for p in primerange(2, M+1):
    q = p
    while q <= M:
        pk.append((q, math.log(p))); q *= p
dev = 0.0
for x in range(1, M+1):
    lhs = sum((x//q)*lp for q, lp in pk if q <= x)
    rhs = math.lgamma(x+1)
    dev = max(dev, abs(lhs-rhs))
out['P3_maxdev'] = dev; out['P3_n'] = M

# P4/P5/P6: the degree the reduction needs
rows = []
for k in [8,10,12,16,20,30]:
    Y = 10.0**k
    lnY = k*math.log(10); lnlnY = math.log(lnY)
    D2 = math.ceil(lnY/lnlnY)                 # = d+2
    bal = math.exp(lnY/D2)                    # Y^(1/D2)
    rows.append(dict(k=k, D2=D2, d=D2-2, balance=bal, ln_pow105=lnY**1.05,
                     pieces=(D2-1)*bal, ln3=lnY**3,
                     P4=bal <= lnY**1.05, P5=(D2-1)*bal <= lnY**3,
                     P6_d2=10.0**(k/4) > lnY**3))
out['rows'] = rows
out['P4_all'] = all(r['P4'] for r in rows)
out['P5_all'] = all(r['P5'] for r in rows)
out['P6_all'] = all(r['P6_d2'] for r in rows)
json.dump(out, open('arith.json','w'), indent=1)
for r in rows:
    print("k=%3d  d+2=%3d (d=%3d)  Y^(1/(d+2))=%9.2f  (lnY)^1.05=%9.2f  pieces=%11.2f  (lnY)^3=%12.1f  P4=%s P5=%s P6=%s"
          % (r['k'],r['D2'],r['d'],r['balance'],r['ln_pow105'],r['pieces'],r['ln3'],r['P4'],r['P5'],r['P6_d2']))
print({k:v for k,v in out.items() if k!='rows'})

# ---- P7, held out: run only after the verdict is hashed ----
heldout = []
for k in [50, 100]:
    lnY = k*math.log(10); D2 = math.ceil(lnY/math.log(lnY))
    bal = math.exp(lnY/D2)
    heldout.append(dict(k=k, D2=D2, balance=bal, ln_pow105=lnY**1.05,
                        pieces=(D2-1)*bal, ln3=lnY**3,
                        P4=bal <= lnY**1.05, P5=(D2-1)*bal <= lnY**3))
json.dump(heldout, open('heldout.json','w'), indent=1)
for r in heldout: print(r)
