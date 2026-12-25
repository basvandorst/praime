# Independent check, plain Python ints + sympy: K for every 25th prime of cell 1 at u = 2.2 and 3.0; loss and E[K] vs the json.
import sympy, math, json
lo, hi = 9000000, 9200000; xc = (lo+hi)/2
pred = json.load(open("pred_c1.json")); meas = json.load(open("meas_c1.json"))
def rough(n, z):
    for q in sympy.primerange(2, z+1):
        if n % q == 0: return False
    return True
for u in ("2.2", "3.0"):
    z = pred[u]['z']; s = pred[u]['s']; Ks = []
    p = sympy.nextprime(lo); i = 0
    while p < hi:
        if i % 25 == 0:
            q = sympy.nextprime(p); K = sum(1 for n in range(p+1, q+1) if rough(n, z)); Ks.append(K)
        p = sympy.nextprime(p); i += 1
    L = [-(math.log2(s) + (K-1)*math.log2(1-s)) for K in Ks]
    print("u=%s z=%d subsample n=%d: loss %.4f (full %.4f), E[K] %.4f (full %.4f), max K %d" % (u, z, len(Ks), sum(L)/len(L), meas[u]['loss'], sum(Ks)/len(Ks), meas[u]['EK'], max(Ks)))
# endpoint asymptotics numeric: R vs eps log2(1/eps) + eps/ln2
from lib import *
for eps in (0.001, 0.01, 0.05, 0.1):
    u = 2+eps; print("eps=%.3f R=%.5f  leading %.5f  ratio %.3f" % (eps, R_of_u(u), eps*math.log2(1/eps)+eps/math.log(2), R_of_u(u)/(eps*math.log2(1/eps)+eps/math.log(2))))
