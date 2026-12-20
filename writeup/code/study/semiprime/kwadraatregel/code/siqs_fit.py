#!/usr/bin/env python3
"""Fit van SIQS-tijden aan L_N[1/2, c] = exp(c sqrt(ln N ln ln N)) en extrapolatie."""
import math, sys
data = [tuple(map(float, l.split(':'))) for l in sys.argv[1:]]  # digits:seconden
def L(d): n = d * math.log(10); return math.sqrt(n * math.log(n))
xs = [L(d) for d, t in data]; ys = [math.log(t) for d, t in data]
n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
c = sum((x-mx)*(y-my) for x, y in zip(xs, ys)) / sum((x-mx)**2 for x in xs)
lnC = my - c*mx
print(f"fit over {[int(d) for d,_ in data]} cijfers: t = {math.exp(lnC):.3e} s * L_N[1/2, {c:.3f}]")
for d, t in data:
    print(f"  {int(d):3d} cijfers  gemeten {t:9.2f} s  fit {math.exp(lnC + c*L(d)):9.2f} s")
for d in (84, 90, 100, 110, 120, 129, 155):
    t = math.exp(lnC + c*L(d))
    print(f"  {d:3d} cijfers  voorspeld {t:12.3e} s = {t/3600:10.2f} uur = {t/86400:9.2f} dagen = {t/86400/365.25:8.3f} jaar")
