"""Ronde 17, idee 7: exacte nacontrole (Decimal, 50 cijfers) van de 5/5-schijnformule(s) uit de C-census."""
import sys; sys.path.insert(0, '.')
from decimal import Decimal as D, getcontext
from r14_common import RIJEN, controle
getcontext().prec = 50
def rnd(x): return int((x + D('0.5')).to_integral_value(rounding='ROUND_FLOOR'))
def schijn(n): return rnd(D(n).ln() * D(5) ** (D(1) / 3) - 5)
print("Schijnformule F(n) = rnd(ln(n)·∛5 − 5)  [= rnd(ln(n)·∛5) − 5]")
ok7 = 0
for n, f in RIJEN:
    v = schijn(n); ok7 += (v == f)
    print(f"  n={n:6d} f={f:3d} F={v:3d} ruw={D(n).ln()*D(5)**(D(1)/3)-5:.4f} {'ok' if v==f else 'FOUT'}")
ctrl = controle(50); okc = sum(schijn(n) == f for n, p, q, f, b in ctrl)
print(f"Maker 5/5: {sum(schijn(n)==f for n,f in RIJEN[:5])}/5; alle 7 rijen: {ok7}/7; 91 controles: {okc}/91; totaal {ok7+okc-0}/98 (rijen tellen 7)")
print(f"Voorspelling gat 1225: F = {schijn(1225)} (waar 6)")
# waar faalt ze: bereik van n waarin rnd(1.71 ln n - 5) nog bij (p+q)/2 kan liggen
import math
print("Groei: F(n) ~ 1,71·ln n, echte f ≥ n^¼: voor n = 10^6 F =", schijn(10**6), ", n^¼ =", round(10**6 ** 0.25, 1))
