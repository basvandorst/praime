"""Idee 1: symmetriestelling. Elke symmetrische polynoom in (p,q) is polynoom in (f, m=sqrt n);
elke symmetrische stuksgewijs-polynoom (min/max/abs) is polynoom in (f, b) maar NIET in (f, m).
Toets: fit op (p,q) met p<q<60, hold-out p<q in [60,100)."""
import math, sys, time
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit('/',1)[0])
from r14_common import priemen, los_op, RIJEN, ontbind_semipriem

def monomen(deg):
    return [(i, j) for i in range(deg+1) for j in range(deg+1-i)]

def fit_en_test(naam, Q, basis, train, test, deg):
    mons = monomen(deg)
    A = [[x**i * y**j for i, j in mons] for x, y in (basis(p, q) for p, q in train)]
    y = [Q(p, q) for p, q in train]
    c = los_op(A, y)
    fouten = 0
    for p, q in test:
        x, yv = basis(p, q)
        pred = sum(ci * x**i * yv**j for ci, (i, j) in zip(c, mons))
        if pred != Q(p, q): fouten += 1
    # ook residu op train
    res = sum(1 for r, yy in zip(A, y) if sum(ci*a for ci, a in zip(c, r)) != yy)
    terms = " + ".join(f"({ci}){'·f^'+str(i) if i else ''}{'·'+basis.__name__[-1]+'^'+str(j) if j else ''}" for ci, (i, j) in zip(c, mons) if ci != 0)
    return res, fouten, terms

def fb(p, q): return Fr(p+q, 2), Fr(q-p, 2)
def fm(p, q): return Fr(p+q, 2), Fr(p*q)
fb.__name__ = "basis_b"; fm.__name__ = "basis_m"

def S_abs(p, q): return sum(abs(i-j) for i in range(1, p+1) for j in range(1, q+1))
def S_min(p, q): return sum(min(i, j) for i in range(1, p+1) for j in range(1, q+1))
def S_max(p, q): return sum(max(i, j) for i in range(1, p+1) for j in range(1, q+1))
def sigma(p, q): return (1+p)*(1+q)
def phi(p, q): return (p-1)*(q-1)
def J2(p, q): return (p*p-1)*(q*q-1)
def ggdsom(p, q): return (2*p-1)*(2*q-1)        # sum_{k<=pq} ggd(k,pq)
def kwadraten(p, q): return (p+1)*(q+1)//4        # #kwadraten mod pq incl 0
def catalan(p, q): return math.comb(p+q, p)//(p+q)
def frob(p, q): return p*q - p - q
def pick_inw(p, q): return (p-1)*(q-1)//2
def toren2(p, q): return p*q*(p-1)*(q-1)//2
def opteltabel(p, q): return sum(i+j for i in range(1, p+1) for j in range(1, q+1))
def binom_k(p, q): return math.comb(p+q, p)

P = [p for p in priemen(100) if p > 2]
train = [(p, q) for i, p in enumerate(P) for q in P[i+1:] if q < 60]
test = [(p, q) for i, p in enumerate(P) for q in P[i+1:] if q >= 60]
t0 = time.time()
print(f"train {len(train)} paren (q<60), hold-out {len(test)} paren (q>=60)")
print("\nKlasse A: symmetrisch polynomiaal -> polynoom in (f, m) [en dus b-vrij]")
for naam, Q, deg in [("σ(m)", sigma, 2), ("φ(m)", phi, 2), ("J2(m)", J2, 4), ("Σggd", ggdsom, 2), ("#kwadraten mod m", kwadraten, 2),
                     ("Frobenius", frob, 2), ("Pick binnen", pick_inw, 2), ("2 torens", toren2, 4), ("Σ(i+j)", opteltabel, 3)]:
    res, fouten, terms = fit_en_test(naam, Q, fm, train, test, deg)
    print(f"  {naam:18s} in (f,m): trainresidu {res}, hold-out fouten {fouten}/{len(test)}  ->  {terms}")
print("\nKlasse B: symmetrisch stuksgewijs (min/max/abs) -> polynoom in (f, b), NIET in (f, m)")
for naam, Q, deg in [("Σ|i−j|", S_abs, 3), ("Σmin(i,j)", S_min, 3), ("Σmax(i,j)", S_max, 3)]:
    res_b, fout_b, terms_b = fit_en_test(naam, Q, fb, train, test, deg)
    res_m, fout_m, _ = fit_en_test(naam, Q, fm, train, test, 4)
    print(f"  {naam:10s} in (f,b) graad {deg}: trainresidu {res_b}, hold-out fouten {fout_b}/{len(test)}  ->  {terms_b}")
    print(f"  {naam:10s} in (f,m) graad 4: trainresidu {res_m}, hold-out fouten {fout_m}/{len(test)}  (geen polynoom)")
print("\nKlasse C: niet polynomiaal (binomiaal/Catalan) -> buiten beide klassen")
for naam, Q in [("C(2f,p)", binom_k), ("C(2f,p)/(2f)", catalan)]:
    res_b, fout_b, _ = fit_en_test(naam, Q, fb, train, test, 4)
    print(f"  {naam:12s} in (f,b) graad 4: trainresidu {res_b}, hold-out fouten {fout_b}/{len(test)}")
print("\nControle op de 7 rijen voor Σ|i−j| via de (f,b)-formule:")
res_b, fout_b, terms_b = fit_en_test("Σ|i−j|", S_abs, fb, train, test, 3)
for n, f in RIJEN:
    m = math.isqrt(n); p, q = ontbind_semipriem(m)
    print(f"  n={n}: Σ|i−j| = {S_abs(p,q)}  (f={f}, b={(q-p)//2})")
print(f"tijd {time.time()-t0:.2f}s")
