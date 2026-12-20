"""Idee 2: equivalentieklassen van rekenkundige functies op semipriemen m = pq: triviaal / partieel / puzzel-volledig."""
import math, sys, random, time
sys.path.insert(0, '.')
from r14_common import rijen_pqfb, controle, miller_rabin
random.seed(4); t0 = time.time()
data = [(p*q, p, q, f, b) for n, p, q, f, b in rijen_pqfb() + controle(50)]
print(f"{len(data)} getallen m = pq (7 rijen + 91 controle)")
# triviaal
triv = {"τ(m)": lambda p,q: 4, "ω": lambda p,q: 2, "Ω": lambda p,q: 2, "μ(m)": lambda p,q: 1, "Liouville": lambda p,q: 1,
        "rad(m)/m": lambda p,q: 1, "#x²≡1 mod m": lambda p,q: sum(1 for x in range(p*q) if x*x % (p*q) == 1)}
print("Klasse 0 (triviaal: constant op alle semipriemen):", {k: sorted(set(g(p,q) for m,p,q,f,b in data)) for k, g in triv.items()})
# partieel: stellingen
t1 = all((f % 2 == 0) == (m % 4 == 3) for m,p,q,f,b in data)
t2 = all((m % 4 != 3) or ((f % 4 == 0) == (m % 8 == 7)) for m,p,q,f,b in data)
t3 = all((m % 3 != 2) or (f % 3 == 0) for m,p,q,f,b in data)
t4 = all((m % 4 != 1) or (f % 2 == 1) for m,p,q,f,b in data)
jac = lambda a, m: pow(a, (m-1)//2, m)  # alleen voor priem... gebruik expliciete formules
print(f"Klasse 1 (partieel): f even ⇔ m≡3 (mod 4) [= (−1|m) = −1]: {t1}; als m≡3 mod 4: 4|f ⇔ m≡7 (mod 8) [= (2|m)=+1]: {t2}; m≡2 (mod 3) ⇒ 3|f: {t3}; m≡1 mod 4 ⇒ f oneven: {t4}")
print("  bewijs: p+q ≡ 0 mod 4 ⇔ q ≡ −p ⇔ pq ≡ −1 mod 4; mod 8: pq≡7 ⇒ {1,7},{3,5} ⇒ p+q≡0; pq≡3 ⇒ {1,3},{5,7} ⇒ p+q≡4; pq≡2 mod 3 ⇒ p≡−q ⇒ 3|p+q.")
# puzzel-volledig: reducties X -> f
def f_from_sigma(m, s): return (s - m - 1)//2
def f_from_phi(m, ph): return (m + 1 - ph)//2
def f_from_J2(m, j): return math.isqrt((m*m + 2*m + 1 - j)//4)
def f_from_sigma2(m, s2): return math.isqrt((s2 - m*m - 1 + 2*m)//4)
def f_from_ggdsom(m, g): return (4*m + 1 - g)//4
def f_from_kwadraten(m, k): return (4*k - m - 1)//2
def f_from_kempner(m, S): return (S + m//S)//2
def f_from_D(m, D): return D//2
def f_from_lambda(m, lam):
    """Carmichael λ: a^λ ≡ 1 voor alle a; wortel-van-1-reductie (gerandomiseerd) geeft een factor."""
    e = lam
    while e % 2 == 0: e //= 2
    for _ in range(200):
        a = random.randrange(2, m-1)
        if math.gcd(a, m) > 1: g = math.gcd(a, m); return (g + m//g)//2
        x = pow(a, e, m)
        while x != 1 and x != m-1:
            y = x*x % m
            if y == 1: g = math.gcd(x-1, m); return (g + m//g)//2
            x = y
    return None
ok = {k: 0 for k in ["σ","φ","λ","J₂","σ₂","Σggd","#kwadraten","Kempner S","Leibniz D","F"]}
for m,p,q,f,b in data:
    ok["σ"] += f_from_sigma(m, (1+p)*(1+q)) == f
    ok["φ"] += f_from_phi(m, (p-1)*(q-1)) == f
    ok["λ"] += f_from_lambda(m, (p-1)*(q-1)//math.gcd(p-1, q-1)) == f
    ok["J₂"] += f_from_J2(m, (p*p-1)*(q*q-1)) == f
    ok["σ₂"] += f_from_sigma2(m, 1+p*p+q*q+m*m) == f
    ok["Σggd"] += f_from_ggdsom(m, (2*p-1)*(2*q-1)) == f
    ok["#kwadraten"] += f_from_kwadraten(m, (p+1)*(q+1)//4) == f
    ok["Kempner S"] += f_from_kempner(m, q) == f
    ok["Leibniz D"] += f_from_D(m, p+q) == f
    ok["F"] += f == f
print(f"Klasse 2 (puzzel-volledig: X ⇒ f in O(1), en f ⇒ X via p,q = f ∓ √(f²−m)): {ok} van {len(data)}")
print("  λ-reductie is gerandomiseerd (wortel van 1 mod m), de rest is één formule. Gevolg: al deze functies zijn op semipriemen onderling even moeilijk als ontbinden;")
print("  klasse 0 draagt 0 bit, klasse 1 draagt precies de bits die restklassen van m al prijsgeven (f mod 2, soms f mod 4, soms 3|f).")
print(f"tijd {time.time()-t0:.1f}s")
