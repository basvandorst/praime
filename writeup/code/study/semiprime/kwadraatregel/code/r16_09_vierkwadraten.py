"""Ronde 16, idee 9: f telt roosterpunten op de 3-sfeer: r4(m) = 8 sigma(m) voor oneven m."""
import sys, math, time
sys.path.insert(0, '.')
from r14_common import controle, rijen_pqfb
t0 = time.time(); out = []
def P(*a): s=' '.join(str(x) for x in a); print(s); out.append(s)
data = rijen_pqfb() + controle(50)
M = max(p*q for _,p,q,_,_ in data)
# r2-tabel tot M via directe lus, dan r4 = r2 * r2 (convolutie)
r2 = [0]*(M+1)
for x in range(-math.isqrt(M), math.isqrt(M)+1):
    xx = x*x
    for y in range(-math.isqrt(M-xx), math.isqrt(M-xx)+1):
        r2[xx+y*y] += 1
def r4(m): return sum(r2[k]*r2[m-k] for k in range(m+1))
def brute_r4(m):
    c = 0; R = math.isqrt(m)
    for x in range(-R, R+1):
        for y in range(-R, R+1):
            s = x*x+y*y
            if s > m: continue
            for z in range(-R, R+1):
                t = m - s - z*z
                if t < 0: continue
                w = math.isqrt(t)
                if w*w == t: c += 1 if w == 0 else 2
    return c
ok = 0; ok3 = 0; t_tel = 0; t_pd = 0
P("rij: m  r4(m)  sigma=r4/8  f=(sigma-m-1)/2  controle  |  sigma3  f uit kubiek")
for i,(n,p,q,f,b) in enumerate(data):
    m = p*q
    ta = time.perf_counter(); R4 = r4(m); t_tel += time.perf_counter()-ta
    ta = time.perf_counter()
    for d in range(3, math.isqrt(m)+1):
        if m % d == 0: break
    t_pd += time.perf_counter()-ta
    sig = R4 // 8; f_hat = (sig - m - 1) // 2
    assert R4 % 8 == 0 and (sig-m-1) % 2 == 0
    ok += (f_hat == f)
    # sigma3 via r8 = 16 sigma3 (oneven m): hier sigma3 direct; kubiek 8f^3 - 6mf - (sigma3-1-m^3) = 0
    s3 = (1+p**3)*(1+q**3); c = s3 - 1 - m**3
    lo, hi = math.isqrt(m), m
    while lo < hi:
        mid = (lo+hi)//2
        if 8*mid**3 - 6*m*mid < c: lo = mid+1
        else: hi = mid
    ok3 += (lo == f and 8*lo**3-6*m*lo == c)
    if i < 7:
        P(f"{m:5d} {R4:7d} {sig:6d} {f_hat:4d} {'ok' if f_hat==f else 'FOUT'}  | {s3:9d} {lo:4d}  brute r4 = {brute_r4(m)}  Hurwitz-rechtsdelers 24*sigma = {24*sig}")
P(f"\nf = (r4(√n)/8 − √n − 1)/2 klopt {ok}/{len(data)}; f uit σ3 (kubiek 8f³ − 6mf = σ3 − 1 − m³, uniek want stijgend voor f ≥ √m) klopt {ok3}/{len(data)}")
P(f"Kosten: r4 via r2-convolutie O(m) per m na O(M)-tabel; totale teltijd {t_tel*1e3:.1f} ms vs proefdeling {t_pd*1e3:.2f} ms over {len(data)} getallen.")
P("Directe telling x²+y²+z²+w² = m is O(m^1.5); proefdeling O(√m): de 3-sfeer-telling is een herformulering van σ, geen snellere methode.")
P("Meetkundige lezing: het aantal roosterpunten op de 3-sfeer met straal n^¼ is 8(√n + 2f + 1); de puzzel = (roosterpunten − 8√n − 8)/16.")
P("Interpretatie quaternionen: m heeft in de Hurwitz-orde 24·σ(m) rechtse delers (tot eenheden σ(m) = √n + 2f + 1), dus f telt quaternionontbindingen van √n.")
# check eigenschap r4(m) ≡ 8 (mod 16)?  m oneven => sigma(m) oneven? pq oneven: sigma = (1+p)(1+q) even. toon r4 mod 16 patroon
P("r4(m) mod 32 voor de 7 rijen:", [r4(p*q) % 32 for _,p,q,_,_ in data[:7]], "(= 8σ, σ=(1+p)(1+q) ≡ 0 mod 4)")
P(f"\nlooptijd {time.time()-t0:.3f} s")
open('../results/r16_09.txt','w').write('\n'.join(out)+'\n')
