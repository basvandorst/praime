"""Ronde 28, idee 4: eindtabel kosten per cijferlengte voor RSA-formaat (p ~ q) op deze machine (2 kernen, 3 GB), alle bronnen met rondenummer.
rho: C-ijking 1,8 sqrt(p) iteraties x 10,5 ns (19.5/20.7; boven 2^63 56 ns, 22.6). ECM: C 128-bit gemeten tot p = 10^15 (20.4), geextrapoleerd met
exp(sqrt(2 ln p ln ln p)) en bignum-kost; Python-ECM 20x C (26.4). SIQS v1 gemeten (siqs_schaal.txt), v2 gemeten 54-72 (26.2, 27.3) / geprojecteerd,
v3 = v2 x 1,055 zeef (28.2) + C-algebra (28.3), met F x 2 (28.3: zeef x0,69). Literatuur (rsa100_literatuur.txt, 20.7). Geen nieuwe meting, een synthese."""
import math, time
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
def fmt(t):
    if t != t: return "—"
    if t < 1e-3: return f"{t*1e6:.0f} µs"
    if t < 1: return f"{t*1e3:.1f} ms"
    if t < 120: return f"{t:.2f} s"
    if t < 7200: return f"{t/60:.1f} min"
    if t < 86400*3: return f"{t/3600:.1f} u"
    if t < 86400*400: return f"{t/86400:.0f} d"
    y = t/86400/365.25
    return f"{y:.0f} jaar" if y < 1e4 else f"10^{math.log10(y):.1f} jaar"
L = math.log
def Lc(d, c): N = 10**d; return math.exp(c*math.sqrt(L(N)*L(L(N))))
# rho, C: 1,8 sqrt(p), p = 10^(d/2); 10,5 ns tot p*q < 2^63 (d <= 18), daarboven 56 ns (u128 Montgomery, 22.6), boven 38 cijfers bignum ~ 4x meer per bit (schatting)
def rho(d):
    p = 10**(d/2); it = 1.8*math.sqrt(p)
    ns = 10.5 if d <= 18 else (56 if d <= 38 else 56*(d/38)**1.6)
    return it*ns*1e-9
# ECM C: geijkt 21 ms bij p = 10^15 (20.4), schaal exp(sqrt(2 ln p ln ln p)) x (bits/50)^1.6 voor de vermenigvuldigkost boven 128 bit
def ecm_c(d):
    p = 10**(d/2); f = lambda x: math.exp(math.sqrt(2*L(x)*L(L(x))))
    cost = 1.0 if d <= 38 else (d/38)**1.6
    return 0.021*f(p)/f(1e15)*cost
def ecm_py(d): return 20*ecm_c(d)
v1 = {30:0.11,36:0.04,42:0.09,48:0.42,54:1.35,60:4.85,66:16.74,72:73.7,78:337.7,84:1443.5}
v1_zeef = {54:0.89,60:3.19,66:11.64,72:55.7,78:285.0,84:1310.2}; v1_alg = {54:0.43,60:1.55,66:5.04,72:17.8,78:52.6,84:132.9}
v2 = {54:1.1,60:3.6,66:10.7,72:44.8}          # gemeten (26.2 kern 54-66; 27.3: 72)
v2_zeef = {54:0.94,60:2.85,66:8.30,72:36.1}
f72 = 55.7/36.1                                 # zeeffactor v2 op 72 cijfers (27.3), gebruikt voor projectie 78-100
# v3: zeef v2/1,055 (28.2), algebra C dicht: 60: 0,02 s, schaal n^3 vanaf 20k = 11 s (28.3) na reductie x0,63
def alg_c(F): n = 0.63*F; return 0.21*(F/3000)**1.3 + 11.0*(n/20000)**3    # Python-reductie ~F^1,3 + C dicht
Fd = {54:1900,60:3000,66:4600,72:6800,78:9500,84:13000,90:19000,100:30000}
pr("# Ronde 28 idee 4: eindtabel kosten per cijferlengte, RSA-formaat (q/p ~ 1-1,1), deze machine (2 kernen, 3 GB). Alle tijden wandklok; bron per kolom in de kop.")
pr("# rho: 1,8 sqrt(p) it. x 10,5 ns (64 bit) / 56 ns (128 bit, 22.6) / bignum-schatting [19.5, 20.7]. ECM C: geijkt 21 ms bij p = 10^15 [20.4], exp(sqrt(2 ln p ln ln p)) [extrapolatie]; ECM Python = 20x [26.4].")
pr("# SIQS v1: gemeten [siqs_schaal.txt]; v2: gemeten 54-72 [26.2, 27.3], 78-100 geprojecteerd met de 72-zeeffactor 1,54; v3: v2-zeef / 1,055 [28.2] + C-algebra (Python-reductie + M4RI, 28.3); v3 F x 2: zeef x 0,69 [21.4/27.4], algebra 28.3.")
pr("# Literatuur RSA-100 [rsa100_literatuur.txt, 20.7]: YAFU 122-158 s (1 EPYC 9655), CADO-NFS 286 s (thuis-pc), 2350 s (2-core VM 2017), msieve 4 u (Athlon 64, 2009), MasPar 1991 ~3 d.")
pr(f"\n{'cijfers':>7} | {'rho C':>12} | {'ECM C':>12} | {'ECM Py':>12} | {'SIQS v1':>10} | {'SIQS v2':>10} | {'v3 (28.2+3)':>12} | {'v3 F x 2':>10} | {'beste':>10} | status")
rows = []
for d in (20,24,28,30,36,42,48,54,60,66,72,78,84,90,100):
    tr = rho(d); te = ecm_c(d); tp = ecm_py(d)
    t1 = v1.get(d, float('nan'))
    if d in v2: t2 = v2[d]; z2 = v2_zeef[d]
    elif d in v1_zeef: z2 = v1_zeef[d]/f72; t2 = z2 + alg_c(Fd[d])*0 + (v1_alg[d]/2.1)  # v2-algebra = struct Python ~ dicht/2,1 (22.3)
    elif d == 100: z2 = 11.5*3600/1.54; t2 = z2 + 3.8*60
    elif d == 90: z2 = (2.03e-11*Lc(90,0.998))*0.9/1.54; t2 = z2 + 2.0*60   # 20.7-fit x0,9 zeefaandeel
    else: t2 = float('nan'); z2 = float('nan')
    if z2 == z2 and d >= 54:
        t3 = z2/1.055 + alg_c(Fd[d]); t3b = z2/1.055*0.69 + alg_c(2*Fd[d])
    else: t3 = t3b = float('nan')
    cands = {'rho': tr, 'ECM C': te}
    for k, v in (('SIQS v1', t1), ('SIQS v2', t2), ('v3', t3), ('v3 Fx2', t3b)):
        if v == v: cands[k] = v
    best = min(cands, key=cands.get)
    status = 'gemeten' if (d in v1 and d <= 72) else ('RSA-100: lopende run' if d == 100 else ('geprojecteerd' if d >= 78 else 'extrapolatie'))
    pr(f"{d:>7} | {fmt(tr):>12} | {fmt(te):>12} | {fmt(tp):>12} | {fmt(t1):>10} | {fmt(t2):>10} | {fmt(t3):>12} | {fmt(t3b):>10} | {best:>10} | {status}")
    rows.append((d, tr, te, t1, t2, t3, t3b))
pr("\nVerhoudingen (RSA-formaat): rho/SIQS-v1 kruising ~29 cijfers [19.5]; ECM is voor gebalanceerde p nooit de beste boven 34 cijfers [22.6] en ECM Python nergens [26.4];")
pr("v2/v1 = 1,15 (54), 1,32 (60), 1,56 (66), 1,64 (72) [26.2, 27.3]; v3/v2 = 1,055 zeef [28.2] + algebra van minuten naar seconden [28.3]; v3 F x 2 wint pas door C-algebra (Python struct ~F^2,3 [27.4]).")
r100 = [r for r in rows if r[0] == 100][0]
pr(f"\nRSA-100 (100 cijfers): v1 (lopende run, siqs.py) voorspeld 11,5 u zeef + 13-27 min Gauss [20.6/21.4]; v2 ~ {fmt(r100[4])}; v3 ~ {fmt(r100[5])}; v3 met F x 2 ~ {fmt(r100[6])} [alle geprojecteerd].")
for naam, lit in (("YAFU SIQS, 1x EPYC 9655 (2026)", 122), ("CADO-NFS, thuis-pc", 286), ("CADO-NFS, 2-core VM 2017", 2350), ("msieve QS, Athlon 64 (2009)", 4*3600), ("MasPar 1991", 3*86400)):
    pr(f"  implementatiekloof t.o.v. {naam:<34}: v1 {11.5*3600/lit:>7.1f}x   v2 {r100[4]/lit:>7.1f}x   v3 {r100[5]/lit:>7.1f}x   v3 Fx2 {r100[6]/lit:>7.1f}x   (in cijfers bij L[1/2,1]: {math.log(11.5*3600/lit)/math.log(Lc(101,1)/Lc(100,1)):.0f} / {math.log(r100[6]/lit)/math.log(Lc(101,1)/Lc(100,1)):.0f} cijfers)")
pr("\nPer-kern-vergelijking (zuiverste maat, 20.7): 2-core VM 2350 s tegen onze 2 kernen: v1 x18, v3 met F x 2 x" + f"{r100[6]/2350:.0f}" + " — de resterende kloof is DLP met bucket-/resieving in C, polynoomwissels in C en een echte C-zeef met kleine-priem-trucs.")
pr("Eerlijk: alleen de v1/v2-kolommen tot 72 cijfers en de 60/66-cijfer-metingen van 28.2/28.3 zijn gemeten; 78-100 cijfers v2/v3 zijn projecties met de 72-zeeffactor; ECM boven 38 cijfers en rho boven 24 cijfers zijn extrapolaties; de literatuurgetallen zijn [NV] uit fora/GitHub/arXiv.")
pr(f"\ntijd {time.time()-t0:.2f} s")
open('results/r28_04.txt', 'w').write('\n'.join(out) + '\n')
