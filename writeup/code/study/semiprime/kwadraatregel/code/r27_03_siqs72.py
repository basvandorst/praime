"""Ronde 27, idee 3: een 72-cijferige run met de geintegreerde siqs_v2 (skip p<256, drempel -2,5 logsom, resieve >= 4096, C-scan modus B, gestructureerde Gauss);
zelfde N als results/siqs_schaal.txt (zaad 7+72). Controle p*q = N; herziene L-fit over 54-72 cijfers (v2-totalen) en RSA-100-schatting."""
import sys, os, time, math, random
sys.path.insert(0, 'code'); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
import multiprocessing as mp; mp.set_start_method("fork", force=True)
import siqs as S0, siqs_v2 as V
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
OUD = {48: (0.21, 0.12), 54: (0.89, 0.43), 60: (3.19, 1.55), 66: (11.64, 5.04), 72: (55.7, 17.8), 78: (285.0, 52.6), 84: (1310.2, 132.9)}
V2 = {54: (0.80, 0.25), 60: (2.85, 0.86), 66: (8.30, 2.68)}   # r26_02: zeef, struct-algebra (zelfde N en zaad)
def Lf(d): n = d*math.log(10); return math.sqrt(n*math.log(n))
def fit(pts):
    xs = [Lf(d) for d, t in pts]; ys = [math.log(t) for d, t in pts]; n = len(xs); mx = sum(xs)/n; my = sum(ys)/n
    c = sum((x-mx)*(y-my) for x, y in zip(xs, ys))/sum((x-mx)**2 for x in xs); return math.exp(my - c*mx), c
if __name__ == '__main__':
    t0 = time.time()
    pr("# Ronde 27 idee 3: 72 cijfers met siqs_v2 (skip 256 / frac 2,5 / rs 4096 / scan cB / solver struct), 2 processen naast de nice-10 RSA-100-run")
    V.V2CFG.update(dict(skip_p=256, skip_frac=2.5, rs_p=4096))
    N, p, q = S0.random_semiprime(72, random.Random(7 + 72))
    pr(f"N = {N} ({len(str(N))} cijfers); siqs.py (siqs_schaal.txt): zeef 55,7 s + lin.alg. 17,8 s = 73,5 s")
    g, iv = V.siqs(N, verbose=False, seed=7 + 72, solver='struct', scan='cB')
    ok = g in (p, q) and N % g == 0
    pr(f"factor {g} -> {'ok: p*q = N' if ok else 'FOUT'}; zeef {iv['t_sieve']:.1f} s, lin.alg. (struct) {iv['t_la']:.1f} s, kern totaal {iv['t_sieve']+iv['t_la']:.1f} s (wandklok incl. processtart/join {iv['t_total']:.1f} s)")
    pr(f"relaties {iv['rels']} (vol {iv['fulls']}, gecombineerd {iv['combined']}, partieel {iv['partials']}) uit {iv['polys']} polynomen; {iv['rels']/iv['t_sieve']:.0f} rel/s, {1e3*iv['t_sieve']/iv['polys']:.3f} ms/polynoom; F = {iv['F']}, M = {iv['M']}, s = {iv['s']}, k = {iv['k']}")
    f_z = 55.7/iv['t_sieve']; f_t = 73.5/(iv['t_sieve']+iv['t_la'])
    pr(f"factor t.o.v. siqs.py: zeef x{f_z:.2f}, totaal x{f_t:.2f} (26.2 voorspelde x1,40 zeef / x1,53 totaal op basis van de 66-factor)")
    V2[72] = (iv['t_sieve'], iv['t_la'])
    pr("\nL-fit t = C * L_N[1/2, c] (kerntijd zeef + algebra):")
    for naam, D in (("siqs.py 48-84", [(d, sum(OUD[d])) for d in (48,54,60,66,72,78,84)]), ("siqs.py 54-72", [(d, sum(OUD[d])) for d in (54,60,66,72)]),
                    ("v2 54-72", [(d, sum(V2[d])) for d in (54,60,66,72)]), ("v2 60-72", [(d, sum(V2[d])) for d in (60,66,72)])):
        C, c = fit(D); t100 = C*math.exp(c*Lf(100)); t84 = C*math.exp(c*Lf(84))
        pr(f"  {naam:<14}: C = {C:.3e} s, c = {c:.3f}; voorspeld 84 cijfers {t84:8.0f} s, 100 cijfers {t100/3600:6.1f} u")
    pr("  (kleine-x-fit: c ligt bij 60-72 cijfers onder 1 omdat vaste kosten en processtart meewegen; de 84-84-ijking van siqs.py gaf c = 1,04)")
    r = (iv['t_sieve']+iv['t_la'])/73.5
    pr(f"\nRSA-100-schatting via gemeten verhouding op 72 cijfers: 11,5 u zeef (fit 20.6) x {iv['t_sieve']/55.7:.2f} = {11.5*iv['t_sieve']/55.7:.1f} u zeef + 2,6-3,8 min algebra; via 26.2 (66-factor) 8,2 u; direct uit de v2-fit zie boven.")
    pr(f"Kanttekening: een getal, 2 processen die de CPU delen met de nice-10 RSA-100-run; timing +-20 %.")
    pr(f"\ntijd {time.time()-t0:.1f} s")
    open('results/r27_03.txt', 'w').write('\n'.join(out) + '\n')
