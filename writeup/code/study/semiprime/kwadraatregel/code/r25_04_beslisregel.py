"""Ronde 25, idee 4: beslisregel voor een onbekende N van 30-38 cijfers. Steekproef van 50 oneven semipriemen per cijferlengte uit de echte verdeling
van de kleinste priem (half-discreet: gewicht (1/ln p)(li(M_hi/p) - li(max(M_lo/p, p))) per p, exact voor p < 2000, log-bakken erboven),
echte tijden per trap met code/r25_04_strat (128-bit C: p-1, rho met budget, ECM-ladder); SIQS-terugval = gemeten kerntijd 22.6 (0,023/0,043/0,093 s),
'altijd rho' met budget 3e6 iteraties en daarboven geextrapoleerd (1,14 sqrt p * gemeten ns/iteratie). Vergelijk volgordes en kies budgetten."""
import sys, os, math, time, random, subprocess
sys.path.insert(0, 'code')
from r14_common import miller_rabin, priemen
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
rng = random.Random(25)
def li(x):
    if x < 3: return 0.0
    L = math.log(x); return x/L*(1 + 1/L + 2/L**2)
def nextprime(n):
    n |= 1
    while not miller_rabin(n, 12): n += 2
    return n
def sample_p(d, k):
    Mlo, Mhi = 10**(d-1), 10**d
    # exact deel p < 2000
    ps = [p for p in priemen(2000) if p > 2]
    wts = [(li(Mhi/p) - li(max(Mlo/p, p))) for p in ps]; wts = [max(w, 0) for w in wts]
    # continu deel: u = ln p van ln 2000 tot 0.5 ln Mhi
    u0, u1 = math.log(2000), 0.5*math.log(Mhi); nb = 3000; du = (u1 - u0)/nb
    ub = []; wb = []
    for i in range(nb):
        u = u0 + (i + 0.5)*du; p = math.exp(u)
        w = du*p/u*(li(Mhi/p) - li(max(Mlo/p, p)))
        if w > 0: ub.append(u); wb.append(w)
    tot = sum(wts) + sum(wb)
    out_ = []
    for _ in range(k):
        r = rng.random()*tot
        if r < sum(wts):
            p = rng.choices(ps, wts)[0]
        else:
            u = rng.choices(ub, wb)[0] + (rng.random() - 0.5)*du; p = nextprime(int(math.exp(u)))
        lo = max(Mlo//p + 1, p + 1); hi = Mhi//p
        if hi <= lo: continue
        q = nextprime(rng.randrange(lo, hi))
        if q*p >= Mhi or q <= p: continue
        out_.append((p*q, p, q))
    return out_, sum(wts)/tot
SIQS_T = {30: 0.023, 34: 0.043, 38: 0.093}
NS_IT = {30: 40e-9, 34: 45e-9, 38: 55e-9}   # rho ns/iteratie 128-bit (22.6)
def run_tool(Ns, stages):
    inp = '\n'.join(str(n) for n in Ns) + '\n'
    res = subprocess.run(['./code/r25_04_strat'] + stages, input=inp, capture_output=True, text=True).stdout
    outl = []
    for line in res.strip().split('\n'):
        parts = line.split(); found = parts[-1] == 'FOUND'; st = []
        for tok in parts[1:-1]:
            name, rest = tok.split('=', 1); f = rest.split(','); st.append((name, float(f[0]), f[1] == 'OK'))
        outl.append((found, st))
    return outl
pr("# Ronde 25 idee 4: beslisregel voor onbekende N van 30, 34, 38 cijfers; 50 semipriemen per lengte uit de echte verdeling van de kleinste priem p;")
pr("# trappen in C (128-bit Montgomery): pm1:B1 (p-1 stage 1), rho:budget (Brent), ecm:B1:krommen (stage 1+2, B2 = 50 B1); SIQS-terugval = gemeten kerntijd 22.6; 1 kern naast de nice-10 RSA-100-run.")
LADDER = ['ecm:300:3', 'ecm:1000:6', 'ecm:3000:12', 'ecm:10000:25']
STRATS = {
 'alleen rho (3e6 it, rest geextrapoleerd)': ['rho:3000000'],
 'altijd SIQS': [],
 'p-1 -> SIQS': ['pm1:700'],
 'p-1 -> rho 2e4 -> SIQS': ['pm1:700', 'rho:20000'],
 'p-1 -> rho 2e5 -> SIQS': ['pm1:700', 'rho:200000'],
 'p-1 -> rho 2e4 -> ECM-ladder -> SIQS': ['pm1:700', 'rho:20000'] + LADDER,
 'p-1 -> rho 2e5 -> ECM-ladder -> SIQS': ['pm1:700', 'rho:200000'] + LADDER,
 'p-1 -> ECM-ladder -> SIQS': ['pm1:700'] + LADDER,
 'p-1 -> ECM kort (300x3,1000x6,3000x6) -> SIQS': ['pm1:700', 'ecm:300:3', 'ecm:1000:6', 'ecm:3000:6'],
 'p-1 -> ECM middel (t/m 3000x12) -> SIQS': ['pm1:700'] + LADDER[:3],
 'rho 2e5 -> ECM-ladder -> SIQS': ['rho:200000'] + LADDER,
}
samen = {}
for d in (30, 34, 38):
    S, frac_small = sample_p(d, 50)
    ps = sorted(p for n, p, q in S)
    pr(f"\n=== {d} cijfers: {len(S)} getallen; kleinste priem p: mediaan {ps[len(ps)//2]:.3g}, kwartielen {ps[len(ps)//4]:.3g} / {ps[3*len(ps)//4]:.3g}, max {ps[-1]:.3g}; aandeel p < 2000 in de verdeling {100*frac_small:.0f} %, in de steekproef {100*sum(1 for p in ps if p < 2000)/len(ps):.0f} %; p > 10^12: {sum(1 for p in ps if p > 1e12)}")
    Ns = [n for n, p, q in S]
    pr(f"{'strategie':<42}{'E[t] ms':>9}{'mediaan ms':>11}{'max ms':>9}  {'opgelost door':<60}")
    for naam, stages in STRATS.items():
        if time.time() - t0 > 55: pr(f"  {naam} overgeslagen (tijdbudget)"); continue
        if stages: R = run_tool(Ns, stages)
        else: R = [(False, [])]*len(Ns)
        times = []; wie = {}
        for (n, p, q), (found, st) in zip(S, R):
            t = sum(x[1] for x in st)
            if found:
                w = [x[0].split(':')[0] + (':' + x[0].split(':')[1] if x[0].startswith('ecm') else '') for x in st if x[2]][0]
            elif naam.startswith('alleen rho'):
                t = 1.14*math.sqrt(p)*NS_IT[d]; w = 'rho (geextrapoleerd)'
            else:
                t += SIQS_T[d]; w = 'SIQS'
            wie[w] = wie.get(w, 0) + 1; times.append(t)
        times_s = sorted(times)
        samen[(d, naam)] = (sum(times)/len(times), wie)
        pr(f"{naam:<42}{1e3*sum(times)/len(times):>9.3f}{1e3*times_s[len(times)//2]:>11.4f}{1e3*times_s[-1]:>9.1f}  " + ', '.join(f"{k} {v}" for k, v in sorted(wie.items(), key=lambda kv: -kv[1])))
    best = min((k for k in samen if k[0] == d), key=lambda k: samen[k][0])
    pr(f"  -> beste: {best[1]} met E[t] = {1e3*samen[best][0]:.3f} ms tegen 'altijd SIQS' {1e3*SIQS_T[d]:.0f} ms (winst {SIQS_T[d]/samen[best][0]:.0f}x) en 'alleen rho' {1e3*samen[(d,'alleen rho (3e6 it, rest geextrapoleerd)')][0]:.1f} ms")
pr("\nLezing: voor een willekeurige semipriem van 30-38 cijfers heeft de kleinste priem mediaan ~10^3-10^4 (verdeling 18.10/19.7), dus p-1 (B1 = 700, ~5 us) plus een korte rho")
pr("lost het overgrote deel in microseconden op; de ECM-ladder vangt p ~ 10^9..10^14 in milliseconden en alleen de gebalanceerde rest (p > ~10^14, enkele procenten) gaat naar SIQS.")
pr("De ECM-ladder moet stoppen waar een trap duurder wordt dan de SIQS-terugval (bij 30-34 cijfers al bij B1 = 3000-10000), anders betaalt de gebalanceerde rest dubbel.")
pr("'Altijd SIQS' is daardoor 10-100x duurder in verwachting, 'alleen rho' wordt door de gebalanceerde staart (sqrt p iteraties) gedomineerd. Bekende ladder (Pollard, Brent, Lenstra, Pomerance);")
pr("nieuw is de verwachtingswaarde over de echte p-verdeling met gemeten trappen en de budgetkeuze. Kanttekening: 50 getallen per lengte (staart grof), SIQS-tijd uit 22.6 i.p.v. per getal gemeten, ECM-krommenaantallen vast.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r25_04.txt', 'w').write('\n'.join(out) + '\n')
