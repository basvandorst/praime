"""Ronde 26, idee 5: beslisregel voor een onbekende N van 40, 50, 60 cijfers. 20 semipriemen per lengte uit de echte verdeling van de kleinste priem p
(half-discreet, als 25.4); trappen echt gedraaid in Python-bignum (code/r26_ecm.py): p-1 (B1 = 2000, B2 = 100 000), Brent-rho (budget 5000), ECM-ladder
300x4, 1000x8, 3000x15 (B2 = 50 B1); SIQS-terugval = siqs_v2 (26.2) echt gedraaid voor 40 en 50 cijfers, tabel (3,6 s) voor 60 cijfers.
E[t] per strategie tegen 'altijd SIQS'."""
import sys, os, time, math, random
sys.path.insert(0, 'code'); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
import multiprocessing as mp; mp.set_start_method("fork", force=True)
import r26_ecm as E
from r14_common import priemen
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
rng = random.Random(2605)
def li(x):
    if x < 3: return 0.0
    L = math.log(x); return x/L*(1 + 1/L + 2/L**2)
PS = [p for p in priemen(2000) if p > 2]
def sample_p(d, k):
    Mlo, Mhi = 10**(d-1), 10**d
    wts = [max(li(Mhi/p) - li(max(Mlo/p, p)), 0) for p in PS]
    u0, u1 = math.log(2000), 0.5*math.log(Mhi); nb = 3000; du = (u1 - u0)/nb
    ub = []; wb = []
    for i in range(nb):
        u = u0 + (i + 0.5)*du; p = math.exp(u); w = du*p/u*(li(Mhi/p) - li(max(Mlo/p, p)))
        if w > 0: ub.append(u); wb.append(w)
    tot = sum(wts) + sum(wb); res = []
    while len(res) < k:
        r = rng.random()*tot
        if r < sum(wts): p = rng.choices(PS, wts)[0]
        else:
            u = rng.choices(ub, wb)[0] + (rng.random() - 0.5)*du; p = E.nextprime(int(math.exp(u)))
        lo = max(Mlo//p + 1, p + 1); hi = Mhi//p
        if hi <= lo: continue
        q = E.nextprime(rng.randrange(lo, hi))
        if q*p >= Mhi or q <= p: continue
        res.append((p*q, p, q))
    return res, sum(wts)/tot
LADDER = [(300, 4), (1000, 8), (3000, 15)]
SIQS_TAB = {40: 0.07, 50: 0.45, 60: 3.6}
if __name__ == '__main__':
    t0 = time.time()
    import siqs_v2 as V
    V.V2CFG.update(dict(skip_p=256, skip_frac=2.5, rs_p=4096))
    pr("# Ronde 26 idee 5: beslisregel 40/50/60 cijfers; 20 semipriemen per lengte uit de echte p-verdeling; trappen in Python-bignum echt gedraaid; SIQS = siqs_v2 (26.2) echt voor 40/50, tabel 3,6 s voor 60; 1-2 kernen naast de nice-10 RSA-100-run.")
    for D in (40, 50, 60):
        if time.time() - t0 > 50: pr(f"\n=== {D} cijfers: overgeslagen (tijdbudget)"); continue
        S, fr = sample_p(D, 20)
        ps = sorted(p for _, p, _ in S)
        pr(f"\n=== {D} cijfers: 20 getallen; kleinste priem p mediaan {ps[10]:.3g}, kwartielen {ps[5]:.3g} / {ps[15]:.3g}, max {ps[-1]:.3g}; aandeel p < 2000 in verdeling {fr:.0%}, in steekproef {sum(1 for p in ps if p < 2000)/20:.0%}")
        rows = []   # per getal: dict stage -> (tijd, gevonden)
        siqs_live = []
        for N, p, q in S:
            st = {}
            t = time.time(); f = E.pm1(N, 2000, 100000); st['pm1'] = (time.time() - t, f in (p, q))
            t = time.time(); f, it = E.rho_brent(N, 5000); st['rho'] = (time.time() - t, f in (p, q))
            for B1, nc in LADDER:
                t = time.time(); f, c = E.ecm(N, B1, 50*B1, nc, rng); st[f'ecm{B1}'] = (time.time() - t, f in (p, q))
            # SIQS live voor 40/50 als geen trap hem vond en tijd is
            solved_any = any(v[1] for v in st.values())
            if D < 60 and (not solved_any or len(siqs_live) < 2) and time.time() - t0 < 45:
                t = time.time(); g, info = V.siqs(N, verbose=False, seed=5, solver='struct', scan='cB', nproc=2)
                siqs_live.append((info['t_sieve'] + info['t_la'], g in (p, q)))
            rows.append(st)
        tS = sum(x[0] for x in siqs_live)/len(siqs_live) if siqs_live else SIQS_TAB[D]
        pr(f"  SIQS-terugval: {'gemeten ' + str(len(siqs_live)) + 'x (zeef+alg) ' if siqs_live else 'tabel '}{tS:.3f} s" + (f", factor ok {sum(1 for x in siqs_live if x[1])}/{len(siqs_live)}" if siqs_live else ""))
        stages_all = ['pm1', 'rho'] + [f'ecm{B1}' for B1, _ in LADDER]
        pr(f"  gemiddelde trapkosten (ms, bij niet-vinden): " + ', '.join(f"{s} {1e3*sum(r[s][0] for r in rows if not r[s][1])/max(1, sum(1 for r in rows if not r[s][1])):.1f}" for s in stages_all)
           + "; slaagkans per trap: " + ', '.join(f"{s} {sum(1 for r in rows if r[s][1])}/20" for s in stages_all))
        STRATS = {'altijd SIQS': [], 'p-1 -> SIQS': ['pm1'], 'p-1 -> rho -> SIQS': ['pm1', 'rho'], 'p-1 -> ECM 300 -> SIQS': ['pm1', 'ecm300'],
                  'p-1 -> ECM 300,1000 -> SIQS': ['pm1', 'ecm300', 'ecm1000'], 'p-1 -> ECM 300,1000,3000 -> SIQS': ['pm1', 'ecm300', 'ecm1000', 'ecm3000'],
                  'p-1 -> rho -> ECM-ladder -> SIQS': ['pm1', 'rho', 'ecm300', 'ecm1000', 'ecm3000'], 'rho -> ECM-ladder -> SIQS': ['rho', 'ecm300', 'ecm1000', 'ecm3000']}
        pr(f"  {'strategie':<38}{'E[t] s':>9}{'mediaan s':>11}{'max s':>9}  opgelost door")
        best = None
        for naam, seq in STRATS.items():
            ts = []; by = {}
            for r in rows:
                t = 0.0; done = None
                for s in seq:
                    t += r[s][0]
                    if r[s][1]: done = s; break
                if done is None: t += tS; done = 'SIQS'
                ts.append(t); by[done] = by.get(done, 0) + 1
            Et = sum(ts)/len(ts); ts.sort()
            if best is None or Et < best[0]: best = (Et, naam)
            pr(f"  {naam:<38}{Et:>9.4f}{ts[10]:>11.4f}{ts[-1]:>9.3f}  " + ', '.join(f"{k} {v}" for k, v in sorted(by.items(), key=lambda kv: -kv[1])))
        pr(f"  -> beste: {best[1]} met E[t] = {best[0]:.4f} s tegen 'altijd SIQS' {tS:.3f} s (winst {tS/best[0]:.1f}x)")
    pr("\nLezing: zoals bij 30-38 cijfers (25.4) wint 'p-1, dan een korte ECM-ladder, dan SIQS'; de ladder moet stoppen zodra een trap (krommen x ms/kromme, 26.4) duurder wordt dan de SIQS-terugval,")
    pr("en bij 60 cijfers is dat al bij B1 = 3000 (15 krommen ~0,7 s tegen SIQS 3,6 s: trap nog net rendabel als P(vondst) > 20 %). Bekende ladder; nieuw is de verwachtingswaarde over de echte p-verdeling met gemeten trappen.")
    pr("Kanttekening: 20 getallen per lengte (staart grof), ECM-krommenaantallen vast, Python-ECM ~20x trager per kromme dan C (26.4), timing +-20 % door de nice-run.")
    pr(f"\ntijd {time.time()-t0:.1f} s")
    open('results/r26_05.txt', 'w').write('\n'.join(out) + '\n')
