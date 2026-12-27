"""h233 item 1-2: measured brackets and the derived ratio, from existing h226 + h232 data only."""
import json, math, numpy as np

G = '/home/bas/praime/writeup/code/study/gap/'

def h232(k):
    d = json.load(open(G+'h232/d%d.json' % k))
    rows = d['rows']
    Sf = np.array([r['C1_frag'][0] for r in rows]); Qf = np.array([r['C1_frag'][1] for r in rows])
    Sb = np.array([r['C1_frag'][2] for r in rows]); Qb = np.array([r['C1_frag'][3] for r in rows])
    Q  = np.array([r['Q'] for r in rows]);          S  = np.array([r['S'] for r in rows])
    nf = np.array([r['nfrag'] for r in rows], float); lf = np.array([r['ellfrag'] for r in rows], float)
    assert np.allclose(Qf+Qb, Q), 'partition check'
    return dict(nY=len(rows), Sf=Sf, Qf=Qf, Sb=Sb, Qb=Qb, Q=Q, S=S, nf=nf, lf=lf)

def boot(x, y, f, n=400, seed=7):
    """bootstrap over Y of f(x,y) = e.g. sum(x)/sum(y)"""
    rng = np.random.default_rng(seed); m = len(x); out = []
    for _ in range(n):
        i = rng.integers(0, m, m); out.append(f(x[i], y[i]))
    return float(np.std(out))

rat = lambda a, b: float(np.sum(a)/np.sum(b))
print('%-6s %4s %8s %8s %9s %9s %8s %8s' % ('Y','nY','w_frag','se','T2_frag','T2_bulk','T2_all','2P'))
M = {}
for k in (10, 12, 13):
    d = h232(k)
    w  = rat(d['Qf'], d['Q']);  wse = boot(d['Qf'], d['Q'], rat)
    T2f = rat(d['Sf']**2, d['Qf']); T2b = rat(d['Sb']**2, d['Qb']); T2 = rat(d['S']**2, d['Q'])
    P  = rat(d['Sf']*d['Sb'], d['Q'])
    M[k] = dict(w=w, wse=wse, T2f=T2f, T2b=T2b, T2=T2, P=P,
                Qf=float(np.mean(d['Qf'])), Qb=float(np.mean(d['Qb'])),
                nf=float(np.mean(d['nf'])), lf=float(np.mean(d['lf'])), nY=d['nY'])
    print('1e%-4d %4d %8.4f %8.4f %9.4f %9.4f %8.4f %8.4f' % (k, d['nY'], w, wse, T2f, T2b, T2, 2*P))

# --- brackets, from the measured Q's and the measured populations (h226) ---
print()
print('%-6s %9s %9s %9s %9s %9s %9s' % ('Y','Bk_frag','kappa271','Bk_bulk','12/k_b','Qb/Qf','l_f'))
K271 = {8:1.626, 10:2.099, 12:2.582, 13:3.102}
pop = {}
for k in (7,8,9,10,11,12,13):
    pop[k] = json.load(open(G+'h226/f1e%d.json' % k))
for k in (10, 12, 13):
    p = pop[k]; m = M[k]
    Bkf = 12*m['Qf']/(p['Nf']*p['Lf'])
    Bkb = 12*m['Qb']/(p['Nb']*p['Lb'])
    print('1e%-4d %9.4f %9.4f %9.4f %9.4f %9.4f %9.3f'
          % (k, Bkf, K271.get(k, float('nan')), Bkb, 12/p['Kb'], m['Qb']/m['Qf'], p['Lf']))
    M[k]['Bkf'] = Bkf; M[k]['Bkb'] = Bkb

ks = [10, 12, 13]
def slope(key, src=M):
    x = np.array([math.log10(10.0**k) for k in ks]); y = np.array([math.log10(abs(src[k][key])) for k in ks])
    return float(np.polyfit(x, y, 1)[0])
print()
for key in ('Bkb','Bkf','w','T2f','T2b'):
    print('  d log10 %-5s / d log10 Y = %+.4f' % (key, slope(key)))
r = np.array([M[k]['Qb']/M[k]['Qf'] for k in ks])
print('  d log10 (Qb/Qf) / d log10 Y = %+.4f' % float(np.polyfit([10,12,13], np.log10(r), 1)[0]))

# --- the derived ratio (D4) with measured inputs, brackets derived ---
print()
print('%-6s %10s %10s %10s %10s' % ('Y','w_derived','w_meas','ratio','(1-w)/w der'))
for k in (10, 12, 13):
    p = pop[k]
    Bkb_der = 12/p['Kb']                 # (D3) Raabe
    Bkf_der = 1 + 6*p['Lf']/math.pi**2   # (D2) with S(tau)*<1/k0^2> set to 1
    rr = (p['Nb']*p['Lb']*Bkb_der)/(p['Nf']*p['Lf']*Bkf_der)
    wd = 1/(1+rr)
    print('1e%-4d %10.4f %10.4f %10.3f %10.3f' % (k, wd, M[k]['w'], wd/M[k]['w'], rr))

json.dump({str(k): {kk: vv for kk, vv in M[k].items()} for k in ks}, open('meas.json','w'), indent=1)
