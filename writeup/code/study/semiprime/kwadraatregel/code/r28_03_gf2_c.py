"""Ronde 28, idee 3: dichte GF(2)-eliminatie in C (code/r28_03_gf2_c.c -> libr28gf2.so, M4RI met groepen van 8) tegen de Python-eliminatie
(dicht en gestructureerd+dicht, siqs_v2.solve_any) op de echte 60-cijfer-matrix, en op synthetische matrices van RSA-100-formaat
(kolomgewichten ~ 2/p zoals een factorbasis). Daarmee: wat kost F x 2 bij 100 cijfers nu echt?"""
import sys, os, time, random, math, ctypes, bisect
sys.path.insert(0, 'code'); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
import multiprocessing as mp; mp.set_start_method("fork", force=True)
import siqs_v2 as V
from r14_common import zeef
V.V2CFG.update(dict(skip_p=256, skip_frac=2.5, rs_p=4096)); V.CHECK = False
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
U64P = ctypes.POINTER(ctypes.c_uint64)
G = ctypes.CDLL('code/libr28gf2.so')
G.gf2_deps.argtypes = [U64P, ctypes.c_int, ctypes.c_int, ctypes.c_int, U64P, ctypes.c_int, ctypes.c_int, U64P, ctypes.c_int, ctypes.POINTER(ctypes.c_int)]
G.gf2_deps.restype = ctypes.c_int
def c_dense(rowints, ncols, maxdeps=64):
    """rowints: lijst Python-ints (bit c = kolom c). Geeft (deps als Python-ints over rij-indices, rang, tijd, MB)."""
    n = len(rowints); nw = (ncols + 63)//64; nh = (n + 63)//64
    rows = (ctypes.c_uint64 * (n*nw))(); hist = (ctypes.c_uint64 * (n*nh))(); deps = (ctypes.c_uint64 * (maxdeps*nh))()
    mv = memoryview(rows).cast('B')
    for i, r in enumerate(rowints): mv[i*nw*8:(i+1)*nw*8] = r.to_bytes(nw*8, 'little')
    rank = ctypes.c_int(0); t = time.time()
    nd = G.gf2_deps(rows, n, ncols, nw, hist, nh, 1, deps, maxdeps, ctypes.byref(rank)); t = time.time() - t
    dv = memoryview(deps).cast('B')
    D = [int.from_bytes(dv[k*nh*8:(k+1)*nh*8], 'little') for k in range(nd)]
    return D, rank.value, t, (n*nw + n*nh)*8/1e6
def check_deps(rowints, D, nmax=40):
    ok = 0
    for h in D[:nmax]:
        x = 0; i = 0
        while h:
            if h & 1: x ^= rowints[i]
            h >>= 1; i += 1
        ok += (x == 0)
    return ok
if __name__ == '__main__':
    t0 = time.time()
    pr("# Ronde 28 idee 3: dichte GF(2)-eliminatie in C (M4RI, groepen van 8 kolommen, geschiedenis meegevoerd) tegen Python (dicht / gestructureerd + dicht, 22.3)")
    # 1. echte 60-cijfer-matrix
    D = 60; N, p, q = V.random_semiprime(D, random.Random(7 + D)); keep = []
    g, info = V.siqs(N, verbose=False, seed=7 + D, solver='struct', scan='cC', keep_rels=keep)
    rels, fb = keep[0]; F = len(fb); ncols = F + 1
    R = V.rows_of(rels); rowints = [r[0] for r in R]
    w0 = sum(bin(r).count('1') for r in rowints)/len(rowints)
    pr(f"\n=== 60 cijfers: {len(rowints)} relaties x {ncols} kolommen, gemiddeld rijgewicht {w0:.1f}; zeef {info['t_sieve']:.2f} s, struct-Gauss in Python {info['t_la']:.2f} s")
    t = time.time(); depsP = V.dense_deps([r[:] for r in R]); tP = time.time() - t
    t = time.time(); R2, st = V.structured([r[:] for r in R]); depsS = V.dense_deps(R2); tS = time.time() - t
    Dc, rank, tC, mb = c_dense(rowints, ncols)
    okc = check_deps(rowints, Dc); fac = None
    for h in Dc:
        f_ = V.factor_from_hist(rels, h, N, fb)
        if f_ not in (None, 'FOUT'): fac = f_; break
    pr(f"  Python dicht: {tP:.2f} s, {len(depsP)} afhankelijkheden; gestructureerd + dicht: {tS:.2f} s ({st['n']} x {st['c']} na reductie), {len(depsS)} afh.")
    pr(f"  C dicht (M4RI): {tC:.3f} s, rang {rank}, {len(Dc)} afhankelijkheden (max 64 opgehaald), {okc}/{min(40,len(Dc))} exact nul, factor {'ok' if fac in (p, q) else fac}; geheugen {mb:.0f} MB; factor t.o.v. Python dicht x{tP/tC:.0f}, t.o.v. struct x{tS/tC:.0f}")
    # gestructureerd (Python) + C dicht
    t = time.time(); R2, st = V.structured([r[:] for r in R]); tred = time.time() - t
    r2ints = [r[0] for r in R2]; D2, rank2, tC2, mb2 = c_dense(r2ints, ncols)
    pr(f"  gestructureerd (Python {tred:.2f} s, {len(r2ints)} rijen) + C dicht {tC2:.3f} s: samen {tred+tC2:.2f} s")
    # 2. synthetische matrices van RSA-100-formaat
    def synth(Fcols, nrows, rnd, w_target):
        """rijen met Poisson(w_target) factoren, kolommen gekozen ~ 1/p over een factorbasis-achtige priemlijst (helft van de priemen), XOR bij herhaling."""
        lim = int(Fcols * 2 * math.log(Fcols * 20)) + 1000
        s = zeef(lim); allp = [i for i in range(2, lim) if s[i]]
        fbp = [allp[0]] + [x for x in allp[1:] if rnd.random() < 0.5]
        fbp = fbp[:Fcols]
        if len(fbp) < Fcols: fbp += allp[len(allp)-(Fcols-len(fbp)):]
        cum = []; c = 0.0
        for pp in fbp: c += 1.0/pp; cum.append(c)
        rows = []; Lw = math.exp(-w_target)
        for i in range(nrows):
            r = 1 if rnd.random() < 0.5 else 0
            k = 0; pp_ = 1.0
            while True:
                pp_ *= rnd.random()
                if pp_ < Lw: break
                k += 1
            cols = set()
            while len(cols) < k: cols.add(bisect.bisect_left(cum, rnd.random()*c))
            for j in cols: r |= 1 << (j + 1)
            rows.append(r)
        return rows, fbp[-1]
    rnd = random.Random(2803)
    for Fc, nr_ in ((20000, 20024),):
        if time.time() - t0 > 45: pr("  (tijdbudget: synthetisch overgeslagen)"); break
        t = time.time(); rows, pmax = synth(Fc, nr_, rnd, 27.0); tg = time.time() - t
        ws = sum(bin(r).count('1') for r in rows)/len(rows)
        Dc, rank, tC, mb = c_dense(rows, Fc + 1); okc = check_deps(rows, Dc)
        pr(f"\n=== synthetisch {nr_} x {Fc+1} (pmax {pmax}, gem. rijgewicht {ws:.1f} met doel 27 (verschillende kolommen); echte 60-cijfer-matrix {w0:.1f}); opbouw {tg:.1f} s")
        pr(f"  C dicht (M4RI): {tC:.2f} s, rang {rank}, {len(Dc)} afh. opgehaald, {okc}/{min(40,len(Dc))} exact nul; geheugen {mb:.0f} MB")
        t20 = tC
    # schaal: dicht ~ n^3 (met M4RI ~ n^3/(8*64)); Python dicht 13 min bij 30k (21.4), struct 3,8 min (22.3), Lanczos 2,6 min (23.4)
    pr(f"\nSchaling (dicht ~ n^3): 30 024 x 30 001 (RSA-100, F = 30 000) ~ {t20*(30000/20000)**3:.0f} s C dicht (geheugen {2*30024*30024/8/1e6:.0f} MB, hier niet gedraaid: > 120 MB); "
       f"na gestructureerde reductie (x0,63 in rijen/kolommen, 22.3) ~ {t20*(0.63*30000/20000)**3:.0f} s + reductie; Python: dicht 13 min (21.4), struct 3,8 min (22.3), Lanczos 2,6 min (23.4).")
    pr(f"F x 2 bij 100 cijfers (60 000 kolommen): C dicht ~ {t20*(60000/20000)**3/60:.1f} min ({2*60024*60024/8/1e6:.0f} MB), na reductie ~ {t20*(0.63*60000/20000)**3/60:.1f} min (~{2*(0.63*60024)**2/8/1e6:.0f} MB); "
       f"Python struct zou ~{3.8*2**2.3:.0f} min kosten (F^2,3, 27.4), Lanczos ~{2.6*4:.0f} min (O(n^2)).")
    pr(f"Gevolg: met C-algebra is F x 2 bij RSA-100 netto winst: zeef 31 % sneller (21.4/27.4) = 7,1-7,8 u (28.2) x 0,69 = {7.1*0.69:.1f}-{7.8*0.69:.1f} u, algebra enkele minuten i.p.v. 84 min (21.4). "
       f"Kanttekening: de 31 % is op 60 cijfers gemeten; bij 100 cijfers is het optimum van F onbekend (tabelwaarde 30 000 is al ruim), en meer relaties nodig (60 024) kost ook zeeftijd die in de 31 % zit.")
    pr("Bekende theorie: M4RI (Arlazarov e.a. 1970, Bard 2006); nieuw is alleen de meting op onze matrices.")
    pr(f"\ntijd {time.time()-t0:.1f} s")
    open('results/r28_03.txt', 'w').write('\n'.join(out) + '\n')
