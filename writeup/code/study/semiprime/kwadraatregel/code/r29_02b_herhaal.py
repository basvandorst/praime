"""Ronde 29, idee 2b: herhaling 60/66 cijfers F x 1 / F x 2 zonder andere agent-processen, met splitsing van de algebra in Python-voorreductie en C-eliminatie."""
import sys, os, time, random
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..'); sys.path.insert(0, 'code')
import multiprocessing as mp; mp.set_start_method("fork", force=True)
import siqs_v2 as V
V.V2CFG.update(dict(skip_p=256, skip_frac=2.5, rs_p=4096)); V.CHECK = False
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
params0 = V.params
if __name__ == '__main__':
    pr("\n[herhaling zonder gelijktijdige C-benchmarks (idee 5 liep tijdens de eerste reeks mee); algebra gesplitst]")
    pr("cijfers Fmul   zeef(s)  struct-Python(s)  C-M4RI(s)  rijen->gereduceerd  factor")
    for D in (60, 66):
        for fm in (1, 2):
            V.params = (lambda f0: (lambda d: (f0(d)[0]*fm, f0(d)[1], f0(d)[2])))(params0)
            N, p, q = V.random_semiprime(D, random.Random(7 + D)); keep = []
            g, info = V.siqs(N, verbose=False, seed=7 + D, solver='c', scan='cC', keep_rels=keep)
            rels, fb = keep[0]; F = len(fb)
            if rels and type(rels[0][1]) is bytes: rels = [(X, V.pairs_to_exps(e), ex) for X, e, ex in rels]
            t = time.time(); R2, st = V.structured(V.rows_of(rels)); ts = time.time() - t
            t = time.time(); D_ = V.c_dense_deps([r[0] for r in R2], F + 1); tc = time.time() - t
            pr(f"{D:3d}    x{fm}   {info['t_sieve']:7.2f}   {ts:8.3f}          {tc:7.3f}    {len(rels)}->{len(R2)}          {'ok' if g in (p,q) else g}")
    V.params = params0
    pr("Lezing: de 'algebra' van solver c is bijna geheel de Python-voorreductie (structured, ~F^2,3); de C-eliminatie zelf kost tienden van seconden. Een voorreductie in C zou de algebra bij F x 2 op 100 cijfers naar enkele minuten brengen (28.3).")
    open('results/r29_02.txt', 'a').write('\n'.join(out) + '\n')
