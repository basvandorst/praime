import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, kl

NM = 256            # max sampled m per octave
SEED = 7316         # stated in PREDICTION.txt's spirit: fixed, declared here

def sweep(Y, octs, nm=NM, seed=SEED):
    P = kl.prep(Y)
    rng = np.random.default_rng(seed)
    thr = 0.85 * Y ** (1 / 6)
    rows = []
    for a in octs:
        if 2 * a > P['N']:          # K''' is only asserted for M <= |N|
            break
        full = np.arange(a + 1, 2 * a + 1)
        ms = full if len(full) <= nm else np.sort(rng.choice(full, nm, replace=False))
        T, Gb = kl.complex_TG(P, ms, P['th_b'])
        _, Gj = kl.complex_TG(P, ms, P['th_jk'])
        t2 = np.abs(T) ** 2; gb2 = np.abs(Gb) ** 2; gj2 = np.abs(Gj) ** 2
        e2 = np.abs(T - Gb) ** 2
        n = P['N']
        c = float(np.corrcoef(gb2, t2)[0, 1]) if len(ms) > 3 else float('nan')
        rows.append(dict(a=int(a), nm=int(len(ms)), above_thr=bool(a + 1 > thr),
                         rT=float(t2.mean() / n), rGb=float(gb2.mean() / n),
                         rGj=float(gj2.mean() / n), rE=float(e2.mean() / n),
                         ratio=float(gb2.mean() / t2.mean()), corr=c))
        print('  Y=%-11g m in (%5d,%5d] nm=%4d %s rT=%7.4f rGb=%9.4f rGj=%9.4f rE=%9.4f  rGb/rT=%8.3f corr=%+.3f'
              % (Y, a, 2 * a, len(ms), 'ABOVE' if rows[-1]['above_thr'] else 'below',
                 rows[-1]['rT'], rows[-1]['rGb'], rows[-1]['rGj'], rows[-1]['rE'],
                 rows[-1]['ratio'], c))
    return dict(Y=Y, N=int(P['N']), nruns=int(P['nruns']), meanL=float(P['L'].mean()),
                thr=float(thr), rows=rows)

if __name__ == '__main__':
    octs = [1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096]
    out = {}
    for Y in (10**8, 10**9, 10**10):
        print('=== Y = %g  (0.85 Y^(1/6) = %.1f) ===' % (Y, 0.85 * Y ** (1 / 6)))
        out[str(Y)] = sweep(Y, octs)
    json.dump(out, open('oct.json', 'w'), indent=1)
