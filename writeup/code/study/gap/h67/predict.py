import json, glob, numpy as np, sys, math
rows = []
for f in sorted(glob.glob('model_*.log')):
    for l in open(f):
        if l.startswith('{'): rows.append(json.loads(l))
rows.sort(key=lambda r: r['N'])
lN = np.array([math.log(r['N']) for r in rows]); vm = np.array([r['V_model']/r['N']**(1/3) for r in rows]); bm = np.array([r['B_model']/r['N']**(1/3) for r in rows])
def Vm(N): return np.interp(math.log(N), lN, vm)*N**(1/3)
def Bm(N): return np.interp(math.log(N), lN, bm)*N**(1/3)
KV, KB = 1.11, 1.09   # C-implementation overhead factors measured against exact hulls at 1e9..1e11
def analyse(fn):
    R = json.load(open(fn))
    X = R[0]['p0']
    rv = []; rb = []; spreads = []; pmeans = []; totE = 0.0; totB = 0.0; Q = 0; gaps = 0; secs = 0.0; ops = 0
    for r in R:
        p = r['next']['prime']; Q += r['next']['queries']; secs += r['next']['sec']; ops += r['next']['ops']
        gaps += p - r['p0']
        s1 = []
        for N, eseg, eunit, op, evert in r['calls']:
            totE += eseg; totB += KB*Bm(N)
            if N >= 1e8:
                rv.append(evert/Vm(N)); rb.append(eseg/Bm(N))
            if N > X/2: s1.append(evert/Vm(N))
        if s1:
            spreads.append((max(s1)-min(s1))/np.mean(s1)); pmeans.append(np.mean(s1))
    rv = np.array(rv); rb = np.array(rb); pm = np.array(pmeans)
    out = dict(X=X, n=len(R), calls=len(rv), C1_evert_over_Vmodel=float(rv.mean()), C1_sd=float(rv.std()),
               C2_eseg_over_Bmodel=float(rb.mean()), C2_sd=float(rb.std()),
               C3_spread_mean=float(np.mean(spreads)), C3_spread_max=float(np.max(spreads)),
               C4_frac_off5=float(np.mean(np.abs(pm/KV-1) > 0.05)), C4_max_dev=float(np.max(np.abs(pm/KV-1))),
               C5_total_ratio=float(totE/totB), mean_queries=Q/len(R), mean_gap=gaps/len(R), queries_per_gap=Q/gaps,
               sec_per_prime=secs/len(R), ops_per_prime=ops/len(R), calls_per_query=len(rv)/Q)
    return out
if __name__ == '__main__':
    res = [analyse(f) for f in sys.argv[1:]]
    for r in res: print(json.dumps(r))
    if len(res) >= 2:
        a, b = res[0], res[-1]
        ex = math.log(b['sec_per_prime']/a['sec_per_prime'])/math.log(b['X']/a['X'])
        exo = math.log(b['ops_per_prime']/a['ops_per_prime'])/math.log(b['X']/a['X'])
        print('C7 wall exponent', round(ex,3), 'ops exponent', round(exo,3))
