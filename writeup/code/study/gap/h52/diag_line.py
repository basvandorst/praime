"""per-k diagnostic at R, H: non-pinned resonant directions: derived line average vs actual integer-radius
mean; uniform grid vs actual random real radii.  Hull units (weights r^(-2/3))."""
import sys, json, math, numpy as np
import deficit_model as dm
R, H = int(sys.argv[1]), int(sys.argv[2])
tmax = (dm.LAM_MAX * R) ** (1/3)
D = dm.directions(tmax, math.sqrt(2*(R+H))+3); q, p, n, N = D.T; t = np.sqrt(n.astype(float)); s = N/n
rs = np.arange(R, R+H); w = rs**(-2/3)
rng = np.random.default_rng(7); S = rng.integers(16*R*R, 16*(R+H)**2, size=H); rr_ = np.sqrt(S.astype(float))/4; wr = rr_**(-2/3)
rwin = np.linspace(R, R+H-1, dm.NC_WIN); wwin = rwin**(-2/3)
byk = {}
for i in range(len(n)):
    if abs(t[i]-round(t[i])) < 1e-9: continue
    rr = dm.resonances(int(n[i]), int(N[i]))
    if not rr: continue
    ks = [(a, b) for a, b, j, sg in rr]
    if any(a*d - b*c for (a, b) in ks for (c, d) in ks): continue
    k1, k2, j, sg = sorted(rr, key=lambda z: (abs(z[0])+z[1], z[2]))[0]
    lams = t[i]**3/rwin; cs = [dm.offset(sg, x, j, k2, n[i]) for x in rwin]
    pl = dm.P_line_win(lams, cs, s[i], k1, k2, wwin); pu = dm.P_unif_win(lams, s[i], wwin)
    pa = (dm.E_actual(rs, int(n[i]), int(N[i]), s[i])*w).mean(); pr = (dm.E_actual(rr_, int(n[i]), int(N[i]), s[i])*wr).mean()
    d = byk.setdefault("%d,%d" % (k1, k2), dict(count=0, line=0.0, act=0.0, unif=0.0, rnd=0.0, near=0))
    d['count'] += 1; d['line'] += pl; d['act'] += pa; d['unif'] += pu; d['rnd'] += pr
    d['near'] += int(min(abs(q[i]), abs(p[i])) <= 3)
tot = dict(line=0, act=0, unif=0, rnd=0)
for k, d in sorted(byk.items(), key=lambda kv: -abs(kv[1]['act']-kv[1]['rnd'])):
    for kk in tot: tot[kk] += d[kk]
    print("k=%7s n=%5d near=%4d  line-unif=%+.4f  act-rnd=%+.4f  line-act=%+.4f  unif-rnd=%+.4f" % (
        k, d['count'], d['near'], d['line']-d['unif'], d['act']-d['rnd'], d['line']-d['act'], d['unif']-d['rnd']))
print("TOTAL line-unif=%+.4f act-rnd=%+.4f line-act=%+.4f unif-rnd=%+.4f" % (tot['line']-tot['unif'], tot['act']-tot['rnd'], tot['line']-tot['act'], tot['unif']-tot['rnd']))
json.dump(byk, open('diag_line_%d_%d.json' % (R, H), 'w'), indent=1)
