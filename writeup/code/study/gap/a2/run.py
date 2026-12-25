"""run.py a b mode tag   mode = real | fake:<n>   (loops 190-193)
real: primes of [a,b) (plain sieve, measurement).  fake:<n>: n sieve-free fake sets (199-rough thinning).
Writes <tag>.json; real mode also <tag>.npz with p, g, gprev, K_z arrays for the check script."""
import sys, json, math, time
import numpy as np
import lib

a, b, mode, tag = int(float(sys.argv[1])), int(float(sys.argv[2])), sys.argv[3], sys.argv[4]
ZS_CURVE = [2, 3, 5, 7, 13, 31, 97, 199, 499, 997]
x = (a + b) / 2
sq = int(math.isqrt(b + lib.PAD)) + 1
for q in (2.5, 2.2):                      # z = x^(1/2.5), x^(1/2.2), then sqrt
    ZS_CURVE.append(int(x ** (1 / q)))
ZS_CURVE = sorted(set(z for z in ZS_CURVE if z < sq)) + [sq]
ZS_FEAT = [2, 3, 7, 31]
Z_FAKE = 199
t0 = time.time()


def analyse(mask, lo, do_curve, save=None):
    out = {}
    arrs = {}
    p, g, gp, _, _ = lib.ranks(mask, lo, a, b, 2)
    out['N'] = int(len(p))
    out['H_g_plugin'] = lib.plug_entropy(g)
    out['mean_gap'] = float(g.mean())
    arrs.update(p=p, g=g, gprev=gp)
    if do_curve:
        cur = {}
        for z in ZS_CURVE:
            s = lib.s_model(a, b, z)
            _, _, _, K, _ = lib.ranks(mask, lo, a, b, z)
            cur[z] = dict(s=s, R_pred=lib.geom_entropy(s), L_meas=lib.model_logloss(K, s),
                          H_K_plugin=lib.plug_entropy(K), meanK=float(K.mean()))
            if z in (7, 31):
                arrs['K%d' % z] = K
        out['curve'] = cur
    feats = None
    out['gain'] = {}
    for z in ZS_FEAT:
        _, _, _, K, Kp = lib.ranks(mask, lo, a, b, z)
        F = lib.features(p, gp, Kp, a, b) if feats is None else feats
        feats = F
        F['Kprev_4'] = np.minimum(Kp, 4)
        res = {}
        for name, f in F.items():
            res[name] = lib.gain(K, f, nshuf=(40 if mode == 'real' else 10))
        legs = [res[n] for n in res if n.startswith('leg') and n[3:].isdigit()]
        res['leg_sum20'] = (sum(r[0] for r in legs), sum(r[1] for r in legs),
                            math.sqrt(sum(r[2] ** 2 for r in legs)))
        for n in [n for n in res if n.startswith('leg') and n[3:].isdigit()]:
            del res[n]
        out['gain'][z] = res
    if save:
        np.savez_compressed(save, **arrs)
    return out


if mode == 'real':
    mask, lo = lib.cell_primes(a, b)
    out = analyse(mask, lo, True, save=tag + '.npz')
else:
    n = int(mode.split(':')[1])
    rng = np.random.default_rng(190)
    runs = []
    for i in range(n):
        mask, lo = lib.fake_mask(a, b, Z_FAKE, rng)
        runs.append(analyse(mask, lo, False))
        print('fake', i, round(time.time() - t0), flush=True)
    out = dict(runs=runs)
    agg = {}
    for z in ZS_FEAT:
        agg[z] = {}
        for name in runs[0]['gain'][z]:
            v = np.array([r['gain'][z][name][0] - r['gain'][z][name][1] for r in runs])
            agg[z][name] = (float(v.mean()), float(v.std(ddof=1)))
    out['gain_pred'] = agg
    hg = np.array([r['H_g_plugin'] for r in runs])
    out['H_g_pred'] = (float(hg.mean()), float(hg.std(ddof=1)))
out['cell'] = [a, b]
out['seconds'] = time.time() - t0
json.dump(out, open(tag + '.json', 'w'), indent=1)

if mode == 'real':
    print('N', out['N'], 'H(g) plug-in', round(out['H_g_plugin'], 4), 'mean gap', round(out['mean_gap'], 3))
    print('  z        s   R_pred   L_meas  H(K)plug  I=H-L')
    for z, c in out['curve'].items():
        print('%6d %7.4f %8.4f %8.4f %8.4f %7.4f' % (z, c['s'], c['R_pred'], c['L_meas'], c['H_K_plugin'],
                                                    out['H_g_plugin'] - c['L_meas']))
    for z in ZS_FEAT:
        print('gain on K_%d: feature  gain  null_mean  null_sd  pull' % z)
        for n, (gv, nm, ns) in out['gain'][z].items():
            print('   %-13s %+8.5f %+8.5f %8.5f %+6.1f' % (n, gv, nm, ns, (gv - nm) / ns if ns else 0))
else:
    print('H(g) fakes', out['H_g_pred'])
    for z in ZS_FEAT:
        print('fake-predicted EXCESS (gain - shuffled null) on K_%d' % z)
        for n, (mv, sd) in out['gain_pred'][z].items():
            print('   %-13s %+8.5f +- %8.5f' % (n, mv, sd))
print('seconds', round(out['seconds']))
