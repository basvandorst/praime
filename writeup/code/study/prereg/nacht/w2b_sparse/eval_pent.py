import json, math
from collections import defaultdict
from rule import rule_parity
from rule2 import rule2_parity
from pent_model import wloc, gcd4
from pyddf import factor_count, from_exps
from tri_lib import prime_factors
def ordp(p):
    o, x = 1, 2 % p
    while x != 1: x = x * 2 % p; o += 1
    return o
const = {tuple(map(int, k.split(','))): v for k, v in json.load(open('pent_const_classes.json')).items()}
cal = json.load(open('pent_calib.json'))
out = {}
def confirm(ex, pred):
    r = factor_count(from_exps(ex))
    return r >= 0 and r % 2 != pred
def exact_checks(rows, name):
    res = {'P1': [0, 0, 0], 'P2': [0, 0, 0], 'P3': [0, 0, 0], 'P4': [0, 0, 0]}
    for ex, r in rows:
        n, mids = ex[0], ex[1:-1]
        if r < 0: continue
        p = rule_parity(n, mids)
        if p is not None:
            res['P1'][0] += 1
            if r % 2 != p:
                res['P1'][1] += 1; res['P1'][2] += confirm(ex, p)
        p = rule2_parity(n, mids)
        if p is not None:
            res['P2'][0] += 1
            if r % 2 != p:
                res['P2'][1] += 1; res['P2'][2] += confirm(ex, p)
        if len(mids) == 3:
            key = (n % 8, mids[0] % 8, mids[1] % 8, mids[2] % 8)
            if key in const:
                res['P3'][0] += 1
                if r % 2 != const[key]:
                    res['P3'][1] += 1; res['P3'][2] += confirm(ex, const[key])
            g = gcd4(n, *mids)
            if r == 1 and g > 1:
                res['P4'][0] += 1
                if g % 2 == 0 or any((n // g) % ordp(q) for q in prime_factors(g)):
                    res['P4'][1] += 1
    out[name + '_exact'] = {k: {'covered': v[0], 'violations': v[1], 'confirmed': v[2]} for k, v in res.items()}
def load_pent(path):
    rows = []
    for line in open(path):
        n, a, b, c, r, c1, c2 = map(int, line.split())
        rows.append(([n, a, b, c, 0], r))
    return rows
def load_mul(pin, pout):
    rows = []
    for li, lo in zip(open(pin), open(pout)):
        rows.append((list(map(int, li.split())), int(lo)))
    return rows
pex = load_pent('test_pex.txt'); psa = load_pent('test_psa.txt')
exact_checks(pex, 'PEX'); exact_checks(psa, 'PSA')
exact_checks(load_mul('test_mul1_in.txt', 'test_mul1_out.txt'), 'MUL1')
exact_checks(load_mul('test_mul2_in.txt', 'test_mul2_out.txt'), 'MUL2')
def p5(rows):
    st = defaultdict(lambda: [0, 0.0, 0.0])
    for ex, r in rows:
        if r < 0 or r % 2 == 0: continue
        n, a, b, c = ex[:4]
        if gcd4(n, a, b, c) != 1: continue
        p = 8.0 / n * wloc((n, a, b, c), n)
        s = st[n]; s[0] += r == 1; s[1] += p; s[2] += p * (1 - p)
    return st
st = p5(pex)
O = sum(v[0] for v in st.values()); E = sum(v[1] for v in st.values()); V = sum(v[2] for v in st.values())
se = math.sqrt(V) / E
tol = 3 * math.sqrt(se ** 2 + 0.0022 ** 2)
cls = {}
for n, (o, e, v) in sorted(st.items()):
    sd = math.sqrt(v + (0.0022 * e) ** 2 + (0.008 * e) ** 2)
    cls[n] = {'obs': o, 'exp': round(1.003 * e, 1), 'ratio': round(o / e, 4), 'z': round((o - 1.003 * e) / sd, 2)}
out['P5_PEX'] = {'obs': O, 'E': E, 'ratio': O / E, 'tol': tol, 'pooled_pass': abs(O / E - 1.003) <= tol, 'classes': cls, 'class_pass': all(abs(c['z']) <= 3 for c in cls.values())}
st = p5(psa)
O = sum(v[0] for v in st.values()); E = sum(v[1] for v in st.values()); V = sum(v[2] for v in st.values())
se = math.sqrt(V) / E; tol = 3 * math.sqrt(se ** 2 + 0.0022 ** 2 + 0.008 ** 2)
out['P5_PSA'] = {'obs': O, 'E': E, 'ratio': O / E, 'tol': tol, 'pass': abs(O / E - 1.003) <= tol}
fr = defaultdict(lambda: [0, 0])
for ex, r in psa:
    if r < 0: continue
    fr[ex[0]][r % 2] += 1
P6 = {}; F = {}; S = {}
for res in range(8):
    ns = [n for n in fr if n % 8 == res]
    f = cal['P6_fit'][str(res)]
    tot = sum(sum(fr[n]) for n in ns); odd = sum(fr[n][1] for n in ns)
    obs = odd / tot
    pred = sum(sum(fr[n]) * (f['L'] + f['c'] / n) for n in ns) / tot
    x = 1 / 320
    vpred = f['vLL'] + 2 * x * f['vLc'] + x * x * f['vcc']
    var = f['chi2dof'] * pred * (1 - pred) / tot + vpred
    sig = math.sqrt(var)
    F[res] = obs; S[res] = math.sqrt(max(1.0, f['chi2dof']) * obs * (1 - obs) / tot)
    P6[res] = {'obs': round(obs, 4), 'pred': round(pred, 4), 'sigma': round(sig, 4), 'z': round((obs - pred) / sig, 2), 'pass': abs(obs - pred) <= 3 * sig, 'per_n': {n: round(fr[n][1] / sum(fr[n]), 4) for n in sorted(ns)}}
out['P6'] = P6
out['P6_all_pass'] = all(v['pass'] for v in P6.values())
P7 = {}
for name, val, sg in (('f0+f4-1', F[0] + F[4] - 1, math.hypot(S[0], S[4])), ('f1+f3-1', F[1] + F[3] - 1, math.hypot(S[1], S[3])), ('f5+f7-1', F[5] + F[7] - 1, math.hypot(S[5], S[7])), ('f2-1/2', F[2] - 0.5, S[2]), ('f6-1/2', F[6] - 0.5, S[6])):
    P7[name] = {'value': round(val, 4), 'sigma': round(sg, 4), 'z': round(val / sg, 2), 'pass': abs(val) <= 3 * sg}
out['P7'] = P7
def bias(n):
    v = fr[n]; f = v[1] / sum(v)
    return (1 if n % 8 in (1, 7) else -1) * (f - 0.5)
primes = [307, 311, 313, 317, 331, 337]; m3 = [303, 309, 315, 321, 327, 333, 339]
bp = sum(bias(n) for n in primes) / len(primes); b3 = sum(bias(n) for n in m3) / len(m3)
others = [n for n in range(301, 341, 2) if n not in primes and n not in m3]
bo = sum(bias(n) for n in others) / len(others)
out['P8'] = {'bias_primes': round(bp, 4), 'bias_mult3': round(b3, 4), 'bias_other_odd': round(bo, 4), 'diff': round(bp - b3, 4), 'interval': [0.005, 0.055], 'pass': 0.005 <= bp - b3 <= 0.055}
json.dump(out, open('eval_pent.json', 'w'), indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
