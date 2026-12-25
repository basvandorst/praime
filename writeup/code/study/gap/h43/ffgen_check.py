"""Order of PARI's ffgen(2^r) and what h35's zeta = ffgen^((Q-1)/3) actually was; then the d = 2 sequences of
spec C and D recomputed with a genuine order-3 zeta (ffprimroot), j = 1..9, and their Berlekamp-Massey profiles."""
import json, time
from lib29 import pari, weights, berlekamp_massey, bm_profile
x = pari("'x")
print('r  ord(ffgen)  zeta=ffgen^((Q-1)/3) has order')
for r in range(2, 23, 2):
    Q = 2**r; g = pari(f"ffgen(2^{r}, 'g)"); o = int(pari.fforder(g)); z = g**((Q-1)//3)
    print(r, o, int(pari.fforder(z)), '<-- zeta = 1, corrupted term' if int(pari.fforder(z)) == 1 else '')
def stats(G, g, r):
    Q = 2**r; gp = [g**i for i in range(r)]
    N = PP = 0
    for c in range(Q):
        e = 0*g; cc = c; i = 0
        while cc:
            if cc & 1: e = e + gp[i]
            cc >>= 1; i += 1
        fa = pari.factor(G + e); exps = [int(v) for v in fa[1]]
        wy, wz = weights(exps); N += wy - wz; PP += 1 if len(exps) == 1 else 0
    return N, PP
out = {}
for spec in ['C', 'D']:
    seqN = []; seqP = []
    for j in range(1, 10):
        r = 2*j; Q = 2**r; g = pari(f"ffgen(2^{r}, 'g)"); p = pari.ffprimroot(g); z = p**((Q-1)//3)
        assert int(pari.fforder(z)) == 3
        G = x**6 + x**5 + z*x if spec == 'C' else x**6 + z*x**3 + x
        t = time.time(); N, PP = stats(G, g, r); seqN.append(N); seqP.append(PP)
        print(spec, 'j', j, 'r', r, 'N', N, 'PP', PP, f'{time.time()-t:.1f}s', flush=True)
    out[spec] = {'N': seqN, 'PP': seqP, 'bm_profile_N': bm_profile(seqN), 'bm_profile_PP': bm_profile(seqP)}
    print(spec, 'BM profile N:', out[spec]['bm_profile_N'], 'PP:', out[spec]['bm_profile_PP'])
json.dump(out, open('seq_d2_corrected.json', 'w'), indent=1)
