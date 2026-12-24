"""Tr T_{q^2} on S_k(SL_2(Z)) for k <= 24, q <= 113 (coefficient q^2 of the trace form), for Sym^2 / Lambda^2 of S[k]."""
import json, cypari2
pari = cypari2.Pari(); pari.allocatemem(600_000_000)
qs = [3, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113]
out = {}
for k in range(12, 25, 2):
    mf = pari.mfinit([1, k], 1)
    if int(pari.mfdim(mf)) == 0: continue
    co = pari.mfcoefs(pari.mftraceform([1, k]), 113 * 113)
    out[str(k)] = {str(q): str(co[q * q]) for q in qs}
json.dump(out, open('/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic/pari_tr2.json', 'w'))
print({k: v['3'] for k, v in out.items()})
