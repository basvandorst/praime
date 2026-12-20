"""Ronde 18, idee 9: is de zigzag van θ = ½ ln(q/p) langs de m-volgorde toeval?"""
import math, random, time
t0 = time.time()
def primes(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(3, n + 1) if s[i]]
LIM = 300000; P = primes(LIM // 3)
S = sorted((p * q, p, q) for i, p in enumerate(P) for q in P[i+1:] if p * q <= LIM)
TH = [0.5 * math.log(q / p) for m, p, q in S]
N = len(TH)
def autocorr(x, lag):
    n = len(x); mu = sum(x) / n; v = sum((a - mu) ** 2 for a in x)
    return sum((x[i] - mu) * (x[i + lag] - mu) for i in range(n - lag)) / v
def runs(x):
    d = [1 if x[i+1] > x[i] else -1 for i in range(len(x) - 1)]
    r = 1 + sum(1 for i in range(len(d) - 1) if d[i] != d[i+1])
    n = len(x); exp = (2 * n - 1) / 3; var = (16 * n - 29) / 90
    return r, exp, var, (r - exp) / math.sqrt(var)
def kwant(x, qs): y = sorted(x); return [y[int(q * (len(y) - 1))] for q in qs]
out = []
out.append(f"Ronde 18, idee 9: zigzag van θ_k = ½ ln(q_k/p_k), oneven semipriemen p<q ≤ {LIM} op volgorde van m: N = {N}")
out.append(f"gemiddelde θ {sum(TH)/N:.4f}, se-grens 1/√N = {1/math.sqrt(N):.4f}")
out.append("lag  autocorr(echt)  autocorr(geschud)")
random.seed(18); SH = TH[:]; random.shuffle(SH)
for lag in range(1, 6):
    out.append(f"{lag:3d}  {autocorr(TH, lag):14.4f}  {autocorr(SH, lag):14.4f}")
r, e, v, z = runs(TH); rs, es, vs, zs = runs(SH)
out.append(f"runs-test op teken van Δθ: echt {r} runs, verwacht {e:.1f}, sd {math.sqrt(v):.1f}, z = {z:+.2f}; geschud: {rs} runs, z = {zs:+.2f}")
D = [TH[i+1] - TH[i] for i in range(N - 1)]
qs = [0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99]
out.append("kwantielen Δθ (echt):   " + " ".join(f"{q:.0%}:{v:+.3f}" for q, v in zip(qs, kwant(D, qs))))
DS = [SH[i+1] - SH[i] for i in range(N - 1)]
out.append("kwantielen Δθ (geschud):" + " ".join(f"{q:.0%}:{v:+.3f}" for q, v in zip(qs, kwant(DS, qs))))
# bijzonderheid: opeenvolgende m met zelfde p (bv. 3·q, 3·q') geven bijna gelijke θ? aandeel stappen met gelijke p
same = sum(1 for i in range(N - 1) if S[i][1] == S[i+1][1]) / (N - 1)
out.append(f"aandeel opeenvolgende paren met dezelfde kleinste priem p: {same:.3%} (toevalsverwachting bij geschud: {sum(1 for i in range(N-1) if S[i][1]==S[random.randrange(N)][1])/(N-1):.3%})")
# fractie van de stappen waarbij θ van teken-van-afwijking t.o.v. mediaan wisselt
med = sorted(TH)[N // 2]
wis = sum(1 for i in range(N - 1) if (TH[i] > med) != (TH[i+1] > med)) / (N - 1)
out.append(f"wisselkans boven/onder mediaan tussen opeenvolgende m: {wis:.4f} (onafhankelijk: 0,5)")
out.append(f"rekentijd {time.time()-t0:.1f} s")
open('results/r18_09.txt', 'w').write("\n".join(out) + "\n"); print("\n".join(out))
