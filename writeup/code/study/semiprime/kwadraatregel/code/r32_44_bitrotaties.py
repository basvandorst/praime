"""32-44 Bitrotaties. Voor elke priem p < 2^16: bekijk de bitstring van lengte L = bitlengte(p) en zijn L cyclische
rotaties; tel welk aandeel van die L rotaties (als geheel gelezen) priem is. Een punt per priem op (p, L), kleur = aandeel.
Mersenne-priemen 2^q-1 bestaan uit louter enen, dus elke rotatie is weer dezelfde priem -> aandeel 100 % (de onderrand L = q
van elke rij). Uitgezoomd: alle priemen tot 65536 (x = p, y = bitlengte 2..16); ingezoomd: de kleine priemen met hun getal.
Theorie: cyclische priemen / circular primes (bekend); 'alleen Mersenne-priemen blijven priem onder elke bitrotatie' = eigen
formulering (praime FINDINGS:244, P38/MERSENNE §16)."""
import sys, math, time
sys.path.insert(0, "code"); import r32_common as C
T0 = time.time()
LIM = 1 << 16
z = C.zeef(LIM)                                   # z[n] == 1 <=> n priem
def rotaties(p, L):
    """De L cyclische bitrotaties van p (L-bit), met multipliciteit (lijst van L getallen)."""
    out = []; x = p; mask = (1 << L) - 1
    for _ in range(L):
        x = ((x << 1) & mask) | (x >> (L - 1))    # roteer 1 naar links (top-bit naar onder)
        out.append(x)
    return out
MERS = {3, 7, 31, 127, 8191}                      # 2^q-1 priem, q = 2,3,5,7,13 (< 2^16)
data = []                                         # (p, L, f)
perL = {}
for p in range(2, LIM):
    if not z[p]: continue
    L = p.bit_length()
    rot = rotaties(p, L)
    f = sum(1 for r in rot if r < LIM and z[r]) / L
    data.append((p, L, f)); perL.setdefault(L, []).append(f)
print("bitlengte: gem.aandeel priem-rotaties  (aantal priemen)")
for L in sorted(perL):
    v = perL[L]; print(f"  L={L:2d}: {sum(v)/len(v):.3f}  (n={len(v)})")
for m in sorted(MERS):
    d = [f for (q, LL, f) in data if q == m][0]; print(f"  Mersenne {m} (L={m.bit_length()}): aandeel {d:.3f}")
allf = [f for (_, _, f) in data]
print(f"meting: gemiddeld aandeel {sum(allf)/len(allf):.3f}; aandeel priemen met 100 %: "
      f"{100*sum(1 for f in allf if f>=0.999)/len(allf):.2f} %; alle {len(MERS)} Mersenne-priemen 100 %: "
      f"{all(([f for (q,_,f) in data if q==m][0])>=0.999 for m in MERS)}")

def kleur(f):
    """aandeel 0 -> donkerblauw, 0.5 -> groen, 1 -> warm rood (Mersenne)."""
    if f <= 0.5:
        t = f / 0.5; return (int(30 + 20 * t), int(60 + 150 * t), int(200 - 80 * t))
    t = (f - 0.5) / 0.5; return (int(50 + 205 * t), int(210 - 150 * t), int(120 - 110 * t))
def teken(v, r):
    for (p, L, f) in data:
        v.stip(p, L + 0.28 * (((p * 131) % 97) / 97 - 0.5), r if f < 0.999 else r + 1.2, kleur(f))
    if v.x1 < 300:                                # in-beeld: labels bij kleine priemen
        for (p, L, f) in data:
            if p < v.x1: v.tekst(p + 1.5, L + 0.18, str(p), C.ZWART, 2)
C.tweeluik("3244_bitrotaties", teken, (0, LIM, 1.3, 16.7), (1, 160, 1.3, 8.7), r_uit=1.0, r_in=4.5)
print("klaar", round(time.time() - T0, 1), "s")
