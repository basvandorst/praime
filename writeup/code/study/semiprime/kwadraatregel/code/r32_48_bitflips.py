"""32-48 Bitflips tussen opeenvolgende priemen (eigen idee). Voor elk paar (p_n, p_{n+1}): het aantal bits dat verschilt,
popcount(p_n XOR p_{n+1}), uitgezet tegen de positie (ln p) en gekleurd naar het gat g = p_{n+1} - p_n. Een klein gat kan toch
veel bits omzetten als het paar een macht van 2 overschrijdt (carry-ketting: 2^k - 1 -> 2^k zet k+1 bits om); daardoor staan er
pieken precies bij de machten van 2, terwijl het gemiddelde ruwweg met log2 van de priemgrootte meegroeit. Uitgezoomd: alle
paren tot 10^6; ingezoomd: een venster rond een macht van 2 waar de pieken zichtbaar zijn. Meting: gemiddelde bitflip per gat g
en de verdeling. Theorie: eigen (praime, binaire diepte / rotaties, FINDINGS:234-244)."""
import sys, math, time
from collections import defaultdict
sys.path.insert(0, "code"); import r32_common as C
T0 = time.time()
LIM = 10 ** 6
P = C.priemen(LIM)
data = []                                           # (ln p_n, hamming, g, p_n)
perg = defaultdict(list)
for i in range(len(P) - 1):
    a = P[i]; b = P[i + 1]; g = b - a; h = bin(a ^ b).count("1")
    data.append((math.log(a), h, g, a)); perg[g].append(h)
allh = [d[1] for d in data]
print(f"paren: {len(data)}; gemiddelde bitflip: {sum(allh)/len(allh):.2f}; max {max(allh)} bij p = "
      f"{[d[3] for d in data if d[1]==max(allh)][0]}")
print("gat g: gemiddelde bitflip  (aantal)")
for g in sorted(perg)[:10]:
    v = perg[g]; print(f"  g={g:3d}: {sum(v)/len(v):.2f}  (n={len(v)})")
# pieken bij machten van 2: gemiddelde bitflip van paren die 2^k overschrijden vs. de rest
over = [h for (lp, h, g, a) in data if (a & (a + g)) < a and bin(a ^ (a + g)).count("1") >= 0 and
        any(a < (1 << k) <= a + g for k in range(1, 20))]
rest = [h for (lp, h, g, a) in data if not any(a < (1 << k) <= a + g for k in range(1, 20))]
print(f"paren die een macht van 2 overschrijden: {len(over)}, gem. bitflip {sum(over)/len(over):.2f} "
      f"vs. overige {sum(rest)/len(rest):.2f}")

def kleur(g):
    t = min(g, 40) / 40.0
    return (int(40 + 215 * t), int(120 * (1 - t)), int(220 * (1 - t)))   # klein gat blauw, groot gat rood
def teken(v, r):
    # markeer de machten van 2 als verticale lijnen
    for k in range(2, 20):
        x = math.log(1 << k)
        if v.x0 <= x <= v.x1: v.lijn(x, v.y0, x, v.y1, (225, 225, 220))
    for (lp, h, g, a) in data:
        v.stip(lp, h + 0.25 * (((a * 53) % 71) / 71 - 0.5), r, kleur(g))
C.tweeluik("3248_bitflips", teken, (math.log(2), math.log(LIM) + 0.1, 0, 21), (math.log(60000), math.log(70000), 0, 21),
           r_uit=0.6, r_in=3.0)
print("klaar", round(time.time() - T0, 1), "s")
