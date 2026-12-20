"""Ronde 25, idee 7: driver — compileert/draait code/r25_07_grotegaten.c (gesegmenteerde zeef, Ω(n) = 2 via priemmacht-telling + log-som voor de grote factor) tot 3·10⁹,
schrijft results/r25_07.txt met recordgaten en de groei van het maximale gat tegen ln²x (Cramér-voor-priemen-vorm) en ln²x/ln ln x (Cramér-analoog voor semipriemen:
gemiddeld gat ~ ln x/ln ln x, maal ln(aantal) ~ ln x)."""
import os, sys, subprocess, time, math, re
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..'); t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
if not os.path.exists('code/r25_07_grotegaten') or os.path.getmtime('code/r25_07_grotegaten') < os.path.getmtime('code/r25_07_grotegaten.c'):
    subprocess.run(['gcc', '-O2', '-o', 'code/r25_07_grotegaten', 'code/r25_07_grotegaten.c', '-lm'], check=True)
X = int(sys.argv[1]) if len(sys.argv) > 1 else 3000000000
txt = subprocess.run(['./code/r25_07_grotegaten', str(X)], capture_output=True, text=True).stdout
P(f"# Ronde 25 idee 7: recordgaten tussen opeenvolgende oneven semipriemen p<q tot {X:.1e} (code/r25_07_grotegaten.c)")
P(txt.strip())
recs = [(int(g), int(m)) for g, m in re.findall(r'g=\s*(\d+)\s+m=(\d+)', txt)]
# fit: gat_record(m) tegen a·ln²m en b·ln²m/ln ln m, kleinste kwadraten door de oorsprong over records met m ≥ 10⁴
sel = [(g, m) for g, m in recs if m >= 10000]
def fit(fn):
    num = sum(g * fn(m) for g, m in sel); den = sum(fn(m) ** 2 for g, m in sel); a = num / den
    rms = math.sqrt(sum((g - a * fn(m)) ** 2 for g, m in sel) / len(sel)); return a, rms
a1, r1 = fit(lambda m: math.log(m) ** 2); a2, r2 = fit(lambda m: math.log(m) ** 2 / math.log(math.log(m)))
a3, r3 = fit(lambda m: math.log(m) * math.log(m) / math.log(math.log(m)) * (math.log(math.log(m)) + 0.26 - 0.5) / math.log(math.log(m)))
P(f"\nFit over {len(sel)} recordgaten met m ≥ 10⁴ (door de oorsprong): gat = {a1:.4f}·ln²m (rms {r1:.1f}); gat = {a2:.3f}·ln²m/ln ln m (rms {r2:.1f})")
P("Verhouding record/ln²m per record: " + ', '.join(f"{g/math.log(m)**2:.3f}" for g, m in sel))
P("Verhouding record·ln ln m/ln²m per record: " + ', '.join(f"{g*math.log(math.log(m))/math.log(m)**2:.3f}" for g, m in sel))
# Cramér-analoog: dichtheid ρ(x) ≈ (ln ln x + M − ½)/ln x per geheel getal (oneven semipriemen p<q); verwachte max gat ≈ ln(S)/ρ ≈ ln x·ln x/(ln ln x + M − ½)
M = 0.2614972128
def cram(x): l = math.log(x); return l * l / (math.log(l) + M - 0.5)
P("Cramér-analoog max gat ≈ ln x · (1/ρ) met 1/ρ = ln x/(ln ln x + M − ½): " + ', '.join(f"x=10^{k}: {cram(10**k):.0f}" for k in (5, 6, 7, 8, 9)) + "  (gemeten 40, 60, 74, 84, 116)")
P("Priemen ter vergelijking (Cramér): max gat ≈ ln²x: 10^9 → 429 (echt 282, record 10^9: 282 bij 436 273 009); verhouding echt/ln² ≈ 0,66; semipriemen: 116/429,5 = 0,27.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r25_07.txt', 'w').write('\n'.join(out) + '\n')
