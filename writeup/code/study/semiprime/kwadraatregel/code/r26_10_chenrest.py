"""Ronde 26, idee 10: het 4 %-overschot van de Chen-komeet (23.9) en de 2–3 % van de tweede-orde-komeet (22.9) — driver voor code/r26_10_chenrest.c.
Per band (2n ≈ 10⁶, 3·10⁶, 9,8·10⁶; 40 even 2n in stap 14) de verhouding gemeten/verwacht voor drie verwachtingen: (a) constante dichtheden bij n (23.9),
(b) convolutie van lokale dichtheden Σ_{oneven r} ρ_p(r)ρ_s(2n−r), (c) convolutie × restklasseproduct ∏_{ℓ≤101} h_ℓ(2n mod ℓ) × staart (singuliere reeks met de
gewogen klasse-0-fracties f₀(ℓ) van de semipriemen). Bekende theorie: HL-singuliere reeks, Chen 1973; nieuw is de ontleding van het overschot in convolutie- en restklasse-aandeel."""
import os, subprocess, time, math
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..'); t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
if not os.path.exists('results/r26_10_raw.txt'):
    subprocess.run(['gcc', '-O2', '-o', 'code/r26_10_chenrest', 'code/r26_10_chenrest.c', '-lm'], check=True)
    open('results/r26_10_raw.txt', 'w').write(subprocess.run(['./code/r26_10_chenrest'], capture_output=True, text=True).stdout)
rows = []; kop = []
for line in open('results/r26_10_raw.txt'):
    if line.startswith('#'): kop.append(line.strip()); continue
    a, b = line.split('|'); t = a.split(); u = b.split()
    rows.append((int(t[0]), int(t[1]), float(t[2]), float(t[3]), float(t[4]), float(t[5]), int(u[0]), float(u[1]), float(u[2]), float(u[3]), float(u[4])))
P("# Ronde 26 idee 10: overschot van de Chen-komeet R_c (priem + semipriem) en de tweede-orde-komeet R₂ (semipriem + semipriem) ontleed (code/r26_10_chenrest.c)")
for k in kop: P(k)
def stats(vals):
    n = len(vals); m = sum(vals) / n; sd = math.sqrt(sum((v - m) ** 2 for v in vals) / (n - 1)); return m, sd / math.sqrt(n)
P(f"\n{'band 2n':>10} {'N':>3} | R_c/E_const {'':>6} R_c/E_conv {'':>7} R_c/E_full {'':>7} resfac | R₂/E_const {'':>7} R₂/E_conv {'':>8} R₂/E_full {'':>8} resfac")
for c in (1000000, 3000000, 9800000):
    sel = [r for r in rows if abs(r[0] - c) < 400]
    rc = [stats([r[1] / r[i] for r in sel]) for i in (2, 3, 4)]; r2 = [stats([r[6] / r[i] for r in sel]) for i in (7, 8, 9)]
    fc = stats([r[5] for r in sel]); f2 = stats([r[10] for r in sel])
    P(f"{c:>10} {len(sel):>3} | " + ' '.join(f"{m:.4f} ± {e:.4f}" for m, e in rc) + f"  {fc[0]:.3f} | " + ' '.join(f"{m:.4f} ± {e:.4f}" for m, e in r2) + f"  {f2[0]:.3f}")
# spreiding per 2n: hoe goed voorspelt E_full de individuele waarden (relatieve sd)
for naam, i_r, i_e in (('R_c', 1, 4), ('R₂', 6, 9)):
    rel = [r[i_r] / r[i_e] for r in rows]; m, e = stats(rel); sd = math.sqrt(sum((v - m) ** 2 for v in rel) / (len(rel) - 1))
    pois = math.sqrt(sum(1 / r[i_r] for r in rows) / len(rows))
    P(f"{naam}: over alle {len(rows)} 2n gemeten/E_full = {m:.4f} ± {e:.4f}, relatieve spreiding per 2n {sd:.4f} (Poisson-verwachting {pois:.4f})")
# mod-3-klassen apart (klasse 0 van 2n: de band)
P("\nPer klasse 2n mod 3 (gemiddelde gemeten/E_conv en gemeten/E_full), alle banden:")
for cl in range(3):
    sel = [r for r in rows if r[0] % 3 == cl]
    P(f"  2n ≡ {cl} (mod 3): N = {len(sel)}; R_c/E_conv {stats([r[1]/r[3] for r in sel])[0]:.4f}, R_c/E_full {stats([r[1]/r[4] for r in sel])[0]:.4f}; R₂/E_conv {stats([r[6]/r[8] for r in sel])[0]:.4f}, R₂/E_full {stats([r[6]/r[9] for r in sel])[0]:.4f}")
P("\nLezing. Het 'overschot' van 23.9 (R_c/E_const ≈ 1,04) is de convexiteit van de dichtheden: de convolutie Σ ρ_p(r)ρ_s(2n−r) ligt 3–4 % boven 2·2n·ρ_p(n)ρ_s(n) omdat 1/ln t bij kleine r groot is,")
P("en met de convolutie alleen is de verhouding al 0,98–1,00 (band 9,8·10⁶: 1,08 door de klassenmix van de steekproef). Het restklasseproduct is per klasse 2n mod 3 ≈ 1,27 (3 | 2n) of ≈ 0,89 (anders),")
P("gemiddeld ≈ 1, en maakt de voorspelling per 2n goed: gemeten/E_full = 1,002 ± 0,001 (R_c) en 1,001 ± 0,001 (R₂) over 120 waarden, alle drie klassen binnen 0,5 %; de resterende spreiding per 2n")
P("(1,2–1,5 %, nog 3× de Poisson-ruis 0,4 %) zijn de restklassen ℓ > 101 en tweede-orde-effecten. Het overschot verdwijnt dus volledig; de 2–3 % van 22.9 (R₂) evenzo. Lokale dichtheden uit blokken van 2¹⁶.")
P(f"\nrekentijd analyse {time.time()-t0:.1f} s (C-deel: zie kop)")
open('results/r26_10.txt', 'w').write('\n'.join(out) + '\n')
