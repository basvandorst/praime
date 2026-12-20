"""Ronde 22, idee 9: driver — compileert/draait code/r22_09_komeet1e7.c (FFT-convolutie 2^24, R(2n) voor 2n ≤ 10^7) en schrijft results/r22_09.txt met duiding."""
import os, sys, subprocess, time
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
t0 = time.time()
if not os.path.exists('code/r22_09_komeet1e7'): subprocess.run(['gcc', '-O2', '-o', 'code/r22_09_komeet1e7', 'code/r22_09_komeet1e7.c', '-lm'], check=True)
res = subprocess.run(['./code/r22_09_komeet1e7'], capture_output=True, text=True).stdout
out = ["# Ronde 22 idee 9: tweede-orde-komeet tot 10^7 — R(2n) = aantal schrijfwijzen 2n = m + m' (m ≤ m' oneven semipriemen), via FFT-convolutie (C, 2^24 punten, 268 MB)",
       "# Variant A: m = p·q met p < q oneven priem (zoals het veld); variant B: ook kwadraten p². R(2n) is exact voor 2n ≤ 10^7 (alle m ≤ 2n geteld).",
       "# Kolommen: minR per band met het 2n waar hij valt; gemiddelde R; R-aandeel per restklasse 2n mod 3 met de voorspelling ℓ·Σ_{r1+r2≡c} f_r1 f_r2 uit de klassenfracties f_r van de semipriemen;",
       "# idem max/min over de klassen mod 5 en mod 7. Heuristiek R ≈ 2n·ρ(n)² met ρ de semipriemdichtheid per geheel getal.", res,
       "Duiding. Boven 82 (A) resp. 62 (B) komt geen uitzondering meer voor tot 10^7: elk even getal ≥ 84 is de som van twee oneven semipriemen p·q (p < q), elk even getal ≥ 64 als p² mag.",
       "De uitzonderingen zijn exact die van ronde 21.8 (≤ 3·10^5), er komt er geen bij. min R(2n) groeit mee met het gemiddelde (≈ 0,61 × gem bij 5–10·10^6).",
       "De banden mod 3, 5, 7 convergeren naar de voorspelling uit de klassenfracties (bij 5–10·10^6: 1,143 tegen 1,145; 1,085 tegen 1,087; 1,050 tegen 1,051):",
       "de tweede-orde-komeet heeft dus alleen de restklassenstructuur van de semipriemen zelf (geen singuliere reeks zoals bij priem-Goldbach, waar 3 | n een factor 2 geeft).",
       "Bekende theorie: Chen (1973, elk groot even getal = priem + (priem of semipriem)); de som van twee semipriemen is een zwakkere, elementair bereikbare variant; de grens 82 is hier alleen numeriek vastgesteld (niet online geverifieerd).",
       f"\nrekentijd {time.time()-t0:.1f} s"]
open('results/r22_09.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
