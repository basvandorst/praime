# Plan ronde 17: tien nieuwe richtingen (6 december 2026)

Status: UITGEVOERD op 6 dec 2026 (5 agenten); alle tien getest, resultaten in BEVINDINGEN.md "Ronde 17" en results/r17_*.txt (elk < 30 s, idee 8 21 s).
Elk idee < 30 s. Niet herhaald: alles uit rondes 1–16. Na afloop: alle bevindingen gepubliceerd als artifact (webpagina).

1. **Het getal 12.** De makerpriemen {3,5,7,13} zijn precies de oneven priemen p met (p−1) | 12, en precies de oneven priemdelers van 2¹² − 1 = 4095. Toets: voor welke k geeft
   {p oneven priem: p−1 | k} resp. {p | 2^k − 1} een viertal waarvan de zes paren één dubbel b hebben; kans op "alle p−1 delen één getal ≤ 12" onder willekeurige 4-sets;
   gevolg: Pollard p−1 met B = 13 lost alle vijf rijen in één stap op (de rijen zijn maximaal glad).
2. **Hint-economie.** Welke hintbits zijn het meest waard: bits van b (W = b²/(f·2^k), ronde 14), van d = f − ⌈√m⌉ (W = d/2^k), van p (brute 2^{log p − k}), of van p via
   Coppersmith/Howgrave-Graham (halve bits volstaan, polynomiaal; LLL in pure Python, dimensie ≤ 8)? Tabel per regime en RSA-100: bits nodig om onder 10⁹ stappen te komen.
3. **Multiplier-hyperbool.** Hyperbool op k·m (Lehman/Hart): met k ≈ q/p wordt b′ = |q − kp|/2 klein en de fase in r verdwijnt; totale kosten O(m^{1/3}). C-implementatie,
   regimes A–D en raster, vergeleken met rho (ronde 16) en de k = 1-hyperbool; voor de maker is k = 1 optimaal (d ≤ 2).
4. **Modulaire informatie ⊥ grootte.** Stelling: gegeven m mod ℓ is P(f ≡ x mod ℓ) ∝ 1 + χ_ℓ(x² − m), dus I(f mod ℓ; m mod ℓ) ≈ 1 bit per priem ℓ, terwijl I(grootte van b of d;
   residuen) → 0. Exacte entropieën voor ℓ ≤ 50 en CRT-combinaties, empirisch op 10⁶ semipriemen; verklaart de 0,01 bit van ronde 10.
5. **Fermat-aanval in het wild (web).** Zoek de 2022-Fermat-aanval op RSA-sleutels met dichte priemen (printers, CVE-2022-26320), de aantallen, hoe klein r − 1 was, en de FIPS
   186-eis |p − q| > 2^{nlen/2 − 100}: vertaal die naar b en hyperboolstappen d = b²/(2√m) met onze formules.
6. **Minkowski-inproduct tussen rijen.** ⟨(f,b),(f′,b′)⟩ = ff′ − bb′ = (pq′ + p′q)/2 en (ff′ − bb′)² − mm′ = ((pq′ − p′q)/2)²: twee opgeloste rijen geven een opgeloste hyperbool voor
   mm′; bij een gedeelde priem s is het inproduct s·f(rest). Gram-matrix van de makerrijen, rapiditeiten ½ ln(q/p), toets op alle paren van 98 getallen.
7. **Formule-census XL.** Ronde 16: 0 van 50 360 korte formules past de vijf rijen. In C met grotere grammatica (constanten 1–10, machten, log, ⁴√) tot 8–9 knopen: wat is de
   kleinste schijnformule die vijf rijen past, en haalt ze 7 of 98? Minimale beschrijvingslengte van de puzzel.
8. **Vermoeden ronde 14 tot 10⁹.** "Elke f ≥ 4 heeft een priempaar f ± b met b² < 2f − 1": 1670 uitzonderingen tot 10⁷, laatste 1 353 559. Gesegmenteerde zeef in C tot
   f = 5·10⁸: uitzonderingen per decade, laatste uitzondering, heuristische verwachting Σ exp(−c√f/ln²f): eindig of niet?
9. **Alle RSA-getallen in puzzelcoördinaten (web).** Haal de factoren van alle ontbonden RSA-uitdagingsgetallen (RSA-100 … RSA-250), controleer de producten en bereken r, b, d,
   hintbits: welk RSA-getal had de dichtste priemen, en hoeveel hyperboolstappen had elk gekost?
10. **Eerste-stap-wet.** Aantal semipriemen m ≤ X met d = 0 (hyperbool raak in één stap, ⇔ b² ≤ 2⌈√m⌉ − 1): heuristiek N₀(X) ~ c·X^{3/4}/ln²X met c uit Hardy–Littlewood;
    telling tot 10¹² in C, fit van exponent en constante; de maker koos alleen d ≤ 2.
