# Plan ronde 28 — 10 ideeën, voortbouwend op ronde 27 (nacht 6–7 dec 2026)

Status: UITGEVOERD (alle 10 ideeën, zie BEVINDINGEN.md Ronde 28)

Zelfde werkwijze en testsets als PLAN_RONDE19.md. Bouwt voort op: relatie-opbouw als resterende Python-kost (27.5); struct-Gauss ~F^2,3 remt grotere F (27.4);
exacte autocorrelatie-identiteit (27.7); kruiscovariantie tussen lagen (27.10); Markov 31 % (27.8); D₁ gesloten, c₂ numeriek (27.9).
Code code/r28_XX_*.py/.c, uitvoer results/r28_XX.txt, samenvatting ≤ 3 zinnen in scratchpad r28_pXX.md. Geen numpy. Bekende theorie benoemen;
mislukte claims eerlijk.

## Front 1 — slot
1. **RSA op de makerlijn.** De 26 ontbonden RSA-getallen (results/r17_09.txt, rsa_punten.json) in (ln N, ln f): |ρ|, helling, δ_max; hun h = ln cosh θ
   tegenover de puzzelrijen en tegenover willekeurige semipriemen van dezelfde grootte (percentiel); conclusie in één zin: zitten sleutelmakers en
   puzzelmaker op dezelfde onderlijn, en wat zegt dat (niets over f, wel over de keuze "gebalanceerd")?

## Front 2 — goedkoopste f
2. **Relatie-opbouw in C.** Breng exps-boekhouding, limbs en process_all (31 % Python in 27.5) naar C: kandidaten → volledige relatie (factorvector als
   bitmasker + grote priem) in één aanroep; meet ms/polynoom en rel/s op 60 en 66 cijfers tegen siqs_v2; nieuwe RSA-100-schatting.
3. **Dichte GF(2)-eliminatie in C.** Bit-gepakte uint64-rijen, gestructureerde voorreductie (22.3) en daarna dichte eliminatie in C ("vier Russen" mag);
   tijd voor de 60-cijfer-matrix en voor een synthetische 20k×20k en 30k×30k (RSA-100-formaat, dichtheid als gemeten); daarmee: wat kost F × 2 bij 100 cijfers
   nu echt, en wat wordt de RSA-100-schatting met F × 2 (zeefwinst 31 % uit 21.4/27.4)?
4. **Eindtabel kosten per cijferlengte.** Eén tabel 20 … 100 cijfers voor RSA-formaat: rho (C), ECM (C, Python), SIQS v1 gemeten, v2 gemeten/geprojecteerd,
   v3 (idee 2+3) geprojecteerd, literatuur (YAFU, CADO); verhoudingen en de "implementatiekloof" per cijferlengte; alle bronnen met rondenummer.
5. **Hyperbool bit-parallel.** 8 of 64 kandidaatposities per 64-bit woord met QR-tabellen (bitmaskers mod 64·3·5·7·11·13 als in 15.6) in C: stappen/s tegen
   de 0,8–1,2 ns/stap van 19.5/23.6; verschuift de haarlijn r* (23.6) en met hoeveel (r* − 1 ∝ snelheid^{−1/2}?)?

## Front 3 — structuur in het veld
6. **Kruiscovariantie: echt of artefact?** Herhaal 27.10 met (a) de lagen onderling verschoven (laag 5 over een offset Δ ≫ H): covariantie moet verdwijnen,
   (b) priemtellingen in de disjuncte bereiken [x/3, (x+H)/3] en [x/5, (x+H)/5] rechtstreeks (zonder semipriemen), (c) detrending op li versus lokaal gemiddelde;
   welke covariantie overleeft alle drie? Zo ja: zoek de schaal (H/p) waarop ze maximaal is.
7. **Drie-punts-statistiek van het veld.** Tel drietallen stippen met verschuivingen (Δ₁, Δ₂) voor de 20 vaakste paren; voorspel exact uit priem-drietal-
   tellingen met de ordeningsregel van 27.7; afwijkingen alleen door de rand? Zijn er configuraties (bv. gelijkzijdige ruiten) die boven de voorspelling liggen?
8. **Tweede-orde Markov en de gatenstaart.** Hazard op (klasse mod 30, vorige gatlengte-klasse) uit de zeef van 26.7/27.8 over [10⁸, 6·10⁸): verklaart dat
   méér dan 31 % van de extra staarthelling 1,185 × ρ/2; wat is de kleinste Markov-orde die de staart binnen 5 % reproduceert?
9. **c₂ in gesloten vorm.** De 1/L-term van D₁(x): c₂ = −2,551 (27.9) numeriek op 4 cijfers verfijnen en toetsen tegen combinaties van E₁, E₂ = Σ ln²p/(p(p−1))-type
   constanten, γ, ln 2, ζ′/ζ-waarden; identificatie of eerlijke "geen".
10. **Riemann-nulpunten in S(x).** Rest S(x) − (li-model) over x = 10⁶ … 5·10⁹ (C-telling in 2000 logaritmische punten); normeer met √x/ln x en neem de
    Fourier-transformatie in ln x: piek bij t = 14,13 (eerste nulpunt) en 21,02? Amplitude tegen de verwachting Σ_p x^{½}/(p^{½} ln x)·…; bekend voor π(x)
    (expliciete formule), hier voor semipriemen gemeten.
