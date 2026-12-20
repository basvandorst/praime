# Plan ronde 22 — 10 ideeën, voortbouwend op ronde 21 (nacht 6–7 dec 2026)

Status: UITGEVOERD (alle 10 ideeën, zie BEVINDINGEN.md Ronde 22)

Zelfde werkwijze en testsets als PLAN_RONDE19.md. Bouwt voort op: γ = 2 is de grens voor sepárabele machten (21.2) — maar niet-separabele
symmetrische polynomen omzeilen dat; DLP 3,3× met trage scan en Gauss ~F^2,7 (21.4, 21.5); rho 48 µs in D (21.3); wiel-Cramér verklaart het veld,
≈ 0,01 bit rest (21.7, 21.10); tweelingfamilie (−1, −5) (21.9); tweede-orde-komeet (21.8). Code code/r22_XX_*.py/.c, uitvoer results/r22_XX.txt,
samenvatting ≤ 3 zinnen in scratchpad r22_pXX.md. Geen numpy. Bekende theorie benoemen; mislukte claims eerlijk.

## Front 1 — rechte lijn: niet-separabele assen
1. **Het Pythagoras-paar.** Elke stip is een primitieve Pythagoras-drietal (m, 2ab, a² + b²): (a² + b²)² − (2ab)² = m². In de assen X = (2ab)², Y = (a² + b²)²
   ligt een m-venster tussen Y = X + M² en Y = X + (M + W)², rechte evenwijdige randen, relatieve breedte ∝ W/M³ (γ = 3?). Meet w(M), |ρ|, en de
   ontaardingstoetsen van 21.1 (wig-verhouding, variantie-aandeel van de 1 % verste punten) voor N = 1000 bij M = 10³ … 3·10⁵; eerste 100 en puzzelrijen.
2. **De toren van identiteiten.** Met F_n = ((a+b)ⁿ + (a−b)ⁿ)/2 en G_n = ((a+b)ⁿ − (a−b)ⁿ)/2 geldt F_n² − G_n² = mⁿ (n = 1: (a, b); n = 2: Pythagoras).
   Assen (G_n², F_n²): leid γ(n) = n + 1 af, meet n = 1 … 4, en toets de ontaarding: is dit echte rechtheid of dynamisch-bereik-ontaarding (zoals hogere
   machten in 19.1)? Formuleer de eerlijke conclusie van front 1: welke maat is zinvol en wat is dan het optimum?

## Front 2 — goedkoopste f
3. **Gestructureerde Gauss.** Voor de eigen SIQS-matrix (54 en 60 cijfers, uit code/siqs.py): verwijder singletons, doubletons en merge zware kolommen
   vóór de dichte Python-eliminatie; meet matrixgrootte en tijd tegen de huidige Gauss; extrapoleer naar 100 cijfers (13 min nu) en naar F×2.
4. **C-scan voor kandidaten.** Trial-division/resieving van zeefkandidaten in C (ctypes) i.p.v. Python; meet rel/s voor de modi A/B/C (enkel/dubbel grote
   priemen) van 21.5 op 60 cijfers; nieuwe voorspelling voor 84 en 100 cijfers (zeeftijd én algebra).
5. **Rho sneller.** Brent-rho met batch-ggd (per 50–200 stappen), Montgomery-vermenigvuldiging en 2 parallelle startwaarden; ns per iteratie en µs in
   regime D tegen de 12,7 ns / 48 µs van 21.3; optimale B1 van een p−1-voorloop over de echte Dickman-kans van p−1-gladheid.
6. **Kaart 30–38 cijfers gemeten.** Met code/r20_04_ecm (128-bit): voor N van 30, 34, 38 cijfers en p = 10⁸ … 10¹⁷ gemeten tijden van rho, ECM en SIQS
   (code/siqs.py); de echte grenzen rho/ECM/SIQS als functie van (cijfers, θ) tegen de fit van het fasediagram 20.5; corrigeer het beeld 14 waar nodig.

## Front 3 — structuur in het veld
7. **Het restgeheugen van 0,01 bit.** Nulmodellen met wiel mod 30, 210, 2310 (Granville-Cramér): verdwijnt het resterende geheugen I(p_k; p_{k+j}) als het
   wiel groeit? Idem voor de reeksstatistiek (lengte 6–8) en gat 6 / gat 2 van 19.8: hoeveel wiel is nodig om alle veldstatistieken te reproduceren?
8. **Tweelingfamilies als priemconstellaties.** Alle (Δp, Δq) met |Δ| ≤ 30 waarvoor (p + Δp)(q + Δq) − pq = 2 een lineaire familie q = (αp + β)/γ geeft;
   per familie het aantal tweelingen ≤ 3·10⁵ en de Hardy–Littlewood-verwachting van de constellatie (p, p + Δp, q, q + Δq); welke families dragen 90 %?
9. **Tweede-orde-komeet tot 10⁷.** R(2n) via bigint-kwadraat van de indicator tot 10⁷ (ook kwadraten p² meetellen én apart): zijn er uitzonderingen boven 82;
   groei van min R(2n); banden mod 3, 5, 7 tegen de klassenfracties; vergelijk met Chen (priem + semipriem, bekend).
10. **Het veld in de Berggren-boom.** Elke stip is een primitief Pythagoras-drietal (m, 2ab, a² + b²) met oneven been m semipriem; bepaal voor de
    13 861 stippen diepte en pad (drie matrices) in de Berggren-boom; verdeling tegen alle primitieve drietallen met oneven been < 10⁶; zitten semipriem-
    benen dieper, ondieper of gelijk? Puzzelrijen: (15, 8, 17), (21, 20, 29), (39, 80, 89), …
