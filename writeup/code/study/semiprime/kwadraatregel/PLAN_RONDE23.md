# Plan ronde 23 — 10 ideeën, voortbouwend op ronde 22 (nacht 6–7 dec 2026)

Status: UITGEVOERD (alle 10 ideeën, zie BEVINDINGEN.md Ronde 23)

Zelfde werkwijze en testsets als PLAN_RONDE19.md. Bouwt voort op: lokale rechtheid als zinvolle maat (22.2); resieving als enige weg uit de
hits()-vloer (22.4); gestructureerde Gauss ×2 (22.3); rho-bodem 37 µs (22.5); tweelingoverschot 17 % = HL (22.7); tweede-orde-komeet zonder
singuliere reeks (22.9). Code code/r23_XX_*.py/.c, uitvoer results/r23_XX.txt, samenvatting ≤ 3 zinnen in scratchpad r23_pXX.md. Geen numpy.
Bekende theorie benoemen; mislukte claims eerlijk.

## Front 1 — rechte lijn (slotstukken onder de lokale maat)
1. **Eindrangschikking onder de lokale maat.** Definieer de lokale relatieve afwijking δ = max en gemiddelde |residu|/(lokale schaal) t.o.v. de rechte
   Y = X + c̄ voor een m-venster; rangschik alle census-paren van 19.3, de toren n = 1 … 4, exponentiële assen en (ln p, ln q) voor N = 1000 bij
   M = 10⁴ en 10⁵ en voor de eerste 100; beeld results/beelden/16_drie_assen.png met (b, a), (b², a²) en het Pythagoras-paar naast elkaar (zelfde venster).
2. **Kegelsnede door de makerrijen.** Door 5 punten (f, b) gaat precies één kegelsnede; bepaal haar voor de 5 makerrijen (exact, in breuken), haar type,
   en toets of rijen 6 en 7 (14, 9), (15, 4) en de voorspelde rij (6, 1) erop liggen; herhaal in (√m, f), (p, q) en (ln p, ln q); vergelijk met toevalsvijftallen.

## Front 2 — goedkoopste f
3. **Resieving in C.** Vervang hits() door een tweede zeefpas die per kandidaat de delende priemen registreert (O(zeef) i.p.v. O(F·kandidaten));
   meet µs per kandidaat en rel/s voor de modi A/B/C van 21.5 op 60 cijfers; nieuwe eerlijke voorspelling voor 84 en 100 cijfers (zeef + algebra).
4. **Blok-Lanczos of Wiedemann in zuivere Python.** GF(2)-oplosser met bit-gepakte ints op de gestructureerd gereduceerde matrix van 22.3
   (54 en 60 cijfers); tijd tegen dichte Gauss; extrapolatie 100 cijfers en F×2; is de algebra dan verwaarloosbaar?
5. **Drietraps-portefeuille in regime D.** p−1 (B1 ≈ 700) → p+1 (klein B1) → ECM met 1–2 krommen (kleine B1) → twee-ketens-rho: zoek met de
   Dickman-kansen de verwachte tijd per volgorde en meet op 200 getallen; komt het onder 36,6 µs? Idem voor q/p = 100 en 10⁴ (regime B).
6. **De haarlijn van de hyperbool.** Exacte kruising hyperbool (C, wiel) / beste rho uit 22.5 als functie van m = 10¹², 10¹⁴, 10¹⁶, 10¹⁸ (64-bit) en
   10²⁰, 10³⁰ (128-bit, rho 56 ns): r* − 1 en d* per m; fit r* − 1 = c·m^{−γ} tegen 14·m^{−1/8} (ronde 16.6); hoeveel semipriemen vallen er in de haarlijn (N₀-wet 17.10)?

## Front 3 — structuur in het veld
7. **Singuliere reeks voor semipriem-tweelingen.** Leid de Hardy–Littlewood-achtige voorspelling af voor #{m ≤ x : m, m+2 beide oneven semipriem}
   als som over paren (p, p′) van paarcorrelaties (q, (p q + 2)/p′) met de singuliere reeks van die lineaire vorm; vergelijk met 17 234 (≤ 3·10⁵) en met het
   wiel-model 14 693; verklaart dit de 17 % volledig? Idem reeksen van lengte 3 (2376 tegen 1979).
8. **Waar zit het restgeheugen?** Per cel (p, p′) van de overgangsmatrix: gemeten minus wiel-2310-model (5–10 trekkingen); welke cellen dragen de
   0,0047 bit — (3, 3) via priemtweelingen (3q, 3q + 6), (3, 5)/(5, 3) via q en (3q + 2)/5, …? Toets: zijn de opeenvolgende semipriemen 3q, 3q′ met
   q′ = q + 2 (priemtweelingen) precies het overschot?
9. **Chen-komeet.** R_c(2n) = #{2n = priem + oneven semipriem} tot 10⁷ via FFT (code van 22.9); kleinste 2n zonder schrijfwijze; banden mod 3, 5 tegen
   een gemengde heuristiek (priem mijdt 0 mod ℓ, semipriem bijna niet); vergelijk met Goldbach- en tweede-orde-komeet; Chen 1973 benoemen.
10. **Geheugenloosheid van het veld in de kolomvolgorde.** Lees het veld kolom voor kolom (a oplopend, binnen de kolom b oplopend) en meet de
    overgangsmatrix en wederzijdse informatie van p (= a − b) van opeenvolgende stippen, en van de kolomtelling G(a) → G(a+1) (lag-correlaties);
    vergelijk met de m-volgorde (0,042 bit) en het wiel-model; welke leesvolgorde van het veld heeft het meeste geheugen en waarom?
