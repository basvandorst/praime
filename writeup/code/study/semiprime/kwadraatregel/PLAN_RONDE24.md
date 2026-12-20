# Plan ronde 24 — 10 ideeën, voortbouwend op ronde 23 (nacht 6–7 dec 2026)

Status: UITGEVOERD (alle 10 ideeën, zie BEVINDINGEN.md Ronde 24)

Zelfde werkwijze en testsets als PLAN_RONDE19.md. Bouwt voort op: (ln p, ln q) wint lokaal (23.1); DLP onrendabel door priem-cofactoren (23.3);
Lanczos (23.4); haarlijn-telling (23.6); HL-singuliere reeks voor semipriemparen klopt op 2 % en het wiel-Cramér-model telde dubbel (23.7, 23.8).
Code code/r24_XX_*.py/.c, uitvoer results/r24_XX.txt, samenvatting ≤ 3 zinnen in scratchpad r24_pXX.md. Geen numpy. Bekende theorie benoemen;
mislukte claims eerlijk.

## Front 1 — rechte lijn (definitief slot)
1. **Globaal tegen lokaal: (ln p, ln q) versus (b², a²).** Voor vensters N = 1000 bij M = 10³ … 3·10⁵ en voor de eerste 100/1000: beide maten (PCA-breedte w en
   δ_max, δ_mediaan) voor beide paren plus (b, a); schaalwetten (ln-paar: w ∝ W/(M ln M)?, δ ∝ W/M); beeld results/beelden/17_log_tegen_kwadraat.png;
   formuleer de eindconclusie van front 1 in één alinea met beide optima en waarom ze verschillen.
2. **Wat is de lijn waard?** De strook in (ln p, ln q) is "ken m"; de positie op de lijn is θ. Bereken H(θ | m ∈ venster) in bits met de half-discrete
   θ-verdeling (18.10) voor M = 10³ … 10¹⁵ en vergelijk met log₂(aantal kandidaten a); hoeveel bits over f geeft het "op een rechte liggen" boven m alleen? (verwacht 0)

## Front 2 — goedkoopste f
3. **LP-factor en drempel met de C-pijplijn.** Met code/r23_03_resieve: LP = k·pmax voor k ∈ {3, 10, 30, 100} en zeefdrempel ±2 bits, modi B en C, 60 cijfers;
   rel/s en gecombineerde opbrengst (kwadratisch) → optimale instelling en nieuwe voorspelling 84/100 cijfers; vergelijk met de 71 %-priem-cofactor-diagnose.
4. **Bucket-zeef voor grote priemen.** Prototype in C: priemen > 2¹⁴ via buckets per 64 KB-blok tegen directe zeef; posities/s op M = 2¹⁹ en F = 30 000
   (RSA-100-instelling) en op 60-cijfer-instelling; verwachte winst op de 82 % zeeftijd (20.6).
5. **Hoe vaak valt een echte RSA-sleutel in de haarlijn?** Voor willekeurige p, q van 512 en 1024 bits (10⁵ trekkingen, en analytisch): kans dat
   d = f − ⌈√N⌉ < 10⁹, < 10¹² (haarlijn met budget), en de FIPS-grens |p − q| > 2^{nlen/2−100}; vergelijk met de 26 RSA-getallen en de 172 certificaten
   van 2022 (17.5); formule P(d < D) ≈ … in puzzelcoördinaten.
6. **66 cijfers met de nieuwe pijplijn.** Draai code/siqs.py op een 66-cijferig getal (eerder 16,7 s) met (a) gestructureerde Gauss, (b) Lanczos, (c) C-scan
   modus B, waar integreerbaar zonder siqs.py te breken (kopie code/siqs_v2.py); gemeten versnelling; herziene ladder t(cijfers) en RSA-100-schatting.

## Front 3 — structuur in het veld
7. **Gecorrigeerd nulmodel.** Wiel-Cramér met ontdubbeling (model-semipriemen tellen één keer; alternatief: model-"priemen" ≤ 1000 zijn echte priemen, erboven
   Cramér) en herhaal de 26 veldkenmerken van 21.10, de tweeling- en reeksstatistiek van 22.7 en de lags van 21.7; welke afwijkingen blijven (verwacht: 2C₂-tweelingtekort
   bij priemen en gat 6)?
8. **Paarcorrelatie van semipriemen.** g(h) = #{m, m+h beide oneven semipriem ≤ 3·10⁵}/verwacht voor h = 2, 4, …, 60; HL-achtige voorspelling per h via de
   singuliere reeks van 23.7 (som over (p, p′) van de lineaire vorm p′q′ − pq = h); vergelijk de gatvoorkeuren 2 : 6 : 12 van 19.8.
9. **Variantie uit paarcorrelatie.** Var/gem ≈ ½ (19.8) afleiden uit g(h): Var(H) = ρH + 2ρ²Σ_{h<H}(H − h)(g(h) − 1); vergelijk voorspeld met gemeten voor
   H = 10 … 5000; hoeveel van de sub-Poisson komt uit h ≤ 10 (uitsluiting) en hoeveel uit de staart?
10. **Klasse 0 en de banden.** Aandeel van oneven semipriemen ≡ 0 (mod ℓ) voor ℓ = 3, 5, 7 als functie van x tot 5·10⁹ (C-zeef van 20.9): voorspelling
    1/(ℓ·(ln ln x + c)) ... exact: π(x/ℓ)/S(x); leid de bandverhouding van de tweede-orde-komeet (22.9: 1,143 mod 3) analytisch af uit dat aandeel en vergelijk
    bij 3·10⁵ en 10⁷; wat wordt het bij 10³⁰ (convergeert de komeet naar vlak)?
