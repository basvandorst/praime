# Plan ronde 21 — 10 ideeën, voortbouwend op ronde 20 (nacht 6–7 dec 2026)

Status: UITGEVOERD (alle 10 ideeën, zie BEVINDINGEN.md Ronde 21)

Zelfde werkwijze en testsets als PLAN_RONDE19.md. Bouwt voort op: γ → 2 voor (b², a²) en boustrofedon over a = b + p (20.1, 20.2),
ladder hyperbool → rho → ECM → SIQS met kruising rho/ECM bij p ≈ 3·10⁸ (20.4), Dickman-rendement 1,08 en zeef = 82 % kerntijd (20.6),
variantielagen en overgangsmatrix (20.8, 20.10). Code code/r21_XX_*.py/.c, uitvoer results/r21_XX.txt, samenvatting ≤ 3 zinnen in scratchpad
r21_pXX.md. Geen numpy. Bekende theorie benoemen; mislukte claims eerlijk.

## Front 1 — rechte lijn (afronding)
1. **Onverenigbaarheid hyperbool en p-lijn.** Stelling: geen separabele transformatie (φ(b), ψ(a)) maakt zowel de hyperbolen a² − b² = m als de
   lijnen a − b = p recht (alleen affiene afbeeldingen bewaren rechten; affien kan de hyperbool niet rechttrekken). Meet de Pareto-curve in de
   machtsfamilie α ∈ [1, 3]: strookbreedte w van het m-venster tegen de kromming (max. afwijking van de koorde) van de p-lijnen; waar ligt het compromis?
2. **Bewijs van γ = 2.** Leid af dat voor (b^α, a^α) de relatieve strookbreedte van een venster [M, M+W] schaalt als W·M^{−α}·(randfactor) voor α ≤ 2
   en voor α > 2 door kromming begrensd blijft (γ < 2); check numeriek bij M = 10³ … 3·10⁵ met α = 1, 1,5, 2, 2,5, 3 en N = 1000; sluit front 1.

## Front 2 — goedkoopste f
3. **SQUFOF, p−1 en p+1 tegen rho in regime D.** C-implementaties (64-bit) van SQUFOF (met vermenigvuldigers), Pollard p−1 (B1 ≈ 10⁴–10⁵) en
   Williams p+1 voor p ≈ 10⁷, q ≈ 10⁸ (√n ≈ 10¹⁵), 20 getallen; µs per methode en slaagkans; is rho (97 µs) echt de goedkoopste in regime D?
4. **Parameterraster voor de eigen SIQS.** Op 54 en 60 cijfers: F ∈ {×0,5, ×1, ×2} en M ∈ {×0,5, ×1, ×2} rond de huidige keuze (≤ 9 runs, totaal < 60 s;
   60 cijfers duurde 4,85 s); fit t(F, M); extrapoleer de optimale F, M voor 100 cijfers en de verwachte winst t.o.v. F = 30 000, M = 524 288.
5. **Dubbele grote priemen: opbrengstschatting.** In code/siqs.py op 60 cijfers: tel de kandidaten met cofactor < LP² (twee grote priemen) naast de
   enkelvoudige partiëlen; schat met union-find het aantal extra cykels (relaties) bij gelijk zeefwerk; verwachte versnelling voor 84 en 100 cijfers
   (literatuur: factor 2–2,5, Lenstra–Manasse 1994 [bekend]).
6. **Zeefprofiel en RSA-100-update.** In de eigen SIQS op 60 cijfers: relatie-opbrengst als functie van |x|/M (bakken van 0,1): is M te groot
   (opbrengst zakt naar de randen als ln) en wat zou een kleinere M met meer polynomen opleveren? Grote-priem-verdeling van de partiëlen
   (welke LP-grootte combineert het vaakst). Plus het nieuwste meetpunt van results/siqs_rsa100.txt in de fit van 20.6.

## Front 3 — structuur in het veld
7. **Geheugen over meer lags.** I(p_k; p_{k+j}) voor j = 1 … 30 over de 52 682 oneven semipriemen ≤ 3·10⁵; vervalvorm (exponentieel? machtswet?);
   vergelijk met een nulmodel: per laag p willekeurige "priemen" met dichtheid 1/ln x en de minimale afstand 2p (uitsluiting) — verklaart de
   uitsluiting alle 0,042 bit of blijft er geheugen over dat uit priemcorrelaties komt?
8. **Het veld van tweede orde.** Paren oneven semipriemen (m, m′) in dezelfde coördinaten A = (m + m′)/2, B = (m′ − m)/2: kolomtelling R(2n) =
   aantal schrijfwijzen 2n = m + m′ (Goldbach voor semipriemen) tot 2n = 3·10⁵; kleinste even getal zonder schrijfwijze; vorm van de "komeet" tegen
   een heuristiek ∝ 2n·(ln ln 2n/ln 2n)² en restklassefactor mod 3; vergelijk de banden met de priem-komeet.
9. **Tweelingen in (a, b).** Voor alle tweelingen (m, m + 2) ≤ 3·10⁵: Δa, Δb en de euclidische afstand tussen hun stippen; de dichtste tweeling in (a, b);
   verdeling van Δθ tegen generieke opeenvolgende paren; welke (p, p′)-combinaties liggen het dichtst; de puzzelrij 91 (91, 93) en 15 (15, ?) erin.
10. **Nulmodel voor het veld.** Vervang de priemen < 1000 door een Cramér-trekking (zelfde dichtheid, oneven, geen 1) en bouw het veld opnieuw
    (10 trekkingen): vergelijk kolomtelling-spreiding, aantal lege kolommen, ruiten (1,±1), autocorrelatie-top (3,−3), reeksstatistiek van opeenvolgende
    semipriemen en het aantal d = 0-stippen met het echte veld; welke kenmerken van het echte veld zijn níét door het Cramér-model te halen (dus echte
    priemcorrelaties), en welke wel?
