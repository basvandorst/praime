# Plan ronde 20 — 10 ideeën, voortbouwend op ronde 19 (nacht 6–7 dec 2026)

Status: UITGEVOERD (alle 10 ideeën, zie BEVINDINGEN.md Ronde 20)

Zelfde werkwijze en testsets als PLAN_RONDE19.md (lijst_13861.json, 7 puzzelrijen m = 15, 21, 39, 65, 91, 115, 209, oneven semipriemen ≤ 3·10⁵).
Bouwt voort op: w = W/(2(a_max² − a_min²)) (19.2), goedkoopste methode = functie van θ (19.5), rho/SIQS-kruising 29 cijfers (19.5),
RSA-100-fit (19.6), sub-Poisson door 3-vouden (19.8), kwadratische labels (19.9). Code code/r20_XX_*.py/.c, uitvoer results/r20_XX.txt,
samenvatting ≤ 3 zinnen in scratchpad r20_pXX.md. Geen numpy. Bekende theorie benoemen; mislukte claims eerlijk.

## Front 1 — rechte lijn
1. **Schaalwet per as-paar.** Voor vensters van N = 1000 opeenvolgende semipriemen bij M = 10³, 3·10³, 10⁴, 3·10⁴, 10⁵, 3·10⁵: strookbreedte w(M)
   voor (b, a), (b², a²), (ln p, ln q), (√b, √a), (a⁴, b⁴), (θ, ln m-vrij: (ln p, ln(a+b))) e.a. uit de census-top; fit w ∝ M^{−γ}; afleiden: (b, a) γ = ½
   (sagitta van de hyperbool), (b², a²) γ = 2 (minus ln M); welke exponent is de beste haalbare zonder m in de assen?
2. **Rechtste pad door het veld.** Minimaliseer de totale draaihoek van een polylijn door de eerste N stippen (N = 100, 1000): p-rij-volgorde, kolom,
   θ-gesorteerd, gretig-kleinste-hoek, en een 2-opt-verbetering; vergelijk met m-volgorde (2,1–2,3 rad) en willekeurig (2,1); ondergrens?
3. **Collineariteitscensus voor de makerrijen.** Hoeveel van de 1560 as-paren (ronde 19.3, zonder m) leggen de 5 makerrijen exact (of op 1 % na) op één
   rechte, tegenover willekeurige vijftallen uit het veld van dezelfde grootte? Idem 7 rijen. Is de makerkeuze "rechter" dan toeval?

## Front 2 — goedkoopste f
4. **ECM-licht in C.** Montgomery-kromme stage 1 (+ eenvoudige stage 2) voor p = 10⁷ … 10¹³ (q ≈ 10·p tot 10⁴·p); meet seconden en kromme-aantal;
   waar kruist ECM Pollard–Brent-rho (theorie exp(√(2 ln p ln ln p)) tegen √p)? Regime D (p ≈ 10⁷) en de ladder hyperbool → rho → ECM → SIQS.
5. **Fasediagram van de goedkoopste methode.** Over (log₁₀ m, θ) voor m = 10¹⁰ … 10⁶⁰: gemeten stapkosten (19.5, idee 4) en stapformules (hyperbool
   d ≈ m(cosh θ − 1)/(2√m)… exact: a − ⌈√m⌉, rho 4√p, proefdeling π(p), Lehman m^{1/3}, SIQS-fit L_m[½, 1,05], ECM uit idee 4); beeld
   results/beelden/14_fasediagram.png met de 26 RSA-getallen en de 7 puzzelrijen als punten.
6. **RSA-100: voorspelling bijstellen en zeefrendement.** Nieuwe meetpunten uit results/siqs_rsa100.txt (verwacht ~15 000 s); herfit; relaties per
   polynoom tegen de Dickman-verwachting (u = ln(M·√N·…)/ln F, bekende theorie); hoeveel procent van de zeeftijd gaat in polynoomwissels?
   Verificatieplan klaarzetten (p·q = N, f, b, d, r) als script code/r20_06_check.py dat na afloop draait.
7. **Kostenladder op deze machine, 20–100 cijfers.** Tabel t(cijfers) voor RSA-formaat: gemeten (rho ≤ 24, SIQS 30–84, RSA-100-voorspelling) en de
   literatuur (YAFU 108–158 s, CADO 286 s voor RSA-100): implementatiekloof als factor en als cijfers; waar zou GNFS op deze machine winnen?

## Front 3 — structuur in het veld
8. **Lagen van de variantie.** Splits de semipriemtelling in vensters H naar kleinste priem p (3q, 5q, 7q, …); variantie per laag (= priemvariantie op
   lengte H/p) en kruiscovarianties tussen lagen: is de sub-Poisson-ratio ½ puur de som van onafhankelijke priemlagen, of correleren lagen (bv. via 3-vouden)?
9. **Omgekeerde Chebyshev-bias.** Tel oneven semipriemen ≤ 3·10⁵ (en ≤ 10⁷ als het in 60 s kan) per restklasse mod 3, 4, 5, 7, 8, 12: kwadraatresten
   tegen niet-resten. Priemen favoriseren niet-resten (Chebyshev); producten van twee niet-resten zijn resten, dus semipriemen zouden resten favoriseren
   (bekend als bias van λ/Liouville-type, Rubinstein–Sarnak). Grootte van de bias, teken, en in het veld (a, b): welke lijnen a ≡ ±b (mod ℓ) zijn vol?
10. **Overgangsmatrix van de kleinste priem.** Voor opeenvolgende oneven semipriemen m_k, m_{k+1} ≤ 3·10⁵: matrix P(p_{k+1} | p_k) voor p ∈ {3, 5, 7, 11, 13, ≥17};
    vergelijk met het product van marginalen; wederzijdse informatie in bits; verklaring via minimale afstanden (3q en 3q′ ≥ 6 uit elkaar); hetzelfde voor
    de tweelingen (m, m+2): welke (p, p′)-combinaties komen voor en welke zijn verboden?
