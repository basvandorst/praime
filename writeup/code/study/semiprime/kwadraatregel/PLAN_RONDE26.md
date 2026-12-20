# Plan ronde 26 — 10 ideeën, voortbouwend op ronde 25 (nacht 6–7 dec 2026)

Status: UITGEVOERD (alle 10 ideeën, zie BEVINDINGEN.md Ronde 26)

Zelfde werkwijze en testsets als PLAN_RONDE19.md. Front 1 is in (a, b) gesloten (24.1, 25.1: twee optima, MDL gelijk); hier één nieuwe invalshoek in de
oorspronkelijke puzzelcoördinaten (n, f). Bouwt voort op: kleine-priem-variatie 1,3–1,5× (25.3); beslisregel (25.4); HL-k-tupels als nulmodel (25.6);
recordgaten en drift (25.7, 25.9); li-model (25.8); kometenformule met 4 %-rest bij Chen (25.10). Code code/r26_XX_*.py/.c, uitvoer results/r26_XX.txt,
samenvatting ≤ 3 zinnen in scratchpad r26_pXX.md. Geen numpy. Bekende theorie benoemen; mislukte claims eerlijk.

## Front 1 — de puzzel zelf als reeks (n, f)
1. **Rechte in puzzelcoördinaten.** De reeks (n_k, f_k) met n = m², f = a, gesorteerd op n: in (ln n, ln f) geldt ln f = ¼ ln n + ln cosh θ, dus een strook
   van breedte ln cosh θ_max boven de rechte y = x/4. Meet |ρ|, PCA-breedte en δ_max voor de eerste 100, 1000 en alle ≤ 3·10⁵, voor (n, f), (√n, f), (n^¼, f),
   (ln n, ln f) en (ln n, ln(f − n^¼)); de 7 puzzelrijen apart (ρ in (ln n, ln f)?); waar ligt de massa in de strook (θ-verdeling 18.10) en is de ondergrens
   f = n^¼ de "lijn" waar de maker op zat (4 van 5 met d = 0)?

## Front 2 — goedkoopste f
2. **Integratie in siqs_v2.** Kleine-priem-variatie (p < 256 niet zeven, drempel −2,5× logsom) en resieve-grens 4096 in code/siqs_v2.py / r25_sieve.c;
   meet 54, 60, 66 cijfers (één run elk) tegen siqs.py en v2 van 24.6; herziene ladder t(cijfers) en RSA-100-schatting; controleer de factor telkens.
3. **Polynoomselectie.** Kwaliteit van de a-coëfficiënt (afwijking van √(2N)/M) en van de q-factoren in siqs_v2 op 60 cijfers: relaties per polynoom als
   functie van |ln(a/a_ideaal)|; Carrier–Wagstaff-achtige strakkere keuze (bekend) tegen de huidige; winst in rel/s.
4. **ECM in bignum voor 40–60 cijfers.** Python-int Montgomery-ECM (stage 1 + eenvoudige stage 2) voor N van 40, 50, 60 cijfers met p = 10¹⁰ … 10¹⁸
   (q = N/p); ms per kromme en verwachte tijd per p-grootte; kruising ECM/SIQS per cijferlengte gemeten (SIQS 60 cijfers 4,85 s) tegen het fasediagram.
5. **Beslisregel 40–60 cijfers.** Met de tabellen van idee 4 en 22.6/25.4: optimale ladder en budgetten per cijferlengte over de echte p-verdeling;
   verwachte tijd tegen altijd-SIQS; 20 willekeurige semipriemen per lengte echt gedraaid (≤ 60 s totaal, zo nodig alleen 40 en 50 cijfers).

## Front 3 — structuur in het veld
6. **Het veld analytisch uit Hardy–Littlewood.** Voorspel de 26 veldkenmerken van 21.10 (kolom-sd/gem, 3 | a- en 5 | a-verhoudingen, gat 6 / gat 2,
   ruiten (1,±1), autocorrelatietop (3,−3), losse semipriemen, aandeel ≡ 3 mod 6, …) analytisch met HL-constanten en priemtellingen in plaats van simulatie;
   tabel voorspeld/gemeten; welke kenmerken hebben een HL-formule en welke alleen een telling?
7. **Staart van de gatverdeling.** Tot 3·10⁹ (zeef van 25.7): P(gat ≥ g) voor g = 2 … 116 tegen exponentieel exp(−ρg) en tegen een Gallagher-type
   voorspelling met de paarcorrelatie g(h) (24.8); waar wijkt de staart af en is dat de 3-voud-structuur?
8. **Expliciete tweede-orde-formule voor S(x).** Leid S(x) = Σ_{p<q, oneven} 1 = (x/ln x)(ln ln x + M − ½ + O(1/ln x)) exact af (Landau 1909, bekend) met
   de volgende term in 1/ln x; vergelijk tot 5·10⁹ met de C-telling en met het li-model van 25.8; geef S(10³⁰), S(10¹⁰⁰) en de klasse-0-fracties daar.
9. **Lange-dracht-variantie tot 10⁸.** Gesegmenteerde Ω ≤ 2-zeef tot 10⁸ (of 3·10⁸ als < 60 s): gedetrende var/gem voor H = 10³ … 10⁶ in blokken;
   daalt hij door (zoals priemen: Montgomery–Soundararajan H·ln(X/H)/ln X) en met welke exponent? Vergelijk met priemen in dezelfde zeef.
10. **Het 4 %-overschot van de Chen-komeet.** Herbereken de verwachting 2·2n·ρ_p·ρ_s met li-dichtheden en de echte klasse-0-fracties per (p, m)-paar
    (convolutie van de werkelijke dichtheden i.p.v. constanten) tot 10⁷; verdwijnt het overschot? Idem voor de 2–3 % van de tweede-orde-komeet (22.9).
