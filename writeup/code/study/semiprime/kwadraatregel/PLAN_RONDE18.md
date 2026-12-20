# Plan ronde 18 — 10 nieuwe ideeën (6 dec 2026)

Status: UITGEVOERD (zie BEVINDINGEN.md, Ronde 18; alle 10 ideeën uitgevoerd en gevalideerd)

Aanpak: 5 agenten, elk 2 ideeën; elk idee < 30 s rekentijd, Python (of C); testen en valideren op het veld
results/lijst_13861.json (alle paren oneven priemen < 1000, rijen [a,b,m,p,q,flag], flag 0 = geplakte lijst), de 7 puzzelrijen
(m = 15, 21, 39, 65, 91, 115, 209) en waar zinvol alle oneven semipriemen tot 10⁵. Bekende theorie mag, maar eerlijk zo benoemen.
Uitkomst per idee: ≤ 3 zinnen (uitkomst + formule + wat nieuw is) in scratchpad r18_pXX.md, code in code/r18_XX_*.py, uitvoer in results/r18_XX.txt.

1. **Priemen plotten in het kwadraatrooster.** In (x, y) = (b², a²) ligt m op de rechte y = x + m; het aantal roosterpunten op die rechte is τ(m)/2
   (delerparen). Priemen = rechten met precies één punt. Toets exact tot 10⁵ en maak een beeld (code/raster_png.py Img-klasse).
2. **Hardy–Littlewood voor kolommen én rijen.** Kolom a = aantal Goldbach-splitsingen G(a) van 2a; rij b = aantal priemparen met verschil 2b.
   Voorspel beide met de singuliere reeks (2C₂ ∏(ℓ−1)/(ℓ−2)) · a/ln²a resp. · x/ln²x; fout per restklasse mod 3, 5. Bekende theorie, hier getoetst.
3. **Fourier van de Goldbach-komeet.** DFT van G(a), a ≤ 450: pieken bij frequenties 1/3, 1/5, 1/7; amplitudes vergelijken met 1/(ℓ−2).
4. **2D-autocorrelatie van het stippenveld.** Tel paren stippen per verschuiving (Δa, Δb); top-10 ↔ priemgatparen (Δp, Δq) = (Δa−Δb, Δa+Δb);
   ruiten = (1,±1); verwachting: (3,3)/(3,−3) ↔ gat 6 het sterkst.
5. **Zeefconvergentie.** Toegestane cellen volgens masker mod 2·3·5·7·11·13 (a ≢ ±b mod ℓ tenzij ℓ | m); bezettingsgraad als functie van ℓ_max,
   en bezetting van toegestane cellen als functie van a (verwacht ∝ 1/ln²a).
6. **Padlengte-vergelijking.** Lengte van het pad door de eerste N stippen op volgorde m, versus p-rijen, kolommen en gretige dichtstbijzijnde-buur;
   verhouding en schaalgedrag met N (100 … 10 000). Hoe niet-lokaal is de m-ordening?
7. **Goldbach-prior voor de puzzel.** Gegeven m: kandidaten a ∈ [⌈√m⌉, (m+9)/6]; weeg met HL-voorspelling G̃(a) (geen ontbinding nodig) versus
   uniform; meet rang van de ware a en gewonnen bits over alle oneven semipriemen ≤ 10⁵.
8. **Fermat-wiel in het kwadraatrooster.** Op y = x + m moeten x en y kwadraten zijn; kwadraatresten mod 2^k, 3, 5, 7, … laten slechts een fractie
   van de x toe. Meet de overlevingsfractie voor ℓ ≤ 50 (verwacht ∏(ℓ+1)/(2ℓ)); winstfactor; toepassing op d van RSA-100. Bekende techniek, gemeten.
9. **Is de zigzag toeval?** Hyperbolische hoek θ = ½ ln(q/p) van opeenvolgende oneven semipriemen: autocorrelatie θ_k, θ_{k+1}, runs-test op
   tekenwisselingen, verdeling van Δθ. Verwachting: geen geheugen.
10. **Verdeling langs de hyperbool.** Voor m ∈ [M, 2M]: histogram van θ versus de voorspelling ∝ 1/(ln p · ln q) (dp-maat); waar zit de
    massa (kleine p of gebalanceerd)? Puzzelrijen in deze verdeling.
