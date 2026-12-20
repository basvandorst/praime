# Review Ronde 2 — onafhankelijke controle van de 8 "nieuw"-kaarten

Datum: 6 dec 2026. Gecontroleerd: FINDINGS.md sectie "Ronde 2" + "07:40 (CET)" en de kaarten met `cat:'nieuw'`
in `artifact/getalregel-tester.html` (ids herhaling, herhaling2, grondtallen, cosinus, veelhoeken, bitrijtjes, periode2, eenheidswortels).

Eigen code en uitvoer (niets in FINDINGS.md of het artefact gewijzigd):
- `code/review_ronde2.py` → `results/review_ronde2.txt` (python3 -I, alleen standaardbibliotheek): alle 980 oneven semipriemen p<q met n ≤ 5000
  (de 587 uit FINDINGS zijn die met n ≤ 3000), randgevallen, de 07:40-tabel, 30 willekeurige semipriemen met p,q ≤ 10⁵ (n tot 9·10⁹) voor A2,
  30 willekeurige met n ≤ 3·10⁵ voor A, A2, K, X, G, I, en de float-nauwkeurigheid van I aan de JS-grens.
- `code/review_ronde2_js.js`, `code/review_ronde2_js2.js` → `results/review_ronde2_js.txt`: de letterlijke JS-functies uit het artefact (regels 118–294)
  getest met node v22 aan hun opgegeven grenzen.

## Samenvatting

| # | Kaart | Wiskunde | JS-implementatie | Oordeel |
|---|-------|----------|------------------|---------|
| A | herhaling (eerste herhaald kwadraat) | juist; bewijsschets heeft één onuitgesproken stap | ok (n ≤ 3·10⁶) | JUIST |
| A2 | herhaling2 (versneld) | grenzen ⌈√n⌉ ≤ f ≤ (n+9)/6 juist; tabel 07:40 klopt exact | ok tot 5·10⁸ (k² < 2⁵³) | JUIST MET KANTTEKENING (zeefdichtheid, kwadraten) |
| K | grondtallen | eindformule juist; tussenstap in FINDINGS off-by-one | ok (n ≤ 10⁶) | JUIST MET KANTTEKENING |
| C | cosinus | juist (orthogonaliteit eenheidswortels) | ok (n ≤ 2500, afwijking ≤ 1,5·10⁻¹⁰) | JUIST |
| S | veelhoeken | juist als "veelhoek" = hoekpuntenverzameling | ok (n ≤ 1000) | JUIST MET KANTTEKENING (sterveelhoeken) |
| X | bitrijtjes | juist | ok (n ≤ 4000) | JUIST |
| G | periode2 | juist | ok (n ≤ 3·10⁶) | JUIST |
| I | eenheidswortels | identiteit juist | **NaN voor 10 semipriemen binnen de grens n ≤ 3·10⁵** | JUIST MET KANTTEKENING (wiskunde) / FOUT (implementatie aan de grens) |

Alle acht regels geven f = (p+q)/2 voor alle 980 semipriemen n ≤ 5000 (C en S getest tot n = 600, O(n²)) en voor alle willekeurige steekproeven.
Eén echte fout gevonden: de JS-kaart `eenheidswortels` faalt numeriek voor ca. 0,3% van de semipriemen tussen 2,6·10⁵ en 3·10⁵ (details bij I).

## Per claim

### A — Eerste herhaald kwadraat: JUIST
Bewijs nagelopen. Volledig argument: bij k = f = (p+q)/2 is er een botsing met m = (q−p)/2 (f² − m² = n), en f < n/2 omdat (p−1)(q−1) > 1.
Elke eerdere botsing k² ≡ m² met 0 < m < k < f heeft k + m < 2f = p + q < n, dus n | (k−m)(k+m) met beide factoren in (0, n):
p deelt de ene, q de andere, dus k ≥ (p+q)/2 — tegenspraak. (Let op: het product (k−m)(k+m) is in het algemeen r·n met r ≥ 1, niet per se n;
het argument werkt toch.) De schets in FINDINGS neemt "k < n/2" stilzwijgend aan; dat is gerechtvaardigd door de bestaande botsing bij f, maar
staat er niet. Geen probleem met p = 3, q dicht bij p of q > 2p.
Randgevallen (niet-semipriem): n priem → (n+1)/2; n = p² → níet p (m = 0 is geen eerdere rest): 9 → 5, 25 → 10 (hier is (k−m)(k+m) = 3n);
n = pqr → de meest gebalanceerde splitsing. Op alle 1831 oneven samengestelde n ≤ 5000 is de eerste herhaalde rest gelijk aan de kleinste
Fermat-oplossing, behalve voor de 34 oneven kwadraten. n = 400000003 → 20218, zoals in FINDINGS vermeld.
Controle: 980/980 (n ≤ 5000), 30/30 willekeurig (n ≤ 3·10⁵). JS: k·k ≤ 9·10¹² bij n ≤ 3·10⁶, exact. Worst case n = 2999949 = 3·999983: 59 ms.

### A2 — Versneld: JUIST MET KANTTEKENING
- Grenzen: ⌈√n⌉ ≤ f ≤ (n+9)/6 geldt voor alle 980 semipriemen; f = ⌈√n⌉ komt 63× voor, f = (n+9)/6 precies bij de 259 semipriemen met p = 3
  ((n+9)/6 is dan geheel). Onder √n kan inderdaad niets herhalen (k² < n ⇒ k² mod n = k², alle verschillend). Bovengrens volgt uit
  f = (p + n/p)/2 dalend in p < √n.
- "Rest herhaalt ⇔ k² − n is een kwadraat": voor de *eerste* k bij semipriemen juist (volgt uit A); empirisch ook voor alle oneven
  samengestelde niet-kwadraten ≤ 5000; onjuist voor kwadraten (9: origineel 5, versneld 3). Niet relevant voor p < q, maar de kaart zegt
  "hetzelfde" zonder voorbehoud.
- Tabel 07:40: alle 11 regels (naief, grenzen, zeef) exact gereproduceerd, incl. 3000009 → 11648 en 8999997 → 19441 tests.
  De kolom "r-venster (Lehman)" is niet nagerekend (hangt van implementatiedetails af).
- Zeefdichtheid: FINDINGS zegt 0,6–3,3% (kaart: 1–3%). Gemeten over 200 semipriemen: 0,43%–5,19% (n = 3000009: 2,34%). Kleine afwijking in
  de tekst, niet in de methode.
- JS: kmax = ⌊(5·10⁸+9)/6⌋ = 83333334, kmax² = 6,94·10¹⁵ < 2⁵³ = 9,0·10¹⁵: exact. Modulo-negatieven correct afgevangen met ((x%M)+M)%M.
  Worst case n = 499999947 = 3·166666649 → 83333326 in 24 ms; n = 400000003 → 20218; priem 499999993 → NaN (correct: geen oplossing onder (n+9)/6).
- Complexiteitsopmerkingen: bisectie onmogelijk door niet-monotone test — juist; ggd(n, X!)-test O(X) — juist; Pollard–Strassen Õ(n^¼) en
  Lehman 1974 O(n^⅓) met venster ~n^(1/6)/(4√r) — juist weergegeven.

### K — Cijfersommen in alle grondtallen: JUIST MET KANTTEKENING
Identiteit s_b(m) = m − (b−1)·Σ_{j≥1}⌊m/b^j⌋ (Legendre-type) juist; s_b(n) − s_b(n−1) = 1 − (b−1)·#{j ≥ 1 : b^j | n} juist.
Pas op met de somgrenzen: A(n) loopt tot b = n (term s_n(n) = 1), A(n−1) tot b = n−1. Dus
D = A(n) − A(n−1) = 1 + Σ_{b=2}^{n−1} (1 − (b−1)·[b | n]) = (n−1) − Σ_{1<b<n, b|n}(b−1) voor kwadraatvrije n, en voor n = pq: D = n + 1 − (p+q).
De tussenstap in FINDINGS, "D = (n−1) − Σ(b−1) + 1", telt de 1 dubbel (geeft 9 i.p.v. 8 voor n = 15); correct is "(n−2) − Σ(b−1) + 1".
De eindformule en de kaarttekst zijn juist; pariteit klopt (n + 1 − D = p + q is even).
Controle: 980/980; 30/30 (n ≤ 3·10⁵); n = 999993 = 3·333331 → 166667 en 997393 = 769·1297 → 1033 ook in JS (28 ms). Sommen ≤ ~n²/8 ≈ 1,3·10¹¹: exact.
Randgeval: n priem geeft 1 (niet (1+n)/2); n = p² geeft p (toevallig het "juiste" antwoord met f = p).

### C — Dubbele cosinussom: JUIST
Σ_{j=0}^{k−1} cos(2πjn/k) = k·[k | n] is de orthogonaliteit van de k-de eenheidswortels (reëel deel van een meetkundige som); de dubbelsom is
σ(n) − 1 − n = p + q. Numeriek: grootste afwijking van een geheel getal 1,5·10⁻¹⁰ (Python, n ≤ 600); node: alle 40 semipriemen in
[2300, 2500] goed (≤ 40 ms per n). Kanttekening: "geen ⌊⌋, mod of ggd" klopt voor de formule, maar de implementatie rondt af (Math.round) —
onvermijdelijk en onschuldig. Dit is de klassiekste identiteit van allemaal; de "nieuwheid" zit alleen in het weglaten van [k | n].

### S — Regelmatige veelhoeken in de n-hoek: JUIST MET KANTTEKENING
Een regelmatige k-hoek met hoekpunten op de n-hoek ligt op dezelfde omgeschreven cirkel, dus zijn hoekpunten vormen een nevenklasse van de
ondergroep van orde k in Z/n (k | n, k ≥ 3): n/k stuks per deler. Voor n = pq: q + p + 1 = 2f + 1 (p ≥ 3, dus geen deler valt weg).
Kanttekening: dit telt *hoekpuntenverzamelingen*. Wie regelmatige sterveelhoeken (pentagram {5/2} enz.) als aparte veelhoeken telt, komt op
een andere (φ-achtige) telling uit — die staat in Stap 2 als "sterveelhoeken". De kaarttekst ("tel de regelmatige veelhoeken (≥ 3 hoekpunten)
waarvan alle hoekpunten …") is op dit punt niet eenduidig. Even n (digonen) is hier niet aan de orde.
Controle: banen letterlijk geteld: 116/116 (n ≤ 600) en gelijk aan Σ_{d|n, d≥3} n/d; n = 15 → 9. Node: 965…995 goed (≤ 135 ms).

### X — Draaisymmetrische bitrijtjes: JUIST
Periodieke rijtjes = 2ⁿ − Σ_{d|n} μ(d)·2^{n/d} (= OEIS A152061 = 2ⁿ − n·A001037(n)); voor n = pq: 2^p + 2^q − 2. Brute force 15 → 38, 21 → 134,
9 → 8, gelijk aan Möbius. 980/980; node: 15 (brute), 3991, 3997 en alle semipriemen in [3900, 4000] goed.
JS: bitbewerkingen voor n ≤ 16 blijven onder 2³¹ (s < 2¹⁶, verschuiving ≤ 15); BigInt daarboven correct.
Randgeval: n = p² geeft wél een getal (9 → 2, want N + 2 = 2¹ + 2³), geen NaN; n = pqr → NaN. Niet in strijd met de claim (p < q).

### G — Grondtal met periode 2: JUIST
Periode van 1/n in grondtal b = ord_n(b), mits ggd(b, n) = 1 ("zuiver repeterend" — in de kaart correct geëist). Periode 2 ⇔ b² ≡ 1, b ≢ 1.
Voor n = pq zijn er vier wortels ±1, ±u; min(u, n−u) < n − 1 is de kleinste b, en ggd(b−1, n) ∈ {p, q}. Periodes expliciet nagerekend
(15: b = 4, 21: 8, 39: 14, 55: 21, 57: 20, alle periode 2). 980/980; 30/30; node 2999949 → 499993 (64 ms), 2985959 = 1723·1733 → 1728.
Randgeval: n = p² → NaN (geen niet-triviale wortel; b = n−1 geeft ggd 1); n = pqr → een niet-prieme splitsing (105 → 11 = (7+15)/2).
Inhoudelijk is dit het leerboekfeit "niet-triviale wortel van 1 ⇒ factorisatie" (Rabin–Miller/RSA).

### I — Afstand tot de primitieve eenheidswortels: wiskunde JUIST, implementatie FOUT aan de grens
Identiteit: Σ_{k=1}^{n−1} csc²(πk/n) = (n²−1)/3 (klassiek) en Möbius-inversie over de delers geeft Σ_{ggd(k,n)=1} csc²(πk/n) = J₂(n)/3;
|1−ζ|² = 4 sin²(πk/n) ⇒ 12S = J₂(n) = (p²−1)(q²−1) = (n+1)² − (p+q)². Juist. 980/980; 30/30 (n ≤ 3·10⁵).
**Fout:** de JS-functie (en de identieke Python-aanpak) geeft NaN voor 10 van de 3038 semipriemen in [150001, 300000] met p ≥ 200 — alle binnen
de opgegeven grens n ≤ 3·10⁵: 265357 = 443·599, 283319 = 449·631, 284569 = 383·743, 284929 = 499·571, 292153 = 463·631, 295261 = 503·587,
295739 = 433·683, 296059 = 383·773, 296423 = 461·643, 297943 = 401·743. Onder n = 150000 (3987 semipriemen met p ≥ 100) geen fouten.
Oorzaak: catastrofale uitdoving. 12S ≈ 9·10¹⁰ terwijl (p+q)² ≈ 10⁶; voor k dicht bij n is sin(πk/n) klein maar het argument ≈ π heeft een
absolute afrondfout ~2·10⁻¹⁶, dus relatieve fout ~10⁻¹¹ in een term van ~2·10⁹: tot ~0,1 per term. Gemeten: 12S − J₂ = −2,9 bij n = 297943,
waardoor |√v − (p+q)| = 1,27·10⁻³ > tolerantie 1,14·10⁻³. Afronden van 12S op een geheel getal (zoals `round(3*s)` in code/nieuw2.py) zou hier
óók fout gaan (fout 2,9 > 0,5); nieuw2.py is alleen tot 3000 getest.
Remedie (getest): gebruik de symmetrie k ↔ n−k en sommeer alleen k < n/2 met verdubbeling — fout in 12S daalt tot ≤ 3·10⁻³ en alle 10 gevallen
geven de juiste f. Alternatief: grens verlagen naar ~2·10⁵ of tolerantie absoluut maken (|ri − r| < 0,25).

## Literatuur / nieuwheid (eerlijk gezegd: beperkt controleerbaar)
oeis.org weigerde alle directe opvragingen (HTTP 403, Cloudflare), dus de OEIS-inhoud is alleen via zoekmachine-snippets bekeken.
Zoekopdrachten (WebSearch) op de letterlijke formuleringen leverden het volgende op:
- **A (eerste herhaald kwadraat):** niets gevonden dat de regel "kwadrateer tot een rest terugkomt ⇒ (p+q)/2" als puzzelregel of stelling formuleert.
  Gevonden verwant materiaal: Fermat-factorisatie (https://en.wikipedia.org/wiki/Fermat%27s_factorization_method), congruentie van kwadraten
  (https://en.wikipedia.org/wiki/Congruence_of_squares), Golomb-varianten die unieke kwadraten mod N opsommen
  (https://www.cs.umd.edu/~gasarch/papers/golumb-algorithms.pdf), en de NRICH-opgave "Clock Squares" over kwadraten mod n
  (https://nrich.maths.org/697) — die vraagt naar het patroon, niet naar de eerste herhaling of factorisatie. Een OEIS-zoektocht op de
  termen 2,3,3,4,4,3,5,6,6,4,7,8,4 (n = 3..15) kon niet worden uitgevoerd (403). Oordeel: de nieuwheidsclaim als *formulering* is niet weerlegd;
  wiskundig is het Fermat/congruente kwadraten, wat de auteur zelf ook zegt.
- **K (cijfersommen in alle grondtallen):** de som zelf staat in OEIS als A043306 (https://oeis.org/A043306, "sum of all digits in all base-b
  representations of n, 2 ≤ b ≤ n") met precies de gebruikte floor-formule (Shevelev, Acta Arith. 126 (2007)); A014837 is de variant tot n−1.
  Een OEIS-reeks voor het eerste verschil A043306(n) − A043306(n−1) of de koppeling aan σ(n) heb ik niet gevonden
  (zoekresultaten: alleen A043306/A014837 zelf). De stap van de Shevelev-formule naar n + 1 − (p+q) is een tweeregelig gevolg; als puzzelregel
  niet aangetroffen. Claim niet weerlegd.
- **S (regelmatige veelhoeken):** geen OEIS-treffer voor de telling Σ_{d|n, d≥3} n/d (termen 1,1,1,3,1,3,4,3,1,10,1,3,9 vanaf n = 3) via
  zoekmachines; de gevonden reeksen (A320577 gelijkbenige driehoeken, A000940, A344857) zijn andere tellingen. Niet als "f-regel" gevonden;
  de telling zelf is elementair (nevenklassen van ondergroepen van Z/n).
- **X (bitrijtjes):** periodieke binaire rijtjes = OEIS A152061 (https://oeis.org/A152061), met a(n) = 2ⁿ − n·A001037(n) en de opmerking a(p) = 2
  voor priem p. De specialisatie 2^p + 2^q − 2 voor n = pq is nergens expliciet gevonden, maar volgt in één regel uit de formule in A152061.
  Niet als "f-regel" gevonden.
Conclusie over de nieuwheid: de auteur formuleert het zelf correct ("nieuw is de formulering, niet de rekenkunde"). Voor A en K is de
puzzelformulering in de bekeken bronnen inderdaad niet te vinden; voor K en X bestaan de onderliggende reeksen wel in OEIS (A043306, A152061),
wat in FINDINGS vermeld zou mogen worden.

## Overige opmerkingen bij de tekst
- FINDINGS "587/587" en kaarten "587/587 gecontroleerd" kloppen (587 oneven semipriemen p<q met n ≤ 3000); hier uitgebreid tot 980 (n ≤ 5000).
- "Werkt tot n = 5·10⁸" (herhaling2): bevestigd, inclusief het ongunstigste geval p = 3.
- De opmerking bij 400000003 ("meest gebalanceerde splitsing") klopt voor dit getal en is empirisch waar voor alle oneven samengestelde
  niet-kwadraten ≤ 5000; een algemeen bewijs staat er niet en is niet triviaal (de eerste botsing heeft (k−m)(k+m) = r·n met r mogelijk > 1).
