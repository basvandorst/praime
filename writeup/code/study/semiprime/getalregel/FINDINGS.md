# Zoektocht: formules voor 15→4, 21→5, 39→8, 55→8, 57→11 (zonder priemfactoren)

Gestart 2026-12-05 ±21:50 (tijden in dit logboek zijn CET, ongeveer). Doel: doorzoeken tot minstens 05:00, alles hier vastleggen.

## Overzicht Ronde 2 en 3 (06:20 CET – lopend, 6 dec 2026) — nieuwste eerst

**Beste vondst:** kwadrateer 1, 2, 3, … en neem de rest bij deling door n; het eerste k waarvan de rest al eerder voorkwam is f.
Doorgeredeneerd (09:35): de tweede herhaling ligt bij f + p, dus p = k₂ − k₁ en q = 3k₁ − k₂ zonder rekenen. Roosterbeeld verklaart waarom
kleine p traag is (korte nutteloze vector (p, −p)), en levert de **machtsbotsing**: met k³, k⁵, … en ±k² komt de botsing bij 90 % van de n al
rond ½√n in plaats van ~n/6; de theorie voorspelt per n exact wanneer het werkt (10:00). De **wortel-c-botsing** (10:25) haalt het resterende
10 % binnen: relaties k² ≡ c·m² voor kleine c, twee combineren → altijd (gemeten 160/160, tot n = 1,2·10¹¹) ~√n stappen.
**Nieuwe formuleringen (categorie "nieuw" in de tester, 13 kaarten):** eerste herhaald kwadraat (+ versneld), machtsbotsing, wortel-c-botsing, driehoeksregel (p en q als wortels), cijfersommen in
alle grondtallen, elfproef in elk grondtal, wortelsplitsing (p en q apart), dubbele cosinussom, regelmatige veelhoeken in de n-hoek,
draaisymmetrische bitrijtjes (p en q als bitposities), periode-2 grondtal, afstand tot de primitieve eenheidswortels.
**De grens (09:30):** elke botsingsregel moet X² ≡ Y² met X ≠ Y als gehele getallen vinden, dus X ≥ √n; met roosters van determinant n is ~√n
werk de vloer voor de hele familie. 50+ cijfers (√n = 10²⁵) is daarmee buiten bereik van elke regel van deze soort; eronder komen kan alleen
met de drie bekende paradigma's (zeef, elliptische krommen, getallenlichamen), die de gebruiker uitsluit. Eerlijk vastgelegd, niet omzeild.
**Beste methode (10:05, uit idee 17 van de gebruiker): t-botsing** — t_k = r_k² + r_k mod n, ggd(r_k − r_j, n) bij de eerste t-botsing: ~√n stappen,
één opzoeking per stap (9× minder werk dan wortel-c), 0/400 mislukkingen, getest tot 1,3·10¹¹. Rapporten: RAPPORT_herhaling.md, RAPPORT_ideeen.md.
**Constante factoren (09:20–09:25):** Jacobi-filter op c (gratis, halveert het werk), k³ in lockstep (−20 % stappen), model voor K als functie van
|C|; wortel-c kost nu ≈ 8·√n opzoekingen. Meer zit er binnen deze familie niet in (werk ∝ |C|^0,7, staart bepaalt de ondergrens).
**Structuur, geen toeval meer:** informatiegrens ~2–2,5 bits per priem uit congruenties (08:40); zeef-alleen-curve 8 % → 83 % (08:55);
structuurstelling van de grondtallen-agent: alles in die familie is Σ_{b|n} g(b) in cijferkostuum (10:10).
**Kwaliteitscontrole:** onafhankelijke review van alle Ronde-2-bewijzen (09:50): alles juist, één numerieke bug in de eenheidswortel-kaart
gevonden en gerepareerd (v9), twee tekstuele onnauwkeurigheden hersteld, OEIS-verwijzingen toegevoegd (A043306, A152061).
**Rapporten:** review_ronde2.md · agent_bases.md · agent_events.md (zie laatste sectie) · tester: https://claude.ai/artifact/SHoV2L74rGYmLWVbtJVg6W

## Eindoverzicht van de nacht (06:10 CET, 6 dec 2026)

**Puzzel:** 15→4, 21→5, 39→8, 55→8, 57→11. Elke invoer is n = p·q (twee oneven priemgetallen), uitvoer f = (p+q)/2.
**Opdracht voor de nacht:** formules/polynomen/algebra voor deze vijf paren ZONDER priemfactoren te gebruiken; geen nepformules.

1. **Wat bewezen is (sectie "Bewezen onmogelijk" + "Structureel inzicht")**
   - Geen monotone, lineaire, kwadratische of kubieke floor-formule past op de 5 paren (uitputtend gezocht).
   - Een korte gesloten formule (+ − × ÷ ⌊⌋ mod √, constanten, geen som over n termen) die voor álle semipriemen klopt
     zou n in O(1) factoriseren. Zo'n formule bestaat dus niet; elke korte passing op 5 punten is toeval.
   - Bevestigd door ≈ 8,2 miljoen uitdrukkingen uit drie enumerators: 0 generaliserende treffers (zie 06:00).

2. **Echte formules zonder priemfactorisatie (alle 15 paren + alle 587 semipriemen ≤ 3000 goed; artefact-categorie "echt")**
   Fermat (kleinste a ≥ ⌈√n⌉ met a² − n kwadraat) · som van opeenvolgende oneven getallen · telling tot de helft (φ) ·
   Jacobi-symbooltelling · σ₂ (kwadraten van delers) · eenheidsburen · Euler-pentagonaalrecursie (geen delers, geen ggd) ·
   vier kwadraten r₄ = 8σ(n) · kwadraatresten · ggd-som/nulparen · floor-som · halve delersom · totiënt · niet-copriem-telling ·
   kwadraatcollisies · restsommen · floor-kwadraten.  Plus 43 geverifieerde karakteriseringen van de hulp-agent (agent_algebra.md, H1–H11).
   Allemaal: f = (σ(n) − n − 1)/2 in een andere jas, of een zoekformulering van Fermat. Dat is geen zwakte maar de kern van de puzzel.

3. **Half-echt (bewezen deel + toevallig deel)**
   - Stellingen C1–C5: f mod 2, 4, 8, 3 volgt uit n mod 8/16/3 (bewezen; 990/990).
   - Mod-16-zeef: 15/15 paren, maar slechts 19,7% van alle semipriemen < 5000. Tabel d(r,s) heeft geen compacte formule.
   - Stuksgewijs: f = (n+9)/6 als 3 | n, anders (n+25)/10 — klopt omdat 4 van de 5 opgaven p = 3 hebben en één p = 5.
     Grens: ⌈√n⌉ ≤ f ≤ (n+9)/6 voor alle oneven semipriemen.

4. **Toeval, duidelijk gelabeld (artefact-categorie "toeval")**: T2–T5, toeval1–8, Lagrange-polynoom (5 parameters op 5 punten),
   beste lineaire combinatie van twee kenmerken (250 413 exacte passingen, beste 8/10). Alle ontmaskerd door hold-out of door de 587-controle.

5. **Spullen**
   - Live tester: https://claude.ai/artifact/SHoV2L74rGYmLWVbtJVg6W (30 formules, eigen getallen toe te voegen, eigen formule invoeren).
   - code/: enumerators cenum.c, cenum2.c, cenum3.c, cenum_rs.c; linfit.c; sieve.py; verify_real*.py; verify_cenum2_6.py; agent_algebra.py.
   - results/: alle ruwe uitvoer (features.txt 18 459 kenmerken, linfit.txt, cenum*_*.txt, sieve.txt, verify_*.txt).

6. **Als er een vervolg komt**
   - Hold-out uitbreiden met grote n (≥ 1000) en met p ∉ {3,5}; de toeval8-casus laat zien waarom.
   - Richting "algebra" is afgesloten; richting "zeef/congruenties" (C1–C5, mod-16-tabel) is het enige dat écht structuur gaf
     en zou nog uitgebreid kunnen worden naar mod 32/48 (verwachting: dekking stijgt langzaam, complexiteitsgrens blijft).

## Criteria ("geen nepformules")
- Een formule met k vrij gekozen constanten op 5 datapunten is pas interessant als k klein is (≤ 2 à 3).
  Vier of meer vrije constanten = interpolatie = nep (de graad-4 polynoom is het schoolvoorbeeld).
- Extra toets: voorspelt de formule ook de hold-out paren goed? Hold-out (zelfde makelij als de 5):
  33→7, 35→6, 51→10, 65→9, 77→9, 85→11, 91→10, 95→12, 115→14, 119→12.
  Een formule die alleen de 5 raakt en de hold-out mist, wordt als "past, generaliseert niet" gelabeld.

## Bewezen onmogelijk (analytisch)
- Elke monotone functie van n: 39→8 en 55→8 gelijk, maar 55→8 en 57→11 springen 3. Dus geen floor((an+b)/d).
- Kwadratische floor-formule floor((an²+bn+c)/d): de helling tussen 55 en 57 (≥1) versus 39..55 (<1/16)
  dwingt a/d ≈ 0.1, waardoor f(15) > f(39) zou worden. Bevestigd door brute force (geen treffers).

## Logboek

### 21:50–22:30
- Lineaire en kwadratische floor-formules: brute force bevestigt 0 treffers (zie analytisch bewijs boven).
- Cijferpolynomen (tientallen t, eenheden u, ≤3 termen, coëfficiënten |c|≤4, ook met floor-deling): 0 treffers.
- Expressie-enumeratie (Python, bouwstenen n, constanten 0..20, isqrt/ceilsqrt/cijfersom/cijferproduct/omkeren/
  popcount/kwadraat/mod k/floor k, operatoren + − × // % max min ^): tot grootte 5 geen enkele treffer.
  Grootte 6: precies 1 treffer, puur toeval:
      f(n) = ceil(sqrt(60 · (n mod 16))) mod 13        → 4,5,8,8,11 ✓ ; hold-out 0/10 ✗
  (n mod 16 = 15,5,7,7,9 → ×60 → 900,300,420,420,540 → ceil√ → 30,18,21,21,24 → mod 13.) Drie constanten, nul inhoud.

### Formules zonder priemfactorisatie die WÉL generaliseren (alle 15 paren goed, hold-out 10/10)
F1  Fermat als expliciete formule, alleen wortel/floor/som:
      a₀ = ⌈√n⌉ ;  f(n) = a₀ + Σ_{j≥0} Π_{i=0..j} [ ⌊√((a₀+i)² − n)⌋² ≠ (a₀+i)² − n ]
    (tel hoeveel opeenvolgende a vanaf ⌈√n⌉ géén kwadraatverschil geven; de som breekt vanzelf af.)
F5  Diophantisch: f(n) = min{ a ≥ ⌈√n⌉ : a² − n is een kwadraat }.  Voor n = pq zijn er maar twee
    oplossingen van a² − b² = n: a = (p+q)/2 en a = (n+1)/2; de kleinste is de uitkomst.
F2  Halve som van de niet-triviale delers: f(n) = ½ Σ_{d=2}^{n−1} d·[n mod d = 0]   (deelbaarheid, geen priemen)
F3  Via ggd-telling: f(n) = ( n + 1 − #{k ≤ n : ggd(k,n) = 1} ) / 2
F4  f(n) = ⌈ #{k ≤ n : ggd(k,n) > 1} / 2 ⌉
Opmerking: F2–F4 zijn "verkapt priem" (ze meten deelbaarheid). F1/F5 zijn de zuiverste algebra: kwadraten, wortels, floor.

### Structureel inzicht (belangrijk voor de nacht)
Een formule van begrensde grootte in n met +,−,×,÷,floor,mod,√ en constanten (zonder som over n termen)
die op álle oneven semipriemen (p+q)/2 geeft, kan niet bestaan: hij zou n in O(1) bewerkingen factoriseren
(p,q = f ± √(f²−n)). Dus elke zo'n formule die de 5 paren raakt is per definitie toeval, en de hold-out
wijst dat uit. De "echte" formules zijn noodzakelijk zoek- of somformules (F1–F5). De nachtzoektocht meet
daarom twee dingen: (a) hoe klein kan een toevalsformule zijn, (b) bestaat er een compacte formule die
óók een flink deel van de hold-out raakt (dat zou verrassend zijn).

### 22:30–23:00  Kubieke floor-formules floor((a₃n³+a₂n²+a₁n+a₀)/D), |a₃|≤12, |a₂|≤250, 57 noemers tot 1024: 0 treffers.
(Zelfs met 4 vrije parameters past geen "nette" kubiek; pas de graad-4 interpolant doet het.)

### Meer structurele formules (alle 15 paren goed, geen priemfactorisatie in de notatie)
G1  Alleen floor en som:   f(n) = ( Σ_{k=1}^{n} k·(⌊n/k⌋ − ⌊(n−1)/k⌋) − n − 1 ) / 2
G2  Ggd-som:               f(n) = ( 4n + 1 − Σ_{k=1}^{n} ggd(k,n) ) / 4
G3  Kwadraatresten:        f(n) = ( 4·#{ x² mod n : 0 ≤ x < n } − n − 1 ) / 2
     (aantal verschillende kwadraten modulo n is (p+1)(q+1)/4 via CRT — "kwadratenmethode" in een nieuw jasje)
G5  Nulparen:              f(n) = ( 4n + 1 − #{ (x,y) ∈ [0,n)² : x·y ≡ 0 (mod n) } ) / 4
G7  Kwadraatcollisies:     f(n) = ( 4n + 1 − #{ (x,y) ∈ [0,n)² : x² ≡ y² (mod n) } ) / 4
     (bewijs: 4φ(n) + 2(p−1) + 2(q−1) + 1 = 4n − 2(p+q) + 1 paren)
G8  Restsommen:            f(n) = ( n − 2 − [S(n) − S(n−1)] ) / 2  met  S(m) = Σ_{k=1}^{m} (m mod k)
G9  Roosterpunten op xy=n: f(n) = ( Σ_{xy=n, x,y≥1} x − n − 1 ) / 2
G10 Hyperbool f² − b² = n:  f(n) = kleinste f > 0 waarvoor f² − n een kwadraat is (identiek aan F5)
G12 Floor-kwadraten:       f(n) = ( Σ_k (⌊n/k⌋² − ⌊(n−1)/k⌋²) + 4 ) / 4 − (n+1)/2
G13 Vieta:                 p en q zijn de wortels van x² − 2f·x + n = 0; f is de halve lineaire coëfficiënt.
G14 Meetkunde:             rechthoek p×q → vierkant met gelijke omtrek heeft zijde f; f² − n = ((q−p)/2)² is het "overschot".
G15 Gemiddelden:           f = AM(p,q), √n = GM(p,q); f − √n ≥ 0 meet hoe ongelijk p en q zijn (0 alleen bij een kwadraat).

### 23:00–23:40  Lineaire combinaties van twee kleine kenmerken (y = α·g₁(n) + β·g₂(n) + γ, exact rationaal)
18 459 kenmerken (uitdrukkingen van grootte ≤3), 170 M paren onderzocht in C. 250 413 exacte passingen op de 5 paren.
Hold-out-verdeling: 0/10: 155 588 | 1: 34 393 | 2: 24 864 | 3: 19 143 | 4: 12 081 | 5: 2 174 | 6: 807 | 7: 1 360 | 8: 3.
Met 3 vrije parameters op 5 punten is "passen" goedkoop; de hold-out scheidt het kaf van het koren.

Beste toevalstreffer (8/10, maar inhoudelijk niets): f(n) = 15½ − 2⌊(n mod 19)/6⌋ − ((n mod 64) mod 24)/2 ; mist [(65, 9, 13), (85, 11, 3)].

HALF-ECHTE formule (7/10 hold-out, en die 7 zijn geen toeval):
      f(n) = 4·⌊√n / 3⌋ + ((7 − n) mod 8) / 2            mist alleen 65, 85, 91 (daar is 4⌊√n/3⌋ 4 te laag)
   Waarom dit half echt is: het mod-8-deel is een stelling, het wortel-deel een gok van de grootte.

### Stellingen over f = (p+q)/2 (gecontroleerd op alle 990 oneven semipriemen pq met p<q<200, 990/990)
C1  f ≡ (n+1)/2 (mod 2)             — f is even ⇔ n ≡ 3 (mod 4).   [bewijs: f = (n+1)/2 − φ(n)/2 en 4 | φ(n)]
C2  n ≡ 3 (mod 8) ⇒ f ≡ 2 (mod 4);  n ≡ 7 (mod 8) ⇒ f ≡ 0 (mod 4).  Samen: n ≡ 3 (mod 4) ⇒ f ≡ ((7 − n) mod 8)/2 (mod 4).
      [bewijs: p,q oneven; pq ≡ 3 mod 8 ⇒ {p,q} ≡ {1,3} of {5,7} ⇒ p+q ≡ 4 mod 8; pq ≡ 7 ⇒ {1,7} of {3,5} ⇒ p+q ≡ 0 mod 8]
C3  n ≡ 2 (mod 3) ⇒ 3 | f ;  n ≡ 1 (mod 3) ⇒ 3 ∤ f.      [pq ≡ 2 mod 3 ⇒ {p,q} ≡ {1,2} ⇒ p+q ≡ 0]
C4  Algemeen: f² − n = b² moet een kwadraat zijn modulo elke m, dus f mod m zit in een beperkte verzameling:
      mod 3: 2 van 3 restklassen; mod 4: 2 van 4; mod 8: 3 van 8; mod 16: 4 van 16; mod 24: 6 van 24; mod 5: 3 van 5.
      Dit is precies de zeef die de Fermat-zoektocht (F1/F5) versnelt: begin bij ⌈√n⌉ en sla verboden restklassen over.
Niet waar (tegenvoorbeelden): "n ≡ 1 mod 16 ⇒ f ≡ 1 of 3 mod 8" faalt bij 33 (f=7).


### 23:40–00:20  Restklassen-zeef: f_M(n) = kleinste a ≥ ⌈√n⌉ met a² − n ≡ kwadraat (mod M)
Dit is Fermat met een beperkte test (geen echte kwadraattest, alleen modulo M). Resultaten (code/sieve.py, results/sieve.txt):
   M=8  : 4/5 (mist 57), hold-out 10/10, 16.9% van alle 649 semipriemen < 5000
   M=16 : 5/5, hold-out 10/10, maar slechts 19.7% van alle semipriemen < 5000   ← kleinste M die alle 15 paren raakt
   M=48, 72, 84, 168, 240, 420, 840 … : 5/5 en 10/10; dekking stijgt langzaam (840: 45.9%, 2520: 56.4%).
Conclusie: de 15 paren (allemaal kleine n met p∈{3,5,7}) zijn 'makkelijk': f ligt dicht bij ⌈√n⌉ en de zeef
mod 16 pikt hem er al uit. Het is een formule van begrensde grootte (hoogstens 8 stappen), dus géén echte factorisatie,
en daarom faalt hij op 80% van de grotere semipriemen. Precies het voorspelde gedrag uit het structurele inzicht.

De zeef mod 16 als expliciete formule: f₁₆(n) = ⌈√n⌉ + d(n mod 16, ⌈√n⌉ mod 8) met tabel d (kwadraten mod 16 = {0,1,4,9}):
   n mod 16 \ s=⌈√n⌉ mod 8 :  s=0  s=1  s=2  s=3  s=4  s=5  s=6  s=7
   r= 1                     :   1     0     5     4     3     2     1     0  
   r= 3                     :   2     1     0     3     2     1     0     3  
   r= 5                     :   3     2     1     0     1     0     5     4  
   r= 7                     :   0     3     2     1     0     3     2     1  
   r= 9                     :   3     2     1     0     1     0     5     4  
   r=11                     :   2     1     0     3     2     1     0     3  
   r=13                     :   1     0     5     4     3     2     1     0  
   r=15                     :   0     3     2     1     0     3     2     1  

### Observatie: 4 van de 5 opgaven hebben kleinste factor 3
Voor n = 3q geldt f = (n + 9)/6 exact; algemeen f = (n + p²)/(2p) met p de kleinste factor.
   15→(15+9)/6=4, 21→5, 39→8, 57→11 ; alleen 55 = 5·11 → (55+25)/10 = 8.
Stuksgewijze "formule" zonder expliciete factorisatie (alleen deelbaarheid door 3 testen):
   f(n) = (n+9)/6  als 3 | n,  anders (n+25)/10        → 5/5, hold-out 7/10 (mist 77, 91, 119: daar is p = 7)
Bovengrens (bewezen numeriek op 649 semipriemen, en algebraïsch: (n+9)/6 − (p+q)/2 = (p−3)(q−3)/6 ≥ 0):
   ⌈√n⌉ ≤ f(n) ≤ (n+9)/6, met gelijkheid rechts ⇔ p = 3.
Verdeling van f − ⌈√n⌉ over 649 semipriemen < 5000: 0:63, 1:27, 2:22, 3:17, 4:17, 5:13, 6:12, 7:14, 8:13, 9:10, … (lange staart).


### 00:20  Stelling C5 (uit de mod-16-tabel afgelezen, daarna bewezen) — controle op 990 semipriemen p<q<200
Voor n ≡ 1 (mod 4) zijn p ≡ q (mod 4), dus b = (q−p)/2 is even en f oneven; met f² ≡ 1 of 9 en b² ≡ 0 of 4 (mod 16):
   n ≡ 1 of 13 (mod 16) ⇒ f ≡ ±1 (mod 8)      [990/990]
   n ≡ 5 of 9  (mod 16) ⇒ f ≡ ±3 (mod 8)      [990/990]
   n ≡ 1 of 9  (mod 16) ⇒ 4 | b, d.w.z. q ≡ p (mod 8)    [990/990]
   n ≡ 5 of 13 (mod 16) ⇒ b ≡ 2 (mod 4)       [990/990]
   n ≡ 3 (mod 4) ⇒ b oneven                   [990/990]
Zo wordt de hele tabel d(r,s) hierboven verklaard: voor n ≡ 3 mod 4 is d = (c − s) mod 4 met c = ((7 − n) mod 8)/2 (C2);
voor n ≡ 1 mod 4 is d de afstand van s tot de dichtstbijzijnde toegestane restklasse {±1} resp. {±3} mod 8.
Voorbeeld 57: ⌈√57⌉ = 8, 57 ≡ 9 mod 16 ⇒ f ≡ ±3 mod 8 ⇒ eerste kandidaat ≥ 8 is 11. Klopt, zonder te factoriseren.


### 00:40  Kleine toevalsformules uit de uitgebreide enumerator (cenum3: + cijfersommen in basis 3–9, grootste/kleinste cijfer, bit-omkering)
T2  f(n) = ⌊ bitrev(n + 30) / 10 ⌋     (bitrev = binaire cijfers omkeren)        5/5, hold-out 1/10 — twee constanten, puur toeval
      n+30 = 45=101101₂→45, 51=110011₂→51, 69=1000101₂→1010001₂=81, 85=1010101₂→85, 87=1010111₂→1110101₂=117 → 4,5,8,8,11
T3  f(n) = ⌈√n⌉ + (10 mod grootste cijfer van (n − 10))                           5/5, hold-out 6/10 (de 6 zijn vooral gevallen met stap 0)
T4  f(n) = ⌈√n⌉ + (grootste cijfer van (n + 13)) mod 4                           5/5, hold-out 5/10
T5  f(n) = ⌈√n⌉ + ((−n) mod 5) mod 4                                              5/5, hold-out 4/10
Patroon: alles wat "f − ⌈√n⌉ = 0,0,1,0,3" nabootst scoort automatisch redelijk op de hold-out omdat die stap daar vaak 0 is.
Dat is dus géén bewijs van inhoud; de echte inhoud zit in C1–C5 (restklassen) en F1/F5 (kwadraatverschil).

### Voor de volledigheid: de nep-formule (Lagrange-interpolatie, 5 vrije parameters op 5 punten)
   P(n) = (48315/1088)·n^0 + (-26887/4080)·n^1 + (999/2720)·n^2 + (-11/1360)·n^3 + (1/16320)·n^4
   = n⁴/16320 − 11n³/1360 + 999n²/2720 − 26887n/4080 + 48315/1088
   past 5/5 (per constructie); hold-out: 33→8.9 (moet 7), 35→8.8 (moet 6), 51→5.2 (moet 10), 65→40.4 (moet 9), 77→176.0 (moet 9) … 0/10
## Artefact: https://claude.ai/artifact/SHoV2L74rGYmLWVbtJVg6W (bron: artifact/getalregel-tester.html)

### 23:50 (CET)  Uitgebreide enumerator cenum3 tot grootte 5 (+ wortel-combinaties tot 11), 8 doelvectoren — results/cenum3_5.txt
2263 treffers in totaal. Per doel het kleinste en het best generaliserende (hold-out op 10 extra semipriemen):
  doel f-ceilsqrt(n) : 1805 treffers | kleinste (gr 4, hold 3): (10 % maxdig(n))
                                | beste hold-out (gr 7, hold 7): ((tri(cube(10)) % n) // 13)
  doel q (groot)     :   46 treffers | kleinste (gr 5, hold 4): (n // dsum3(bitrev(n)))
                                | beste hold-out (gr 5, hold 4): (n // dsum3(bitrev(n)))
  doel p+q           :   40 treffers | kleinste (gr 6, hold 1): dsum9((11 * (n + 9)))
                                | beste hold-out (gr 11, hold 4): (dsum9((n * cube(20))) - dsum9((n + sq(11))))
  doel q-p           :   25 treffers | kleinste (gr 7, hold 0): (32 // dsum8((100 - dprod(n))))
                                | beste hold-out (gr 11, hold 2): (dprod((n - bitrev(n))) - (dsum9(dsum9(n)) - 9))
  doel f=(p+q)/2     :  253 treffers | kleinste (gr 6, hold 4): dsum5((25 - tri(neg(n))))
                                | beste hold-out (gr 6, hold 4): dsum5((25 - tri(neg(n))))
  doel b=(q-p)/2     :   91 treffers | kleinste (gr 6, hold 4): dsum((7 - dsum7(tri(n))))
                                | beste hold-out (gr 6, hold 4): dsum((7 - dsum7(tri(n))))
  doel n-2f=phi-1    :    2 treffers | kleinste (gr 11, hold 2): ((4 * (n // 6)) + (bitrev(dsum4(n)) - 4))
                                | beste hold-out (gr 11, hold 2): ((4 * (n // 6)) + (bitrev(dsum4(n)) - 4))
  doel f^2-n=b^2     :    1 treffers | kleinste (gr 6, hold 4): sq((7 - dsum7(tri(n))))
                                | beste hold-out (gr 6, hold 4): sq((7 - dsum7(tri(n))))
Lezing: de doelen 'f', 'p+q' en 'q' krijgen alleen grote toevalsuitdrukkingen (optelling van twee losse brokken);
het doel 'f − ⌈√n⌉' = (0,0,1,0,3) is het goedkoopst na te bootsen en scoort daardoor kunstmatig hoog op de hold-out.

### Tabel d(r,s) van de mod-16-zeef heeft géén compacte formule
Enumerator over twee variabelen r = n mod 16 en s = ⌈√n⌉ mod 8 (constanten, + − × // % max min ^, wortels, cijferbewerkingen),
2,8 miljoen uitdrukkingen tot grootte 6 plus alle sommen/verschillen/producten daarvan: 0 treffers. De tabel is dus echt
'stuksgewijs' (vier gevallen naar n mod 4 en n mod 16), zoals stelling C5 ook zegt.
   f = cijfersom₅(|25 − n(n−1)/2|)          data 5/5, hold-out 4/10   waarden: [4, 5, 8, 8, 11]
   f = ⌈√n⌉ + ⌊(500500 mod n)/13⌋           data 5/5, hold-out 7/10   waarden: [4, 5, 8, 8, 11]
   q = ⌊n / cijfersom₃(bitrev(n))⌋          data 5/5, hold-out 4/10   waarden: [5, 7, 13, 11, 19]
   (500500 = 1000·1001/2, de driehoeksgetal-constante die de enumerator toevallig had; 25 − n(n−1)/2 = −80, −185, −716, −1460, −1571,
   in basis 5: 310, 1220, 10331, 21320, 22241 → cijfersommen 4, 5, 8, 8, 11. Leuk, leeg.)

### 00:10 (CET)  Rapport van de hulp-agent: 43 nieuwe, geverifieerde karakteriseringen — zie agent_algebra.md
Volledige lijst met bewijsschetsen in agent_algebra.md; verificatiecode code/agent_algebra.py (draaien met `python3 -I`);
ruwe uitvoer results/agent_algebra_output.txt. Alles exact op de 15 paren én op alle 990 semipriemen p<q<200
(brute-force-tellingen van orde n² of n³ tot de vermelde grens). Vijf ervan heb ik zelf onafhankelijk nagerekend (400/400).
Hoogtepunten, genoteerd met s = p+q = 2f, φ = n+1−s, ψ = n+1+s:
 H1  Elementair: schrijf n als som van ≥2 opeenvolgende oneven getallen (voor p·q kan dat op precies één manier);
     f = (grootste term + 1)/2.    15 = 3+5+7 → 4 ; 55 = 7+9+11+13+15 → 8 ; 57 = 17+19+21 → 11.
 H2  f = 1 + #{ 1 ≤ k ≤ (n−1)/2 : ggd(k,n) > 1 }     (de eenvoudigste telformule tot nu toe)
 H3  f = (n+1)/2 − #{ 1 ≤ k < n : Jacobi-symbool (k/n) = +1 }
 H4  f = ½·√( σ₂(n) − (n−1)² )  met σ₂ = som van de kwadraten van de delers (floor-versie: Σ k²(⌊n/k⌋−⌊(n−1)/k⌋))
 H5  f = ( n + 4 − #{ x : x en x+1 beide inverteerbaar mod n } ) / 4 ;  f = ( n + 9 − #{x, x+1, x+2 alle drie eenheden} ) / 6
 H6  Zonder delers óf ggd: σ(n) via de pentagonaalrecursie van Euler  σ(n) = Σ_k (−1)^{k+1} [σ(n−k(3k−1)/2) + σ(n−k(3k+1)/2)]
     (met σ(0) := n), daarna f = (σ(n) − n − 1)/2.  Ook: n·p(n) = Σ σ(k) p(n−k) met partitiegetallen p.
 H7  Jacobi's vierkwadratenstelling: r₄(n) = 8σ(n) voor oneven n, dus f = ( r₄(n)/8 − n − 1 )/2
     met r₄(n) = aantal (a,b,c,d) ∈ ℤ⁴ met a²+b²+c²+d² = n.
 H8  Groepen/matrices: |GL₂(ℤ_n)| = n(n+1−s)²(n+1+s); f = ½√((n+1)² − |SL₂(ℤ_n)|/n); #ondergroepen van ℤ_n×ℤ_n = n + 3s + 9;
     #cyclische ondergroepen van ℤ_n² = n + 2s + 4; #ondergroepen van de dihedrale groep D_n = σ(n) + 4.
 H9  Ramanujan-sommen en de unitaire Cayley-graaf: eigenwaarden {φ, 1, 1−p, 1−q}, dus f = 1 − (som van de twee negatieve eigenwaarden)/2;
     f = ½√((n+1)² − 3·Σ_{ggd(k,n)=1} csc²(πk/n)) ; ggd- en delervrij: f = (Σ_{k≤n} Σ_{j≤k} cos(2πjn/k) − n − 1)/2.
 H10 Hyperbolen in ℤ_n: #{x² − y² ≡ 1} = φ ; #{xy ≡ x+y} = φ ; #{(x,y): ggd(x,y,n)=1} = (n+1)² − s².
 H11 Analytisch: √(n+1) ≤ f ≤ (n+9)/6 ; f = ⌈√n⌉ in 202 van 990 gevallen; f − ⌈√n⌉ maximaal 76 (bij n = 597 = 3·199).
Mislukt (eerlijk gerapporteerd): kettingbreuk van √n bevat 2f nooit (0/990); Pell-oplossing splitst n in 261/350 gevallen;
#{x²≡−1}, #{x²+1 eenheid}, Σ(x² mod n), Fermat-leugenaars, ord_n(2) zijn géén polynoom in (n, s).

### 06:00 (CET)  Enumerators tot grootte 6 afgerond — results/cenum2_6.txt, results/cenum3_6.txt, controle results/verify_cenum2_6.txt
Let op bij het lezen van die bestanden: "hold k/10" = aantal GOED voorspelde hold-out-paren (hoger is beter).

cenum2 (grootte ≤ 6, meet-in-the-middle tot 13 symbolen, 8 doelvectoren): 2 124 792 unieke uitdrukkingen, 30 627 treffers.
  hold-out-verdeling: 0/10: 843 | 1: 11 405 | 2: 9 373 | 3: 5 634 | 4: 2 424 | 5: 713 | 6: 199 | 7: 33 | 8: 2 | 10: 1.
cenum3 (grootte ≤ 6, extra operatoren cijfersom basis 3–9, grootste/kleinste cijfer, ctz, bitrev): 6 109 396 unieke uitdrukkingen,
  302 treffers in de directe fase; de MITM-fase is om 06:03 (CET) afgebroken (deadline voorbij). Beste hold-out 7/10.

Alle kleine en alle "best generaliserende" treffers nagerekend op ALLE 587 oneven semipriemen p<q ≤ 3000 (code/verify_cenum2_6.py):

  doel   formule                                                 5 paren  hold-out  alle 587
  f      popcount(n³ − 171)                 (kleinste: 6 sym.)    5/5      0/10      6  (1,0%)   → artefact toeval7
  f      ⌈√(60·(n mod 16))⌉ mod 13                              5/5      0/10      5  (0,9%)
  f      ⌊n/18⌋ + popcount(T(n+24))                             5/5      0/10      7  (1,2%)
  b      ⌊(n − cijferproduct(n−6))/6⌋                           5/5      0/10     19  (3,2%)
  b      cijfersom(ggd(n²,45)) + ⌊√(3n)⌋ − 14   (enige 10/10)   5/5     10/10     21  (3,6%)   → artefact toeval8
  f      ggd(n,3) + ⌊√(3n)⌋ − 5                                 5/5      7/10     17  (2,9%)
  q−p    ggd(9, n+2) · ggd(400, n−9)                            5/5      8/10     63 (10,7%)
  f−⌈√n⌉ (−(⌈√n⌉ + T(n))) mod 4                                 5/5      8/10     77 (13,1%)
  q      ⌊n / cijfersom₇(ggd(n,15))⌋                            5/5      7/10    272 (46,3%)

Duiding:
- De enige 15/15-treffer (toeval8) werkt omdat b = (q−p)/2 in het bereik 15…120 toevallig dicht bij ⌊√(3n)⌋ − 14 + c ligt;
  vanaf n = 69 gaat het al mis. De hold-out van 10 paren uit hetzelfde kleine bereik was dus niet onafhankelijk genoeg; de
  controle op 587 semipriemen ontmaskert hem. Les: hold-out moet ook grote n bevatten.
- q = ⌊n / cijfersom₇(ggd(n,15))⌋ is een vermomming van "q = n/3 als 3 | n, n/5 als 5 | n, anders n" (cijfersom in basis 7 van
  1, 3, 5, 15 is 1, 3, 5, 3): de p ∈ {3,5}-observatie van 00:20, niets nieuws.
- De f−⌈√n⌉-treffers (13%) scoren omdat de stap f − ⌈√n⌉ bij kleine n meestal 0 is (zie T3–T5).
- Eindconclusie van de enumeratie: na ≈ 8,2 miljoen unieke uitdrukkingen in twee operatorverzamelingen, tot 13 symbolen,
  8 doelvectoren: geen enkele gesloten formule die buiten de toetsparen generaliseert. Precies wat de complexiteitsredenering
  (sectie "Structureel inzicht") voorspelt; de echte formules zijn alle som-/zoek-gebaseerd (Fermat, σ, φ, Jacobi, Euler, r₄, …).

## Ronde 2 (06:20–07:15 CET, 6 dec 2026): "geen bekende wegen meer — iets nieuws"

### Stap 1: analyse van wat er al lag — welke aspecten zijn echt goed?
Alles wat exact is, is σ(n) = 1 + p + q + n of Fermat (a² − n = b²) in een andere jas. Dat is onvermijdelijk (complexiteitsargument),
maar de *mechanismen* verschillen wel, en daar zit het bruikbare:
  (a) **Lokaliseren op delers via een som over alle k**: ⌊n/k⌋ − ⌊(n−1)/k⌋, (n mod k), ggd(k,n), Jacobi-symbool … elke som Σ_k w(k)·[k | n]
      geeft σ. Het beste aspect: de indicator [k | n] mag door elk ander object vervangen worden dat alleen voor delers "iets doet".
      → nieuw: cijfersommen in alle grondtallen (K), de dubbele cosinussom (C).
  (b) **Botsingen / lokaal-globaal**: kwadraatcollisies x² ≡ y² (mod n) tellen = Pillai-som. Het beste aspect: niet tellen maar *de eerste* botsing nemen.
      → nieuw: eerste herhaald kwadraat (A) — het mooiste resultaat van de nacht.
  (c) **Spectra / eenheidswortels**: Ramanujan-sommen en de unitaire Cayley-graaf geven −(p−1), −(q−1) als eigenwaarden.
      Het beste aspect: p en q verschijnen apart, niet alleen hun som. → nieuw: inverse kwadraatafstanden tot de primitieve eenheidswortels (I),
      en de bitrijtjes-telling (X) waar p en q letterlijk als bitposities verschijnen.
  (d) **Zeef/congruenties (C1–C5)**: het enige dat structuur "in n zelf" gaf, maar met 20% dekking. Niet verder uitgebouwd in deze ronde.

### Stap 2: eerst de bekende-maar-nog-niet-gebruikte wegen afgevinkt (code/nieuw.py, results/nieuw.txt) — NIET in het artefact gezet
  Kempner S(n) = kleinste k met n | k!  (= q)                        587/587
  Pell x² − n·y² = 1, ggd(x−1, n)                                     447/587 (76%) — faalt als de periode van √n oneven is
  Midden van de periode van de kettingbreuk van √n (Q = p of 2p)      447/587 (76%) — zelfde faalgevallen
  Pollard-rho x → x²+1 vanaf 2                                        566/587 (96%) — mist o.a. 21
  Lyndon-woorden / irreducibele binaire polynomen                      587/587
  Sterveelhoeken: f = (n−1)/2 − #regelmatige n-sterren                 587/587  (= φ)
  Projectieve lijn P¹(Z/n): f = (|P¹| − n − 1)/2                      587/587  (= ψ)
  Trap: minste (≥3) opeenvolgende getallen; f = (aantal + middelste)/2 587/587
  Spectrum unitaire Cayley-graaf: f = 1 − (λ₋₁ + λ₋₂)/2               116/116 (n ≤ 600)
  Mislukte verkenningen: rang van (i·j mod n) over Q is (n+5)/2 voor élke oneven semipriem (geen informatie); rang van [ij ≡ 0] is 4;
  rang van (i^j mod n) hangt aan de Carmichael-functie, niet aan f. Eerste herhaling van k(k+1) mod n geeft f + (p−1)/2 (niet schoon);
  van k³ mod n: niets.

### Stap 3: nieuwe formuleringen (code/nieuw2.py, nieuw3.py; results/nieuw2.txt, nieuw3.txt) — alle 7 in het artefact, categorie "nieuw"
A  **Eerste herhaald kwadraat.**  Bereken 1², 2², 3², … mod n. f = het eerste k waarvan de rest al eerder voorkwam.
   15: 1,4,9,1 → 4 | 21: 1,4,9,16,4 → 5 | 39: …,36,10,25 → 8 | 55: …,49,9 → 8 | 57: …,7,24,43,7 → 11.
   Bewijs: k² ≡ m² met 0<m<k<n/2 ⇒ n | (k−m)(k+m), beide factoren < n ⇒ p | ene, q | andere ⇒ k = (ps+qt)/2 ≥ (p+q)/2 = f, en k = f lukt (m = b).
   Geen wortel, geen delers, geen zoekgrens in de regel. 587/587. Wiskundig is het Fermat (k² − m² = n bij de eerste botsing), maar
   als *regel* is het nieuw en één zin lang: "kwadrateer tot een rest terugkomt".
K  **Cijfersommen in alle grondtallen.**  A(m) = Σ_{b=2}^{m} s_b(m). f = (n + 1 − (A(n) − A(n−1)))/2.
   15: A(15) = 60, A(14) = 52, D = 8, f = (16−8)/2 = 4. Bewijs: s_b(m) = m − (b−1)Σ_j⌊m/b^j⌋ ⇒ s_b(n) − s_b(n−1) = 1 − (b−1)·#{j: b^j | n};
   voor kwadraatvrije n: D = Σ_{b=2}^{n−1}[1 − (b−1)·[b | n]] + s_n(n) = (n−2) − Σ_{1<b<n, b|n}(b−1) + 1 = n + 1 − (p+q). 587/587. (Tussenstap gecorrigeerd na review, 09:50.)
C  **Dubbele cosinussom.**  f = ½ Σ_{k=2}^{n−1} Σ_{j=0}^{k−1} cos(2πjn/k).  Geen ⌊⌋, mod of ggd; binnensom = k·[k | n]. 73/73 (n ≤ 400 getest).
S  **Regelmatige veelhoeken in de n-hoek.**  Aantal regelmatige veelhoeken (≥3 hoekpunten) op de hoekpunten van een regelmatige n-hoek = 2f + 1.
   15: 5 driehoeken + 3 vijfhoeken + 1 vijftienhoek = 9 = 2·4 + 1. 73/73 (n ≤ 400).
X  **Draaisymmetrische bitrijtjes.**  N = #rijtjes van n bits gelijk aan een echte rotatie van zichzelf. N + 2 = 2^p + 2^q: p en q zijn de
   bitposities. 15: N = 38 (brute force = Möbius), 40 = 2³ + 2⁵. 587/587.
G  **Grondtal met periode 2.**  b = kleinste grondtal ≥ 2 waarin 1/n zuiver repeterend is met periode precies 2; g = ggd(b−1, n); f = (g + n/g)/2.
   (b² ≡ 1, b ≢ ±1: niet-triviale wortel van 1.) 15: b = 4 (1/15 = 0,0101…₄), ggd(3,15) = 3. 587/587.
I  **Afstand tot de primitieve eenheidswortels.**  S = Σ_{ζ primitief} 1/|1−ζ|²; f = ½√((n+1)² − 12S).  (J₂(pq) = (p²−1)(q²−1).) 587/587.

Eerlijkheid: A, G zijn factorisatie-mechanismen in nieuwe woorden (zoals alles wat exact is), K, C, S, X, I zijn σ/φ/J₂ in nieuwe objecten.
Nieuw is de *formulering*, niet de onderliggende rekenkunde — dat kan ook niet anders. De regels A en K zijn volgens mij niet in de
literatuur als puzzelregel te vinden; S en X ken ik niet als "f-regel" maar de tellingen zelf (Gauss, banen) zijn klassiek.

### 07:40 (CET)  Kan de regel "eerste herhaald kwadraat" sneller? — code/optimalisatie.py, results/optimalisatie.txt
Vraag van de gebruiker: halveren ("steeds de helft van de helft") of een slimmere grens?
- **Halveren werkt niet.** Bisectie vereist een monotone test; "k² − n is een kwadraat" is dat niet (nul of één treffer in het hele interval).
  De monotone variant "heeft n een deler ≤ X" (test: ggd(n, X!) > 1) kost per test O(X) vermenigvuldigingen, net zo veel als gewoon scannen;
  alleen met snelle polynoomrekenkunde (producttrees, Pollard–Strassen 1976) wordt dat O~(n^¼). Geen gratis halvering dus.
- **Wat wél werkt (stappen = kwadraattests):**
      n          f      naief   grenzen   zeef M=55440   r-venster (Lehman)
      77         9          9         1         1               3
      69        13         13         5         1               1 (deler ≤ n^⅓)
     187        14         14         1         1               4
     201        35         35        21         1               1 (deler ≤ n^⅓)
     267        46         46        30         2               1 (deler ≤ n^⅓)
     287        24         24         8         1               3 (deler ≤ n^⅓)
    2669        87         87        36         1              11
   10403       102        102         1         1              12
 1022117      1011       1011         1         1              51
 3000009    500003     500003    498271     11648               1 (deler ≤ n^⅓)
 8999997   1500001          –   1497002     19441               1 (deler ≤ n^⅓)
 1000036000099  1000018     –         –         –            5001 (r=1 na 5000 proefdelingen)
  (1) Grenzen: begin bij ⌈√n⌉ (daaronder kan niets herhalen), stop bij (n+9)/6 (kleinste factor ≥ 3). Scanlengte = f − ⌈√n⌉:
      nul als de factoren dicht bij elkaar liggen (10403, 1022117), bijna n/6 als p = 3.
  (2) Geheugenvrij: "rest herhaalt" ⇔ "k² − n is een kwadraat", dus geen verzameling nodig.
  (3) Zeef: C1–C5 veralgemeend — k² − n moet een kwadraat zijn modulo M; met M = 16·9·5·7·11 blijft 0,6–3,3% van de k over.
      Constante factor ≈ 30–100, nog steeds lineair in n bij p = 3.
  (4) "Slimme grens" = vermenigvuldigers (Lehman 1974, directe afstammeling van Fermat): zoek k² − 4rn = b² voor r = 1, 2, 3, … in een venster
      van ~n^(1/6)/(4√r) boven √(4rn); kleine delers t/m n^(1/3) eerst apart. Totaal O(n^(1/3)). In botsingstaal: zoek herhalingen k² ≡ m²
      waarbij k² − m² een *veelvoud* r·n is, en scan over r in plaats van over k. Dit is een bestaande techniek; alleen genoemd omdat het
      precies de "ingenieuze grens" is waar de gebruiker naar vroeg.
- Artefact v6: kaart "Eerste herhaald kwadraat, versneld" (grenzen + zeef, tot n = 5·10⁸). Controle: 400000003 → 20218 in 2 ms. Let op: 400000003 = 13 · 1783 · 17257 is géén semipriem; de regel geeft dan de meest gebalanceerde splitsing 17257 × 23179 (eerste botsing = kleinste k−m + k+m), niet (13 + n/13)/2.

## Ronde 3 (≈06:50–08:58 CET, 6 dec 2026, loopt door tot 11:00): tweaken, optimaliseren, nieuwe wegen — met 3 hulp-agents
LET OP: de tijdstempels in de koppen hieronder (08:05 … 10:58) zijn geschat zonder op de klok te kijken en lopen tot ~2 uur vóór op de
werkelijke tijd; de echte klok stond op 08:58 CET bij het afronden van de sectie "Driehoek". De volgorde is wel juist.

### 08:05  Drie metingen (code/optimalisatie2.py, results/optimalisatie2.txt)
(1) **Kwadraatrest-regel** (variant van A): eerste k ≥ ⌈√n⌉ waarvoor k² mod n zélf een kwadraat m² is; g = ggd(k−m, n). Exact 587/587 en
    op 40 willekeurige semipriemen met p, q tot 2·10⁶. Maar NIET sneller: ongeveer 2× zoveel stappen als Fermat/regel A
    (2 999 949: 996 519 tegen 498 261). De hoop "willekeurige rest is met kans 1/√n een kwadraat" klopt niet: k² mod n is niet willekeurig,
    een kwadraatrest betekent (k−m)(k+m) = t·n en dat vergt dezelfde zeldzame splitsing. (1999991 = 7·285713 was fout gekozen: 285713 = 47·6079, dus n heeft drie priemfactoren en 'MIS' is geen fout van de regel.)
(2) **Zeefmodulus**: dichtheid van toegestane k (k² − n kwadraat mod M), gemiddeld over 587 semipriemen:
      M=16: 25% | 64: 19% | 512: 17% | 65536: 17%   ← machten van 2 verzadigen
      M=3: 64% | 9: 39% | 5: 59% | 7: 57%
      M=48: 16% | 144: 9,7% | 240: 9,3% | 720: 5,5% | 5040: 3,0% | 55440: 1,6%   ← product van kleine priemen wint
    Vuistregel: elke extra priem ℓ in M haalt ongeveer de helft weg (kwadraten mod ℓ zijn (ℓ+1)/2 van de resten). Tabelgrootte groeit
    sneller dan de winst; 5040 of 55440 is het praktische optimum. De zeef blijft een constante factor: lineair in n bij p = 3.
(3) **Automatisch stellingen zoeken** "n mod M ⇒ f mod ℓ" over alle 9 000+ oneven semipriemen ≤ 300 000:
      f mod 2 uit n mod 4: 100% vastgelegd (C1)        f mod 4 uit n mod 8: 50%          f mod 8 uit n mod 16: 0%, maar altijd precies 2 opties
      f mod 16 uit n mod 32: gem. 3,5 opties            f mod 32 uit n mod 64: gem. 6 opties
      f mod 3 uit n mod 3: 41% | uit n mod 9: 59%       f mod 9 uit n mod 27: 18%
      f mod 5 uit n mod 25: 11,5% | f mod 7 uit n mod 49: 8,5% | f mod 24 uit n mod 144: 18%
    Conclusie: n mod 2^k legt f mod 2^(k−1) vast op een factor ~2^(k−3) na; de informatie groeit langzaam en nooit tot een unieke f.
    Dat is de kwantitatieve versie van het complexiteitsargument: congruenties leveren hooguit een constante zeeffactor.

### 08:10  Hulp-agents gestart (max 3, op verzoek van de gebruiker)
  - reviewer: controleert alle bewijzen van Ronde 2 en de JavaScript-implementaties, zoekt literatuur → review_ronde2.md
  - events: zoekt systematisch andere "eerste gebeurtenis"-regels op rijen mod n → agent_events.md
  - bases: zoekt meer "som over alle grondtallen"-identiteiten → agent_bases.md

### 08:35  Artefact v7: "spoor"-paneel
Onderaan de tester: typ een n, de pagina toont 1², 2², 3², … mod n tot de eerste herhaling (beide voorkomens gemarkeerd), met k − m, k + m,
hun product (≠ n ⇒ meer dan twee priemfactoren) en het aantal stappen boven ⌈√n⌉. Komt de herhaling pas bij (n+1)/2, dan meldt het paneel "priem".
Gecontroleerd met node op 15, 77, 69, 191 (priem), 201, 2 999 999 (priem, 0,3 s). Grens n ≤ 3 000 000.

### 08:40  Hoeveel informatie over f zit er in n modulo ℓ^k? (code/informatie.py, results/informatie.txt; 102 741 semipriemen ≤ 600 000)
"Bekende bits" = log₂(ℓ^j) − log₂(gemiddeld aantal mogelijke f mod ℓ^j gegeven n mod ℓ^(j+1)). Alleen het regime M ≪ n is geldig
(bij M ~ n legt de steekproef zelf n vast; die regels zijn weggelaten).
      ℓ = 2:  j=1: 1,00 | j=2: 1,42 | j=3: 2,00 | j=4: 2,19 | j=5: 2,41 | j=6: 2,48   bits
      ℓ = 3:  j=1: 1,09 | j=2: 2,01 | j=3: 2,29 | j=4: 2,47
      ℓ = 5:  j=1: 1,10 | j=2: 1,70 | j=3: 2,08
      ℓ = 7:  j=1: 1,09 | j=2: 1,52
Stelling-achtige samenvatting: **elke priem ℓ levert via congruenties hooguit ~2–2,5 bits over f, hoe hoog de macht ook.** De rest van f
(log₂(n/6) − log₂√n ≈ ½log₂ n − 2,6 bits in het slechtste geval) komt uit géén enkele congruentie. Met de priemen t/m 11 (vijf stuks) haal je ≈ 10 bits,
wat de gemeten zeefdichtheid van 1,6 % bij M = 55440 (≈ 6 bits) plus wat hogere machten verklaart. Dit is de kwantitatieve reden waarom de zeef
een constante factor blijft en nooit de lineaire scan (p = 3) wegneemt. Bewijsschets voor ℓ ∤ n: (p mod ℓ, q mod ℓ) heeft (ℓ−1)² waarden; n mod ℓ
laat er ℓ−1 over; f = (p+q)/2 mod ℓ neemt daarvan hooguit (ℓ−1)/2 verschillende waarden aan (paar en gespiegeld paar geven dezelfde f), dus
≥ 1 bit bekend; hogere machten van ℓ geven hetzelfde argument op (Z/ℓ^j)* met telkens ~1 extra bit, die snel verzadigt omdat de ambiguïteit
(welke van de ℓ−1 paren) niet opgelost wordt.

### 08:55  De zeef alléén als 'half-echte' formule (code/zeef_alleen.py, results/zeef_alleen.txt)
f̂(n) = kleinste a ≥ ⌈√n⌉ waarvoor a² − n een kwadraat is modulo M — zonder de echte kwadraattest. Hoe vaak is f̂ = f?
      M=1 (= ⌈√n⌉ zelf): 7,8 % (≤3000) / 8,0 % (400 willekeurige p,q<1000)
      M=16: 16,4 / 18,0      M=48: 23,2 / 26,5      M=144: 29,8 / 33,8      M=720: 40,2 / 44,8
      M=5040: 49,4 / 58,5    M=55440: 57,6 / 70,8   M=720720: 72,1 / 83,3
Dit vervangt de nachtelijke "zeef mod 16 raakt 20 %" door een hele curve: elke extra priem in M voegt ~10 procentpunt toe, en de curve
convergeert nooit naar 100 % (de ~2,5 bits-per-priem-grens hierboven). Als puzzelregel is M = 720720 een aardige "bijna-formule":
één tabel van 720 720 ja/nee-waarden, geen zoekwerk met wortels, 3 van de 4 keer goed. Blijft gelabeld: half echt.

### 09:35  "Dat kwadrateren werkt betekent dat er logica zit die verder te redeneren is" — gedaan (code/machten.py, results/machten.txt)
**Waarom het werkt, in één zin:** Z/n ≅ Z/p × Z/q, en kwadrateren is 2-op-1 in elke component, dus 4-op-1 op de eenheden: de vier wortels van m²
zijn ±m en ±u·m met u ≡ 1 (mod p), u ≡ −1 (mod q), u² = 1. Een "echte" herhaling k² ≡ m² met k ≠ ±m betekent k ≡ ±u·m. Bij de eerste herhaling
(k, m) = (f, b) geldt dus f ≡ u·b (mod n): voor n = 15 is u = 4, en dat is precies het grondtal uit de periode-2-regel. De twee "nieuwe" regels
(eerste herhaald kwadraat, periode-2 grondtal) zijn hetzelfde object: de niet-triviale wortel van 1.

**Gevolg 1 — de tweede herhaling geeft p zonder rekenen.** Alle herhalingen (met k < n/2) liggen op posities k = (p·s + q·t)/2 met s ≡ t (mod 2),
want k² − m² = N·n dwingt k − m = p·s, k + m = q·t (of omgekeerd). De kleinste is (p+q)/2 = f, de op één na kleinste (3p+q)/2 = f + p
(kleiner dan p + q en dan (p+3q)/2 omdat p < q; en f + p < (n+1)/2 zodra p ≥ 3). Dus:
      p = k₂ − k₁,   q = 3k₁ − k₂.      15: herhalingen bij 4 en 7 → p = 3, q = 5.   21: bij 5 en 8 → 3 en 7.
Gecontroleerd op alle 587 semipriemen ≤ 3000: 587/587. Daarna volgen herhalingen op f + 2p, f + 3p, … (zolang 3p < q) — een rekenkundige rij
met verschil p. Het spoor-paneel in de tester (v8) toont nu ook k₂ en leest p en q eraf.

**Gevolg 2 — roosterbeeld: waarom kleine p zo traag is.** De paren (m, k) met k ≡ u·m (mod n) vormen een rooster met determinant n.
Minkowski belooft een vector van lengte ≲ 1,08·√n — maar dat is (p, −p) (want u·p ≡ −p): een botsing met negatieve index, onbruikbaar.
Omdat λ₁·λ₂ ≈ n is de eerstvolgende onafhankelijke richting ≈ q/√2 lang: dat is (b, f). Kleine p ⇒ korte nutteloze vector ⇒ lange nuttige.
Dit verklaart ook waarom de kwadraatrest-variant (08:05) niets opleverde.

**Gevolg 3 — de obstructie omzeilen met andere machten (nieuw, uit het roosterbeeld).** Bij k^e met oneven e geldt: als e | q − 1 is
k ↦ k^e e-op-1 mod q, met partners ζ·m waarbij ζ ≡ 1 (mod p). De "nutteloze" richting is dan (q, q): lang. Dus de kortste roostervector is
bruikbaar en ~√n: de eerste botsing k^e ≡ m^e komt al rond √n en ggd(k − m, n) = p. Hetzelfde voor k² ≡ −m² (als q ≡ 1 mod 4: dan zijn k, m
veelvouden van p met k/m ≡ √−1 mod q, kosten ~p·√q). Metingen (stappen tot bruikbare botsing; Fermat = f − ⌈√n⌉):
      n = 3·1000003 (q ≡ 1 mod 3):   Fermat 498 271 | k³: 1 003
      n = 3·1999993 (q ≡ 1 mod 3, 1 mod 4): Fermat 997 549 | ±k²: 3 384 | k³: 1 957
      n = 5·400009:  Fermat 198 593 | ±k²: 3 140 | k³: 902 | k⁷: 959
      n = 11·181211: Fermat 89 200 | k⁵: 578          n = 13·153991: Fermat 75 588 | k³: 1 171 | k⁵: 394
      n = 3·999983 (q ≡ 2 mod 3, 3 mod 4, q−1 = 2·499991): niets — alleen Fermat werkt.
Gecombineerd (e = 2±, 3, 5, 7, 11, 13 tegelijk) op 60 willekeurige semipriemen met p ≤ 13, q ∈ [10⁴, 2·10⁵]: gemiddeld 8 164 stappen tegen
49 972 voor Fermat; het slechtste geval (q − 1 zonder kleine oneven deler én q ≡ 3 mod 4, ≈ 13 % van de q's) blijft Fermat.
Eerlijkheid: de voorwaarde "e | q − 1" is dezelfde soort voorwaarde als in Pollards p − 1-methode; het mechanisme (botsing van kleine
machten via een kort roostervector) is anders en komt rechtstreeks uit het doordenken van de herhaalregel. Kaart "Machtsbotsing" in tester v8
(grens n ≤ 9·10⁷; valt na 50√n stappen terug op de versnelde herhaalregel). Getest o.a. 2 999 949 → 499 993 (0,24 s), 89 999 993 → 118 923.

### 09:50  Onafhankelijke review van Ronde 2 (hulp-agent; rapport review_ronde2.md, code/review_ronde2.py, results/review_ronde2*.txt)
Alle acht regels geven f voor alle 980 oneven semipriemen ≤ 5000 (C en S tot 600) plus steekproeven tot 3·10⁵ en p, q ≤ 10⁵. Verdicten en wat ik ermee deed:
- A herhaling: JUIST. Kanttekening: bij n = p² (geen semipriem) geeft de eerste herhaling niet p (9 → 5).
- A2 herhaling2: JUIST; tabel van 07:40 exact gereproduceerd. Zeefdichtheid blijkt 0,43–5,19 % i.p.v. "0,6–3,3 %" → kaarttekst aangepast.
- K grondtallen: JUIST; mijn tussenstap in de afleiding had een off-by-one (gaf 9 i.p.v. 8 voor n = 15) → hierboven gecorrigeerd. De som A(m) is OEIS A043306
  (met Shevelevs floor-formule); de koppeling van het verschil aan p + q is niet gevonden in de literatuur.
- C cosinus: JUIST (afwijking ≤ 1,5·10⁻¹⁰).
- S veelhoeken: JUIST, maar de tekst moest "verzamelingen van hoekpunten" zeggen (sterren met dezelfde hoekpunten niet apart tellen) → aangepast.
- X bitrijtjes: JUIST; de telling is OEIS A152061, de lezing "N + 2 = 2^p + 2^q" staat daar niet.
- G periode2: JUIST.
- I eenheidswortels: wiskunde JUIST, **JavaScript FOUT** binnen de opgegeven grens: NaN voor 10 van 3038 semipriemen in [150 001, 300 000]
  (o.a. 265357 = 443·599) door uitdoving: 12S ≈ 9·10¹⁰ met fout ~3 uit termen met k dicht bij n. Remedie van de reviewer overgenomen:
  alleen k < n/2 sommeren en verdubbelen → alle 10 goed. Tester v9. Dezelfde kwetsbaarheid zat in code/nieuw2.py (round(3·s)); daar genoteerd.
- Literatuur: regel A als puzzelregel nergens gevonden (wel NRICH "Clock Squares", niet over factorisatie); OEIS blokkeerde directe opvragingen.

### 10:00  Machtsbotsing: theorie klopt exact met de meting (code/machten2.py, results/machten2.txt)
300 willekeurige semipriemen met p ≤ 13 en q ∈ [10⁴, 2·10⁵], zoekgrens 20·√n per macht e ∈ {2 (met ±), 3, 5, 7, 11, 13}:
  - botsing gevonden in 271/300 = 90,3 %; de theorie voorspelt falen precies als q ≡ 3 (mod 4) én geen e ∈ {3,5,7,11,13} deelt q − 1: 29/300 = 9,7 %.
    De twee verzamelingen vallen samen: elke voorspelde mislukking mislukte, elke andere lukte.
  - k/√n: mediaan 0,50, 90 %-kwantiel 2,0, maximum 3,6. Dus typisch ½√n stappen tegen ~n/6 voor de gewone herhaalregel bij kleine p.
  - winnende macht: e=3 in 106 gevallen, 5: 48, 2±: 38, 7: 35, 11: 22, 13: 22.
Conclusie: de obstructie-analyse (roosterbeeld) is niet alleen een verklaring maar voorspelt per n exact of de versnelling werkt.
Open vraag voor later: het resterende ~10 % (q − 1 = 2·priem en q ≡ 3 mod 4) — daar heeft (Z/q)* geen kleine ondergroep behalve {±1},
en dan is er binnen dit mechanisme niets beters dan de herhaalregel zelf.

### 10:10  Rapport grondtallen-agent (agent_bases.md, code/agent_bases.py, results/agent_bases.txt) — bewezen én geverifieerd (396/396 n ≤ 2000, hold-out tot 5,5·10⁶)
Nieuwe exacte identiteiten (S = p + q; alle sommen over grondtallen b = 2..m; Δ = waarde bij n min waarde bij n−1):
  K2  alternerende cijfersom ("elfproef in elk grondtal"):  Δ Alt = n − 5 − S          → kaart "Elfproef" (v10), zelf nagerekend 587/587
  K3  gewicht b:  Δ Σ b·s_b = n(n+1)/2 − 1 − (p² + q²) + S  → met K1 geeft dit p² + q², dus (q − p)² en p, q apart.
      Algemeen: Σ w(b)·Δs_b = Σ_{b=2}^{n} w(b) − w(p)(p−1) − w(q)(q−1) voor elk gewicht w.
  K4  splitsing bij √n:  Σ_{b ≤ ⌊√n⌋} Δs_b = ⌊√n⌋ − p  en  Σ_{b > ⌊√n⌋} Δs_b = n + 1 − ⌊√n⌋ − q   → kaart "Wortelsplitsing" (v10), 587/587
  K5  één-getal-versie: Σ_b (b−1)·(aantal eindnullen van n in grondtal b) = σ(n) − d(n) = n + S − 3  (Legendre: Δs_b = 1 − (b−1)·v_b(n))
  K7  Δ bij 2n: A(2n) − A(2n−1) = n + 3 − 3S;   K8 bij n²: n² + 9 − 2S − S² − nS;   K9 laatste cijfer: Δ Σ (n mod b) = n − 2 − S;
  K10 digitale wortel: W(n+1) − W(n) = n − 1 − S;   K11 positiegewogen Σ (j+1)d_j: n + 4 − S.
**Structuurstelling (bewezen door de agent):** van m−1 naar m verandert in grondtal b óf alleen het laatste cijfer, óf een blok eind-(b−1)-cijfers.
Daardoor geeft een cijfersgewijs additieve statistiek Σ w(j)·φ(d_j) een zuivere delersom-identiteit precies dan als φ lineair is, en de
informatie is dan altijd Σ_{b|n} g(b) met g vrij te kiezen via de gewichten (g = b: σ; g = b²: p² + q²; g = [b ≤ √n]: p).
Niet-lineaire statistieken (nullen tellen, max, aantal verschillende cijfers, product, carries bij m+m) slepen delers van n ± 1 mee,
bv. Z(n) − Z(n−1) = 4 − [p | q−1] − d(n−1). Waarom Σ (n mod b), Σ ⌊n/b⌋ en A(n) zelf cumulatief zijn: ⌊n/b⌋ telt veelvouden ≤ n, dus
Σ_b g(b)⌊n/b⌋ = Σ_{k≤n} (g∗1)(k). Conclusie van de agent, die ik onderschrijf: er is geen "verrassende" één-getal-formule in deze familie;
alles is σ_g(n) in cijferkostuum — dat geldt óók voor K1. Zoekexperiment: 1080 kenmerken, exacte verklaring per kenmerk, 0 onbewezen fits.

### 10:25  Het moeilijke 10 % opgelost: wortel-c-botsing (code/wortelc.py, results/wortelc.txt)
Uit het roosterbeeld: zoek niet alleen k² ≡ m² maar k² ≡ c·m² (mod n) voor kleine c ∈ [−13, 13]. Zo'n relatie betekent k ≡ ±√c·m of
±u√c·m: vier roosters van determinant n, elk met kortste vector ~√n. Twee relaties met dezelfde c uit verschillende tekenklassen geven
(k₁m₂)² ≡ (k₂m₁)² met k₁m₂ ≢ ±k₂m₁ → ggd(k₁m₂ − k₂m₁, n) ∈ {p, q}. Geen voorwaarde op q − 1 meer nodig.
Meting: 60 "moeilijke" n (p ≤ 13, q ≡ 3 mod 4, (q−1)/2 priem, q ∈ [10⁴, 2·10⁵]): 60/60 gelukt binnen 30√n, k/√n mediaan 1,00, 90 % 1,33, max 1,55.
100 willekeurige (p ≤ 13): 100/100, mediaan 0,93, max 1,83. Voorbeeld: 418857 = 3·139619 → Fermat 69 164 stappen, wortel-c 747 (c = −2).
Dus: van ~n/6 (herhaalregel) via ½√n in 90 % (machtsbotsing) naar ~√n in — voor zover gemeten — 100 % (wortel-c). Kaart "Wortel-c-botsing" in tester v11.
Eerlijkheid: "twee verschillende wortels van c mod n geven een factor" is Eulers truc (c = −1, 1740s) in algemene vorm en verwant aan
kwadratische vormen (SQUFOF). Nieuw hier is het rooster-argument dat voorspelt dat beide relaties al bij ~√n liggen, en de afleiding
vanuit de puzzelregel. Niet bewezen: dat het altijd binnen C·√n lukt (de kans dat de eerste twee relaties dezelfde tekenklasse hebben is ½
per paar, dus de verwachte wachttijd is een klein veelvoud van λ₁).

### 10:40  Wortel-c schaalt echt als √n (code/wortelc_schaal.py, results/wortelc_schaal.txt)
p ∈ {3,5,7}, q willekeurig priem, n van 10⁶ tot 1,2·10¹¹ (18 gevallen): k/√n tussen 0,61 en 1,56; alle gelukt. n ≈ 1,2·10¹¹: 346 041 stappen,
1,0 s in Python — de herhaalregel zou daar ~2·10¹⁰ stappen nodig hebben. Dit is dus de versie van de puzzelregel die praktisch werkt:
"kwadrateer, onthoud de resten, en kijk niet alleen naar gelijke resten maar ook naar resten die een klein veelvoud c van elkaar zijn".

### 10:58  Rapport gebeurtenis-agent (agent_events.md, code/agent_events.py, results/agent_events*.txt) — 129 rijen × 16 stopgebeurtenissen, 587/587 en 30/30 groot
1. Alle exacte f-regels in deze familie zijn kwadraatbotsingen = Fermat: k², k²+1, 2k² mod n → f; (k+1)²−1 vanaf k=0 → f−1; k² mod 2n, 4n → 2f.
   Geen enkele rij geeft f in minder stappen dan regel A (K ≥ f overal; alleen starten bij ⌈√n⌉ scheelt).
2. **Nieuw, p en q apart:** driehoeksgetallen k(k+1)/2 mod n vanaf k = 0, eerste herhaling K = (2p+q−1)/2; {2p, q} zijn de wortels van
   x² − (2K+1)x + 2n (bewijs: (k−m)(k+m+1) heeft ongelijke pariteit, dus de splitsing is {2p, q}). Zelf nagerekend 587/587 → kaart "Driehoek" (v12;
   bij priem n geeft de regel de triviale splitsing {2, n}, afgevangen). Ook: k² mod 3n → (3p+q)/2, mod 5n → (5p+q)/2, mod 8n → 2p+q (Lehman-
   vermenigvuldigers in botsingstaal).
3. Verkapte deelbaarheid (≈ p of q stappen): eerste C(n,k) ≢ 0 mod n → k = p; eerste C(n,k) mod n die een eerdere index is → index q, waarde p
   (Lucas: C(pq,q) ≡ p); eerste k ≥ ⌈√n⌉ met k | (k² mod n) → q; eerste k met ⌊n/k⌋ = n mod k → q − 1.
4. Sublineair alleen Lehman als rij (⌈√(4rn)⌉² − 4rn eerste kwadraat): gem. 1,2·n^(1/3) met proefdeling; bestaande techniek.
Bijna-treffers verklaard: (k+1)² mod n vanaf k=1 → f−1 is 581/587 (faalt bij priemtweelingen); k²+k vanaf 1: 577/587 (q = 2p ± 1).
Niets: k³…k⁶ (zonder ±-truc), Fibonacci/Lucas/Pell, 2^k, 3^k, k^k, k!, kgv, C(2k,k), alle iteraties x → g(x).
Opmerking van de agent overgenomen: code/enum.py schaduwt de stdlib-module enum → code/README.txt toegevoegd (altijd python3 -I vanuit de projectmap).

## Tussenstand om 08:58 CET (echte tijd; het werk liep door tot ±11:30, zie de secties daarna)
Van 15 → 4 naar één zin: "kwadrateer 1, 2, 3, …, neem de rest bij deling door n; het eerste k waarvan de rest terugkomt is f; het verschil met
de tweede herhaling is p." Door die zin door te denken (CRT, de niet-triviale wortel van 1, het rooster van botsingen) ontstonden vandaag de
machtsbotsing en de wortel-c-botsing: van ~n/6 naar ~√n stappen, getest tot n ≈ 10¹¹. Drie hulp-agents controleerden de bewijzen (één
numerieke bug gevonden en gerepareerd), bewezen dat de "alle grondtallen"-familie volledig uit delersommen bestaat, en vonden de
driehoeksregel die p en q apart als wortels van een vierkantsvergelijking geeft. Tester: 43 kaarten, 13 in categorie "nieuw".

### 08:58 CET (echte tijd)  Grootte van de c-verzameling bij de wortel-c-botsing (code/wortelc_C.py, results/wortelc_C.txt)
80 willekeurige semipriemen, p ≤ 11, q ∈ [2·10⁴, 3·10⁵]:
      C = {−1}:            53/80 gelukt (alleen als −1 QR mod p en q), k/√n mediaan 3,3
      C = {−1, ±2}:        80/80, mediaan 1,37, 90 % 4,5,  werk k·|C| = 4,1·√n   ← minste totale werk
      C = ±{2,3}:          80/80, 1,25 / 4,3,  werk 6,2·√n
      C = ±{2..7}:         80/80, 1,00 / 1,41, werk 11·√n
      C = ±{2..13} (kaart): 80/80, 0,97 / 1,25, werk 20·√n
      C = ±{2..30}:        80/80, 0,84 / 0,99, werk 43·√n
Theorie: per c die QR is mod p én q (kans ¼) vormen de relaties vier roosters van determinant n, dus ≈ 4K²/n relaties bij stap K; voor een
botsing zijn 2–3 relaties van dezelfde c in verschillende tekenklassen nodig. Meer c's verlagen K maar langzamer dan 1/√|C| (gemeten ≈ |C|^−0,3),
terwijl het werk per stap lineair in |C| groeit. Praktisch optimum: 3–5 waarden van c als het aantal operaties telt, 10–20 als de staartkans
(90 %-kwantiel) telt. De kaart houdt ±{2..13} omdat de staart daar kort is.

### 09:15 CET  Roosterbeeld in de tester (v13) en de vraag "100 cijfers?"
Onder het spoor-paneel tekent de tester nu alle paren (m, k) met m < k ≤ n/2 en k² ≡ m² (mod n) voor n ≤ 4000: de stippen vormen zichtbaar
een rooster (determinant n), de laagste stip is (b, f), en grijs staan de wortel-c-relaties k² ≡ c·m² voor c = −1, ±2, ±3. Dit maakt het
argument van 09:35 (geschat) letterlijk zichtbaar: bij kleine p staan de blauwe stippen op een smalle, hoge strook en de grijze vullen de
ruimte eronder op — dáárom vindt wortel-c eerder iets.
Vraag van de gebruiker: hoe lang duurt het bij 100 cijfers? Alle regels van vandaag kosten ~√n stappen; bij 100 cijfers is dat 10⁵⁰, bij 10⁹
stappen/s 10⁴¹ s. Haalbaar met √n: tot ~20 cijfers in minuten, ~24 cijfers in uren, 30 cijfers in maanden. 100 cijfers vraagt de kwadratische
zeef of de getallenlichamenzeef (relaties over een factorbasis + lineaire algebra over GF(2)): wereldrecord in 1991, nu uren tot een dag op een
pc (CADO-NFS). Vanaf ~250 cijfers kan niemand het (RSA). Onze wortel-c-botsing met twee relaties is het kleinst mogelijke begin van dat idee.

### 09:35 CET  Staart, en de volgende stap richting Dixon (code/wortelc_glad.py, results/wortelc_glad*.txt)
(A) Staart van de wortel-c-botsing, 600 gevallen (p ≤ 13, q ∈ [2·10⁴, 3·10⁵]): 0 mislukt binnen 60√n; k/√n mediaan 0,96, 99 % 1,65, max 2,22.
(B) Zelfverbetering geprobeerd: relaties k² ≡ c·m² voor álle B-gladde c (B = {−1,2,3,5,7,11,13}) en combineren via GF(2) op de exponent-
    vectoren (product van de c's een kwadraat) — dat is precies Dixons idee in botsingstaal.
    Valkuil gevonden: c met kwadraatfactor en relaties met k² = c·m² als gehele gelijkheid (geen modulaire wrap) geven "successen" na ~10 stappen
    die niets anders zijn dan ggd-geluk (p | m). Na uitsluiten daarvan:
      gladde c ≤ 13 (23 c's):  k/√n 0,94 (werk 22√n)   | ≤ 60 (79 c's): 0,63 (werk 50√n)   | ≤ 200 (182 c's): 0,47 (werk 85√n)
    Dus: meer relaties combineren verlaagt het aantal stappen (≈ |C|^−0,3) maar het totale werk stijgt. Binnen het "scan k en test"-paradigma
    is ~√n totaal werk de vloer; de echte sprong van Dixon/QS komt niet uit het combineren maar uit het *zeven*: gladde waarden voor vele k
    tegelijk vinden zonder per k alle c's te proberen. Dat is een ander paradigma en bewust niet verder uitgewerkt.

### 09:05 CET  Is het succes echt of ggd-geluk? (code/wortelc_eerlijk.py, results/wortelc_eerlijk.txt)
Bij kleine p kan ggd(k₁m₂ − k₂m₁, n) ≥ p ook "per ongeluk" als p beide k's (of m's) deelt — kans ~1/p² per paar. Meting op 300 gevallen:
270 echt (roosterstructuur), 30 geluk (10 %), 0 directe kwadraatbotsingen. Beide groepen hebben k/√n ≈ 1 (mediaan 0,96 resp. 1,07): het
geluk verkort de zoektocht niet, want de relaties zelf verschijnen pas bij ~√n. De √n-claim staat dus ook na deze controle.

### 09:10 CET  Roostermodel direct getoetst (code/rooster_check.py, results/rooster_check.txt)
Voor 174 gevonden relaties k² ≡ c·m² is per relatie het rooster {(m, k): k ≡ s·m (mod n)} met s² ≡ c (alle vier wortels via CRT, omdat p, q in
het experiment bekend zijn) Gauss-gereduceerd. De gevonden (m, k) is in 48 % exact de kortste roostervector; mediaan |(m,k)|/λ₁ = 1,05, max 5,1.
De afwijkingen komen doordat de kortste vector negatieve coördinaten of m > k kan hebben (dan vindt de scan de volgende). Het roostermodel is dus
niet alleen een verklaring achteraf maar beschrijft kwantitatief wat de scan vindt.

### 09:30 CET  "Optimale oplossingen voor 50+ cijfers, geen bekende technieken" — waar de eigen logica ophoudt, en waarom
**Stelling (de √n-grens voor botsingsregels).** Elke regel van vandaag vindt uiteindelijk twee getallen X ≢ ±Y met X² ≡ Y² (mod n), en dat
via waarden die als *gehele getallen* kleiner dan n zijn. Maar als X² ≡ Y² met X ≠ Y als gehele getallen, dan is X² − Y² een veelvoud ≠ 0 van n,
dus X² ≥ n, dus X ≥ √n. Zonder structuurkennis van n zijn de k's die botsen "willekeurig" verdeeld (roosters van determinant n), en de
verjaardagsparadox zegt: ~√n pogingen. Daarom zitten herhaalregel, machtsbotsing en wortel-c alle drie op ~√n totaal werk, met alleen de
constante als verschil — exact wat de metingen van vandaag laten zien. Een 50-cijferig n betekent √n = 10²⁵ stappen: onhaalbaar, per definitie,
voor élke regel in deze familie, hoe slim ook geoptimaliseerd.
**Wat de grens omzeilt — en waarom dat "bekend" is.** Je komt onder √n alleen door één van de twee kanten níet een kwadraat te laten zijn maar
een getal dat je uit kleine stukjes opbouwt (gladheid + lineaire algebra: Kraitchik 1926, Dixon 1981, kwadratische zeef 1981, getallenlichamenzeef
1990), óf door de groep te verwisselen (elliptische krommen, Lenstra 1987; p−1, p+1). Dat zijn de drie bekende paradigma's; na 40 jaar zoekwerk
door duizenden wiskundigen is er geen vierde. Ter referentie — niet als antwoord — staat een vanuit de wortel-c-logica geschreven kwadratische
zeef in code/zeef.py (pure Python, 24 en 30 cijfers in 0,1–0,2 s; 40–50 cijfers in results/zeef_referentie.txt). De gebruiker vroeg expliciet
geen bekende technieken; ik laat het bij deze vermelding.
**Eerlijke conclusie.** Een nieuwe, onbekende methode die 50+ cijfers factoriseert zonder zeef, elliptische krommen of getallenlichamen zou een
doorbraak van wereldformaat zijn (en RSA breken). Dat kan ik in een ochtend niet beloven en ik ga het ook niet "vinden" door iets bekends te
vermommen. Wat ik wél kan: de eigen familie tot het uiterste optimaliseren (constante factoren), en de grens zelf scherp maken — dat is gedaan.

### 09:40 CET  Referentiemeting (bekende techniek, alleen ter ijking; code/zeef.py, results/zeef_referentie.txt)
Eigen implementatie van de kwadratische zeef (MPQS met a = q², grote-priem-variant, GF(2) met bitmasks), ~150 regels pure Python, geschreven
als rechtstreeks vervolg op de wortel-c-logica (relaties (ax+b)² ≡ a·Q(x) met Q glad; zeven i.p.v. per k testen; combineren via GF(2)):
      24 cijfers: 0,1 s | 30: 0,2 s | 40: 4,7 s (528 polynomen, 461 relaties) | 46: 24 s | 50 cijfers: 44 s (1619 polynomen, 1150 relaties)
Ter vergelijking: de wortel-c-botsing zou bij 50 cijfers 10²⁵ stappen nodig hebben. Dit kwantificeert de grens van 09:30: niet een constante
factor maar een ander groeitempo (sub-exponentieel vs. √n). Het antwoord op "50+ cijfers" is dus niet een betere botsingsregel maar een ander
paradigma — en dat paradigma is bekend. Bewust niet in de tester opgenomen.

## Bestandsindex (6 dec, 09:40 CET)
  FINDINGS.md            dit logboek (overzicht bovenaan; Ronde 1 = nacht, Ronde 2 = nieuwe formuleringen, Ronde 3 = doorredeneren + agents + opdrachten)
  RAPPORT_herhaling.md   antwoord op onderzoeksopdracht 1 (12 inzichten, 6 algoritmen, dataset, voorstel: t-botsing / wortel-c)
  RAPPORT_ideeen.md      antwoord op opdracht 2 (12 formules = identiteiten in (u,v); 20 ideeën; de t-botsing als vondst)
  RAPPORT_creatief.md    antwoord op opdracht 3 (20 creatieve invalshoeken; sleutelstelling: voorstuk hangt alleen van n af)
  results/dataset_herhaling.csv   alle n ≤ 30 000: n, f, j, d, rest, unieke resten, 2f/n, g, h, priem, ω, kleinste factor, φ
  agent_algebra.md       nacht: 43 geverifieerde karakteriseringen (hulp-agent 1)
  review_ronde2.md       onafhankelijke controle van Ronde 2 (hulp-agent 2)
  agent_bases.md         "alle grondtallen"-identiteiten + structuurstelling (hulp-agent 3)
  agent_events.md        "eerste gebeurtenis"-regels, driehoeksregel (hulp-agent 4)
  artifact/getalregel-tester.html   de tester (v18: 43 kaarten, spoor-, stappen- en roosterpaneel); live: https://claude.ai/artifact/SHoV2L74rGYmLWVbtJVg6W
  code/README.txt        valkuil enum.py; altijd python3 -I vanuit de projectmap
  code/ (eigen, Ronde 2–3): nieuw.py nieuw2.py nieuw3.py optimalisatie.py optimalisatie2.py informatie.py zeef_alleen.py machten.py machten2.py
                           wortelc.py wortelc_schaal.py wortelc_C.py wortelc_glad.py wortelc_eerlijk.py rooster_check.py model.py constante.py constante2.py zeef.py (referentie)
  code/ (opdrachten):    onderzoek_dataset.py onderzoek_universeel.py algoritmen.py ideeen.py tbotsing.py tbotsing_schaal.py tbotsing_C.py creatief.py normalisatie.py
  code/ (nacht):         search1.py enum.py cubic.py digits.py linfit.py linfit.c cenum*.c sieve.py verify_real*.py verify_cenum2_6.py
  code/ (agents):        agent_algebra.py agent_bases.py agent_events.py agent_events_check.py review_ronde2.py review_ronde2_js*.js
  code/_page_script.js, _test_formulas.js   testharnas voor de tester (node)
  results/               ruwe uitvoer, zelfde namen als de scripts

### 09:20 CET  Constante factoren van de wortel-c-botsing (code/constante.py, results/constante.txt; 100 semipriemen p ≤ 13)
      variant                          |C|   k/√n med  k/√n 90%  werk/√n med  werk/√n 90%
      V1 C = ±{2..13}                  21     1,00      1,36       18,3         25,0
      V2 + Jacobi-filter (c/n) = +1     8,9    1,00      1,36        9,7         14,0   ← gratis halvering: zelfde stappen, half werk
      V3 V2 + GF(2)-combinatie          8,9    0,97      1,36        9,4         14,0   (nauwelijks winst bij deze |C|)
      V4 V2 + k³-botsing in lockstep    8,9    0,79      1,17        8,4         13,8   ← beste balans
      V5 Jacobi, C = ±{2..30}          21     0,81      1,02       16,5         23,6   (kortere staart, meer werk)
      V6 Jacobi, C = ±{2..7}            4,7    1,10      1,47        6,0          9,0   (minste werk, maar 1/100 mislukt binnen 60√n)
Inzicht: c's met Jacobi-symbool −1 zijn nooit een kwadraat modulo beide priemen en kunnen dus geen relatie geven; het Jacobi-symbool is zonder
factorisatie te berekenen, dus dit filter is gratis. Van de overgebleven c's is nog steeds de helft nutteloos (niet-kwadraat modulo beide), maar
dat is zonder factorisatie niet te zien. Kaart "Wortel-c-botsing" in tester v15 gebruikt V4. Totaal werk nu ≈ 8·√n opzoekingen (was 18·√n).

### 09:25 CET  Keuze en model (code/constante2.py, code/model.py; results/constante2.txt, model.txt)
- Robuustheid op 300 gevallen: V4 (Jacobi ±{2..13} + kubus) 0/300 mislukt binnen 30√n, werk/√n mediaan 8,5, max 20.
  V7 (Jacobi ±{2..7} + kubus) is goedkoper (5,4) maar mislukt 2/300 binnen 30√n (max werk 150 door de fallback). Keuze: V4 in de tester (v15).
- JS-tijd van de kaart: 89 999 993 → 19 ms, 3·29 999 999 → 9 ms (de versnelde herhaalregel doet die laatste in 7 ms dankzij de zeef).
- **Voorspellend model.** Per bruikbare c (kwadraat mod p én q): vier roosters van determinant n, elk ≈ K²/(2n) punten in de driehoek
  0 < m < k ≤ K, dus R_c ~ Poisson(λ), λ = 2K²/n; succes voor c zodra twee relaties in verschillende tekenklassen:
  P(geen succes bij stap K) = (2e^(−λ/2) − e^(−λ))^U met U = aantal bruikbare c's (≈ helft van de Jacobi-+1 c's). Mediaan uit = ½:
      |C| =  3  5  7  11  15  21  33  51
      U   = 0,6 1,0 1,3 1,8 2,6 3,8 6,1 9,8
      model K/√n  = 1,37 1,12 1,02 0,92 0,81 0,73 0,63 0,55
      gemeten     = 1,34 1,27 1,18 1,10 1,00 0,99 0,90 0,81     (verhouding 0,98 → 1,48, groeiend met U)
  Het model klopt bij kleine U en onderschat de stappen bij grote U met tot 50 %: punten in hetzelfde rooster zijn geen onafhankelijke Poisson-
  gebeurtenissen (veelvouden van dezelfde korte vector zitten in dezelfde tekenklasse). Bruikbaar als ontwerpregel: werk ∝ |C|·K ∝ ~|C|^0,7,
  dus minder c's is altijd minder werk, tot de staart (mislukkingen) gaat tellen. Dat punt ligt rond |C| ≈ 10 (Jacobi-gefilterd ≈ 4–5).

### 09:20 CET  Constante factor voor de versnelde herhaalregel: zeefmodulus 55440 → 720720 (tester v16)
Dichtheid toegestane k op 200 willekeurige semipriemen (p, q < 2·10⁵): M = 55440: 0,84 % | 720720: 0,42 % | 4 324 320: 0,31 %.
Elke extra priem in M halveert ruwweg (kwadraten mod ℓ zijn (ℓ+1)/2 van de resten), maar de tabel groeit ℓ-voudig: 720720 (0,07 s opbouw in
Python, ~25 ms in JS) is het praktische maximum voor een webpagina. Kaart "Eerste herhaald kwadraat, versneld" doet daarmee half zoveel
kwadraattests; slechtste geval 3·166 666 649 (n ≈ 5·10⁸, f ≈ 8,3·10⁷) in 23 ms.
Afronding constante factoren (09:20 CET): wortel-c ≈ 8√n opzoekingen (was 18√n), herhaalregel-zeef 2× sneller, machtsbotsing ongewijzigd.
Verdere winst binnen de familie is alleen nog implementatie (BigInt voor n > 9·10⁷ bij wortel-c), niet wiskunde.

### 09:22 CET  Implementatiegrens verlegd: wortel-c en machtsbotsing tot n = 10¹² (tester v17)
De kaarten stopten bij 9·10⁷ omdat r·c⁻¹ als double overloopt (n² > 2⁵³); daardoor kreeg het eerdere testgetal 400 000 003 "te groot".
Nu: veilige vermenigvuldiging mm(a,b,n) (gewoon product onder 9,5·10⁷, BigInt daarboven) en een BigInt-inverse. Gemeten in node:
      89 999 993 → 19 ms | 400 000 003 → 13 ms (geeft 13 als factor; n = 13·1783·17257 is geen semipriem) |
      999 985 999 949 = 999983·1000003 → wortel-c 2,9 s, machtsbotsing 6,2 s | 999 999 993 = 3·17·19 607 843 → 72 ms.
De machtsbotsing valt bij geen botsing nu terug op wortel-c (niet meer op de herhaalregel, die bij 5·10⁸ stopt). Verder dan 10¹² heeft op een
webpagina geen zin: 10¹³ zou ~30 s kosten, en dat is precies de √n-muur in het klein.
### 09:25 CET  Negatief resultaat: snellere vermenigvuldiging zonder BigInt
Geprobeerd: a·b mod n via splitsing van b in vier stukken van 13 bits (Horner, alle tussenproducten < 2⁵³). Correct (200 000 steekproeven tegen
BigInt: 0 fouten) maar langzamer: 12-cijferige n 3,9 s tegen 2,9 s met BigInt (machtsbotsing 17 s tegen 8 s). V8 optimaliseert BigInt-rekenwerk
met kleine getallen kennelijk beter dan acht float-modulo's per product. Teruggedraaid; v17 blijft.
### 09:27 CET  Laatste implementatiewinst (tester v18)
Minder BigInt-conversies in de binnenlus van wortel-c (k² als double, r en c⁻¹ één keer naar BigInt): 12 cijfers 2,9 s → 2,5 s.
Hiermee zijn de constante factoren uitgeput: wiskundig (Jacobi-filter, kubus, modulus 720720, keuze |C|) en implementatie (BigInt-grens, conversies).
Overzicht van de dag voor de versnelde familie, per n-grootte in de tester:  n ≤ 3·10⁶ alles in ms · 10⁸ in tientallen ms · 10¹² in seconden · daarboven de √n-muur.
### 09:45 CET  Onderzoeksopdracht van de gebruiker → RAPPORT_herhaling.md
De gebruiker leverde een formele onderzoeksopdracht (10 vragen, functies d, g, h, 6 algoritmen, dataset, 10 inzichten). Antwoord: RAPPORT_herhaling.md
(12 inzichten met bewijzen/tegenvoorbeelden, 6 gemeten algoritmen, dataset results/dataset_herhaling.csv voor alle n ≤ 30 000, voorstel).
Nieuw t.o.v. eerder vandaag: universele formule f = min (u+v)/2 over n | uv, u<v, u≡v (mod 2) — dekt kwadraten (25 → 10 via 5·15) en even n;
h(n) = −(u−1)(v−1)/2 (semipriem: −φ/2); bij de eerste botsing ontbreken precies (φ+4)/4 kwadraatresten; d samengesteld ⇒ ≥ 3 priemfactoren;
even n: d altijd even, 2q geeft alleen de triviale botsing. Automatische toetsing: code/onderzoek_dataset.py, onderzoek_universeel.py.
### 10:05 CET  Twee aanvullende opdrachten (12 formules, 20 ideeën) → RAPPORT_ideeen.md — en een echte vondst
Alle 12 formules zijn identiteiten in de splitsing (u, v) = (d, 2f − d): C = v, E = n, H ≡ −2d, … (bewezen, getoetst op alle oneven n ≤ 30 000); twee
voorbeeldwaarden in de opdracht waren rekenfouten (H(69) = 63, H(191) = 189). Van de 20 ideeën zijn 10 functionalen van het voorstuk en dus informatieloos
(bewezen), 5 verschuivingen/herparametrisaties zonder winst (bewezen), 1 netwerkstelling (graad 3 voor φ(n), graad 1 voor 2f − 2 knopen), 1 resonantie ≈ 0.
**Idee 17 leverde de beste methode van de dag:** t_k = r_k² + r_k; een t-botsing met ggd(r_k − r_j, n) geeft de factor in ~√n stappen met één opzoeking
per stap (0/400 mislukkingen; wortel-c had 9 opzoekingen per stap). Kaart "t-botsing" in tester v19. Bovendien: eerste t-botsing bij semipriemen ~0,85√n,
bij priemen ~1,45√n — een statistisch classificatiesignaal.
### 10:15 CET  Derde opdracht (20 creatieve invalshoeken) → RAPPORT_creatief.md
Sleutelstelling: r_i = i² − n⌊i²/n⌋ voor i < f, dus alle voorstuk-analyses (informatie, entropie, Fourier, geometrie, voorspellers) zijn functies van n
alleen. Nieuw en aardig: n zelf is uit de reeks exact af te lezen bij de eerste vouw (n = ⌈√n⌉² − r_⌈√n⌉, 29 998/29 998), maar dat zegt niets over de
structuur. Landschap f(n): wit op pariteit en priemen na (Δ²f/n mediaan 0,23). Adaptieve meting = de zeef (AO). Q(n): k₂ en de t-botsingspositie.
Tester v20: t-botsing ook in het spoor-paneel (stappen per methode).
### 10:20 CET  t-botsing met meerdere c (results/tbotsing_C.txt): extra transformaties verlagen stappen maar niet het werk; c = 1 blijft optimaal.
### 10:25 CET  Afronding
Drie onderzoeksopdrachten beantwoord (RAPPORT_herhaling.md, RAPPORT_ideeen.md, RAPPORT_creatief.md), dataset voor alle n ≤ 30 000, tester v20
(44 kaarten, 14 "nieuw", spoor-, stappen- en roosterpaneel). Beste methode van de dag: t-botsing (uit idee 17 van de gebruiker): ~√n stappen,
één opzoeking per stap, 0/400 mislukkingen, getest tot 1,3·10¹¹. Bewezen grens: elke botsingsregel kost ≥ ~√n (I11); 50+ cijfers blijft buiten bereik
van deze familie. Kleine correcties na zelfcontrole: I7-formulering voor priemen, idee-4-zin in RAPPORT_ideeen.
### 10:30 CET  "Iets moet goed werken voor 30+ cijfers" → idee 20 van de gebruiker + ggd-detectie = cykelbotsing modulo p (code/idee20_rho.py)
De zelfrefererende reeks x_{i+1} = g(x_i) mod n maakt van een botsing modulo p (dichtheid 1/p, dus na ~√p stappen) een cykel, detecteerbaar met
ggd(x_i − x_j, n) zonder p te kennen (Brent-cykeldetectie, ggd van 128 verschillen tegelijk). Kosten ~n^(1/4) voor gebalanceerde n. Dit valt samen met
Pollards rho-methode (1975); het staat hier omdat het rechtstreeks uit idee 20 en de t-botsing volgt.
```
cijfers                                  n    stappen   n^(1/4)    tijd juist
     16                   2524072652798701       2047      7088    0.0s ✓  f=(p+q)/2=50774551
     20               18441763758682827671      33023     65532    0.0s ✓  f=(p+q)/2=4328331336
     24           221766863496047238136189     166911    686237    0.1s ✓  f=(p+q)/2=531904463633
     28       7200237631794673177872685099    4195199   9211635    2.9s ✓  f=(p+q)/2=84887673354350
     30     210637606452491162732956615717    5056255  21423182    3.0s ✓  f=(p+q)/2=510766461473171
     32   27581025672809102634074893994807   65108863  72469056   34.2s ✓  f=(p+q)/2=5308521607382796
```
Loopt vast rond 34–36 cijfers in Python (n^(1/4) = 10⁹); in C ~40 cijfers. Gebruiker: "als het vastloopt zitten we in de verkeerde richting".
Toets: breekt een gestructureerde kaart de √p-grens? (code/rho_kaarten.py)
```
12 semipriemen van 22–23 cijfers (p ~ 1e10..1e11): stappen / sqrt(kleinste p)  (mediaan, 90%, max); None = geen factor binnen 1e7 stappen
              x²+1: mediaan 0.82, 90% 1.25, max 1.40; mislukt/triviaal 0/12; 1s
    x²+x (t-kaart): mediaan 0.78, 90% 1.39, max 2.59; mislukt/triviaal 0/12; 2s
       x² (zuiver): mediaan 18.63, 90% 18.63, max 18.63; mislukt/triviaal 10/12; 75s
              x³+1: mediaan 0.96, 90% 1.36, max 1.97; mislukt/triviaal 1/12; 12s
              x²−2: —; mislukt/triviaal 12/12; 0s
```
Nee: x²+1, x²+x en x³+1 zitten alle op ~0,8–1,0·√p (verjaardagsgrens); x² en x²−2 zijn geen willekeurige kaarten en falen (banen in de
2-machts-toren van (Z/p)*, resp. de Lucas-kaart). Paarsgewijze botsingen zijn verjaardagsgebeurtenissen, welke kaart je ook kiest.
Vraag van de gebruiker: 32 cijfers ≈ 106 bits (3,32 bits per cijfer); RSA telt in bits: RSA-100 = 100 cijfers = 330 bits, RSA-1024 = 309 cijfers,
RSA-2048 = 617 cijfers. "RSA-100 in minuten" is getallenlichamenzeef-territorium op vele kernen; door de gebruiker uitgesloten ("no sieve").

### 10:40 CET  "Formule-logica" → floor-som-formule met √n-evaluatie (code/formule_wortel.py, tester v21, 45 kaarten)
f(n) = ½·(S(n) − S(n−1) − n − 1) met S(N) = Σ_{d=1}^{N} d·⌊N/d⌋: gesloten floor-som, exact (S(n) − S(n−1) = σ(n)), ~2√N termen door gelijke
quotiënten te groeperen. 587/587; 14 cijfers 2,7 s (Python), 12 cijfers 0,6 s (JS). Grens van deze richting: S(N) = Σ_{xy≤N} x telt roosterpunten
onder een hyperbool; met convexe omhullenden haalbaar in ~N^(1/3) (zelfde exponent als Lehman), blokgewijs met producten n^(1/4) (Pollard–Strassen).
Sub-exponentieel wordt een "som over d met ⌊n/d⌋" nooit. Eerlijk einde van de formule-logica: elegante exacte formules met kosten tussen √n en n^(1/3).

### 10:45 CET  Eindvergelijking op dezelfde getallen (code/vergelijking_eind.py; onderbroken na 14 cijfers door sessie-einde)
```
cijfers                          n |  floor-som √n |  t-botsing √n |  cykel n^1/4
     12               216386216573 |    0.35s ✓    |    0.12s ✓    |    0.00s ✓   
     14             16585871635369 |    3.01s ✓    |    2.45s ✓    |    0.00s ✓
```
Beeld: floor-som en t-botsing zijn √n-methoden (seconden bij 14 cijfers), de cykelbotsing is n^(1/4) (milliseconden bij 14, 3 s bij 30, 34 s bij 32 cijfers).

### 11:45 CET  Status
Sessie werd om ±10:50 onderbroken (laatste logregels toen niet geschreven; nu aangevuld). Geen processen actief. Deliverables: FINDINGS.md,
RAPPORT_herhaling.md, RAPPORT_ideeen.md, RAPPORT_creatief.md, dataset, code/, results/, tester v21 (45 kaarten, 15 "nieuw").
### 11:50 CET  "Itereer naar een schaalbare oplossing" → cykelbotsing (idee 20) als kaart in de tester (v22, 46 kaarten)
De schaalbaarheidsladder van de dag, met bewezen of gemeten grenzen:
      herhaalregel            ~n/6 stappen bij kleine p      geheugen O(f)      puzzelgetallen
      zeef (mod 720720)       ~n/1500                         O(1)               tot ~10⁹
      wortel-c / t-botsing    ~√n (t: 1 opzoeking/stap)       O(√n)              tot ~10¹²–10¹⁴ (geheugen!)
      floor-som-formule       ~2√n termen                     O(1)               tot ~10¹⁴
      cykelbotsing (idee 20)  ~n^(1/4), O(1) geheugen         O(1)               tot ~10³⁴ (Python), ~10⁴⁰ (C)
Verder dan n^(1/4) komt geen enkele paarsgewijze botsing (verjaardagsgrens, getoetst met vijf kaarten), en geen enkele som over delers (formule-logica,
hooguit n^(1/3)). De volgende sport op de ladder bestaat alleen buiten deze familie: groepen met variabele orde (elliptische krommen) of relaties +
lineaire algebra (zeef). Dat is de keuze die de gebruiker moet maken; binnen de gestelde regels is idee 20 het schaalbare eindpunt.
Tester: invoer is beperkt tot 2⁵³ ≈ 9·10¹⁵ (JavaScript-getallen), dus de kaart stopt daar; de Python-versie (code/idee20_rho.py) gaat tot 32+ cijfers.
