# Ronde 32 — Rastergalerij III: vijftig nieuwe vormen uit de praime-repo

Status: UITGEVOERD (9 dec 2026) — 50 vormen + verdieping 1/p V01–V10, pagina https://claude.ai/artifact/NKYgdqrHyYC1WgoSeRtX43 v2

Opdracht gebruiker: "lees de praime-repo, zoek meer ideeën voor visualisatie, kom met nieuwe ideeën (niet te veel bestaand), 50 ideeën, itereer over de beste."
Bronnen: /home/bas/praime (FACTS.md, LOGIC.md, STUDY.md, RIEMANN.md, MERSENNE.md, IDEAS.txt, FINDINGS.txt, writeup/*.md); samenvattingen in scratchpad r32_bron_{facts,study,riemann,puzzels}.md (item-nummers hieronder verwijzen daarnaar: F = facts, S = study, R = riemann, P = puzzels; X = eigen nieuw idee). Uitsluitingslijst: scratchpad r32_bestaand.md (120 praime-lay-outs, 37 praime-priempagina's, onze 64 vormen) — niets daarvan opnieuw.
Techniek als ronde 31: code/r31_common.py (View/tweeluik; zuivere Python), code/r31_paneel.py (grafiekpanelen), code/r31_zeta.py (Riemann–Siegel, nulpunten). Per vorm code/r32_NN_naam.py, beelden results/beelden/32NN_naam_{uit,in}.png (rood kader), één meting, theorie bij naam, eerlijk als er niets te zien is, < 60 s.
Invoer mag per vorm verschillen (priemen tot 10⁶–10⁷ met een bytearray-zeef is prima); waar het past óók de 3000 lijstgetallen (oneven p·q) meenemen.

## Agent A — gaten en opeenvolging (01–10)
01 gatenproduct: g_n·g_{n+1}/p_{n+1} tegen p (log) — alles onder 1 behalve (5,7,11) en (19,23,29); kleur g mod 6. [F2, eigen bewijs repo]
02 eerste optreden van elk gat: g tegen ln(eerste p), kromme √g, band 0,12…30,83·√g·e^√g, kleur g mod 6 (6-vouden vroeg: 14 vóór 10/12, 34 vóór 16); priemen tot 10⁷. [F7, P45]
03 Jacobsthal-ringen Z/p# voor p = 5, 7, 11, 13: coprieme resten als lichtpunten, langste donkere boog j(p#) = 6, 10, 14, 22 oplichtend; in = ring 13# (30030) uitgesneden. [F6]
04 alternerende som: 2·AS(p_n) − p_n als wandeling tegen n met envelop ±8√p_n; in = eerste 200. [F12, eigen]
05 getekende Gilbreath-piramide: rij k = D_k zónder absolute waarde, kleur teken/log-grootte, linkerrand enen; gelijke termen in één rij met bogen (D₉ 220 op n=2 en 14). [F13; verschilt van "prime waterfall": teken + herhalingen]
06 strengenkaart: positie (log) tegen lengte van de lopende streng in één klasse mod 3 (en mod 4), zaagtand met recordvlaggen; in = eerste start van exact n opeenvolgende ≡ 1 mod 6 (7, 31, 151, 3049, 7351, 1741, …, niet monotoon). [F9]
07 Capelle-vloer: (p−r)(q−r)/r tegen r (log) voor opeenvolgende r<q<p; wolk onder 1, de 15 rode punten erboven (laatste 1327). [F11, eigen bewijs]
08 dichtste clusters: trap k → minimale toelaatbare breedte s(k) en trap k → kleinste gevonden breedte (tot 10⁷), lopen uiteen vanaf k = 11; in = getallenlijn 0–120 met 17…73 (15, breedte 56) en 37…113 (19, breedte 76). [F5, P55]
09 levende binnenpunten: driehoek rij g (≤ 60), kolom m < g, cel = gewicht ρ_m = S(B∪{m})/S(B) of dood (geblokkeerd mod 2,3,5,7); 6|g-rijen dichter. [S2]
10 gatenkubus: drie opeenvolgende gaten (h₁,h₂,h₃) ≤ 18 als 9 sneden van een 9×9×9-kubus, kleur data/HL-wet (of data/onafhankelijk); nulvlakken mod 3 zijn de structuur. [S12]

## Agent B — restklassen, cijfers, grafen (11–20)
11 k-de-buur-matrix: 4×4 (laatste cijfer) en φ(q)×φ(q) (q = 3, 7, 11) afwijking van uniform voor p_n → p_{n+k}, filmstrip k = 1…6: de diagonaalkuil vult zich. [F1, S35; Lemke Oliver–Soundararajan 2016]
12 ranglijst-tapijt: x = log x, y = rang van elke restklasse mod q (q = 8, 12, 10) in de telling, kleur kwadraat/niet-kwadraat; kwadraten zakken structureel. [P49; Rubinstein–Sarnak; anders dan de race: rang i.p.v. telling]
13 Linnik-kaart: q (3…600) × a/q, kleur P(a,q)/(q ln²q); heet punt q = 461 (P = 37363); rand: a(n)/n voor kleinste priem ≡ 1 mod n met recordtrap. [F29]
14 Romanov-kaart: oneven n in raster breedte 210 (en 1155), kleur = aantal k met n − 2^k priem, nullen zwart (127, 149, 251, 331, …, eerste samengestelde 905). [F28]
15 Fermat-quotiëntkaart: basis b (2…60) × priem p (≤ 600), kleur = fase q_p(b)/p op kleurwiel, nullen (Wieferich per basis) als witte sterren; additiviteit b = 4, 8, 16 zichtbaar. [F23; anders dan Wieferich's needle: alle bases]
16 ⟨10⟩ en 1−⟨10⟩: cirkels Z/p (p = 7…97) met ondergroep ⟨10⟩ en haar spiegel x → 1−x; overlap gekleurd; de falende priemen 11, 37, 41, 73 als ringen zonder overlap. [F24, P12; eigen]
17 inversenpariteit: raster x → x⁻¹ mod p (p ≈ 211 en 1009), kleur oneven-oneven/even-even/gemengd; onder: blauw − rood = −1 voor elke p. [F25, eigen bewijs]
18 Chebotarev-strip: priemen als strip, kleur aantal wortels van x³ − 2 (0/1/3, aandelen 1/3, 1/2, 1/6), tweede strip x⁴ − 2; paneel (x,y)-raster waar x² + 27y² priem is. [F21]
19 Commas-rij: 10×10 raster (L, F) met frequentie van verschil 10L+F in A121805; de zeven lege cellen (4, 24, 44, 64, 84, 15, 65); banen mod 10 als cykels. [P9, eigen]
20 cijferverander-graaf: k-cijferige priemen (k = 3, 4) als knopen op 10 kolommen per positie, kanten Hamming-afstand 1, graad als kleur, geïsoleerde (digitally delicate) rood; langste pad 143 / 1061. [P5]

## Agent C — semipriemen, delers, sommen (21–30)
21 sterke-semipriemband: elke semipriem n = pq als punt (ln n, u = ln p/ln n), achtergrond 1/(u(1−u)), band ¼ < u ≤ ½ gekleurd; telling ↔ ln 3 × π(x). [F14, eigen conj-99]
22 Chen-tegels: priemen op volgorde als tegels: p+2 priem / p+2 = qr / geen; 10 rijen p+2k; drie dichtheidsbanden. [F15]
23 Goldbach aan het maximum: r(N)/(π(N−2) − π(N/2−1)) tegen N ≤ 2000, kleur kleinste priemfactor van N, de 16 punten op 1 gelabeld (laatste 210). [F18; Deshouillers e.a. 1993]
24 primoriaal-spiegelkam: aandeel priemen p < n met 2n − p priem, tegen 2n (even, tot 60 000), pieken op veelvouden van 2310/30030; in = spiegelbeeld rond 15015 (51,6 %). [P29; variant op de komeet, gefocust op de spiegeling]
25 Σp ≈ π(x²): twee trappen op dubbel-log, Σ_{p≤x} p en π(x²) (via telling tot 10¹²? nee: x ≤ 3000, x² ≤ 9·10⁶), ratio − 1 inzet. [F19]
26 12m² − 11: n tegen Ω(12n² − 11) als kleur (1/2/3+), bijna alleen twee kleuren; paneel: welke q ooit delen ⇔ (q/33) = 1. [P32, eigen]
27 semipriem-Cunninghamketens: K (oneven) tegen lengte van de keten 2^i K − 1 met Ω ≤ 2, kleur Ω-patroon; pieken bij 15015 | K. [P22, eigen primoriaaltruc]
28 Prime(kn) − k·Prime(n): raster k (delers van 30030) × n, cel priem; dichtheidssprongen bij k = 2, 6, 30, 210, 2310. [P30, eigen]
29 Robins 26: σ(n)/(n ln ln n) tegen n (log) met de lijn e^γ; de 26 uitzonderingen (kolossaal abundant, laatste 5040) gelabeld; in = n ≤ 5040. [P50; Robin 1984]
30 GPD-cykels: functionele graaf p ↦ grootste priemfactor van p + b (b = 2, 6, 30, …, kies b met veel delers), cykels als ringen, bassins als bomen; in = de cykel 5→13→29→61 van 2p+3. [P19]

## Agent D — Riemann en L-functies (31–40)
31 buis-criterium: (G(y) − ln 2π + T(y))/√y tegen ln y (y ≤ 10⁶) tussen de muren ±0,0461914; vulgraad ≈ 0,53; ook χ₄ en χ₃ met hun eigen C. [F37, R19; Ingham, eigen getallen repo]
32 echo-wet en D(δ): ⟨E(ax)E(x)/x⟩ tegen a ∈ [1,12] uit ψ tot ~10⁷ (bemonsterd), knikken op priemmachten met sprong Λ(n)/n; D(δ) gesloten vorm met hoeken op δ = p^k − 1, minimum 0,1594 bij 0,7403. [F38, R21–22, eigen bewezen]
33 gladde trap N_X(t): θ(t)/π + 1 − (1/π)Σ_{n≤X} Λ(n) w(ln n/ln X) sin(t ln n)/(√n ln n) voor X = 30, 100, 300 op t ≤ 100; echte nulpunten als stippen op de treden. [R4; Weil, eigen drempel]
34 lampen: per n ≤ 500 het kleinste aantal nulpunten K waarmee de gladde expliciete formule n goed als priem/samengesteld classificeert; trap K_min(n) met de omhullende ~2,8√x; nulpunten tot t ≈ 500 via r31_zeta. [R11, eigen √x-wet]
35 L-regen: nulpunten van L(s,χ) voor alle karakters mod q (q = 7 of 11, Hurwitz-zeta via Euler–Maclaurin) onder t = 30, raster χ × t; even/oneven karakters twee kleuren; uitdunning bij t → 0. [R17; Iwaniec–Luo–Sarnak; val terug op de reële karakters mod 3, 4, 5, 7, 8, 11, 12 als complexe te duur zijn]
36 Chebyshev-bias in de komeet: Δ(n) = Δ_Π(n) − S(n) met S(n) = #{s ≥ 5 priem: n − s² priem}; komeet r(n) ≤ 2·10⁵ met de klassenparen mod 12 gekleurd; eronder Δ en −S. [R37, eigen identiteit]
37 klassen stoten elkaar af: covariantiematrix φ(q)×φ(q) van klassetellingen in vensters H (mod 12, 8) gemeten vs voorspeld via T(r) = Σ_{χ≠χ₀} χ(r) ln q_χ; T(11) = 0 als neutraal vakje. [R34, eigen afleiding]
38 Montgomery–Soundararajan-lijn: Var/mean van priemtellingen in intervallen H tegen log H (H = 10…10⁵, x ≈ 10⁶–10⁷) met de lijn 1 − (ln H − 1 + γ + ln 2π)/ln x; afwijking = slinger van de nulpunten. [S17; MS 2004]
39 resttabel te regelmatig: 48×20-tabel (p mod 210 × gatklasse) gestandaardiseerd residu, kolomvariantie 0,29 (gat 2) → 0,9 (gat ≥ 40); χ²/vg 0,69 waar 1 hoort. [S11, eigen open punt]
40 verstopte composieten: tussen-kwadraten-raster n = r² + x voor zeef-overlevers (tot N^0,4), de composieten (r+1−s)(r+1+s) groen als schuine lijnen; profiel per k voor priemen (vlak) en overlevers (zaagtand). [R38, eigen]

## Agent E — binair, bomen, eigen vondsten (41–50)
41 wiel mod 60 van 2^p − 1: per klasse p mod 60 het aandeel exponenten zonder factor 2kp+1 (k ≤ 200) als straal; de Mersenne-exponenten ≤ 10⁴ als stippen (beste klasse 49, slechtste 11). [P36, eigen]
42 XOR-vermenigvuldigen: carry-vrije ontbinding van strepen enen (127 = 11⊗13, 2³¹−1 = 37⊗41⊗47⊗55⊗59⊗61); raster n × w (w ≤ 12) groen = n deelt 2^w−1 én deelt zonder carry; samenhang ×1,2…×128. [R31, eigen]
43 Pocklington-rondes: priemen ≤ 10⁵ in lagen (ronde waarin N±1 genoeg bewezen priemen levert), kanten naar helpers; eerste priemen per ronde 3, 19, 173, 21767; gemiddeld log₄(ln N) + 0,51. [P40, eigen]
44 bitrotaties: voor elke priem < 2¹⁶ de ring van bitrotaties, aandeel priem rotaties als kleur op (bitlengte, p); Mersenne-priemen 100 %; histogram per lengte. [P38, MERSENNE §16]
45 zelfgetallen 11-ritme: zelfgetallen < 10⁵ als tikken, gat als kleur; 89,8 % gat 11, breuken 2 + 13(t−1) bij afsluitende negens; gathistogram log = rechte. [P8, eigen wet]
46 afknipbare priemen: radiale boom rechts-afknipbaar (83 knopen, diepte 8) en links-afknipbaar (4260 knopen, 24 lagen) als zonnestraal; de 15 gemeenschappelijke gekleurd. [F33]
47 v₂ van het klassengetal: h(−4p) via gereduceerde vormen voor p ≤ 2·10⁴, v₂ als balkhoogte: lagen 2⁰ (p≡3 mod 4), 2¹ (5 mod 8), ≥2² (1 mod 8), ≥2³ (x²+32y²), aandelen halveren; chaos vanaf 2⁴. [P39; Barrucand–Cohn]
48 bitflips tussen buren: aantal bits dat verschilt tussen p_n en p_{n+1} (popcount van XOR) tegen gat g en tegen positie; carry-ketens maken lange flips bij kleine gaten; verdeling per g. [X, eigen]
49 Legendre-tapijt van buren: raster k (1…64) × n: cel = (p_n / p_{n+k}) (Legendre-symbool), kleur ±1; autocorrelatie en runs per k; reciprociteit maakt rijen (p_n/p_{n+k})(p_{n+k}/p_n) = (−1)^{…} zichtbaar als dambord mod 4. [X, eigen]
50 palindroomkaart per basis: priemen p ≤ 10⁴ × basis b (2…36), cel = p palindroom in basis b; de schuine band b ≈ √p (b | p−1) en de kolom b = p−1 (altijd "11"). [P13 + X]

## Afspraken
Als ronde 31 (namen 32NN_naam, scratchpad r32_{A..E}.md in blokformaat; pagina semipriemgalerij3_artifact.html via code/r32_bouw_pagina.py; daarna beste vorm kiezen en 10 varianten, BEVINDINGEN.md "## Ronde 32", geheugen).

## Verdieping (gebruiker: "itereer over de beste") — de wereld van 1/p
Gekozen: vorm 16 (spiegelgroep ⟨10⟩ ∩ (1−⟨10⟩) mod p) met 15 (Fermat-quotiënt). Thema: de decimale (en b-aire) periode van 1/p, cyclische/volledig-reptende priemen, en de add-with-carry-lag-regel — de kern van puzzel 1230/1238 van de repo. Tien varianten, naam 32V{01..10}, elk uit/in:
V01 periodelengte ord_p(10) tegen p; de volledig-reptende priemen (ord = p−1) op de bovenrand y = p−1; dichtheid → Artin 0,3739; kleur even/oneven = Legendre (10/p).
V02 dezelfde kaart in bases b = 2, 3, 6, 7, 10, 12 naast elkaar: welke priemen cyclisch in welke basis; Artin-constante per basis; 2 is nooit primitief voor p ≡ ±1 mod 8.
V03 Midy-stelling: de twee helften van de periode van 1/p sommeren tot 10^k−1 (en de blokken bij deelbare periode); visualiseer de periodecijfers als ring met de helft-symmetrie.
V04 cyclisch getal 142857 (1/7) en zijn verwanten (1/17, 1/19, 1/23): rotaties als ring/klok, vermenigvuldiging ×1..×6 als permutatie van de ring.
V05 decimale expansie van 1/p als wandeling (cijfer = stap/kleur) voor een reeks p; reptende patronen als gesloten lussen.
V06 lag-regel-raster: per priem p de punten (N, J) met p | 10^N+10^J−1 (de add-with-carry-regels); falende priemen = lege rasters (3, 11, 37, 41, 73, …).
V07 de spiegelgroep in andere bases: ⟨b⟩ ∩ (1−⟨b⟩) mod p voor b = 2, 10; welke priemen falen per basis; overlap-fractie.
V08 ord-structuur: ord_p(10) | p−1; de index (p−1)/ord als kleur in een (p mod iets, p)-raster; wanneer is 10 een macht in F_p*.
V09 periode-staart: lengte van de voor-periode (bij 1/(2^a 5^b m)) vs zuivere periode; en de verdeling van ord_p(10)/(p−1) (de "Artin-dichtheid per deler").
V10 reunit-delers: p | R_n = (10^n−1)/9 precies als ord_p(10) | n; raster p × n, de eerste n (= ord) als rand; verband met repunits/Mersenne-analogie in basis 10.

Status: verdieping af (V01–V10), pagina v2.
