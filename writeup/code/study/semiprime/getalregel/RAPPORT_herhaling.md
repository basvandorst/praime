# Rapport — De eerste herhaling van kwadratische resten modulo n

Onderzoeksopdracht van de gebruiker, 6 december 2026 (ochtend). Alle berekeningen zijn reproduceerbaar: code in `code/`, ruwe uitvoer in `results/`,
chronologisch logboek in `FINDINGS.md`, interactieve tester https://claude.ai/artifact/SHoV2L74rGYmLWVbtJVg6W .
Alle bewijzen vertrekken uitsluitend van de definitie: k² ≡ j² (mod n) ⇔ n | (k − j)(k + j). Er is geen priemgetaltheorie als uitgangspunt genomen;
waar een gevonden eigenschap achteraf met een bekende naam samenvalt, staat dat erbij.

## 0. Definitie en notatie
Voor n > 1: bereken 1², 2², 3², … mod n; stop bij de eerste rest die voor de tweede keer voorkomt. f(n) = positie k van die herhaling,
j = eerdere positie met dezelfde rest (k² ≡ j² mod n), d(n) = k − j, g(n) = (2f − 1)/n, h(n) = f − (n+1)/2, R(n) = 2f/n.
Voorbeelden: 77 → f = 9 (rest 4, j = 2, d = 7); 69 → 13 (rest 31, j = 10, d = 3); 191 → 96 (rest 48, j = 95, d = 1).

## 1. Dataset
`results/dataset_herhaling.csv`: alle n van 2 tot 30 000 (29 999 rijen) met n, f, j, d, herhaalde rest, aantal unieke resten (= f − 1), 2f/n,
g, h, priem?, aantal priemfactoren, kleinste factor, φ(n). Berekend met het letterlijke algoritme (geen formule), daarna gebruikt om elk vermoeden
hieronder automatisch te toetsen (`code/onderzoek_dataset.py`, uitvoer `results/onderzoek_dataset.txt`). Grotere n (tot 10¹¹) staan in
`results/wortelc_schaal.txt`, `results/machten*.txt`, `results/constante*.txt`.

## 2. Tien wiskundige inzichten  (B = bewezen, E = experimenteel vermoeden, met tegenvoorbeelden waar van toepassing)

**I1 (B) Universele formule.**  f(n) = min { (u+v)/2 : 1 ≤ u < v, u ≡ v (mod 2), n | u·v },  met j = (v−u)/2 en d = u.
Bewijs: k² ≡ j² ⇔ n | (k−j)(k+j); zet u = k−j, v = k+j (zelfde pariteit, v > u ≥ 1 omdat j ≥ 1). Omgekeerd geeft elk zo'n paar een botsing.
Getoetst op alle n ≤ 12 000 (`results/onderzoek_universeel.txt`). Dit is de enige formule die ook kwadraten en even n dekt.

**I2 (B) Oneven kwadraatvrije n: f is de meest gebalanceerde splitsing.**  Als n = u·v met 1 < u < v, u + v minimaal, dan f = (u+v)/2, j = (v−u)/2,
d = u; als zo'n splitsing niet bestaat (n priem) dan f = (n+1)/2, j = (n−1)/2, d = 1.
Bewijs: zij a = ggd(k−j, n). Voor kwadraatvrije n volgt n/a | k+j. Dus k−j ≥ a en k+j ≥ n/a, 2k ≥ a + n/a ≥ u + v. a = 1 of a = n geeft de
triviale botsing k + j = n, k = (n+1)/2. Gevolg voor n = p·q: f = (p+q)/2, j = (q−p)/2, d = p.   Tegenvoorbeeld voor niet-kwadraatvrij: 25 → f = 10
(splitsing 5·15 = 3n), 9 → f = 5 (triviaal, want 2·3 > 5). Voor p² met p ≥ 5: f = 2p, j = p, d = p.

**I3 (B) h en g meten de "onbalans".**  Voor de optimale splitsing (u, v): h(n) = f − (n+1)/2 = −(u−1)(v−1)/2.  Dus h(priem) = 0,
h(pq) = −(p−1)(q−1)/2 = −φ(n)/2 (getoetst 587/587 en in de dataset), en algemeen h ≤ 0 met gelijkheid precies bij priemen en n = 9.
g(n) = (2f−1)/n = 1 precies voor oneven priemen (en 9); voor samengestelde n is g = (u+v−1)/n < 1.

**I4 (B) De afstand d = k − j is een deler van n.**  Voor oneven n is d = u, de kleinste factor van de optimale splitsing; d = 1 ⇔ n priem of n = 9
(dataset: 0 uitzonderingen op 15 000 oneven n). Voor semipriemen is d = p, de kleinste priemfactor; algemeen is d de kleinste priemfactor in
45 % en zelf priem in 59 % van de oneven samengestelde n ≤ 30 000. d samengesteld ⇒ n heeft ≥ 3 priemfactoren (4 366 gevallen, geen uitzondering);
omgekeerd niet (105 = 3·5·7 → d = 7).

**I5 (B) Alle botsingen zijn voorspelbaar zodra de eerste bekend is.**  De verzameling botsingsposities is {(u+v)/2 : n | uv, u < v, u ≡ v mod 2}.
Voor n = pq: f, f + p, f + 2p, …, en p + q, (p+3q)/2, …: de tweede botsing ligt bij f + d, zodat p = k₂ − k₁ en q = 3k₁ − k₂ (587/587).
Tegenvoorbeelden bij ≥ 3 factoren of kwadraten: 27 → botsingen 6, 12; 45 → 7, 9 (de tweede komt uit een andere splitsing).

**I6 (B) Verschillen tussen opeenvolgende resten bevatten géén verborgen informatie.**  r_{k+1} − r_k ≡ 2k + 1 (mod n), en r_k = k² − n·⌊k²/n⌋.
Het hele voorstuk vóór de eerste botsing is dezelfde functie van n voor elke n: er is pas informatie op het moment van botsen. (Vraag 3 en 6.)

**I7 (B) Wat ontbreekt bij de eerste botsing.**  Voor n = pq zijn op het moment van de eerste herhaling precies (φ(n) + 4)/4 kwadraatresten
(0 meegeteld) nog niet verschenen; voor priemen ontbreekt op dat moment alleen de rest 0 (de rij 1…(n−1)/2 doorloopt alle kwadraatresten ≠ 0 precies één keer). Bewijs: #kwadraatresten mod pq
= (p+1)(q+1)/4 = (n + 2f + 1)/4 en er zijn f − 1 gezien. Getoetst 587/587.

**I8 (B/E) Grenzen en verdeling.**  ⌈√n⌉ ≤ f ≤ (n+1)/2 voor alle n; voor oneven samengestelde niet-kwadraten f ≤ (n+9)/6 (gelijkheid bij 3 | n);
f ≥ √n omdat (k−j)(k+j) ≥ n. Verdeling van R = 2f/n over oneven samengestelde n ≤ 30 000: minimum 0,012, mediaan 0,038, 90 %-kwantiel 0,20,
maximum 1,11 (n = 9). Spearman-correlaties: h met n −0,98, met φ −0,93; d met aantal priemfactoren +0,64; R met aantal priemfactoren −0,64.

**I9 (B) Het paar (f, d) is een volledige invariant van de optimale splitsing.**  u = d, v = 2f − d; voor semipriemen dus (p, q) zelf.
Meer dan dat zit er niet in: elke functie van de rij tot en met de eerste botsing is een functie van (n, f, j), en (f, j) ⇔ (u, v).
De drie voorgestelde functies d, g, h zijn daarom equivalent aan (u, v) en aan elkaar gegeven n. (Vraag 9.)

**I10 (B/E) Klassen van gehele getallen.**  Oneven priem: (f, d) = ((n+1)/2, 1). Kwadraat p² (p ≥ 5): (2p, p). Semipriem pq: ((p+q)/2, p) met d priem.
≥ 3 priemfactoren: d kan samengesteld zijn. Even n: d is altijd even (dataset 15 000 even n); n = 2q met q priem geeft f = n/2 + 1, d = 2 — dit is
de triviale botsing (k + j = n), die géén factorinformatie draagt; voor n = 4m ontstaan echte botsingen via even splitsingen u·v = n.
Congruenties (`results/informatie.txt`): n mod 4 legt f mod 2 vast; n mod 8 legt f mod 4 in 50 % vast; elke priem ℓ levert via n mod ℓ^k hooguit
2–2,5 bits over f. Dus: de klassen zijn exact leesbaar uit (f, d), maar f is uit congruenties nooit volledig voorspelbaar.

**I11 (B) De √n-grens (vraag 1, 2, 5, 7).**  Elke botsing heeft k ≥ √n. De paren (j, k) met k ≡ s·j (mod n) voor een vaste "partner" s vormen een
rooster met determinant n; de kortste roostervector heeft lengte ~√n (Minkowski). Bij kleine p is die kortste vector (p, −p): onbruikbaar (negatieve
index), en de eerstvolgende is ~q/√2 lang — dat is (j, f) zelf. Daarom kost het letterlijke algoritme bij kleine p ~n/6 stappen, en kan geen enkele
voorspelling uit het voorstuk dat verkorten (I6). Wat wél kan: andere rijen met dezelfde botsingsstructuur maar zonder korte nutteloze vector —
k³, k⁵, … (botsing k^e ≡ j^e als e | q−1) en k² ≡ c·j² voor kleine c — zie §3. Getoetst: 160/160 semipriemen tot 1,2·10¹¹ in ~√n stappen.

**I12 (E) Botsingen zijn kortste roostervectoren.**  Van 174 gevonden relaties k² ≡ c·j² was 48 % exact de kortste vector van het bijbehorende rooster
en de mediaan 5 % langer (`results/rooster_check.txt`). Een Poisson-roostermodel voorspelt de mediane stapgrootte als functie van het aantal c's tot
op 50 % (`results/model.txt`).

## 3. Algoritmische optimalisaties (zes varianten, gemeten; `code/algoritmen.py`, `results/algoritmen.txt`)
A **Sequentieel** (verzameling van resten): O(f) tijd en geheugen.  B **Incrementeel**: r_{k+1} = r_k + 2k + 1 (geen vermenigvuldiging), zelfde orde.
C **Geheugenvrij**: voor oneven n is "rest herhaalt" ⇔ "k² − n is een kwadraat" (I2), dus geen verzameling nodig; begin bij ⌈√n⌉, stop bij (n+9)/6
(daarboven is n priem of kwadraat). O(f − ⌈√n⌉) tijd, O(1) geheugen.  D **Sprong**: k² − n moet een kwadraat zijn modulo M; met M = 720720 overleeft
0,4 % van de k (tabel van 720 720 bytes): 250× minder kwadraattests, zelfde orde.  E **Voorspellende botsingsdetectie**: zoek k² ≡ c·j² (mod n) voor
kleine c met Jacobi-symbool (c/n) = +1 en k³-botsingen in dezelfde lus; twee relaties met dezelfde c geven (k₁j₂)² ≡ (k₂j₁)² en dus de factor.
~√n stappen en ~√n geheugen, totaal ≈ 8√n opzoekingen; 12-cijferige n in 2,5 s in de browser, 10¹¹ in 1 s in Python.  F **Parallel**: C verdeeld
over restklassen k mod P op P processen (lineaire versnelling; of A–E in lockstep op meerdere rijen).
Meetresultaten (tijd, piekgeheugen, juistheid): zie tabel in `results/algoritmen.txt` (ingevoegd in §8).
Schaalbaarheid: A–D zijn lineair in f (slechtst ~n/6), E is ~√n; boven n ≈ 10¹² is ook E onbruikbaar (I11).

## 4. Patronen en tegenvoorbeelden
- "f = (n+1)/2 ⇔ priem": geldt voor oneven n ≠ 9; 9 is het enige tegenvoorbeeld (2p = 6 > 5). Voor even n faalt het: 2q geeft f = n/2 + 1.
- "f = (u+v)/2 met uv = n": faalt precies voor kwadraten (25 → 10 via 5·15 = 3n); I1 herstelt dit met veelvouden t·n.
- "tweede botsing = f + d": alleen voor semipriemen; 27 (6, 12) en 45 (7, 9) zijn tegenvoorbeelden.
- "f ≤ (n+9)/6 voor samengesteld": faalt voor kwadraten (25 → 10 > 5,67) en voor n = 9.
- "d samengesteld ⇔ ≥ 3 priemfactoren": alleen ⇒; 105 → d = 7.
- Snelheid: de kwadraatrest-variant (stop als k² mod n zelf een kwadraat is) is exact maar 2× langzamer dan het origineel (`results/optimalisatie2.txt`).
- De machtsbotsing (k^e) faalt precies als q ≡ 3 (mod 4) en geen e ≤ 13 deelt q − 1 (29/300, exact voorspeld); de wortel-c-botsing haalt die 10 % binnen.

## 5. Bewijzen
Opgenomen bij I1–I9 en I11 hierboven; uitgebreide versies met de nachtelijke congruentiestellingen C1–C5 in `FINDINGS.md` (secties 00:20, 09:35, 09:30 CET).
Onafhankelijke controle van de Ronde-2-bewijzen door een tweede agent: `review_ronde2.md` (alle juist; één numerieke bug in de tester gevonden en hersteld).

## 6. Voorstel: een nieuwe, efficiënte methode op basis van de ontdekte eigenschappen
**Aanvulling 10:10 CET — t-botsing (uit idee 17 van de aanvullende opdracht, zie RAPPORT_ideeen.md §B):** r_k = k² mod n, t_k = (r_k² + r_k) mod n;
bij de eerste k met t_k = t_j is ggd(r_k − r_j, n) of ggd(r_k + r_j + 1, n) de factor (anders doorgaan). Bewijs: t_k = t_j ⇔ n | (r_k − r_j)(r_k + r_j + 1);
een gemengde botsing (gelijk mod p, gespiegeld mod q) is als gewone gelijkheid detecteerbaar. ~√n stappen, één opzoeking per stap, geen voorwaarde op n:
0/400 mislukkingen, 9× minder werk dan de wortel-c-botsing hieronder. Dit is nu het voorstel; de wortel-c-botsing blijft als tweede methode staan.
"**Wortel-c-botsing met uitlezing**": (1) loop k = 1, 2, 3, … en bewaar k² mod n; (2) kijk per stap of k² mod n al voorkwam (herhaalregel), of
k³ mod n (±), of k² ≡ c·j² voor c ∈ ±{2..13} met (c/n) = +1; (3) bij een directe herhaling: f = k, d = k − j, (u, v) = (d, 2f − d); bij twee
relaties met dezelfde c: factor = ggd(k₁j₂ − k₂j₁, n), daarna f = (u + v)/2. Kosten ~√n in tijd en geheugen voor elke oneven samengestelde n
(gemeten tot 1,2·10¹¹; 0 mislukkingen op 600 + 300 + 160 gevallen), tegenover ~n/6 voor het letterlijke algoritme.
Grens: de √n-muur van I11 is intrinsiek; voor 50+ cijfers is deze familie per definitie onbruikbaar. Als primaliteitstest is "d = 1" correct
(oneven n ≠ 9) maar duur (f = (n+1)/2 stappen); de waarde van de methode zit in f en d voor samengestelde n, niet in het herkennen van priemen.

## 7. Antwoord op de centrale vraag
Ja als **bron van informatie**: de eerste herhaling levert met (f, d) exact de meest gebalanceerde splitsing van n, en voor semipriemen (p, q) zelf;
alle botsingen daarna zijn voorspelbaar; de rij vóór de botsing bevat niets. Nee als **efficiëntere classificatie**: de kosten zijn ten minste √n
(bewezen ondergrens voor deze familie) en voor priemen zelfs (n+1)/2; dat is trager dan proefdeling tot √n. De winst van vandaag is dus conceptueel
(een volledig gekarakteriseerd, voorspelbaar botsingspatroon) en praktisch beperkt tot n ≲ 10¹².

## 8. Bijlagen
### 8.1 Zes algoritmen gemeten (tijd, piekgeheugen, juistheid; Python; "—" = overgeslagen omdat te traag)
```
n                   type |                A |                B |                C |                D |                E |                F
      999993     3·333331 (p klein) |    0.16s  17.6MB✓ |    0.14s  17.6MB✓ |    0.12s   0.0MB✓ |    0.31s   0.3MB✓ |    0.01s   0.1MB✓ |    0.26s   4.3MB✓
     1022117 1009·1013 (gebalanceerd) |    0.00s   0.1MB✓ |    0.00s   0.1MB✓ |    0.00s   0.0MB✓ |    0.30s   0.1MB✓ |    0.01s   0.1MB✓ |    0.06s   0.1MB✓
    99999993             3·33333331 |                — |                — |   14.26s   0.0MB✓ |    0.51s   0.3MB✓ |    0.14s   1.3MB✓ |    1.67s   0.1MB✓
    99999977             7·14285711 |                — |                — |    0.00s   0.0MB✗ |    0.30s   0.5MB✗ |    0.08s   1.3MB✗ |    0.81s   0.1MB✗
  9999399973           99991·100003 |                — |                — |                — |    0.29s   0.1MB✓ |    2.58s  12.0MB✓ |  182.89s   0.1MB✓
  2999999811            3·999999937 |                — |                — |                — |    9.54s   0.4MB✓ |    1.55s  10.7MB✓ |   65.06s   0.1MB✓
F (eerste treffer stopt de rest) 9999399973 99991·100003: 0.24s 4.3MB ✓
F (eerste treffer stopt de rest) 2999999811 3·999999937: 48.36s 0.2MB ✓
```
Lezing: A/B kosten f stappen én f geheugen (17 MB bij f ≈ 1,7·10⁵). C is geheugenvrij maar even traag in stappen (14 s bij f ≈ 1,7·10⁷).
D (zeef mod 720720) doet 250× minder kwadraattests: 0,5 s waar C 14 s nodig heeft, en 9,5 s bij n = 3·10⁹ (f ≈ 5·10⁸).
E (wortel-c) is de enige met √n-gedrag: 2,6 s bij n ≈ 10¹⁰ met 12 MB geheugen; bij kleine p wint hij met twee ordes van grootte.
F (vier processen) versnelt C lineair; de eerste meting (182 s) kwam doordat op alle processen werd gewacht — met "eerste treffer stopt de rest"
0,24 s. De rij 7·14285711 was geen semipriem (14285711 is samengesteld); de ✗ daar is een fout van de testverwachting, alle methoden gaven
hetzelfde (juiste) antwoord voor de meest gebalanceerde splitsing.
### 8.2 Universele formule getoetst
```
universele formule f = min (u+v)/2 over n | uv, u<v, u≡v mod 2: FOUT bij [(2, 3, None)]
{'oneven priem: f=(n+1)/2, d=1': 1437, 'n=2q (q priem): f=n/2+1, d=2': 782, 'oneven p²: f=2p, d=p (p>=5)': 27}
aantal n=2q: 782
even n: d altijd even? True | d=2 bij 1215 van 6000
n=4m: f(4m) - f(m) verdeling (top5): [(1, 238), (3, 227), (9, 93), (6, 76), (5, 67)]
```
(De enige "afwijking" is n = 2, waar de toetsroutine zelf u = 1 als enige kandidaat probeert; f(2) = 3 voldoet aan de formule met u = 2, v = 4.)

