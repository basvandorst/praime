# Eerste-gebeurtenis-regels voor n = p·q → f = (p+q)/2 — systematische zoektocht

Agent-rapport, 6 dec 2026. Code: `code/agent_events.py` (hoofdzoektocht + experimenten), `code/agent_events_check.py`
(onafhankelijke controle op grote n). Ruwe uitvoer: `results/agent_events.txt` (volledige run, 587 semipriemen n ≤ 3000),
`results/agent_events_run1.txt` (eerdere run, kleiner passingsrooster), `results/agent_events_check.txt`, `results/agent_events_quick.txt`.

**Opzet.** 129 rijen v_k die alleen uit n worden gebouwd (a·k²+b·k+c mod m·n voor kleine a,b,c en m ∈ {1,2,3,4,6,8,9,12};
(k+d)²; k³…k⁶; driehoeks-, tetraëder-, rechthoeksgetallen; 1²+…+k²; Fibonacci/Lucas/Pell; 2^k, 3^k, k^k; k!, kgv(1..k),
C(2k,k), C(n,k), C(n±1,k); iteraties x→x², x→x²±c, x→n mod x, …; restrijen n mod k, ⌊n/k⌋, (k² mod n) mod k, …;
Fermat-achtige rijen k²−n, n+k², 4n+k², ⌈√(4kn)⌉²−4kn, …) × 16 stopgebeurtenissen (eerste herhaling, eerste nul, eerste kwadraat
na reductie, waarde < k, waarde < √n, waarde = −eerdere waarde, twee opeenvolgende gelijk, 1 < ggd(waarde,n) < n, waarde = eerdere
index, waarde = index, waarde = 1, eerste daling, k | waarde, waarde = j² van eerdere index, eerste ≠ 0).
Voor elk paar is de stopindex K(n) voor alle 587 oneven semipriemen p<q, n ≤ 3000 bepaald, en is exact gezocht naar
δ·K = α·p + β·q + γ (|α|,|β| ≤ 8, δ ∈ {1,2,4}; constante K uitgesloten). Alleen 587/587 telt; overlevenden zijn daarna op
30 willekeurige semipriemen met p,q < 10⁵ gecontroleerd (alle overlevenden 30/30, geen enkele misser).

## 1. Exacte regels (587/587 én groot-n-controle), met bewijs en stappen

Kern: **alle** exacte regels zijn (i) kwadraatbotsingen (Fermat in een ander jasje), (ii) de Lehman-vermenigvuldiger-variant daarvan,
of (iii) een verkapte deelbaarheidstest (geeft p of q). Er is geen regel gevonden die f geeft in minder stappen dan regel A / Fermat.

### 1a. Kwadraatbotsingen — de familie rond regel A
Bewijsschema (overal hetzelfde): v_k ≡ v_m (mod M) met v_k = (k+c)² − c² betekent (k−m)(k+m+2c) ≡ 0 (mod M). Bij de eerste botsing
zijn beide factoren < M, dus de ene is een veelvoud van p en de andere van q (en van de extra factor van M). De kleinste k volgt uit
de kleinste toelaatbare opsplitsing.

| rij (start) | gebeurtenis | K | stappen (vanaf start) | opmerking |
|---|---|---|---|---|
| k² mod n (k=1 of 0) | eerste herhaling | **f** | f | regel A (bekend) |
| k²+1, 2k², 2k²+1 mod n | eerste herhaling | f | f | triviaal equivalent (verschuiving/eenheid) |
| k²+2k = (k+1)²−1 mod n, **start 0** | eerste herhaling | **f − 1** | f−1 | k−m = p, k+m+2 = q ⇒ k = f−1, m = (q−p)/2 − 1 ≥ 0. Met start 1 faalt dit precies bij priemtweelingen q = p+2 (m zou 0 zijn): 581/587, missers 15, 35, 143, 323, … |
| k²−2k mod n | eerste herhaling | f + 1 | f+1 | idem, andere kant |
| k² mod 2n, k² mod 4n | eerste herhaling | **2f = p+q** | 2f | pariteit dwingt k−m = 2p, k+m = 2q |
| k²+2k mod 2n/4n | eerste herhaling | 2f − 1 | | |
| k² − n, start ⌈√n⌉ | eerste kwadraat | f | f − ⌈√n⌉ | Fermat (bekend); dit is de enige formulering waar start ⌈√n⌉ werkt (zie §2) |
| n + k² | eerste kwadraat | **(q−p)/2** | (q−p)/2 | Fermat in b-vorm: n + b² = a² |
| 4n + k² | eerste kwadraat | q − p | q−p | idem met 4n |

### 1b. Botsingen die p en q *apart* opleveren (nieuw als regel, wiskundig weer Fermat/Lehman)
| rij (start) | gebeurtenis | K | reconstructie |
|---|---|---|---|
| **driehoeksgetallen** T_k = k(k+1)/2 mod n, start 0 (ook k²+k, 2k²+2k, (2k+1)² mod 8n) | eerste herhaling | **K = (2p+q−1)/2 = f + (p−1)/2** | {2p, q} zijn de wortels van x² − (2K+1)x + 2n = 0 (587/587 gecontroleerd) |
| k²−k mod n (start 1) | eerste herhaling | (2p+q+1)/2 | zelfde, index +1 |
| **k² mod 3n** | eerste herhaling | **K = (3p+q)/2** | {3p, q} wortels van x² − 2Kx + 3n = 0 |
| **k² mod 5n** | eerste herhaling | **K = (5p+q)/2** | {5p, q} wortels van x² − 2Kx + 5n = 0 (587/587, groot 30/30) |
| k² mod 6n, k² mod 12n | eerste herhaling | K = 3p + q | {3p, q} wortels van x² − Kx + 3n = 0 |
| k² mod 8n | eerste herhaling | K = 2p + q | {2p, q} wortels van x² − Kx + 2n = 0 |

Bewijs driehoeksregel: T_k ≡ T_m ⇔ (k−m)(k+m+1) ≡ 0 (mod n). De factoren hebben verschillende pariteit, dus de opsplitsing
{p, q} is onmogelijk (k = f − ½). De kleinste met één even factor is {2p, q}: k−m = 2p, k+m+1 = q (als q > 2p) of k−m = q, k+m+1 = 2p
(als q < 2p); beide geven k = (2p+q−1)/2 met m = |q−2p|−1)/2 ≥ 0 — bij q = 2p ± 1 is m = 0, daarom moet de rij bij k = 0 beginnen
(met start 1: 577/587, missers 15, 21, 55, 91, …). Voorbeelden: 15: 0,1,3,6,10,0 → K = 5; 21: …,15,0 → 6; 39 → 9; 55 → 10; 57 → 12.
Bewijs k² mod 3n: opsplitsingen van 3pq in twee factoren van gelijke pariteit: {1,3n}, {3,n}, {p,3q}, {3p,q}; de kleinste som is
3p+q (ook als p = 3: dan vallen {9,q} en {3p,q} samen). Algemeen voor priem r ∤ n: K = (rp+q)/2 zolang rp + q ≤ n + r (opsplitsing {r, n}
wint anders). r = 5: altijd (587/587, ook p = 5 want {25,q} = {5p,q}). r = 7: 586/587 — faalt alleen bij n = 15 (7·3+5 = 26 > 22, K = 11).
r = 9 en 15 (samengesteld): K = min(3f, (9p+q)/2) resp. min((3p+5q)/2, (5p+3q)/2, …) — niet affien (≤ 171/587).
Stappen: al deze regels kosten *meer* stappen dan regel A (K ≥ f). Gemiddeld over de 587: A 128 (max 500), Fermat vanaf ⌈√n⌉ 91 (max 445),
driehoek 133 (max 501), k² mod 3n 139 (max 503).

### 1c. Verkapte deelbaarheidstests (geven p of q; "goedkoop factoriseren", kosten p resp. ≈ q stappen)
| rij | gebeurtenis | K | bewijs |
|---|---|---|---|
| n mod k, (−n) mod k, k·(n mod k) | eerste nul | p | proefdeling |
| k², k!, kgv(1..k), k^k, k·2^k, k(k+1)/2, … mod n | eerste 1 < ggd(waarde, n) < n | p (of p−1, p−2 bij verschoven polynomen) | waarde ≡ 0 mod p bij k = p |
| k! mod n, kgv(1..k) mod n | eerste nul | q | Kempner (bekend) |
| **C(n,k) mod n** | eerste waarde ≠ 0 | **p** | Lucas: C(pq,k) ≡ 0 (mod p) ⇔ p ∤ k; dus n | C(n,k) ⇔ ggd(k,n) = 1 (bekend lemma) |
| **C(n,k) mod n** | eerste waarde gelijk aan een **eerdere index** | **K = q, en de waarde is p** | Lucas: C(pq,q) ≡ 0 (mod p), ≡ C(p,1) = p (mod q) ⇒ C(n,q) mod n = p. Voor k < q: ggd(k,n)=1 geeft 0; k = jp geeft waarde q·t ≥ q > k. Dus één regel levert p én q. (40/40 op grote n via Lucas/CRT.) |
| **k² mod n (elke start ≤ ⌈√n⌉), ook k² − n** | eerste k ≥ ⌈√n⌉ met **k \| waarde** | **q** | k \| k² − tn ⇒ k \| tn met t = ⌊k²/n⌋ < k; bij ggd(k,n) = 1 zou k \| t < k, onmogelijk voor √n ≤ k < n; dus k = cp of cq; cp werkt pas als c ≥ q/p, dus cp ≥ q; k = q werkt. |
| **⌊n/k⌋ − (n mod k)** (start 1) | eerste nul ("quotiënt = rest") | **q − 1** | ⌊n/k⌋ = n mod k = a ⇒ n = a(k+1), a < k ⇒ k+1 = q (k+1 = p geeft a = q > k). |
| (k² mod n) mod k, start ⌈√n⌉ | eerste nul | q | zelfde als k \| waarde |

### 1d. Sublineair: Lehman als één rij (bestaande techniek, hier alleen als "eerste gebeurtenis" geformuleerd)
Rij s_r = ⌈√(4rn)⌉² − 4rn (r = 1, 2, 3, …), gebeurtenis "s_r is een kwadraat b² met 1 < ggd(⌈√(4rn)⌉ − b, n) < n".
Zonder proefdeling: altijd gevonden (587/587) maar bij p = 3 kost het r ≈ q/3 ≈ n/9 stappen (n = 2991: 312 stappen, 21,7·n^{1/3}) —
zelfde orde als Fermat. Met proefdeling t/m n^{1/3} vooraf: 587/587 met max 1,14·n^{1/3} stappen (n ≤ 3000); steekproef van 300
semipriemen met p,q ∈ [10⁴,10⁵]: gemiddeld 1,2·n^{1/3}, slechtste 6,1·n^{1/3} (n = 4819947833 = 49253·97861: 10297 stappen,
Fermat zou daar maar ~1500 kosten). Dit is Lehman (1974); met venster w = 1 heb ik géén bewijs van O(n^{1/3}) (mijn Dirichlet-argument
geeft alleen r ≤ max(q/p, p/4) = O(√n)); het bewezen O(n^{1/3}) vereist Lehmans venster per r. Eerlijk gezegd: niets nieuws, wel de enige
geteste "eerste-gebeurtenis"-regel die in de praktijk veel sneller is dan n/6.

## 2. Bijna-treffers en waarom ze falen
- **k²+2k, (k+1)², k(k+2) mod n, start 1 → f − 1: 581/587.** Missers n = 15, 35, 143, 323, …: precies de priemtweelingen (q = p+2),
  waar de botsingspartner m = (q−p)/2 − 1 = 0 is. Met start k = 0 exact. (k+2)²: 575/587 (q−p ≤ 4), (k+3)²: 565/587 (q−p ≤ 6).
- **k²+k, k(k+1)/2 (start 1) → (2p+q−1)/2: 577/587.** Missers 15, 21, 55, 91, …: q = 2p ± 1 (m = 0). Met start 0 exact.
- **k²+3k (start 0) → f + (p−1)/2 − 1: 577/587; k²+5k: 563/587**; missers waar |q − 2p| te klein is: dan is m negatief en springt de
  eerste botsing naar een andere opsplitsing.
- **k²+k mod 4n → (4p+q−1)/2: 580/587**, missers 33, 39, 95, 203 (q > 4p nodig).
- **k² mod n, start ⌈√n⌉, eerste herhaling: 422/587.** Faalt zodra (q−p)/2 < ⌈√n⌉ — de botsingspartner ligt onder de start. Precies 422
  van de 587 hebben (q−p)/2 ≥ ⌈√n⌉. Les: de "geheugenvrije" versnelling van A werkt alleen in de vorm "k² − n is een kwadraat".
- **C(n+1,k) mod n, waarde = eerdere index → q: 585/587** (missers 39, 155); geen schone regel.
- **3n + k² eerste kwadraat → (q−3p)/2: 488/587** (faalt als 3p > q of 3 | n): b-vorm van k² mod 3n.
- **k² mod rn voor r = 5, 7, 9, 15: ≤ 166/587** — de kleinste opsplitsing hangt van p/q af (zie §1b).
- **C(2k,k) mod n eerste nul → (q+1)/2: 397/587** (Kummer: p | C(2k,k) ⇔ een p-cijfer van k ≥ p/2; q-voorwaarde komt eerst, p-voorwaarde
  is niet gegarandeerd). Met ggd: (p+1)/2 exact, maar dat is weer verkapte deling.

## 3. Geprobeerd en niets opgeleverd
- k³, k⁴, k⁵, k⁶ mod n met alle 16 gebeurtenissen: herhaling hangt af van of −3 resp. −1 kwadraatrest is mod p, q; geen affiene K.
- Fibonacci, Lucas, Pell mod n (nul, herhaling, =1, …): index = kgv van de rangen/perioden mod p en q, niet af te lezen aan f.
- 2^k, 3^k, k^k, k·2^k, 2^k+k mod n: orde-verschijnselen (Carmichael), geen relatie met p+q.
- Iteraties x→x², x→x²+1 (rho, referentie), x→x²−2, x→2x, x→n mod x, x→⌊n/x⌋+x: eerste herhaling/nul/ggd niet affien in p,q.
- Restrijen n mod k, ⌊n/k⌋, (n mod k) − (n mod (k+1)), ⌊n/k⌋ − ⌊n/(k+1)⌋, k − (n mod k): alleen de deelbaarheidsgebeurtenissen (§1c).
- Gebeurtenissen "waarde < k", "waarde < √n", "waarde = −eerdere waarde", "twee opeenvolgende gelijk", "eerste daling",
  "waarde = index": bij geen enkele rij affien in (p,q) (de −eerdere-waarde-gebeurtenis vereist −1 kwadraatrest mod p en q).
- 1²+…+k², (1+…+k)², k(k+1)(k+2), tetraëdergetallen: alleen ggd-gebeurtenissen (p).
- Vermenigvuldigers r in de botsingsvorm k² mod rn: geven (rp+q)/2-achtige indices — altijd ≥ f, nooit minder stappen.
- Een "eerste gebeurtenis" op een rij met O(1) werk per stap en index K die f bepaalt, is een factorisatiealgoritme met K stappen;
  alles wat f (of een affiene functie van f) als index geeft heeft K ≥ f − ⌈√n⌉ (Fermat-ondergrens), tenzij de index p of q is
  (proefdeling, ≤ √n stappen) of een Lehman-vermenigvuldiger (O(n^{1/3}) met venster). Binnen de geteste families is dat bevestigd.

## 4. Samenvatting
Nieuw als *regel* (niet als wiskunde): (1) driehoeksgetallen mod n, eerste herhaling → (2p+q−1)/2, waaruit p en q apart volgen;
(2) k² mod 3n → (3p+q)/2, k² mod 5n → (5p+q)/2, k² mod 8n → 2p+q, k² mod 6n → 3p+q (vermenigvuldigers in botsingstaal); (3) C(n,k) mod n: eerste waarde
die een eerdere index is → index q, waarde p; (4) eerste k ≥ ⌈√n⌉ met k | (k² mod n) → q; (5) eerste k met ⌊n/k⌋ = n mod k → q − 1;
(6) (k+1)² mod n vanaf k = 0 → f − 1 (en waarom start 1 bij priemtweelingen faalt). Geen enkele regel geeft f in minder stappen dan
regel A/Fermat; de enige sublineaire eerste-gebeurtenis-regel is Lehmans r-rij, een bestaande methode.
