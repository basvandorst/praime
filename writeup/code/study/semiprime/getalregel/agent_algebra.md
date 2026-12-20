# Nieuwe formules en karakteriseringen voor f(n) = (p+q)/2 bij n = p·q

Puzzel: 15→4, 21→5, 39→8, 55→8, 57→11. Onderliggend: n = p·q (oneven priemgetallen p<q), f(n) = (p+q)/2.
Hieronder staan **alleen** formules die *niet* al in de eerdere lijst stonden (Fermat/verschil van kwadraten,
σ(n), φ(n), gcd-som, kwadraten mod n, xy≡0, x²≡y², S(n)=Σ(n mod k), roosterpunten, Vieta, omtrek, AM/GM,
congruenties). Notatie: s = p+q = 2f, d = (q−p)/2, φ = (p−1)(q−1) = n+1−s, ψ = (p+1)(q+1) = n+1+s,
J₂ = (p²−1)(q²−1) = (n+1)² − s².

**Verificatie**: `code/agent_algebra.py` (alleen standaardbibliotheek; draaien met `python3 -I`, want
`code/enum.py` overschaduwt anders de stdlib-module). Elke formule is exact gecontroleerd op de 15 testparen
(15,4),(21,5),(39,8),(55,8),(57,11),(33,7),(35,6),(51,10),(65,9),(77,9),(85,11),(91,10),(95,12),(115,14),(119,12)
en op alle 990 semipriemen pq met 3≤p<q<200 (grootste n = 39203), **of** – als de brute-force telling te duur is –
op alle semipriemen tot de bij de formule vermelde grens. Niets is "gefit": elke formule is een bewezen identiteit;
de code controleert dat de bewijsschets klopt. Volledige uitvoer: `results/agent_algebra_output.txt`.

Geen enkele formule hieronder gebruikt p of q; wel gcd, floor, mod, delers-als-telling, tellingen in ℤ/nℤ, enz.

---

## A. Delersommen van hogere orde en floor-machten

**A1. Som van kwadraten van delers.**
f = ½·√( σ₂(n) − (n−1)² ), met σ₂(n) = Σ_{d|n} d².
*Bewijs*: σ₂ = 1+p²+q²+n² en p²+q² = s²−2n, dus σ₂ − (n−1)² = s². ✔ 990/990.

**A2. Som van derdemachten van delers.**
s is de unieke positieve wortel van s³ − 3n·s = σ₃(n) − 1 − n³; f = s/2.
*Bewijs*: p³+q³ = s³ − 3ns. De functie s³−3ns is stijgend voor s>√n, dus de wortel is uniek. ✔ n≤6000 (514 stuks).

**A3. Alleen floors, kwadratisch.**
f = ( Σ_{k=1}^{n} [⌊n/k⌋² − ⌊(n−1)/k⌋²] + 2 − 2n ) / 4.
*Bewijs*: ⌊n/k⌋ − ⌊(n−1)/k⌋ = [k|n]; het verschil van kwadraten is dan 2(n/k)−1, gesommeerd 2σ(n) − d(n) = 2σ − 4. ✔ n≤6000.

**A4. Floor-kubussen.** Σ_k [⌊n/k⌋³ − ⌊(n−1)/k⌋³] = 3σ₂ − 3σ + 4; samen met A3 geeft dit σ₂ en daarmee f via A1. ✔ n≤6000.
(Algemeen: Σ_k [⌊n/k⌋^m − ⌊(n−1)/k⌋^m] = Σ_{d|n} (d^m − (d−1)^m).)

## B. Sommen met gcd en lcm (Pillai-achtig)

**B1. Som van k/gcd(k,n) (= Σ lcm(k,n)/n).**
L(n) = Σ_{k=1}^{n} k/gcd(k,n) = ( s² − (n+1)s + n² − n + 2 )/2.
Dus s is een wortel van s² − (n+1)s + (n² − n + 2 − 2L) = 0; de twee wortels zijn s en φ = n+1−s, en s ≤ φ
(want (p−2)(q−2) ≥ 3), dus **f = ( (n+1) − √((n+1)² − 4(n²−n+2−2L)) ) / 4**.
*Bewijs*: Σ_k k/gcd(k,n) = (1 + Σ_{d|n} d·φ(d))/2 = (2 + p(p−1) + q(q−1) + nφ)/2. ✔ n≤6000 (voor n=15 is s=φ=8, dubbele wortel – geen probleem).

**B2. Aantal delers van gcd(k,n).**
f = ( Σ_{k=1}^{n} d(gcd(k,n)) − n − 1 ) / 2.
*Bewijs*: Σ_k d(gcd(k,n)) = Σ_{d|n} d(d)·φ(n/d) = φ + 2(q−1) + 2(p−1) + 4 = n + s + 1 = ψ(n) (Dedekind-psi). ✔ n≤6000.
Ter contrast (geen f): Σ_k σ(gcd(k,n)) = 4n, een constante – gecontroleerd tot n≤2000.

**B3. Möbius van gcd(k,n).**
f = ( n + 4 − Σ_{k=1}^{n} μ(gcd(k,n)) ) / 4.
*Bewijs*: Σ_k μ(gcd(k,n)) = Σ_{d|n} μ(d)φ(n/d) = (p−2)(q−2) = n − 2s + 4 (= aantal primitieve Dirichlet-karakters mod n). ✔ n≤6000.

**B4/B5. Dubbele delersommen.**
f = ( Σ_{a|n} Σ_{b|n} gcd(a,b) − n − 9 ) / 6 en f = ( Σ_{a|n} Σ_{b|n} lcm(a,b) − 9n − 1 ) / 6.
*Bewijs*: per priem is de gcd-tabel van {1,p} som 3+p en de lcm-tabel som 1+3p; multiplicatief: (p+3)(q+3) = n+3s+9,
(3p+1)(3q+1) = 9n+3s+1. ✔ 990/990 beide.

**B6. Idempotenten.** De vergelijking e² ≡ e (mod n) heeft precies 4 oplossingen (0, 1, e, 1−e) en
f = ( Σ_{e²≡e} gcd(e,n) − n − 1 ) / 2.
*Bewijs*: gcd(0,n)=n, gcd(1,n)=1, de twee niet-triviale idempotenten hebben gcd p resp. q, dus de som is σ(n). ✔ n≤6000.

**B7. Som van gcd².** Σ_{k=1}^{n} gcd(k,n)² = n² + 3n + 1 + (n−1)s − s².
De wortels van de bijbehorende kwadratische vergelijking zijn s en φ−2; geen van beide is altijd de kleinste
(n=15: s>φ−2; n=21: gelijk; n≥33: s<φ−2). Met de extra eis "s²−4n is een kwadraat" wordt s eenduidig.
*Bewijs*: Σ_{d|n} d²φ(n/d) = φ + p²(q−1) + q²(p−1) + n². ✔ n≤6000 (zie uitvoer).

## C. Tellingen in ℤ/nℤ

**C1. Halve-interval-telling (de eenvoudigste nieuwe formule).**
**f = 1 + #{ 1 ≤ k ≤ (n−1)/2 : gcd(k,n) > 1 }.**
*Bewijs*: de niet-eenheden ≤ n/2 zijn de veelvouden van p (dat zijn er (q−1)/2) en van q ((p−1)/2); samen f−1. ✔ 990/990.

**C2. Splitsingen in twee copriem delen.**
f = (n+1)/2 − #{ (a,b) : a+b = n, 0<a<b, gcd(a,b)=1 }.
*Bewijs*: gcd(a,n−a) = gcd(a,n), dus de telling is φ(n)/2. ✔ 990/990.

**C3. Jacobi-symbool.**
f = (n+1)/2 − #{ 1 ≤ k ≤ n : (k/n) = +1 }.
*Bewijs*: voor n=pq is (k/n)=+1 voor precies de helft van de eenheden (evenveel als −1), dus de telling is φ/2. ✔ n≤6000.

**C4. Opeenvolgende eenheden.**
f = ( n + 4 − #{ x ∈ ℤ_n : x en x+1 beide eenheden } ) / 4.
*Bewijs*: mod p zijn er p−2 zulke x (x ≢ 0, −1), CRT geeft (p−2)(q−2) = n − 2s + 4. ✔ n≤6000.

**C5. Drie opeenvolgende eenheden.**
f = ( n + 9 − #{ x : x, x+1, x+2 eenheden } ) / 6.
*Bewijs*: (p−3)(q−3) = n − 3s + 9; klopt ook voor p=3 (dan 0 = 0). ✔ n≤6000.
De versie met vier opeenvolgende eenheden, f = (n+16−N₄)/8, **faalt** zodra p=3 (zie sectie "Mislukt").

**C6. Hyperbool x²−y²≡1.**
f = ( n + 1 − #{ (x,y) ∈ ℤ_n² : x² − y² ≡ 1 } ) / 2.
*Bewijs*: (x−y)(x+y)=1 ⇔ u·v=1 met u eenheid: φ(n) oplossingen. ✔ n≤400 (73 stuks, O(n²)).
(De cirkel x²+y²≡1 geeft **geen** formule: het aantal hangt af van p,q mod 4 – gecontroleerd.)

**C7. xy ≡ x+y.** f = ( n + 1 − #{ (x,y) : xy ≡ x+y (mod n) } ) / 2, want (x−1)(y−1) ≡ 1 heeft φ oplossingen. ✔ n≤400.

**C8. Jordan-totiënt J₂.**
f = ½·√( (n+1)² − #{ (x,y) ∈ [0,n)² : gcd(x,y,n) = 1 } ).
*Bewijs*: J₂(n) = n²(1−1/p²)(1−1/q²) = (p²−1)(q²−1) = (n+1)² − s². ✔ n≤400.

**C9. Som van inverses.** f = ( n + 1 − (2/n)·Σ_{x eenheid} (x⁻¹ mod n) ) / 2, want inverteren permuteert de eenheden en Σ eenheden = nφ/2. ✔ n≤6000.

**C10. Drietallen met product 0.**
#{ (x,y,z) ∈ ℤ_n³ : xyz ≡ 0 } = 3s² − 3(3n+1)s + 9n² + 3n + 1, s = kleinste wortel.
*Bewijs*: per priem p³ − (p−1)³ = 3p²−3p+1, multiplicatief uitwerken. ✔ n≤400.

**C11. Vier kwadraten.** #{ (x,y,z,w) : x²+y² ≡ z²+w² (mod n) } = n·( n²+3n+1 + (n−1)s − s² ) (zelfde polynoom als B7, zelfde wortelkeuze). ✔ n≤200.

## D. Matrixgroepen en ondergroepen

**D1. |SL₂(ℤ/nℤ)|.**
**f = ½·√( (n+1)² − |SL₂(ℤ_n)| / n )**, waarbij |SL₂(ℤ_n)| = #{(a,b,c,d) : ad − bc ≡ 1}.
*Bewijs*: |SL₂(ℤ_n)| = n³ Π(1−1/p²) = n·J₂(n) = n((n+1)²−s²). ✔ n≤400 (telling via de tabel N(r)=#{ad≡r}).

**D2. |GL₂(ℤ/nℤ)|** = n·(n+1−s)²·(n+1+s) (= n·φ²·ψ); s is uniek in (0,n+1). ✔ n≤130.

**D3. Cyclische ondergroepen van ℤ_n×ℤ_n.**
f = ( #cyclische ondergroepen van ℤ_n² − n − 4 ) / 4.
*Bewijs*: aantal = Σ_{d|n} ψ(d) = (p+2)(q+2) = n + 2s + 4. ✔ n≤260 (brute force: alle ⟨(x,y)⟩ als verzameling).

**D4. Projectieve lijn.** f = ( #P¹(ℤ/nℤ) − n − 1 ) / 2, met #P¹(ℤ_n) = aantal cyclische ondergroepen van orde n in ℤ_n² = J₂/φ = ψ(n). ✔ n≤260.

**D5. Alle ondergroepen van ℤ_n×ℤ_n.**
f = ( #ondergroepen(ℤ_n×ℤ_n) − n − 9 ) / 6.
*Bewijs*: aantal ondergroepen van ℤ_p² is p+3; multiplicatief (p+3)(q+3) = n+3s+9 (identiek aan B4).
Geteld via Hermite-normaalvormen (roosters tussen nℤ² en ℤ²), ✔ 990/990; brute force voor n=15 geeft eveneens 48.

**D6. Ondergroepen van de dihedrale groep D_n.**
f = ( #ondergroepen(D_n) − n − 5 ) / 2.
*Bewijs*: D_n heeft d(n) cyclische en σ(n) dihedrale ondergroepen: σ+4 = n+s+5. ✔ brute force (sluiting van alle paren) voor n ≤ 60.

## E. Ramanujan-sommen, spectrum van de unitaire Cayley-graaf, trigonometrie

Ramanujan-som c_n(k) = Σ_{gcd(j,n)=1} cos(2πjk/n) (= eigenwaarden van de graaf X_n met x~y ⇔ gcd(x−y,n)=1).

**E1.** f = ( n + 1 − (1/n)·Σ_{k=1}^{n} c_n(k)² ) / 2  (orthogonaliteit: Σ_k c_n(k)² = nφ). ✔ n≤400.
**E2. Spectrum.** De verschillende eigenwaarden van X_n zijn precies {φ, 1, 1−p, 1−q}; dus
f = 1 − (λ₋ + λ₋₋)/2 met λ₋, λ₋₋ de twee verschillende negatieve eigenwaarden. ✔ n≤400.
**E3.** f = ( n + 1 − (2/n)·Σ_{k=1}^{n} k·c_n(k) ) / 2  (Σ_k k·c_n(k) = nφ/2). ✔ n≤400.

**E4. Cosecans-som (nieuw, trigonometrisch).**
**f = ½·√( (n+1)² − 3·Σ_{1≤k<n, gcd(k,n)=1} 1/sin²(πk/n) )**.
*Bewijs*: Σ_{k=1}^{m−1} csc²(πk/m) = (m²−1)/3; Möbius-inversie over de delers van n geeft Σ_{eenheden} csc² = J₂(n)/3. ✔ n≤6000 (floating point, afwijking < 1e−6).

**E5. gcd-vrije en delervrije cosinusformule.**
f = ( Σ_{k=1}^{n} Σ_{j=1}^{k} cos(2πjn/k) − n − 1 ) / 2.
*Bewijs*: de binnenste som is k als k|n en anders 0, dus de dubbelsom is σ(n). ✔ n≤400.

**E6. Cyclotomisch polynoom.** f = ( n + 1 − deg Φ_n(x) ) / 2, met Φ_n berekend door x^n−1 te delen door alle Φ_d, d|n, d<n. ✔ n≤1500.

## F. Genererende functies, thetareeksen, recursies (σ zonder delers)

**F1. Euler's pentagonale recursie.**
σ(n) = Σ_{k≥1} (−1)^{k+1} [ σ(n − k(3k−1)/2) + σ(n − k(3k+1)/2) ], waarbij een term met argument 0 gelijk is aan n;
f = (σ(n) − n − 1)/2. Volledig recursief, zonder delers of gcd. ✔ n≤6000.

**F2. Via partitiegetallen.** n·p(n) = Σ_{k=1}^{n} σ(k)·p(n−k), dus σ(n) = n·p(n) − Σ_{k<n} σ(k)p(n−k), met p(·) de partitiefunctie. ✔ n≤2500.

**F3. Lambert-reeks.** f = ( [xⁿ] Σ_{k≥1} k·x^k/(1−x^k) − n − 1 ) / 2. ✔ n≤6000.

**F4. Jacobi's vierkwadratenstelling.**
**f = ( r₄(n)/8 − n − 1 ) / 2**, r₄(n) = #{(a,b,c,d) ∈ ℤ⁴ : a²+b²+c²+d² = n}.
*Bewijs*: voor oneven n is r₄(n) = 8σ(n). ✔ n≤6000 (via r₂-convolutie) en brute force n≤130.
Voorbeeld: r₄(15) = 192 → (24−16)/2 = 4.

**F5. Legendre/driehoeksgetallen.** f = ( t₄((n−1)/2) − n − 1 ) / 2, met t₄(m) = aantal geordende 4-tallen driehoeksgetallen (0 toegestaan) met som m; t₄(m) = σ(2m+1). ✔ n≤2600.

**F6. Acht kwadraten.** r₈(n) = 16σ₃(n) voor oneven n; met A2 geeft dat f via een kubische vergelijking. ✔ n≤1300.

Negatief: r₂(n) (twee kwadraten) is >0 voor slechts 105 van 514 semipriemen (alleen als p≡q≡1 mod 4) en levert geen f-formule.

## G. Opeenvolgende sommen (trapeziumgetallen)

**G1.** Elke semipriem heeft precies 3 niet-triviale voorstellingen als som van ≥2 opeenvolgende positieve gehele getallen
(lengtes 2, p en q óf 2p). Voor **elke** voorstelling met oneven lengte k≥3 geldt **f = (k + n/k)/2**. ✔ 990/990.
**G2.** n heeft precies één voorstelling als som van ≥2 opeenvolgende **oneven** getallen (p termen, gecentreerd op q):
**f = (grootste term + 1)/2** = (kleinste term − 1)/2 + aantal termen. ✔ 990/990.
(Dit is de "optelversie" van het verschil van kwadraten f²−d²=n.)

## H. Analytische grenzen en verdeling (990 semipriemen)

- **√(n+1) ≤ f ≤ (n+9)/6**, gelijkheid rechts ⇔ p=3 (44 gevallen). f² − n = d² met 1 ≤ d ≤ (n−9)/6. ✔
- f ≥ ⌈√n⌉, met gelijkheid ⇔ ⌈√n⌉² − n is een kwadraat (202 van 990, o.a. 15, 21, 55). ✔
- Verdeling van f − ⌈√n⌉: 0: 202, 1: 82, 2: 65, 3: 48, 4: 40, 5: 34, … maximum 76 (n=3·199=597).
- f/√n: min 1.000, mediaan 1.094, max 4.134 (bij n=3·199=597).
- Algemeen: f = (n + p²)/(2p), dus f ligt op één van de krommen (n+9)/6, (n+25)/10, (n+49)/14, … .

---

## Mislukt / geen formule (eerlijk gerapporteerd)

- **Vier opeenvolgende eenheden**: f = (n+16 − #{x : x..x+3 eenheden})/8 faalt voor alle n met p=3 (bv. 15→31/8), omdat
  (p−4)(q−4) ≠ 0 terwijl de telling 0 is. (k opeenvolgende eenheden werkt alleen voor k ≤ p; k=2,3 zijn dus altijd veilig.)
- **Cirkel x²+y²≡1 mod n**, **#{x : x²+1 eenheid}**, **#{(x,y): x²+y² eenheid}**, **#{x : x² ≡ −1}**: geen polynoom in (n,s) –
  het aantal hangt af van p,q mod 4.
- **Σ_x (x² mod n)** (= spoor van de vermenigvuldigingstabel): geen polynoom in (n,s) van graad ≤2 (hangt samen met klassengetallen).
  Σ_x (x³ mod n) = n(n−1)/2 is een constante (oneven functie) en geeft niets.
- **Σ_k k·(k/n)** (gewogen Jacobi-som): geen polynoom in (n,s).
- **Fermat-leugenaars** #{a : a^{n−1} ≡ 1} = gcd(p−1,q−1)², **#{x : xⁿ ≡ x}**, **Σ_k #{x : x^k ≡ 1}**, **orde van 2 mod n**: geen polynoom in (n,s).
- **Kettingbreuk van √n**: s=2f komt in 0 van 990 gevallen voor onder de Q_k, en 2f komt nooit voor als partiële quotiënt;
  f zelf slechts in 7 gevallen (toeval). Wel: 2d = q−p komt in 35,5 % van de gevallen voor onder de Q_k, en p, q, 2p of 2q in 71,9 % –
  dat is het SQUFOF-mechanisme (ambigue vormen), geen formule voor f. Periodelengte 1…406, gemiddeld 38.
- **Pell x²−ny²=1**: de fundamentele oplossing splitst n via gcd(x±1,n) in 261 van 350 gevallen (n≤3000) – dus niet altijd, en het is
  bovendien een factorisatiemethode, niet een formule voor f.
- **Constanten die níet van f afhangen** (handig als semipriem-test, niet als formule): d(n)=4, #{x²≡x}=4, #{x²≡1}=4,
  Σ_k σ(gcd(k,n)) = 4n, Σ_k [⌊n/k⌋−⌊(n−1)/k⌋] = 4, aantal trapeziumvoorstellingen = 3.

## Wat de generieke identiteitstoets deed

`fit_poly_ns` lost voor een telling T(n) het **overbepaalde** stelsel T(n) = c₀ + c₁n + c₂s + c₃s² + c₄ns + c₅n² exact
(rationaal, Gauss-eliminatie) op over alle semipriemen n≤500 (93 punten). Alleen als het stelsel consistent is, is T een
polynoom in (n,s); dat is iets anders dan een vorm met 3 vrije constanten op 5 punten passen. Gevonden identiteiten:
#{x²−y²≡1} = n+1−s; #{x,x+1 eenheden} = n−2s+4; Σgcd² = n²+3n+1+(n−1)s−s²; Σk/gcd = (s²−(n+1)s+n²−n+2)/2;
Σd(gcd) = n+s+1; Σ x⁻¹ = (n²+n−ns)/2. Al deze zijn hierboven met bewijsschets opgenomen.
