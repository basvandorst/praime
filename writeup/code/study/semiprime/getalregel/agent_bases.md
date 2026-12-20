# Aggregaten over alle grondtallen — exacte identiteiten voor p+q, p en q

Agent "bases", 6 dec 2026. Code: `code/agent_bases.py` (stdlib, `python3 -I`), ruwe uitvoer: `results/agent_bases.txt`.
Notatie: n = p·q (p < q oneven priem), S = p + q, f = S/2. Voor een getal m en grondtal b: cijfers d_j, s_b(m) = Σ d_j,
v_b(m) = aantal nullen waarop m eindigt in basis b. Alle sommen over grondtallen lopen over b = 2 … m (het grondtal b = m geeft "10").
Kernlemma (Legendre/Kummer): s_b(m) = m − (b−1)·Σ_{j≥1} ⌊m/b^j⌋, dus **s_b(m) − s_b(m−1) = 1 − (b−1)·v_b(m)**.

## 0. Samenvatting in één alinea
Alles wat in deze familie exact is, is uiteindelijk een delersom Σ_{b|n} g(b) in een cijferjasje — dat bewijs ik hieronder als
structuurstelling (§2), niet alleen als observatie. Binnen die beperking zijn er wél nieuwe, één-zin-lange puzzelregels gevonden:
de alternerende cijfersom (K2), de splitsing bij √n die p en q *apart* geeft (K4), de gewogen versie die p²+q² geeft (K3), en de
"eén-getal"-versies zonder n−1 (K5, K6) die laten zien wat de cijfersomregel eigenlijk telt. Het grote zoekexperiment
(30 statistieken × 3 gewichten × 3 bereiken × 4 buurcombinaties = 1080 features, 426 semipriemen) vond géén exacte fit die niet door de
structuurstelling wordt verklaard: 51 waardenvectoren liggen in {1, n, n², ⌊√n⌋, p, q, p², q²}, 18 hebben buur-termen (d, σ van n±1), de rest (919)
is cumulatief of niet-lineair en past op geen enkel doel.

## 1. Bewezen identiteiten

Elke identiteit: regel in woorden → formule → bewijs → verificatie. Verificatiegetallen: "396/396" = alle oneven semipriemen n ≤ 2000,
"30/30 hold-out" = 30 willekeurige semipriemen 5000 ≤ n ≤ 40000, "30/30 groot" = 30 willekeurige met p, q ≤ 3000 (n tot 5,5·10⁶).

### K1 — cijfersom in alle grondtallen (de identiteit van vannacht, hier het referentiepunt)
**Regel.** Schrijf n in elk grondtal 2…n en tel alle cijfers op; doe hetzelfde voor n−1 (grondtallen 2…n−1). f = (n + 1 − verschil)/2.
**Formule.** A(m) = Σ_{b=2}^{m} s_b(m); A(n) − A(n−1) = n + 1 − S.
**Bewijs.** Σ_{b=2}^{n−1}[1 − (b−1)v_b(n)] + s_n(n) = (n−2) − Σ_{b|n,1<b<n}(b−1) + 1 = n − 1 − (p−1) − (q−1) = n + 1 − S. ∎
**Verificatie.** 396/396, 30/30 hold-out, 30/30 groot.

### K2 — alternerende cijfersom (de "elfproef" in elk grondtal)  [nieuw]
**Regel.** Schrijf n in elk grondtal b = 2…n en bereken d₀ − d₁ + d₂ − … (de rest-test voor deelbaarheid door b+1). Tel alles op: Alt(n).
Doe hetzelfde voor n−1. f = (n − 5 − (Alt(n) − Alt(n−1)))/2.
**Formule.** Alt(m) = Σ_{b=2}^{m} a_b(m), a_b(m) = Σ_j (−1)^j d_j;  Alt(n) − Alt(n−1) = n − 5 − S.
**Bewijs.** Van m−1 naar m verandert in basis b óf alleen het laatste cijfer (r−1 → r, als b ∤ m): a stijgt met 1; óf (b | m, v_b(m) = k)
eindigt m op d_k 0^k en m−1 op (d_k−1)(b−1)^k: a_b(m) − a_b(m−1) = (−1)^k − (b−1)·Σ_{j<k}(−1)^j, wat voor k = 1 gelijk is aan −1 − (b−1) = −b.
Voor kwadraatvrije n: Σ_{b=2}^{n−1}[a_b(n) − a_b(n−1)] + a_n(n) = (n − 2 − 2) − p − q + (0 − 1) = n − 5 − S. ∎
Controle n = 15: Alt(15) = 16, Alt(14) = 14, (15 − 5 − 2)/2 = 4 ✓.
**Verificatie.** 396/396, 30/30 hold-out, 30/30 groot.

### K3 — gewicht b geeft p² + q² (en dus p en q apart)  [nieuw]
**Regel.** Als K1, maar vermenigvuldig de cijfersom in grondtal b met b vóór het optellen: B(m) = Σ_{b=2}^{m} b·s_b(m).
**Formule.** B(n) − B(n−1) = n(n+1)/2 − 1 − (p² + q²) + S.  Samen met K1 (dat S geeft): p² + q² bekend ⇒ (q−p)² = p² + q² − 2n ⇒ p, q.
**Bewijs.** Σ_{b=2}^{n−1} b·[1 − (b−1)v_b(n)] + n·s_n(n) = (Σ_{b=2}^{n} b) − Σ_{b∈{p,q}} b(b−1) = n(n+1)/2 − 1 − (p²+q²) + S. ∎
Algemeen (zelfde bewijs): voor elk gewicht w geldt Σ_b w(b)s_b(n) − Σ_b w(b)s_b(n−1) = Σ_{b=2}^{n} w(b) − Σ_{b|n,1<b<n} w(b)(b−1).
Met w = b^k: Σ_{b=2}^{n} b^k − p^k(p−1) − q^k(q−1), dus k = 2 geeft p³ + q³ − (p² + q²), k = 3 geeft p⁴ + q⁴ − (p³ + q³) (k = 2, 3 apart gecontroleerd: 116/116, n ≤ 600).
De tabel vond ook p² + q² = Σ_b b²·v_b(n) − n² (eindnullen met gewicht b²: σ₂(n) − 1) en = n(n−1)/2 − 1 − Δ(b·laatste cijfer): zelfde mechanisme.
**Verificatie.** 396/396, 30/30 hold-out, 30/30 groot.

### K4 — splitsen bij √n: p en q apart  [nieuw als regel]
**Regel.** Tel de cijfersommen van n alleen over de grondtallen b ≤ ⌊√n⌋, en dezelfde voor n−1: het verschil is ⌊√n⌋ − p.
De grondtallen b > ⌊√n⌋ geven n + 1 − ⌊√n⌋ − q.
**Formule.** A_≤(m) = Σ_{b=2}^{⌊√m⌋} s_b(m), A_>(m) = Σ_{b=⌊√m⌋+1}^{m} s_b(m).  p = ⌊√n⌋ − (A_≤(n) − A_≤(n−1)),  q = n + 1 − ⌊√n⌋ − (A_>(n) − A_>(n−1)).
**Bewijs.** n is geen kwadraat, dus ⌊√n⌋ = ⌊√(n−1)⌋ en de bereiken vallen samen. In het kleine bereik ligt precies één deler van n (p < √n < q),
in het grote precies één echte deler (q) plus b = n. Kernlemma: klein: (⌊√n⌋ − 1) − (p − 1) = ⌊√n⌋ − p; groot: (n − 1 − ⌊√n⌋) − (q − 1) + 1. ∎
Voorbeeld n = 15: ⌊√15⌋ = 3; klein: s₂(15) + s₃(15) = 4 + 3 = 7, s₂(14) + s₃(14) = 3 + 4 = 7, verschil 0 → p = 3; groot → q = 5.
Eerlijk: dit is "de enige deler onder √n", maar als regel is het één zin en zonder deeltest. Alles ten zuiden van n^(1/3) splitsen geeft niets (geen delers).
**Verificatie.** 396/396 (p en q), 30/30 hold-out, 30/30 groot.

### K5 — één getal, geen n−1: eindnullen met gewicht (b−1)  [laat zien wát K1 telt]
**Regel.** Schrijf n in elk grondtal b = 2…n, tel de nullen waarop n eindigt, vermenigvuldig met b−1 en tel op: Z₁(n). f = (Z₁(n) − n + 3)/2.
**Formule.** Σ_{b=2}^{n} (b−1)·v_b(n) = σ(n) − d(n) = n + S − 3  (kwadraatvrij n).
**Bewijs.** v_b(n) = Σ_{j≥1}[b^j | n]; voor kwadraatvrij n alleen j = 1: Σ_{b|n,b≥2}(b−1) = σ(n) − 1 − (d(n) − 1). ∎
Dit is precies K1 zonder omweg: s_b(n−1) + 1 − s_b(n) = (b−1)·(aantal carries bij n−1 + 1) en het aantal carries is v_b(n).
Zonder gewicht: Σ_b v_b(n) = d(n) − 1 = 3 voor elke semipriem (geen informatie).
**Verificatie.** 396/396, 30/30 hold-out, 30/30 groot.

### K6 — de kortste één-getal-versie: som van de grondtallen waarin n op 0 eindigt
**Regel.** In precies drie grondtallen 2…n eindigt n op een 0; tel die drie grondtallen op: n + p + q. f = (som − n)/2.
**Bewijs.** b | n ⇔ laatste cijfer 0; delers > 1 van pq zijn p, q, pq. ∎  (Dit is σ(n) − 1 — opzettelijk vermeld als ijkpunt: elke
"één-getal"-identiteit in deze familie reduceert hiertoe, zie §2.)
**Verificatie.** 396/396, 30/30 hold-out, 30/30 groot.  Puzzel: 15 → 3+5+15 = 23 → 4; 57 → 3+19+57 = 79 → 11.

### K7 — buren: 2n in plaats van n
**Formule.** A(2n) − A(2n−1) = n + 3 − 3S  (want 2n = 2pq kwadraatvrij met echte delers 2, p, q, 2p, 2q, pq, Σ(b−1) = n + 3S − 4).
Geen nieuwe informatie, wel een controle dat de methode klopt voor niet-semipriemen (σ(2n) = 3σ(n)). **Verificatie.** 396/396, 30/30 hold-out, 30/30 groot (n ≤ 2·10⁶).

### K8 — n² in plaats van n: p² + q² uit één cijfersomverschil
**Formule.** A(n²) − A(n²−1) = n² + 9 − 2S − S² − nS.
**Bewijs.** Delers b van n² met 1 < b < n²: v_b(n²) = 2 voor b ∈ {p, q, pq} en v_b(n²) = 1 voor b ∈ {p², q², p²q, pq²}. Σ (b−1)v_b(n²) = 2(p−1) + 2(q−1) + 2(n−1) + (p²−1) + (q²−1) + (p²q−1) + (pq²−1) = 2S + 2n + (S² − 2n) + nS − 10.
D = (n² − 2) − dat + 1. ∎  Verificatie n ≤ 300 (n² tot 90 000 grondtallen): zie uitvoer.

## 2. Structuurstelling: waarom dit álles is wat deze familie kan geven

**(a) Waarom Σ_b (n mod b) en Σ_b ⌊n/b⌋ cumulatief zijn.** ⌊n/b⌋ = #{k ≤ n : b | k}, dus Σ_b g(b)⌊n/b⌋ = Σ_{k≤n} Σ_{b|k} g(b) = Σ_{k≤n} (g∗1)(k):
de som ziet álle veelvouden van b onder n, dus álle σ-achtige waarden tot n. Hetzelfde voor n mod b = n − b⌊n/b⌋ (Σ_{b≤n}(n mod b) = n² − Σ_{k≤n}σ(k),
numeriek gecontroleerd 50/50). Equivalent: de stap (n mod b) − ((n−1) mod b) = 1 − b·[b|n] is een delersindicator, dus het statistiek zelf
is de *telescoopsom* van delersindicatoren van alle m ≤ n. Dat geldt óók voor de cijfersom (s_b = m − (b−1)Σ_j⌊m/b^j⌋): A(n) alleen is cumulatief;
pas het verschil A(n) − A(n−1) is lokaal. Een statistiek ontsnapt hieraan alleen als het zélf een functie van [b^j | n] is (eindnullen, "eindigt op 0",
het cijfer boven de eindnullen) — en dan is de som over b direct een delersom: K5, K6. Er is dus géén "verrassende" één-getal-formule
in deze familie: alles wat lokaal is, is een delersom, en alles wat niet lokaal is, is cumulatief.

**(b) Classificatie van de verschil-identiteiten.** Neem een cijfersgewijs additieve statistiek T_b(m) = Σ_j w_b(j)·φ_b(d_j).
Van m−1 naar m in basis b verandert óf alleen het laatste cijfer r−1 → r (b ∤ m), óf een blok (d_k−1)(b−1)^k → d_k 0^k (b | m, k = v_b(m)).
Dus Σ_{b=2}^{n−1}[T_b(n) − T_b(n−1)] = Σ_{b∤n} w_b(0)[φ_b(r_b) − φ_b(r_b−1)] + Σ_{b|n}(…). De eerste som is alleen dan vrij van de resten
r_b = n mod b (die cumulatieve/buur-informatie dragen) als φ_b(r) − φ_b(r−1) constant is in r, d.w.z. **φ_b lineair**. Voor lineaire φ en
kwadraatvrije n is het resultaat Σ_{b=2}^{n} w_b(0) − Σ_{b|n,1<b<n}[(b−1)w_b(0) − w_b(1) + w_b(0)] + (randterm b = n).
Conclusie: de informatie-inhoud is altijd een delersom Σ_{b|n} g(b) met g vrij te kiezen via de gewichten: g(b) = b geeft σ (K1, K2, positie-
gewogen som, "lees de cijfers in basis c"), g(b) = b² geeft p² + q² (K3), g(b) = [b ≤ √n] geeft p (K4). Niet-lineaire φ (nullen tellen,
cijfer b−1 tellen, max, aantal verschillende, palindroom, product) slepen de delers van n−1 of n+1 mee — zie §4.

**(c) Wat hieruit volgt voor "2^p + 2^q", "p(q−1)".** p(q−1) = n − p volgt uit K4. 2^p + 2^q is Σ_{b|n,1<b<n} 2^b, dus formeel haalbaar met gewicht
w_b(0) = 1, w_b(1) = b − 2^b — kunstmatig; een natuurlijke cijferstatistiek die 2^b per deler oplevert is niet gevonden (cijferstatistieken
groeien polynomiaal in b). Geen natuurlijke identiteit; zie §4.

### K9 — laatste cijfer in alle grondtallen (= Σ_b (n mod b), eerste verschil)
**Regel.** Tel de laatste cijfers van n in alle grondtallen 2…n op; idem voor n−1 (grondtallen 2…n−1). f = (n − 2 − verschil)/2.
**Formule.** R(m) = Σ_{b=2}^{m} (m mod b); R(n) − R(n−1) = 2n − 1 − σ(n) = n − 2 − S.  Gesplitst bij √n: klein ⌊√n⌋ − 1 − p, groot n − 1 − ⌊√n⌋ − q.
**Bewijs.** (n mod b) − ((n−1) mod b) = 1 − b·[b|n]; Σ_{b=2}^{n−1} = (n−2) − (σ(n) − 1 − n); de term b = n is 0. ∎
Opmerking: R(n) zelf is cumulatief (= n² − Σ_{k≤n}σ(k) − …, zie §2a), zoals A(n). Numeriek gevonden door de zoektocht, daarna bewezen.
**Verificatie.** 426/426 (training + hold-out) in de feature-tabel.

### K10 — digitale wortel, buur n+1
**Formule.** W(m) = Σ_{b=2}^{m} dr_b(m) met dr_b(m) = 1 + ((m−1) mod (b−1)) (b ≥ 3), dr₂ = 1.  W(n+1) − W(n) = 2n − σ(n) = n − 1 − S.
**Bewijs.** dr_b(m) − dr_b(m−1) = 1 − (b−1)·[(b−1) | (m−1)]; voor m = n+1 is de voorwaarde (b−1) | n, b−1 loopt over 1…n−1: Σ = (n−1) − (σ(n) − n), plus de
randterm dr_{n+1}(n+1) = 1. ∎  Hetzelfde met de cijfersom van m−1 in basis b: Σ_{b=2}^{n+1} s_b(n) − Σ_{b=2}^{n} s_b(n−1) = n + 2 − S (K1 met randterm n).
**Verificatie.** 426/426.

### K11 — "lees de cijfers verkeerd": positiegewogen som en cijfers lezen in een andere basis
Elke lineaire cijferfunctionaal Σ_j w(j)d_j geeft via §2b een identiteit. Voorbeelden, alle 426/426 in de tabel:
  Σ_j (j+1)d_j (positiegewogen):  F(n) − F(n−1) = n + 4 − S;    gesplitst: klein ⌊√n⌋ + 1 − p, groot n + 3 − ⌊√n⌋ − q.
  Σ_j (−1)^j d_j (K2):            F(n) − F(n−1) = n − 5 − S.
  Σ_j c^j d_j ("lees de basis-b-cijfers van n alsof het basis c is"), vaste c:  F(n) − F(n−1)
      = Σ_{b∤n} 1 + Σ_{b∈{p,q}} (c − b + 1) + c  =  n − 2 + 3c − S   (c = 1: K1, c = −1: K2; apart gecontroleerd voor c = 3, 10, −2: 116/116, n ≤ 600).
      Met c afhankelijk van b: c = b+1 geeft 2n+1 (geen informatie), c = 2b geeft 3n − 2 + S (116/116).

## 3. Exacte numerieke fits zonder bewijs
**Geen.** Elke exacte fit die de zoektocht vond (10 feature-vectoren voor p+q, 3 voor p²+q², 5 voor p(q−1), 5 voor p, 7 voor q, 0 voor 2^p+2^q en q−p;
8 paar-treffers onder 421 821 paren van onverklaarde features) ligt in de span van {1, n, n², ⌊√n⌋, p, q, p², q²} óf heeft
buur-termen (d, σ, C, T van n−1, n+1) en is dan precies wat §2b voorspelt; alle zijn hierboven bewezen of in §4 verklaard.
De "onverklaarde" features zijn allemaal (i) cumulatieve F(n)-, F(n+1)−F(n)- of F(2n)−2F(n)-sommen van floor-type statistieken (§2a), of
(ii) eerste verschillen van niet-lineaire statistieken (max/min cijfer, aantal verschillende, product, palindroom, carries bij m+m, cijfersom van m², …)
die volgens §2b resten n mod b en dus σ(k) voor k < n meeslepen. Geen enkele daarvan geeft een exacte fit op p+q, p²+q², 2^p+2^q, q−p, p(q−1), p of q,
ook niet in paren met basis {1, n, n², ⌊√n⌋}: alle paar-treffers bestaan uit twee features waarvan het verschil wél in §1 staat (bv. Δ(b·cijfersom) − Δ(b·laatste cijfer)).

## 4. Doodlopende wegen (met reden)
- **Aantal cijfers** L_b(n): Σ_b L_b(n) − Σ_b L_b(n−1) = 1 + #{j ≥ 1 : n is een j-de macht} = 2. Groot bereik alleen: 2n − 2⌊√n⌋. Geen informatie.
- **Leidend cijfer**: F(n) − F(n−1) = #{delers b van n met √n < b ≤ n} = d(n)/2 = 2 (396/396). F(n) zelf = Σ_{b>√n}⌊n/b⌋ + … cumulatief.
- **Aantal nullen** Z: Z(n) − Z(n−1) = 4 − [p | q−1] − d(n−1) (396/396, bewezen in §2b-stijl: het laatste cijfer 1 → 0 bij b | n−1 kost een nul;
  bij b = p verschijnt een extra nul in n−1 precies als q ≡ 1 mod p). Hangt aan d(n−1): onbruikbaar. Idem aantal cijfers b−1 (→ d(n+1)), aantal enen.
- **Carries bij n−1 + 1 / eindnullen zonder gewicht**: Σ_b v_b(n) = d(n) − 1 = 3; met gewicht b: σ(n) − 1 (K6); F(n)−F(n−1) ervan haalt C(n−1), T(n−1) binnen.
- **Carries bij n + n**: c_b(2n) = #{j : n mod b^j ≥ b^j/2} = Σ_j (⌊2n/b^j⌋ − 2⌊n/b^j⌋): cumulatief; het eerste verschil bevat d(2n−1). Onverklaard in de tabel, zoals voorspeld.
- **Cijfersom van n², 2n, n−1 als statistiek van n** (zelfde basisbereik 2…n): F(n)−F(n−1) telt veelvouden van b^j in ((n−1)², n²] resp. (2n−2, 2n]: cumulatief/buren.
  Als eigen aggregaat (K7, K8) wél exact, maar zonder nieuwe informatie boven σ(n).
- **Som van kwadraten van cijfers**: Δ voor b ∤ n is 2(n mod b) − 1 → Σ(n mod b): cumulatief (§2b, φ niet lineair).
- **Digitale wortel** F(n) − F(n−1) = 2n − 2 − σ(n−1): de buur. Pas F(n+1) − F(n) geeft σ(n) (K10).
- **Pariteit cijfersom, palindroom-, repdigit-, max-/min-/verschillende-cijfer-tellingen, cijferproduct**: niet-lineair ⇒ geen exacte fit (tabel), conform §2b.
  Uitzondering in het grote bereik (b > √n, precies twee cijfers): "n = dd in basis b" ⇔ (b+1) | n met n/(b+1) ≤ b−1: precies de grondtallen q−1 (cijfer p)
  en n−1 (cijfer 1); 396/396. Dat is factorisatie in kostuum: f = (som van de twee repdigit-grondtallen + hun cijfers − n − 1)/2.
- **Tellingen "aantal b met s_b(n) = t"**: t = 1: alleen b = n. t = 2: n = b^j(b^i + 1); voor oneven n is b^i + 1 even, dus b ∤ n en het aantal is
  #{(b, j): b^j = n−1} (396/396) — over n−1, niet over n. t = 3: idem over n−1 en n−2. Doodlopend voor p+q.
- **Max/min over b**: max_b s_b(n) = (n+1)/2 (bij b = (n+1)/2), min = 1 (b = n), min over b < n = 2 (b = n−1): constant.
- **Σ_b stat/b of /(b−1) als exacte breuk**: Σ_b (s_b(n) − s_b(n−1))/(b−1) = H_{n−1} − d(n) + 2 (396/396): harmonisch getal + d(n). Geen σ-informatie zonder gewicht b.
- **2^p + 2^q**: Σ_{b|n} 2^b is formeel haalbaar met b-afhankelijke gewichten (§2c), maar geen natuurlijke cijferstatistiek levert 2^b per deler; polynomiale
  groei van cijferstatistieken sluit dit uit. q − p lineair: onmogelijk (p en q zijn niet lineair in de basisfeatures; via K3/K4 wel als wortel/verschil).
- **Splitsen op andere grenzen** (n^(1/3), n/2): p kan zowel onder als boven n^(1/3) liggen (3·1000003 resp. 101·103), dus alleen de grens √n
  scheidt gegarandeerd p van q; andere grenzen geven afhankelijk van n óf 0 óf 1 deler per helft.
- **Hold-out p, q ≤ 3000 voor de volledige tabel**: te duur in puur Python (≈ 5n cijferontwikkelingen per n); daarom volledige tabel tot n = 40 000
  en alleen de bewezen identiteiten via het O(n)-pad (twee cijfers voor b > √n) tot n = 5,5·10⁶.

## 5. Bestanden en kerngetallen
- `code/agent_bases.py`: featuretabel (30 statistieken × gewichten 1, b, b² × bereiken klein/groot/alles × combinaties F(n), F(n)−F(n−1), F(n+1)−F(n), F(2n)−2F(n)
  = 1080 features) voor 396 semipriemen n ≤ 2000 + 30 hold-out (5000 ≤ n ≤ 40 000); exacte verklaring per feature in de basis (Fractions, Gauss);
  doelgerichte fits; paren; extra controles; snel O(n)-pad voor de verificatie van K1–K7 tot n ≈ 5,5·10⁶.
- `results/agent_bases.txt`: volledige uitvoer (verklaringen, fits, controles, puzzelwaarden). Looptijd ≈ 5 min.
- Kerngetallen: 1080 features → 988 verschillende waardenvectoren; 51 in de kernbasis (waarvan 30 met p/q-informatie), 18 met buur-termen, 919 onverklaard
  (per statistiek/combinatie uitgesplitst in de uitvoer; de gewichten b² zijn daar deels bij omdat p³+q³ en Σb² niet in de basis zitten — apart bewezen, zie K3).
- De rij A(n) = Σ_{b=2}^{n} s_b(n) is OEIS A043306 (gevonden via zoekmachine; de OEIS-pagina zelf was niet bereikbaar, dus niet gecontroleerd of het
  eerste verschil 2n − 1 − σ(n) + … daar al vermeld staat; de σ-vorm van het verschil voor algemene n is: A(n) − A(n−1) = n − 1 − Σ_{b≥2,b<n}(b−1)v_b(n)).
