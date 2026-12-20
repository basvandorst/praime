# Plan ronde 14: tien nieuwe richtingen (6 december 2026)

Status: UITGEVOERD op 6 dec 2026; alle tien getest, resultaten in BEVINDINGEN.md "Ronde 14" en results/r14_*.txt (elk < 15 s). Uitgangspunt: geen beperking tot bestaande wiskunde; nieuwe objecten,
stellingen en vermoedens zijn toegestaan en gewenst. Per idee: claim/formule, experiment, wat telt als geslaagd.
Code per idee in code/r14_<nr>_<naam>.py, uitvoer in results/r14_<nr>.txt, samenvatting in BEVINDINGEN.md.

Wat de dertien rondes al bewezen hebben (en wat dit plan dus niet herhaalt): alle (pq)²-identiteiten in f en √n
zijn beschrijvingen van O(√n); alleen proefdeling, hyperbool (f- en b-richting), Fermat-op-n, kansschatting en
dataset-additiviteit zijn methoden. Dit plan zoekt daarom in vier andere lagen:
(I) meta-stellingen die verklaren waarom de eerdere rondes vonden wat ze vonden,
(II) nieuwe wiskundige objecten die uit de puzzel groeien (een functie, een dynamica, een zetafunctie, een vermoeden),
(III) de puzzel als voorwerp van complexiteit en statistiek (informatie-werk, de maker als bron),
(IV) grensgevallen van "formule": continu landschap, andere ringen, één gesloten formule.

---

## 1. Symmetriestelling: waarom élke telling een polynoom in f en √n was  (laag I)

Claim. Elke grootheid die symmetrisch in p en q is en polynomiaal in (p, q), is een polynoom in e₁ = 2f en e₂ = √n
(hoofdstelling symmetrische veeltermen). Elke symmetrische grootheid die stuksgewijs polynomiaal is (met min, max, |·|)
is een polynoom in f en b, met b² = f² − √n. Dus: Q(p,q) = A(f,√n) + b·B(f,√n); b leeft in een kwadratische uitbreiding
van het veld Q(f, √n), en het teken van b is de verwisseling p ↔ q.
Gevolg 1: alle identiteiten uit rondes 2–13 (σ, φ, J₂, ggd-som, #kwadraten, torenpolynoom, …) zijn geen vondsten maar
dwang: ze móesten polynomen in (f, √n) zijn. Gevolg 2: de mislukkingen van ronde 13 (Σ|i−j|, Σmin(i,j)) zijn precies de
"b-nodig"-klasse; voorspelling: ze zijn polynomen in f en b. Gevolg 3: elke b-vrije symmetrische grootheid is zo moeilijk
als de puzzel zelf (uit A(f,√n) en n volgt f door het oplossen van een polynoom van begrensde graad).
Experiment. Classificeer alle ~40 eerder gevonden grootheden in b-vrij / b-nodig; fit Σ|i−j| en Σmin(i,j) als polynoom in
(f, b) over 120 controlegetallen, exacte rationale coëfficiënten. Geslaagd als beide een exact polynoom opleveren en de
classificatie sluitend is.

## 2. De strakste ontbinding F(m) als nieuwe rekenkundige functie, en de spreidingsnotatie  (laag II)

Definitie. F(m) = (u + v)/2 met uv = m en v − u minimaal; B(m) = (v − u)/2. De puzzel is F(√n). F(m) = (m+1)/2 precies
voor priemgetallen, F(m) = √m precies voor kwadraten; algemeen √m ≤ F(m) ≤ (m+1)/2.
Te onderzoeken. (a) De verdeling van het spreidingsoverschot F(m) − √m voor m ≤ 10⁶: gemiddelde orde, extremen (zijn de
rij-waarden van de puzzel ook hier atypisch laag?). (b) Spreidingsnotatie: schrijf m als het paar (F, B) met F² − B² = m.
Hypothese: vermenigvuldigen is bijna altijd goedkoop (het strakste paar van m₁m₂ is één van de drie paringen van
{u₁,v₁,u₂,v₂}) en optellen is duur (volledige herontbinding). Meet de fractie waarin de drie-paringen-regel het strakste
paar mist. (c) Lees de puzzel als grondtalconversie: decimaal → spreidingsnotatie; de moeilijkheid zit in de conversie, niet
in het getal. Vergelijk met positienotatie (+ en × goedkoop, ontbinden duur): twee notaties, gespiegelde moeilijkheid.
Geslaagd als (a) een wet oplevert (bv. gemiddelde van F(m)−√m ~ c·√m/ln m) en (b) een meetbaar percentage.

## 3. Spreidingsdynamica: de puzzel geïtereerd  (laag II)

Definitie. T(m) = 2F(m) = u + v (som van het strakste delerpaar). De puzzelrijen zijn de eerste stap: 15 → 8, 21 → 10,
39 → 16, 65 → 18, 91 → 20, 115 → 28, 209 → 30.
Stelling (te bewijzen en te verifiëren). Voor m ≥ 5 geldt 5 ≤ T(m) ≤ m + 1, met gelijkheid rechts alleen voor priemgetallen,
en T(m) < m voor samengestelde m > 4; daarom eindigt elke baan met m ≥ 5 in de 2-cykel {5, 6} (T(5) = 6, T(6) = 5), en alleen
1, 2, 3, 4 eindigen in het vaste punt 4. Een Collatz-achtige dynamica die wél bewijsbaar convergeert.
Experiment. Bereken banen en diepten (aantal stappen tot de cykel) voor m ≤ 10⁶; recorddiepten; gemiddelde diepte als functie
van m (verwacht ≈ log₂ m plus priem-omwegen); de diepten van de zeven puzzelrijen. Nieuw invariant: spreidingsdiepte.
Geslaagd als het bewijs sluit en de diepteverdeling een eenvoudige wet volgt.

## 4. De puzzel-zetafunctie  (laag II)

Formule. Z(s) = Σ over alle puzzelrijen f(n)·n^{−s} = Σ_{p<q} ((p+q)/2)·(pq)^{−2s} = ½·[P(2s−1)·P(2s) − P(4s−1)],
met P(s) = Σ_p p^{−s} de priemzetafunctie. Convergent voor Re s > 1; eerste singulariteit (logaritmisch) in s = 1; natuurlijke
grens Re s = ½ (geërfd van P). De hele puzzel, alle rijen tegelijk, is één analytische functie.
Gevolg. Gemiddelde van f over alle rijen met n ≤ x via Perron/partiële sommatie; voorspelling Σ_{pq ≤ y} (p+q)/2 ≈ P(2)·y²/(2 ln y)
op hoofdorde (te verfijnen).
Experiment. Partiële sommen tot pq ≤ 10⁷ vergelijken met de formule (P numeriek via Σ μ(k)/k · ln ζ(ks)); het
gemiddelde-orde-resultaat toetsen. Geslaagd als formule en telling op < 0,1 % overeenkomen en de gemiddelde orde klopt.

## 5. Wet van de moeilijkheid, en de maker als statistische bron  (laag III)

Afleiding. Voor willekeurige semipriemgetallen m = pq ≤ X heeft u = ln p / ln m dichtheid ∝ 1/(u(1−u)) op (0, ½). Met
θ = ½·ln(q/p) = ½·(1 − 2u)·ln m is de moeilijkheidsgraad r = f/n^¼ = cosh θ; dit geeft een expliciete verdelingsfunctie
van r (en van d = f − ⌈n^¼⌉). Dit is "de wet van de puzzelmoeilijkheid".
Toetsen op de maker. (a) Alle zeven rijen liggen onder de mediaan van r: kans 2⁻⁷ ≈ 0,8 % onder toeval. (b) De zeven rijen zijn
in n én in f monotoon stijgend, terwijl f niet monotoon in n is (2601 → 10 ligt vóór 4225 → 9): kans onder toeval via simulatie.
(c) Gecombineerd: één getal voor "de maker kiest". (d) Voorspellend: gegeven een nieuwe n van deze maker, de posterior op d
zonder te ontbinden (puzzelregime: d ∈ {0, 1, 3} tot nu toe).
Experiment. Empirische verdeling van r op alle semipriemgetallen tot 10⁶ versus de afgeleide wet; simulatie voor (b).
Geslaagd als de wet past (KS-afstand klein) en de maker-kans onder 1 % uitkomt.

## 6. Vermoeden: elk getal is een makkelijk puzzelantwoord  (laag II, nieuwe wiskunde)

Observatie. d = 0 (⌈n^¼⌉ raakt direct) ⇔ b² < 2f − 1 ⇔ er is een priempaar p = f − b, q = f + b symmetrisch om f binnen afstand
√(2f − 1). Puzzelrijen: (4,1) ✓ (5,2) ✓ (8,5) ✗ (9,4) ✓ (10,3) ✓ (14,9) ✗ (15,4) ✓ — klopt met d = 0,0,1,0,0,3,0.
Vermoeden. Voor elke f ≥ 4 bestaat zo'n paar, op een eindige lijst uitzonderingen na. Heuristiek: het verwachte aantal paren is
≈ 2·C·√(2f)/ln² f → ∞, dus uitzonderingen zijn klein. Dit is sterker dan Goldbach (dat eist alleen een paar p + q = 2f, zonder
afstandsgrens) en verwant aan open vragen over priemgetallen in korte intervallen: een vermoeden dat uit de puzzel geboren is.
Experiment. Zeef tot f = 10⁷: lijst van uitzonderlijke f; aantal paren per f versus de heuristiek; de laatste uitzondering.
Nevenresultaat: tel het aantal puzzelrijen met n ≤ X en het aantal "makkelijke" rijen (d = 0): de fractie makkelijke rijen
daalt als X^{−1/4}·polylog; de maker kiest uit een krimpende verzameling. Geslaagd als de uitzonderingslijst stabiliseert
(geen nieuwe boven een drempel) en de heuristiek de telling binnen enkele procenten volgt.

## 7. Continu landschap: de puzzel als nulpunt van een gladde functie  (laag IV)

Formule. Φ(x) = sin²(πx) + sin²(π·√(x² − √n)) voor x ≥ n^¼. Φ ≥ 0 en Φ(x) = 0 precies in de twee oplossingen x = f en
x = (√n + 1)/2 (het triviale). Tweedimensionale variant op het (f, b)-vlak: Ψ(x, y) = sin²πx + sin²πy + ((x² − y²)² − n)²/n².
Vraag. Hoe werkt continue optimalisatie op een discreet probleem: aantal valse lokale minima tussen n^¼ en f (voorspelling:
≈ f − ⌈n^¼⌉ plus de oscillaties van de tweede term), bassingrootte van het echte nulpunt onder Newton en gradiëntafdaling vanaf
willekeurige startpunten, vergeleken met het triviale nulpunt.
Experiment. Voor de zeven rijen en 120 controlegetallen: telling van de minima, bassinfracties, slaagkans van 1000 starts.
Geslaagd als de bassingrootte een formule in (f, b, n^¼) krijgt — ook een negatief resultaat is hier een resultaat, mits gekwantificeerd.

## 8. In welke ringen is de puzzel makkelijk? De afgeleide-obstructie  (laag IV)

Opzet. Bouw de puzzel na in F₃[x]: p, q irreducibele veeltermen, invoer (pq)², uitvoer (p + q)/2 = 2(p + q). Daar is hij in
polynomiale tijd oplosbaar (wortel trekken uit een kwadraat, dan onderscheiden-graad-ontbinding met ggd(N, x^{3^k} − x)).
Bouw hem ook in Z[i] (Gaussische priemgetallen): daar blijft hij even hard als in Z (normen).
Stelling (te formuleren en te bewijzen). Zij D een Leibniz-afbeelding op Z (D(ab) = aD(b) + bD(a)) met D(p) = c ≠ 0 voor alle
priemgetallen. Dan f = D(√n)/(2c), en omgekeerd geeft f de waarde D(√n). Dus: D op semipriemgetallen berekenen ⇔ de puzzel
oplossen. Over F_q[x] bestaat zo'n D in polynomiale tijd, over Z alleen als ontbinden makkelijk is. De puzzel is daarmee precies
de prijs van het ontbreken van een berekenbare afgeleide op Z (ronde 5A als opmerking; hier als stelling plus tegenproef).
Experiment. Implementatie F₃[x] met 7 "vertaalde" rijen (irreducibelen van graad 2–8), tijdmeting tegen graad; Z[i]-versie
met Gaussische priemen van norm 5, 13, 17, …; het bewijs uitgeschreven. Geslaagd als F₃[x] polynomiaal meet en de stelling sluit.

## 9. Informatie-werk-kromme: hoeveel bits van b kopen hoeveel rekentijd?  (laag III)

Uitgangspunt. Gegeven n is de entropie van f nul (er is precies één antwoord); alle moeilijkheid is rekenwerk. De vraag wordt dus:
hoe ruilt informatie tegen werk? Als de bovenste k bits van b bekend zijn, is b op een interval van lengte b/2^k vastgelegd en kost de
hyperbool-zoektocht in de f-richting W(k) ≈ b²/(f·2^k) stappen (b-richting: b/2^k). Elke bit halveert het werk: een rechte lijn in
log-schaal. Contrast: in de bekende roostertheorie is er een klif (de helft van de bits van p geeft alles); onze kromme is de
"eerlijke" lijn zónder die theorie.
Voorspelling voor regime C uit de benchmark (p ≈ 10³, q ≈ 10¹²): W(k) ≈ 5·10¹¹/2^k, dus ≈ 12 bits van b maken het in 30 s oplosbaar.
Experiment. Benchmark30 hergebruiken; voor k = 0..40 het werkelijke aantal stappen en de tijd meten in de regimes A, B, C, D; de lijn
fitten. Geslaagd als de gemeten kromme op de formule ligt en het 30-seconden-breekpunt per regime als getal uitkomt.

## 10. Eén gesloten formule in n alléén  (laag IV)

Formule. f = ½·( Σ_{k=1}^{√n} k·⌊cos²(πn/k²)⌋ − √n − 1 ).
Reden: ⌊cos²(πn/k²)⌋ = 1 precies als k² | n, de som is dan 1 + p + q + pq (ronde 3I), en f volgt. Geen zoeklus, geen ggd, geen
deelbaarheidstest buiten de cosinus: een uitdrukking met alleen som, floor, cosinus en wortel. Variant zonder deling door k:
met het Wilson-criterium ⌊cos²(π((k−1)! + 1)/k)⌋ voor "k is priem".
Doel. De eerdere uitspraak "er bestaat geen formule" aanscherpen tot: er bestaat géén korte efficiënte formule, maar wél een
gesloten formule van lengte O(√n) termen; de grens ligt niet bij "formule versus algoritme" maar bij "aantal termen". Uitwerken wat
een "formule" is (toegestane symbolen, lengte) en bewijzen dat elke formule met o(√n) termen in deze symbolen de puzzel niet kan
oplossen zonder ontbinden te versnellen.
Experiment. De formule op de zeven rijen en 120 controlegetallen exact narekenen (gehele rekenkunde: cos²-floor vervangen door de
equivalente exacte test, en apart de zwevende-komma-versie met foutmarge). Geslaagd als 127/127 en het begrip "formule" scherp staat.

---

## Volgorde en omvang

Snelle winst eerst (10, 1, 3: elk < 1 uur rekenen en schrijven), dan de rekenzware (6 tot 10⁷ met zeef, 4 en 5 met sommaties tot
10⁶–10⁷), dan 2, 7, 9, 8. Alles in Python zonder nieuwe afhankelijkheden (sympy voor F₃[x] in idee 8 is al beschikbaar).
Elke uitkomst gaat in BEVINDINGEN.md als "Ronde 14.<nr>" in maximaal drie zinnen: uitkomst + formule + wat het nieuw maakt.

## Wat nieuw is, in één regel per idee

1 verklaart dertien rondes met één stelling · 2 maakt van de puzzel een functie op álle getallen · 3 een bewijsbaar convergente
Collatz · 4 alle rijen als één analytische functie · 5 een afgeleide verdelingswet plus de maker als meetbare bron · 6 een nieuw
vermoeden, sterker dan Goldbach · 7 de puzzel als continu optimalisatieprobleem met gemeten bassins · 8 de puzzel als ontbrekende
afgeleide op Z, met een ring waarin hij wél makkelijk is · 9 informatie tegen werk als rechte lijn · 10 wél een gesloten formule,
en een scherp begrip van waarom die niet kort kan zijn.
