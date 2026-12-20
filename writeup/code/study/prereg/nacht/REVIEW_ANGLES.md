# Review: gemiste hoeken in het priemprogramma (18 december 2026)

Gelezen: MORNING, EXTRA, BLOK3, NIGHT, de eerste tien experimenten (RESULTS.md in de bovenmap), en de registraties,
theorie en resultaten van w4b, x1, x5, x14 tot en met x30. X29 en X30 liepen nog; ik heb daar alleen gelezen.
Eén eigen lichte controle gedraaid (zie 2.2). Niets bestaands gewijzigd.

## 1. Korte kaart per draad

**(a) Energie kappa en de factor c**

| stap | wat | uitkomst |
|---|---|---|
| W4b | F2[t]: kappa = vierpunts-HL + 3/N + nulpuntterm | blind geslaagd, geen vrije parameter |
| X1 | zelfde model over Z: kappa = 1 + T3 + T4 + c W1/D, c = 3 | 6/6 blind binnen 3 sigma, maar c daalt al zichtbaar |
| X5, X14, X15 | c = 3 tegen dalende c | steeds onbeslist; X15 haalt nulpuntruis weg |
| X16, X18 | c afleiden: 3,31 en 3,37 | beide verworpen, kloppen alleen bij x <= 2^19 |
| X17 | betere T4 (hl17) | geen bias gevonden, fout 3 keer kleiner |
| X19 | zelfde energie voor Möbius | kappa gaat naar 1, eigen wetten faalden |
| X23, X27, X28 | beslissende race | c = 3 verworpen, c = 2,64 tot 2,66 bij x = 1,4e8 tot 4e8 |
| X29 (loopt) | c per h-band | c is niet vlak: ongeveer 3,9 bij kleine h, 2,0 bij h > x/2 |

**(b) Opeenvolgende priemen (HLc)**: X20 tot X26. Het zeefmodel van Granville exact doorgerekend, blind tot 1e19
geslaagd, binnen de ruis. Fouten onderweg: karakterbug mod 7 en 16, de 3/8 bleek bekend, "60 tot 80 keer" was fout.
X30 (loopt) breidt uit naar gaten en vindt dat z = 113 daar faalt (59 sigma) en z = 2003 nodig is.

**(c) F2[t]**: veel exacte wetten, deels bewezen (compositiepariteit, wet R, twist-polygoon, G_q = L_BT). Drie
herontdekkingen (C3, periodeformule, races mod t^3). Open: TB-telling niet-kwadraatvrij, Linnik-staart (25 tot 45
procent), dichtheid van ongelijkheid bij het twist-polygoon, even d met l_{d-1} = 0.

## 2. Gemiste hoeken binnen de draden

### 2.1 "Eén constante c" is waarschijnlijk het verkeerde object

* c_eff daalt over het hele bereik: 4,1 (2^10), 3,5 (2^16), 3,1 (2^22), 2,6 (3e8). Het winnende model M_ab2 is
  c = 1,21 + 27,7/log x. Dat model zegt dus dat c naar ongeveer 1,2 gaat. Niemand heeft die asymptoot besproken.
* "c = 2,66 +- 0,07" is een waarde bij x rond 2,5e8, geen constante. De race van X23 bestrijkt log x van 18,8 tot
  19,8: een hefboom van 5 procent. Wat X23 echt toont is dat training en blinde data op dezelfde dalende lijn liggen.
* Eenvoudige kandidaten liggen binnen 1 sigma van elkaar (8/3 = 2,667; 2 + beta/2 uit X29). Eén getal kan niet kiezen.
* Betere objecten: het profiel c(theta, x) (X29 is hiermee begonnen), of de reeks in machten van 1/log x van
  sum E^2: het c-stuk is de x^2-term, een drift is de volgende term.

### 2.2 De priemmachten zijn nooit gemeten (eigen controle)

* X1 schreef het overschot boven 3 bij kleine x toe aan priemmachten, "6,5/sqrt(x)". Die 6,5 is gefit onder de
  aanname c = 3. X18 gebruikte dit om priemmachten als oorzaak uit te sluiten. Dat is een cirkel.
* Controle (pure Python, x = 2^14 tot 2^20, kappa van X1 op 5 cijfers gereproduceerd): paren (p^2, priem) hebben een
  eigen singuliere reeks (Bateman-Horn voor n en n^2 + h), niet S(h). Hun afwijking in het kwadraat, gedeeld door W1,
  is 0,185 / 0,187 / 0,196 / 0,194 bij 2^14, 2^16, 2^18, 2^20: constant in x en vlak over de vier banden. Dus een
  x^2-term, geen 1/sqrt(x).
* In de statistiek met Lambda (zoals gebruikt) valt deze term weg tegen het Chebyshev-tekort van de priemen zelf:
  sum E^2 min de "alleen priemen"-versie is -0,17 W1 bij 2^14. De keuze voor Lambda was dus goed. Een versie met
  alleen priemen zou c ongeveer 0,19 hoger geven plus een schommelende term (bij 2^16: -0,15).
* Gevolg: er is geen basis voor 6,5/sqrt(x). Het overschot bij kleine x is echt. De daling van c loopt dus over 15
  octaven, niet over anderhalve. Beperking: de volledige controle heeft maar twee punten (2^14 en 2^16).
* In karakteristiek 2 is kwadrateren een bijectie op elk restklassenlichaam: daar bestaat deze term niet.

### 2.3 De aanwijzing van X15 over K(Q0) is niet gevolgd

* K groeit met Q0: 0,18 / 0,37 / 0,71 / 1,21 / 1,77 voor Q0 = 2 tot 2310. Uit de formule van X28 volgt dat K blijft
  groeien, ruwweg als de som van (log q)/q over kwadraatvrije q. De splitsing "lineair" tegen "niet-lineair" hangt
  dus van Q0 af. Het profiel c_nl in X29 is daarom geen natuurkundig object; alleen c_corr is dat.
* Gemist: K_th en V voor Q0 = 30030 en 510510 (formule en code bestaan), en de vraag of c - c_lin(Q0) naar 0 gaat of
  negatief wordt. Dit is het terrein van Montgomery-Hooley en Barban-Davenport-Halberstam. De constante
  gamma + log 2 pi uit X16 is precies de tweede-orde constante van Montgomery-Hooley. Dat verband is niet gelegd.
* Gemist gereedschap: de afgeknotte delersommen Lambda_R van Goldston-Yildirim. Daarmee zijn gemengde correlaties
  bewijsbaar, in plaats van het ruwe periodieke model mod 2310.

### 2.4 Fourier-kant nooit gebruikt

* sum_h R(h)^2 is de vierde macht van de exponentiële som over priemen, geïntegreerd over de cirkel. kappa meet de
  afstand tussen |S(alpha)|^2 en het singuliere model. Met dezelfde FFT kan het overschot per Farey-boog (noemer q)
  worden uitgesplitst. Dat is het spiegelbeeld van de h-banden van X29 en kost bijna niets.
* Dezelfde energie is ook de Goldbach-energie: sum_N r(N)^2 = sum_h R(h)^2. Een Goldbach-versie van kappa geeft een
  tweede, onafhankelijke vergelijking voor hetzelfde getal, met andere randgeometrie.
* T4 is nu Monte Carlo en de grootste ruisbron. Montgomery-Soundararajan en Kuperberg ("sums of singular series with
  smooth weights") geven reeksen voor precies deze sommen. Met gladde gewichten verdwijnen ook de randen.

### 2.5 De drie verklaringen zijn bijna niet te onderscheiden met h-banden

| vorm over B1..B4 | B1 | B2 | B3 | B4 |
|---|---|---|---|---|
| X16 uniform | 1,41 | 1,20 | 0,92 | 0,50 |
| X18 venster | 1,37 | 1,18 | 0,91 | 0,57 |
| X29 lijnen, 2 + 2g | 1,29 | 1,16 | 0,91 | 0,67 |

* Het verschil zit alleen in B4, met sigma 0,2 per x. De lijnenvorm is achteraf gevonden op de ontwikkelset; "alpha
  = 2 precies" kan toeval zijn.
* Er is een tweede coördinaat nodig: de afstand van het kruispaar. Deel n in 8 tot 16 cellen, meet E_h per cel, en
  bekijk de matrix C(I,J) = sum_h E_h(I) E_h(J). Lijnen voorspellen overschot op I = J en op J = I +- h; uniform
  voorspelt overal even veel. Kost 8 tot 16 FFT's in plaats van 1.
* Op paarniveau kan de massa niet op korte afstand terugkomen: dan zou het tweelingaantal procenten afwijken van HL.
  Lijnen moeten dus een echt vierpuntseffect zijn. Dat staat nergens.

### 2.6 De brug F2[t] naar Z is nooit getoetst aan de F2-kant

* In F2[t] is 3/N een uniforme relatieve toeslag (12/q^n = 6 paren keer 2). X16 bracht precies dat over naar Z en
  faalde. X29 vindt over Z een ander mechanisme. Dan was "c = 3 komt uit F2[t]" vanaf het begin een zwakke prior.
* Niet gedaan: de 3/N per graad van de verschuiving uitsplitsen (de F2-versie van de h-banden); de wet voor q = 3,
  4, 5 (ronde 4 liet F3 falen, daarna niet meer bekeken); een bewijs van 3/N (het volgt uit exacte somregels).
* F2[t] heeft geen randen en geen drietermsrijen (h = -h). Over Z zit het effect juist in de randgeometrie. Een
  Z-toets zonder randen (glad venster) ontbreekt.

### 2.7 HLc

* z is een verborgen knop: 23, toen 113, nu 2003. De restklassentoets slaagt bij z = 113 omdat die statistiek er
  ongevoelig voor is. "Zonder parameter" vraagt een voorspelling voor z naar oneindig (extrapolatie in 1/z).
* De kop "19 tot 1004 keer beter" vergelijkt met de eerste-orde formule. De eerlijke maat is PAIRinf, de exacte
  paarversie: 9 tot 31 keer in ronde 1, 18 tot 409 keer in ronde 2. Dat staat in het artikel, maar niet in de koppen.
* Slagen binnen de ruis betekent dat deze statistiek op deze hoogte niets meer kan weerleggen. Niemand zocht waar
  HLc breekt: volledige tellingen onder 1e12, of grote gaten (zie 3).
* Het artikel v2 noemt Brent 1974 niet (alle-ordes HL voor gaten). X30 kent hem wel. Ook Granville-Lumley en
  Banks-Ford-Tao horen erin.
* W6b deed hetzelfde voor F2[t] (0,0707 tegen 0,125). Dat hoort in hetzelfde artikel.

### 2.8 F2[t]-draad

* Bijna alles is q = 2. Dat is het meest bijzondere geval (geen kwadratische karakters). De analogie met Z loopt
  via oneven q.
* Van de F2-resultaten is alleen kappa naar Z gebracht. Linnik (W8b), cijfers (W3a), nulpuntafstoting (W4a) niet.
* Nieuwheid is op samenvattingen beoordeeld (Kim-Koepf, Bluher, Conrad-Conrad-Gross, Lichtblau ongelezen).

## 3. Niet gedekt: gebieden die het programma niet of nauwelijks raakte

| gebied | status | goedkope geregistreerde proef |
|---|---|---|
| Variantie in korte intervallen (Goldston-Montgomery, Montgomery-Soundararajan) | E3 alleen F_q | Var van psi(n+H) - psi(n) bij H = x^0,3 tot x^0,7: constante -(gamma + log 2 pi) en scheefheid (Kuperberg, 3/8) vooraf vastleggen |
| Grote gaten (Cramér tegen Granville) | nee | verdeling van het grootste gat per venster uit het HLc-model tegen Poisson; of tegen de gepubliceerde recordtabel tot 4e18 |
| Priemraces over Z (Rubinstein-Sarnak) | alleen F2 | puntsgewijze voorspelling van pi(x;q,a) - pi(x;q,b) op verse x uit nulpunten (code X28) |
| Nulpunten van zèta voorbij GUE | alleen F2 (W4a) | 100.000 nulpunten staan op schijf: Bogomolny-Keating-correctie en getalvariantie (Berry) tegen GUE, chi2 vooraf |
| Goldbach en cirkelmethode | nee | kappa voor r(N); gemiddelde fout uit nulpunten (Fujii) |
| IJle verzamelingen | E4 kort | Piatetski-Shapiro voor c = 1,5 / 1,9 / 2,5; cijfersom van priemen over Z als overdracht van W3a |
| Bombieri-Vinogradov, Montgomery-Hooley | X28 indirect | V(x,Q) voor Q = x^0,5 tot x: tweede- en derde-orde term vooraf; grootste fout per q tegen (x/q)^(1/2) |
| psi(x) - x en Mertens | X15 als ruis | M(x) en psi(x) op verse x voorspellen uit nulpunten; verdeling in log x |
| Erdős-Kac, priemfactoren | E9 gefaald door eigen fout | Sathe-Selberg met de juiste factor; twee grootste priemfactoren tegen Poisson-Dirichlet |
| Linnik over Z | E10 half | het muntjesmodel van W8b voor de kleinste priem per klasse, q tot 1e6 |
| Siegel-nulpunten, L(1,chi) | E4, E5 | staart van L(1,chi_d) tot \|d\| = 1e9 tegen Granville-Soundararajan |
| Chebotarev | nee | bias tussen splitsingstypen van x^3 - x - 1 tot 1e9, teken en grootte vooraf |
| Elliptische krommen | nee | Sato-Tate-convergentie; a_p-bias naar rang ("murmurations") voor kleine krommen |

## 4. Toplijst (inzicht per uur op 2 kernen, 3,8 GB)

| # | wat | waarom | beslissende toets | kosten |
|---|---|---|---|---|
| 1 | c(x) over het hele bereik 2^16 tot 5e8, zonder de 6,5/sqrt(x) | bepaalt of "c" een constante is | drie vormen registreren (constant, a + b/log x, 2 + beta(x)/2); 6 verse x tussen 2^23 en 2^26 met hl17; asymptoot a met interval. a < 2,3 op 3 sigma: constante c is weg | 1 tot 2 uur |
| 2 | celmatrix C(I,J) (2.5) | enige toets die lijnen van uniform scheidt | bij 2^22 tot 2^24: aandeel van het overschot op I = J en J = I +- h; lijnen: bijna alles; uniform: ongeveer 3/G bij G cellen | 2 tot 3 uur |
| 3 | 3/N in F2[t] per graad van de verschuiving, en q = 3, 4 | zegt of F2 en Z hetzelfde mechanisme hebben | vlak profiel in F2 (voorspeld door de somregel) tegen het Z-profiel 3,9 naar 2,0 | 1 tot 2 uur |
| 4 | variantie en scheefheid in korte intervallen over Z | lineaire toets van dezelfde constanten (b en 3/8), veel minder ruis dan kappa | Var/H - log(x/H) = -(gamma + log 2 pi) binnen 2 procent op 5 verse x | 30 min |
| 5 | K(Q0) tot 510510 en uitsplitsing per Farey-boog | zegt waar het overschot op de cirkel zit | c - c_lin(Q0) als functie van Q0: naar 0, vlak of negatief, vooraf drie uitkomsten benoemd | 1 tot 2 uur |
| 6 | HLc voor z naar oneindig, en grootste gaten | maakt HLc echt parametervrij en zoekt waar het breekt | extrapolatie uit z = 500, 1000, 2000, 4000 vastleggen; gat-correlatie en grootste gat op verse vensters | 2 tot 3 uur |
| 7 | nulpunten: Bogomolny-Keating op de 100.000 nulpunten | Z-versie van W4a, geen nieuwe data | chi2 van paarcorrelatie tegen GUE en tegen BK; BK moet winnen met Delta chi2 > 20 | 30 min |
| 8 | Linnik over Z met het model van W8b | eerste overdracht F2 naar Z buiten kappa; E10 faalde eerder | verdeling van de kleinste priem per klasse voor 200 verse q | 1 uur |
| 9 | Goldbach-kappa | tweede vergelijking voor dezelfde energie | c_G vooraf voorspeld uit elk van de drie mechanismen | 3 uur |
| 10 | puntsgewijze races en M(x) uit nulpunten | deterministische voorspelling, sterk weerlegbaar | 20 verse x, fout binnen de afkapschatting | 1 tot 2 uur |
| 11 | Chebotarev-bias in een kubisch lichaam | nieuw terrein, goedkoop | teken en grootte van de bias vooraf | 1 uur |
| 12 | opschrijven: HLc-artikel (met Brent, eerlijke maat, F2-deel), pariteitswet (Kim-Koepf door een mens laten lezen), notitie K-theorie | rijp materiaal | geen | 2 uur |

## 5. Zwakke plekken in het protocol

* **c is een rest van een rest.** kappa - (1 + T3 + T4) - dev, gedeeld door W1/D. Alle x delen dezelfde motoren
  (energy5, hl17, lin) en dezelfde K. De poorten toetsen of kopieën gelijk zijn, niet of ze juist zijn. T4 is alleen
  tot 2^19 exact gecontroleerd. Er is geen onafhankelijke herbouw boven 2^20.
* **Fouten te klein.** X27: werkelijke spreiding van hl17 is 1,21 tot 1,27 keer de opgegeven fout; gedeelde termen
  zijn als onafhankelijk geteld. "5,1 sigma" is eerlijk 3 tot 4.
* **K achteraf vervangen.** K_th (X28) kwam na de data en maakte de verwerping sterker. Goed gemeld, maar het telt
  niet als blinde toets. De I = 2 vorm had het oordeel omgedraaid: de uitkomst hing aan een theoriekeuze.
* **Blinde sets wijzen niet één kant op.** X14 en X15 leunden naar 3, X23 ertegen. Alleen de optelsom telt.
* **X29: vier registraties in 21 minuten.** Regels 3 en 4 komen uit data die al gezien was (ontwikkelset plus één
  verse x). De toetsset is 6 x met beta +- 0,15: weinig kracht. Eerlijk gemeld, maar de koppen moeten dat volgen.
* **Toleranties uit het bekende bereik** (X20) en z gekozen op geziene vensters (X20, X30).
* **Referees zijn hetzelfde soort agent.** Ze vinden rekenfouten en formuleringen, geen gedeelde blinde vlek. De
  karakterbug zat in drie agents voordat X24 hem vond. Voor de bewijzen is één menselijke lezer meer waard.
* **Literatuur op samenvattingen.** Drie herontdekkingen en één al bewezen "nieuwe" constante in drie nachten.
* **Verklaringen achteraf** worden soms als uitkomst gemeld (X11 controle C, de 6,5/sqrt(x), "alpha = 2").
