# Ronde 31 — Rastergalerij II: vijftig nieuwe vormen, Riemann en verder

Status: UITGEVOERD (8 dec 2026) — 50 vormen + verdieping V01–V10, pagina https://claude.ai/artifact/LbECi46oH3rCkkcQec93uE v2

Opdracht gebruiker: "denk nog 50 varianten, Riemann++-ideeën, werk ze 1 voor 1 uit, maak minimaal 2 screenshots: uitgezoomd en ingezoomd."

Invoer steeds dezelfde: de eerste 3000 getallen van de lijst (oneven p·q, p<q, op volgorde, m ≤ 15 689) en de 1830 oneven priemen tot 15 689 (code/r31_common.py: S, PR). Elke vorm: code/r31_XX_naam.py → results/beelden/31XX_naam_uit.png en 31XX_naam_in.png (het rode kader in "uit" is het venster van "in"), één meting, bekende theorie bij naam, eerlijk als er niets te zien is. Per vorm < 60 s rekentijd.

## Agent A — Riemann en de expliciete formule (01–10)
01 zeta-nulpunten als stippen: (γ_k, k) met Riemann-Siegel Z(t) in zuivere Python, naast de priemtelling π(x) – li(x) op dezelfde schaal.
02 golven van de expliciete formule: ψ(x) − x opgebouwd uit de eerste K nulpunten, met Λ(n) voor priemen én de semipriemen (die hebben Λ = 0: laat zien waar ze vallen).
03 Chebyshev-trap ψ(x) en de semipriemtrap S(x) naast elkaar, verschil met de hoofdterm x en x ln ln x / ln x.
04 Riemann-Siegel Z(t) als gekleurde strook, nulpunten zwart, priemen als tikjes op t = p·2π/ln(p)?? nee: tikjes op t waar e^{t}≈p (ln-schaal) — toon of dichtheid van nulpunten (ln t / 2π) en priemen (1/ln x) elkaar spiegelen.
05 Möbius-raster: n op (n mod 30, n div 30), kleur μ(n) ∈ {−1,0,1}; priemen μ=−1, semipriemen μ=+1 → de lijst is precies "μ=+1 met Ω=2".
06 Liouville-wandeling L(n)=Σλ(k) als pad; Mertens M(x) ernaast; markeer waar de 3000 getallen vallen.
07 Dirichlet-karakter mod 4 en mod 3 race: π(x;4,1)−π(x;4,3) (Chebyshev-bias) en hetzelfde voor de semipriemen (bias omgekeerd? product van twee niet-residuen is residu).
08 priemen op de eenheidscirkel: e^{2πi p α} voor α = ln 2, √2, 1/ln 2; Weyl-equidistributie; semipriemen ernaast (wolkbeeld, uit/in).
09 Hardy-Littlewood-vergelijking: 2D-raster (h, x) van het aantal priemparen (p, p+h) tot x, gedeeld door de voorspelling; hetzelfde voor paren van lijstgetallen.
10 von Mangoldt-balkenraster: rij per n ≤ 400, kolom per k: Λ(n) in grijs, p en pq apart; zie de "ladder" van priemmachten.

## Agent B — meetkunde van het veld (11–20)
11 Gaussische priemen a+bi (norm ≤ m_N) met daarin de lijstgetallen die som van twee kwadraten zijn (p≡q≡1 mod 4 of … ), uit/in.
12 Eisenstein-priemen (zeshoekig rooster, norm a²−ab+b²), zelfde idee.
13 Minkowski-ruit: punten (a,b) gedraaid 45° → (p,q)/√2, met daar bovenop de hyperbolen a²−b²=m als lichtkegels (Lorentz-boost langs één hyperbool).
14 kwadratische-reciprociteit-dambord: raster (p,q) kleur (p/q)·(q/p) = ±1, met de lijstgetallen als stippen.
15 Legendre-raster (a mod ℓ, b mod ℓ) voor ℓ = 7, 11, 13: welke restklassen (a,b) draagt het veld (a²−b² ≠ 0, maar ook de andere kwadratische beperkingen?).
16 Pell-/hyperboolschillen: punten (a,b) ingekleurd naar m mod 8 (laat zien welke hyperbooltakken a²−b²≡m mod 8 vullen).
17 3D-draai: projectie van (a, b, ln m) onder drie hoeken (orthografisch), uit en in op één hoek.
18 Lissajous/fase: x = sin(2π a/ℓ₁), y = sin(2π b/ℓ₂) voor (ℓ₁,ℓ₂) = (6,6), (30,30): het dambord wordt een eindige puntenwolk.
19 kegelsneden door drie puzzelrijen: alle (a,b) met kleur = teken van de kegelsnede-discriminant t.o.v. de rij 15/65/91 (rond de maker-kegelsnede).
20 Voronoi/dichtstbijzijnde-buur-kaart in (a,b): elk roosterpunt gekleurd naar de dichtstbijzijnde stip (Manhattan), uit/in.

## Agent C — getaltheoretische codes en kettingbreuken (21–30)
21 Stern-Brocot/Calkin-Wilf-boom: q/p als knoop (diepte, positie), kleur p; priemen als p/1.
22 kettingbreuk van q/p: raster (m, lengte) en (m, grootste wijzergetal); tweelingen hebben korte breuken.
23 Farey-raster: breuken p/q op de Farey-rij van orde 541 (x = p/q, y = q) met Ford-cirkels.
24 Zeckendorf-bitraster (Fibonacci-stelsel) voor priemen en producten naast binair.
25 Gray-code-raster: n ↦ n XOR (n>>1), op (hoog, laag) 8+8 bit.
26 Hilbert-kromme: n op de positie van de Hilbert-curve van orde 7 (128×128 = 16 384 ≥ m_N) — ruimtevullend i.p.v. Ulam.
27 Z-order (Morton): n in interleaving van zijn bits.
28 Pascal mod p: driehoek rij n, kolom k, kleur C(n,k) mod 3 (Sierpinski) met de lijstgetallen als rijen gemarkeerd.
29 Collatz-raster: (n, stoptijd) priemen vs semipriemen, en semipriemen vs som van stoptijden van p en q.
30 cijfersom en Hamming-gewicht: (popcount(m), cijfersom(m)) en (popcount p + popcount q, popcount m).

## Agent D — deler- en multiplicatieve rasters (31–40)
31 σ(n)/n tegen n voor priemen (1+1/p) en lijst ((1+1/p)(1+1/q)): twee krommen, in-zoom op de staart.
32 φ(n)/n: priemen 1−1/p, lijst (1−1/p)(1−1/q); en de kaart (φ(m), σ(m)) met m = pq: uit het paar volgt p+q = m+1−φ(m).
33 Euler-φ-raster: (a,b) ingekleurd op φ(m)/m-band; zie dat φ(m) = (a−1)²−b² — dus de lijst ligt op de hyperbool φ.
34 Carmichael λ(m) = lcm(p−1,q−1) tegen m; ggd(p−1,q−1) als kleur (= 2·ggd met b).
35 orde van 2 mod m (ord_m 2) als raster (m, ord/λ): priemen vs producten; Mersenne-structuur.
36 kwadratische rest-dichtheid: raster (p,q) met aantal kwadraatresten mod pq / (pq) = (p−1)(q−1)/(4pq) exact, controle.
37 Fermat-pseudopriem-raster: (m, aantal bases a<m met a^{m−1}≡1) voor m uit de lijst (= ggd(p−1,q−1)²-formule), priemen alle m−1.
38 deelsom-raster: (m, σ(m)−m−1 = p+q) → dus de puzzelformule f = (σ(m)−m−1)/2 als rechte in (σ, m): uit/in.
39 multiplicatieve orde van 10 (periodelengte 1/m) tegen m voor priemen en lijst.
40 ω/Ω-laagjes: alle n ≤ m_N op (n mod 210, n div 210) kleur Ω(n) ∈ {1,2,3,4+}: de lijst is laag Ω=2 minus kwadraten.

## Agent E — spectraal en statistisch (41–50)
41 Fourier-spectrum (DFT) van de indicator van de lijst tot m_N, |F(k)| als strook; pieken bij k/ℓ; naast spectrum priemen.
42 paarcorrelatie van genormaliseerde priemgaten tegen GUE (Montgomery/Odlyzko) en van lijstgaten tegen Poisson en tegen de ½-variantie.
43 "nulpunt-raster": priemen op (p mod γ_1, p mod γ_2) met γ = 14,1347…, 21,0220… (continue mod): toont of nulpuntfases iets doen (verwacht: niets, eerlijk melden).
44 Weyl-sommen: cumulatieve som S(α) = Σ e^{2πi p α} als pad in het complexe vlak voor α = 1/3, 1/5, √2; zelfde voor lijst.
45 Kloosterman-achtig: raster (p mod 31, q mod 31) met e^{2πi(p+q)/31}-fase als kleur: louter hoek.
46 Gauss-cirkelprobleem op het veld: aantal stippen in schijf straal R rond (a₀,b₀) tegen πR²·dichtheid, uit/in.
47 racetrack: π(x) − li(x) en S(x) − hoofdterm als twee rennende lijnen (Skewes-stijl), uit (tot m_N) en in (tot 1000).
48 random-walk van restklassen: stappen ±1 naar m mod 4 ∈ {1,3} voor de lijst en voor priemen (Pólya-achtige wandeling).
49 Kolmogorov-Smirnov-raster: empirische verdeling van θ = ½ln(q/p) per decade van m als heatmap.
50 Shannon-raster: lokale entropie van 3×3-blokken in het (a,b)-veld (bezet/leeg), uit/in — waar zit informatie, waar alleen restklassen.

## Afspraken
- Namen: `31{nr:02d}_{korte_naam}`; vensters zó dat "in" iets laat zien dat "uit" verbergt.
- Samenvatting per vorm (≤ 4 regels) in scratchpad r31_{A..E}.md met: titel, bekende theorie, meting, bevinding, beide bestandsnamen, alt-teksten.
- Na afloop: pagina semipriemgalerij2_artifact.html (nieuw artifact), BEVINDINGEN.md "## Ronde 31", geheugen.

## Verdieping (gebruiker: "pick the best potential and iterate with 10 variants")
Gekozen: vorm 46 (Gauss-cirkel) met haar verwanten 20 (Voronoi) en 50 (Shannon): "het vlak is Poisson (0,88), de volgorde langs m is sub-Poisson (½)". Vraag: waar precies zit de regelmaat van de lijst — in welke richting, op welke schaal, in welke coördinaten — en reproduceert het wiel-Cramér-nulmodel dat?
Tien varianten, naam 31V{01..10}_*, elk weer uit/in:
V01 telvariantie in schijven (a,b) netjes: niet-overlappend, meerdere verschuivingen, lokale dichtheid uit HL-model, σ²/⟨N⟩ tegen R (log-log), exponent.
V02 dezelfde meting in (p,q)-coördinaten (45° gedraaid): factoriseert de variantie in priem×priem?
V03 dezelfde meting in (b²,a²) en (ln p, ln q) (de rechte-lijn-assen): verandert de regelmaat met de kromming van de assen?
V04 richtingsroos: var/gem van tellingen in smalle stroken in 12 richtingen (kolommen a, rijen b, diagonalen a−b (p-lijnen), antidiagonalen a+b (q-lijnen), hyperbooltakken m) — welke richting draagt de ½?
V05 2D-paarcorrelatie g(r) radiaal en kaart g(Δa,Δb), met HL-voorspelling voor de piek-verschuivingen (gaten 2,4,6 → (±1,±1), (±3,±3)…).
V06 naaste-buur-afstand (Hertz-verdeling voor Poisson) en Voronoi-celoppervlak (Poisson-Voronoi, gamma k≈3,6) tegen het veld.
V07 structuurfactor S(k) in 2D via eigen FFT op een 256×256-bezettingsrooster binnen de hoorn (gemaskeerd): S(k→0) → hyperuniform of niet; pieken op restklassen.
V08 wiel-Cramér-nulmodel (priemen = willekeurige getallen coprime met 210 met dichtheid 1/ln x; veld = alle paren) ondergaat V01, V04, V06: reproduceert het 0,88 en de ½?
V09 kaart van lokale var/gem: schuif een venster over de hoorn; van de p=3-rand tot diep in het veld; kleurenkaart uit/in.
V10 ordening bepaalt regelmaat: var/gem van gaten voor zes ordeningen van dezelfde 3000 punten (op m, op a, op b, op p dan q, langs Hilbert-kromme in (a,b), willekeurig) — bewijs dat de ½ een eigenschap van de m-ordening is.
