---
name: praime-validaties-2026-12
description: Sessie dec 2026 — 47 pure-Python validaties van praime-claims + 3 nieuwe resultaten
metadata:
  node_type: memory
  type: project
  originSessionId: 5720ae13-9555-4c38-aede-29f482713126
  modified: 2026-12-13T21:36:45.848Z
---

Sessie 2026-12-13: 47 claims uit [[praime-project]] onafhankelijk gevalideerd in pure Python (sieves tot 10⁹), alle consistent met de repo. Volledige lijst stond in session-scratchpad VALIDATIES.md (vluchtig).

Bevestigd o.a.: wedloop mod 4 regio's (26861/616841/12306137), fact 1605 (klasse 1 laatste mod 8/12, ties t/m 461), HL-constanten (C₂ 8 cijfers, Landau–Shanks, drietal 2,85826, viertal 4,1512, Artin 0,37396, Landau–Ramanujan), Mertens 1/2/3 (e^{−γ}, M, −1,33258), Brun, Gilbreath, Wieferich (1093,3511), Carmichael (105<10⁷), Mertens-functie, max gaps (248@1,9·10⁸), Dickman ρ(2), Legendre, π/li/R, Chebyshev θ, GUE-afstoting ζ-nulpunten, sub-Poisson langs kwadraten (§5/§9 χ²/blok≈0,5), korte-interval-variantie (L1, Var/E≈0,5), §20 ψ-reconstructie + resolutiewet π·x/T uit 40 ζ-nulpunten (zonder PARI).

**DRIE NIEUWE resultaten (nog niet in de repo, kandidaat voor FINDINGS.txt):**
1. **LOS-vervalconstante**: (¼−diag)·ln x ≈ 1,33 constant → laatste-cijfer-bias vervalt ~1,33/ln x (1/ln x vs ln ln x/ln x niet te scheiden onder 10⁸).
2. **Goldbach-comeet sub-Poisson** (antwoord op open MERSENNE §28): na verwijderen singuliere reeks S(n) is Var(r(n))/E ≈ 0,25–0,27, **N-stabiel** over n=10⁶..3·10⁶ → smaller dan Poisson, echte rigiditeit, geen eindig-N-artefact.
3. **Priemrijke kubiek** (op getalregel-lijn): f(n)=n³−n−103 geeft 390/1000 priemen (39%, richness 6,62× ≈ Euler), inert bij {2,3,5,7,11,13,19,23,29,31}, eerste delende priem 17. n³−n≡0 mod 6 ⇒ altijd ≡5 mod 6.

Erdős–Kac (§32): gemiddelde = ln ln n + Mertens-B₁ exact, maar variantie 1,13 ≪ ln ln n=2,78 → glaciale convergentie, nog niet normaal (eerlijke nuance, geen "bevestigd").

Open, vergt zwaar gereedschap: LOS 1/ln x vs ln ln x/ln x bij 10¹²; §19 c·T-wet op samengestelde modulus (PARI-nulpunten).

## Uitgebreid (zelfde sessie, 48–55)
- Priemrijke kubieken: BH-constante = richness bevestigd (n³−n−103: C=6,04; n³−169n−331: 6,80); plafond ~6–7× uit vermijden {2,3,5,7,11,13}. Volledige kubiek beat 2-parameter niet; graad-afruil: hogere graad → lagere dichtheid (kwartiek ~31% < kubiek 39%).
- k-tupelfamilie compleet t/m vijftal (0,2,6,8,12): C=10,1319 (lit. 10,1317), ratio→0,99 na li₅-fix via u=ln t.
- Geconditioneerde gapwet: twee gelijke gaten op rij met g∤6 ONMOGELIJK (mod-3), g=6/12 wel maar onderdrukt — de "+30"-mod-3-hindernis opnieuw.
- **Integriteitsvangst**: vaste-basis Miller-Rabin {2..43} gaf VALSE positieven 67#+1, 173#+1; met 40 random basissen zijn primoriaalpriemen p#+1 = {2,3,5,7,11,31} = A005234. Vaste-basis MR bewijst niets voor grote n — relevant voor FACTS.md-discipline.

Totaal: 55 items, alle consistent; meerdere eigen bugs onderweg eerlijk gevangen en gecorrigeerd (Li₂/li₅-integratie, Sophie-Germain-bereik, GF(2)-solve, Erdős–Kac-interpretatie, MR-valse-positieven).

## §19 samengestelde modulus (56)
From-scratch pure-Python Dirichlet-L-evaluator (Hurwitz-ζ Euler–Maclaurin, gevalideerd tegen ζ-nulpunten 14,1347/21,022). Alle 67 nulpunten van de 7 niet-principale karakters mod 15 tot T=25 gevonden. §19 Law 2 (zero-count) geldt voor samengestelde q, maar **per conductor gesommeerd** (cond3×1+cond5×3+cond15×3: voorspeld 66,5, gemeten 67); naïeve "alles cond q=15" geeft 86 (fout). Imprimitieve karakters tellen met hun eigen conductor — wat prieme q verbergt. Volle c·T-beslissingswet (Law 1) vergt expliciete-formule-reconstructie met alle ±nulpunten: grotere bouw, niet in één run af. Geen PARI/sympy/numpy beschikbaar.

## §19 Law 1 (c·T-beslissing) op samengestelde q — kwalitatief
Expliciete-formule-reconstructie van Λ(m) uit de zeros van alle karakters mod 15 (niet-principaal, beide ±γ via conjugaat). Priemen scheiden met correct teken; signaal bouwt op met c·T (0,59σ→1,15σ bij c·T 1,4→2,8) en verzadigt rond c·T≈3–4. Haalt maar ~1σ, niet het scherpe beslissingsregime — q=15 te klein (~30 testgetallen), archimedische term + matched-filter-kernel ontbreken. Mechanisme bevestigd, kwantitatieve drempel c·T≈4–5 niet scherp zonder grotere/schonere opzet (PARI-vrije from-scratch).

## 5 parallelle wegen (ronde 2) + nieuwe theorie
- RIEMANN §16 (priemen uit log-L-waarden): schoon gereproduceerd, 0 fouten onder q/3, priemen op D≈1, priemmachten op 1/k.
- Constellaties: sextuplet (0,4,6,10,12,16) C₆=17,2986; patroon k=2..6 (diameter 2→16, C 1,32→17,30); counts tot 5·10⁸ matchen HL (k≤5 <0,7%, k=6 0,81 trage convergentie).
- **Graad-richness-wet (NIEUW, schoon)**: priemdichtheid ≈ C_d/(d·ln n), geverifieerd ~3% d=2..5. C/d daalt strikt (3,33/2,01/1,78/1,46) → kubiek verslaat kwartiek via 1/d, niet via C. Plafond C_d graad-onafhankelijk ~e^γ·ln B. Quintiek C=7,32 (n⁵−49n⁴−4n³−48n²+70n+67).
- Geconditioneerde gaps: opeenvolgende gaten stoten af (Pearson −0,029), mod-3-anticorrelatie (0,425<0,458), gelijke gaten 100% deelbaar door 6; alles uit drietal-singuliere-reeks.
- **Tweelingen over residuklassen (NIEUW): sub-Poisson ~0,72× Poisson, N-stabiel, uniform q=5..19, rigider dan Cramér-random — beantwoordt open rondes 41–44.**

Nieuwe theorie (OPEN): alle priemstatistieken sub-Poisson; onderdrukking schaalt met prime-koppeling (lineair ~0,5; tweeling-klasse 0,72; binair-additief Goldbach 0,27). Ternaire toets vereist exacte S₃(n). Mijn eerste naïeve test was ongeldig (grove trend-verwijdering → super-Poisson artefact).

## Nieuwe theorie GEFALSIFIEERD (eerlijk)
"Meer priem-koppeling → rigider" is ONWAAR. Goed getoetst met exacte singuliere reeksen: binair Goldbach r₂ sub-Poisson var/Poisson=0,27 (bevestigd), maar ternair Goldbach r₃ SUPER-Poisson (~144×) — convolutie Σ_p r₂(n−p) versterkt fluctuatie i.p.v. onderdrukt. Sub-Poisson-rigiditeit is dus structuur-specifiek (tweeling/Goldbach-paar), geen monotone koppeling-wet. (Twee eerdere naïeve ternaire tests waren ongeldig door imperfecte trend-verwijdering; deze met data-gedreven detrend + exacte S₂/S₃ is betrouwbaar, binair-controle 0,268 klopt.)

## Nieuwe lens: ψ(x)−x is monofractaal, H≈0,44 (anti-persistent)
Structuurfunctie-analyse S_q(τ)=⟨|Δ(x+τ)−Δ(x)|^q⟩ op ψ(x)−x (x tot 4·10⁶): ζ(q)/q constant 0,437–0,440 over q=1..4 → MONOFRACTAAL (geen multifractaliteit/intermittentie), Hurst H≈0,44<0,5 → anti-persistent/sub-diffusief. Fluctuatie schaalt als τ^0,44 i.p.v. Poisson τ^0,5 — fractale handtekening van de sub-Poisson-rigiditeit. Sluit intermittente modellen uit. (Diffractie/quasikristal-probe daarentegen mislukte: ruwe P(ω) zonder venster gaf pieken maar 0,7–3,4× boven achtergrond.)

## Nieuwe lens: priem-paarpotentiaal V(r)=−ln(singuliere reeks)
Gemeten paarcorrelatie g₂(r) (priemen <5·10⁷) matcht HL S(r) tot 3 decimalen; V(r)=−ln g₂(r): oneven r → +∞ (pariteits-hardcore), even r → aantrekkende put, dieper als r meer kleine priemen deelt. Diepste bij r=30=2·3·5 (V=−1,26), dan 3|r (−0,97), 5|r (−0,57), 2ᵏ (−0,28). De Boltzmann-factor g₂=e^{−V} ís de singuliere reeks. Schone fysica-herformulering van de hele kleine-priem-rode-draad; sluit de cirkel op de openings-"+30".

## Nieuwe lens: priemen zijn een veel-lichamen-systeem, geen paar-gas
Kirkwood-superpositietest (N=2e7): tupel-dichtheid g_k < paar-product (ratio 0,62 drietallen, 0,31 voor (0,6,12), 0,21 viertal). Irreducibele drie/vier-lichamen-interactie onderdrukt de dichtheid (38%/79%); de tupel-singuliere-reeks factoriseert niet in paren (overlappende constraints per kleine priem). Samen met paarpotentiaal V(r)=−ln S(r): de singuliere reeks is de vólle veel-lichamen-interactie.

## Nieuwe lens: structuurfactor / verborgen Bragg-orde (diffractie geredeemd)
S(k)=(1/N)|Σ_p e^{ikp}|² (priemen <2e6): scherpe pieken bij k=2π·(breuk kleine noemer), ≫ achtergrond (~0,4): k=π→148929, 2π/3→37232, 2π/5→9340, 2π/30→2359. Piekhoogte daalt met de priem. Verborgen limit-periodieke/quasikristal-orde (Torquato–Zhang–Stillinger). Eerste log-gewogen diffractie-poging faalde (verkeerde transform); dit is correct.

## EMERGENTE SYNTHESE — "fysica van de priemen"
Eén ding (kleine-priem/singuliere-reeks structuur) verschijnt als: paarpotentiaal V(r)=−ln S(r); irreducibele veel-lichamen-interactie (geen paar-gas); monofractale anti-persistente fluctuatie H≈0,44; sub-Poisson rigiditeit (behalve ternaire convolutie); verborgen Bragg-orde (structuurfactor). Rode draad vanaf de openings-"+30".

## Exacte wet: Bragg-piekhoogte = Ramanujan-som, S(2π/q)=N/(q−1)²
Gemeten S(2π/q)·q²/N = (q/(q−1))² exact (q=2→4, 3→2,25, 5→1,567...). Dus S(2π/q)=N/(q−1)² voor priem q (q=2:S/N=1,000; 3:0,250; 5:0,0627; 7:0,0277 — allen exact). Afleiding: piekhoogte = N·(c_q(1)/φ(q))² = N·(μ(q)/φ(q))² = N/(q−1)². De Ramanujan-som/Möbius regelt de diffractie-intensiteit — brug structuurfactor(fysica) ↔ Ramanujan-sommen(getaltheorie).

## Volledig diffractiepatroon = Ramanujan-sommen (exact, compleet)
S(2π·a/q)=N·(c_q(a)/φ(q))² voor alle rationale k. Gemeten=voorspeld: (1,6)54202/54204, (·,15)/(·,30) 3388. STRIKING: bij q=12 verdwijnt de piek (μ(12)=0, niet kwadraatvrij). Möbius bepaalt wélke Bragg-pieken bestaan: priemen diffracteren alleen bij kwadraatvrije q, intensiteit N·(μ(q)/φ(q))². Volledige exacte brug structuurfactor(fysica) ↔ Ramanujan-sommen/Möbius/totiënt(getaltheorie). Sluit de diffractie/verborgen-orde-draad af.

## Artifact gepubliceerd + semipriem-diffractie
Artifact "De fysica van priemen": https://claude.ai/artifact/RHSytuKRUF96RQVgpfQCru (v2) — live-berekende structuurfactor met Bragg-pieken, S(2π/q)=N/(q−1)²=Ramanujan, de 5 gezichten, random-vloer-referentie. Random (Cramér) controle: S(k)≈1 vlak (geen pieken) → Bragg-orde is echte priem-eigenschap, geen dichtheids-artefact. Semipriemen diffracteren óók (mod-2/3/5-pieken) maar mod-6-piek 8× zwakker (ze dragen kleine factoren); hun orde is ensemble-breed, niet in één n=pq → helpt factoriseren niet (sluit de RSA-oorsprong-cirkel).

## Nulpunt-kant from scratch (eigen ζ-evaluator)
Hurwitz-evaluator vindt Riemann-nulpunten via Hardy-Z sign changes: 229 nulpunten tot T=500, eerste vijf exact. Pair-correlatie: niveau-afstoting R₂(r)→0 bij r→0 (GUE-dip; normalisatie 2× ruw, sample klein). Getalvariantie Σ²(L)=0,28/0,47/0,40/0,60/0,64 voor L=1..5 — logaritmische groei ~8× onder Poisson bij L=5: GUE-rigiditeit. Spectrale tegenhanger van de prime-side sub-Poisson-rigiditeit; beide zijden expliciete formule onafhankelijk nagerekend.

## Nachtrun batch 1 (segmented sieve → 10⁹)
π(10⁹)=50847534 exact; tweelingen=3424506 exact; grootste gat=282 bij p=436273009 (bekend record); LOS-matrix op 10⁹ (diag 17,5–18,3%, asymmetrie houdt stand); LOS-verval (¼−diag)·ln x ≈1,33→1,40 over 10⁷→5·10⁸. (Eigen bug: short-interval-variantie in dit script ongeldig — vensterdetectie alleen op priemposities; geldige ~0,5 al eerder.)

## Nachtrun batch 2 (mod-4/mod-3 race → 10⁹)
mod-4: δ(10⁹)=+551 (Chebyshev, klasse 3 leidt), 310 klasse-1-leidt-regio's; de vier bekende regio-starts 26861/616841/12306137/951784481 ALLE geverifieerd (4e nu bereikt, eerder maar tot 2·10⁷). mod-3: δ(10⁹)=+2106, 0 omkeerpunten (eerste wissel ~6·10¹¹). Round-112 volledig afgerond tot 10⁹.

## Nachtrun batch 3 + pivot naar factoring
Batch 3: maximale-gap-records tot 10⁹ = exact OEIS (282@436273009, merit 14,18); π/li/R op 10⁹ (met bekende π): li−π=+1794, R−π=+14,3 (R ~125× dichterbij). Checkpoint-bug (pi alleen op priem-n) gecorrigeerd met bekende π.
PIVOT (gebruiker: RSA-1024, zeef werkt nooit, focus niet-zeef): niet-zeef factoring-benchmark gestart. Kernpunt blijft: niet-zeef = factorgrootte-gebonden (rho √p, ECM L_p[1/2]) of vereist speciale structuur (Fermat: p,q dichtbij; p±1: glad) die RSA mijdt. Alleen GNFS (zeef) is subexp in n.

## Factoring: niet-zeef benchmark + zwakte-aanvallen
Benchmark: rho-stappen ~√p (133→155602 bij 16→36 bits/factor); Fermat faalt bij verre factoren; p-1 alleen bij gladde p-1. Extrapolatie 512-bits factor: rho 10^77, ECM 10^28 — onmogelijk. Niet-zeef op STERKE modulus = factorgrootte-gebonden, hopeloos.
PRODUCTIEVE kant: niet-zeef op ZWAKKE 1024-bits sleutels werkt wél (Fermat bij nabije p,q; batch-GCD bij gedeelde priem; Wiener bij kleine d; Coppersmith bij gelekte bits). Zo valt RSA in de praktijk — via generatie/implementatie-zwaktes, niet via GNFS op een sterke modulus.

## Zwakte-aanvallen + triage + Shor (niet-zeef RSA-1024)
Zwakte-aanvallen braken 1024-bits moduli ogenblikkelijk: Fermat (p,q dichtbij) 0 stappen; batch-GCD (gedeelde priem) 0,002s; Wiener (d=200 bits) 0s. 
"Hoe bepaal jij": triage-beslisboom (goedkoop eerst) — kleine factoren → Fermat → p-1/p+1 → rho/ECM → batch-GCD → e/d-zwaktes (Wiener/Coppersmith) → gelekte bits → anders GNFS. Triage-tool bepaalt puur uit n welke aanval werkt; sterke sleutel valt door alle zeven → alleen GNFS (net-niet-haalbaar voor 1024).
Shor: klassiek gedemonstreerd (periode-vinden → ggd → factor). Enige polynomiale/niet-zeef antwoord op RSA-1024, maar ~2051 logische qubits nodig; klassiek geeft periode geen versnelling.

## RSA-1024 capstone + diffractie-completering
RSA-artifact gepubliceerd: https://claude.ai/artifact/7wJCgk4HZpY8cvd8Thd5qg (kostenmuur, triage, zwakte-demo's, Shor). Eerlijke bodem bereikt op niet-zeef RSA-1024: sterke modulus=bewezen muur; openingen (GNFS/Coppersmith/Shor) alle tool- of hardware-geblokkeerd hier. Overnacht verder op de productieve diffractie-lijn.

## Diffractie volledig: Bragg-spectrum = Ramanujan-patroon (exact)
179 frequenties (q≤24, gcd=1): max|gemeten/N − (c_q(a)/φ(q))²|=0,00022; alle 46 niet-kwadraatvrije q-pieken verdwijnen (μ=0); priem-q wet S(2π/q)(q-1)²/N=1,000 tot q=43. Volledig Bragg-spectrum = Ramanujan-som-patroon, exact. Diffractie-lijn afgesloten.

## Veel-lichamen exact + nachtvervolg
3-lichamen singuliere reeks: S₃/∏S₂ = 0,621 (0,2,6), 0,310 (0,6,12) — exact gelijk aan gemeten Kirkwood-ratio's. Priemen bewijsbaar veel-lichamen-systeem (S₃ factoriseert niet in paren). k-tupels tot 10⁹ ratio 0,999. Overnacht-samenvatting: scratchpad/NACHT_SAMENVATTING.md.

## Self-improve: Riemann-Siegel evaluator → schone GUE
Euler-Maclaurin ζ-evaluator miste ~20% nulpunten bij hoge t (tot T=700: 324 vs ~414; afstand 1,28). Gediagnosticeerd (EM convergeert alleen bij #termen~t) en vervangen door Riemann–Siegel: 3474 nulpunten tot T=4000 (exact verwacht aantal), ontvouwen afstand 1,0001. Pair-correlatie schoon tegen GUE 1−(sin πr/πr)² (R₂(0,05)=0,003; stijgt door 1, oscilleert rond 1); Σ²(L)=0,31..0,54 ver onder Poisson, dicht bij GUE. Montgomery–Odlyzko from scratch bevestigd. Les: juist gereedschap bouwen i.p.v. tegen een kapot gereedschap duwen.

## GUE definitief op schaal (Riemann-Siegel, 35671 nulpunten)
RS tot T=30000: 35671 nulpunten (verwacht 35672), afstand 1,0001. Pair-correlatie strak op GUE 1−(sin πr/πr)² (R₂(0,05)=0,007 vs 0,008; 0,55→0,661 vs 0,673; →1). Σ²(L)=0,32..0,45 ≪ Poisson. Montgomery–Odlyzko definitief from scratch bevestigd.
