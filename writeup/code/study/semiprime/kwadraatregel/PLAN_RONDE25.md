# Plan ronde 25 — 10 ideeën, voortbouwend op ronde 24 (nacht 6–7 dec 2026)

Status: UITGEVOERD (alle 10 ideeën, zie BEVINDINGEN.md Ronde 25)

Zelfde werkwijze en testsets als PLAN_RONDE19.md. Bouwt voort op: twee optima voor front 1 (24.1); pijplijn v2 1,27× en DLP geremd door
priem-cofactoren (24.6, 24.3); HL-k-tupel als nulmodel, gat 6 = tweelingpriemen in laag 3, var/gem uit g(h), klasse-0-wet (24.7–24.10).
Code code/r25_XX_*.py/.c, uitvoer results/r25_XX.txt, samenvatting ≤ 3 zinnen in scratchpad r25_pXX.md. Geen numpy. Bekende theorie benoemen;
mislukte claims eerlijk.

## Front 1 — rechte lijn (één scalair om af te sluiten)
1. **Minimale beschrijvingslengte.** Codeer de eerste N stippen (N = 100, 1000, 10 000) als (positie langs de rechte, afstand tot de rechte) in
   (b, a), (b², a²), (ln p, ln q) en het Pythagoras-paar, met gehele kwantisatie op de roosterresolutie; totale bits tegen de ruwe codering van (a, b)
   en tegen log₂ C(aantal roosterpunten, N); welke as geeft de kortste beschrijving en hoeveel bits per stip wint de rechte? Is MDL het verzoenende criterium?

## Front 2 — goedkoopste f
2. **DLP met snelle cofactortest.** In code/r23_03_resieve.c: cofactor < LP² < 2⁴⁸ eerst door een 64-bit Montgomery-Miller–Rabin (één basis) en direct
   verwerpen als priem; µs per kandidaat, rel/s modus C tegen B op 60 cijfers; wordt DLP nu netto positief? Nieuwe RSA-100-schatting.
3. **Kleine-priem-variatie en tijdprofiel.** In siqs_v2.py / siqs_sieve.c: priemen < 256 niet zeven en drempel verlagen (bekend: Pomerance/Silverman);
   profiel per polynoom (zeef, scan, partiëlen, wortels) voor 60 en 66 cijfers; winst in rel/s; waar zit de resterende 1,1× van de zeef?
4. **Beslisregel voor een onbekende N van 30–38 cijfers.** Met de gemeten tabellen (19.7, 22.6, 23.5) en de θ-verdeling: verwachte tijd van de
   volgordes "p−1 → rho → ECM(B1) → SIQS" met afbreekbudgetten; optimale budgetten per cijferlengte; vergelijk met "altijd SIQS" en "altijd rho";
   test op 50 willekeurige semipriemen per cijferlengte (echte tijden, ≤ 60 s totaal).
5. **Prijslijst van hints bij 1024 en 2048 bits.** Met P(d < D) ≈ 17√D/N^{1/4} (24.5), de hint-economie (17.2) en Coppersmith (60 % p-bits):
   benodigde bits van d, b, p, θ voor budgetten 10⁹ … 10¹⁵ stappen, in één tabel; welke hintsoort is per bit het duurst en waarom (informatie ⊥ grootte, 17.4)?

## Front 3 — structuur in het veld
6. **k-tupels voor reeksen 4 en 5.** Breid S₃ (23.7) uit naar S₄, S₅ voor reeksen van 4 en 5 opeenvolgende oneven semipriemen en voor patronen
   (m, m+2, m+6), (m, m+4, m+6); vergelijk met de tellingen 749 / 245 (19.8) en de patroontellingen ≤ 3·10⁵; waar breekt de heuristiek (reeksen ≥ 6: 67)?
7. **Grote gaten tot 10⁹.** Gesegmenteerde C-zeef die Ω(n) ≤ 2 telt: recordgaten tussen opeenvolgende oneven semipriemen tot 10⁹ (lijst), groei van het
   maximale gat tegen c·ln²x en tegen ln²x/ln ln x (Cramér-analoog voor semipriemen); gat 44 bij 113 009 als startpunt.
8. **Landau's tweede term en de klasse-0-constante.** Leid c in f₀ = 1/(ℓ(ln ln x + c)) af uit π₂(x) = (x/ln x)(ln ln x + M₂ + …) en π(x/ℓ) (M₂ via Mertens;
   bekend: Landau 1909); vergelijk met de gemeten c = −0,56 / −0,63 / −0,68 (ℓ = 3, 5, 7) en verklaar de ℓ-afhankelijkheid (ln ℓ/ln x-term); wat is c bij 10³⁰?
9. **Variantie op grote H met drift-correctie.** Herbereken g(h) lokaal (per venster van 3·10⁴) en met dichtheidsnormering; voorspel var/gem voor
   H = 1000 … 10⁴ en vergelijk met de meting (0,45 bij 5000); hoeveel is uitsluiting, hoeveel drift?
10. **Banden van alle kometen uit één formule.** Met f₀(ℓ, x) de bandverhoudingen van de tweede-orde-komeet mod 3, 4, 5, 7, 8 en van de Chen-komeet
    (priem mijdt 0, semipriem f₀) bij 3·10⁵ en 10⁷ voorspellen en vergelijken met de FFT-tellingen (22.9, 23.9); één tabel voorspeld/gemeten; limieten.
