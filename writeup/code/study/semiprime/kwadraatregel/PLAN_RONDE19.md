# Plan ronde 19 — 10 ideeën op drie fronten (nacht van 6 op 7 dec 2026)

Status: UITGEVOERD (alle 10 ideeën, zie BEVINDINGEN.md Ronde 19)

Fronten (opdracht van de gebruiker):
(1) kleinste as-transformatie en ordening waarbij de semipriemreeks het dichtst bij één rechte lijn komt (maat |ρ| en relatieve
    strookbreedte = kleinste/grootste PCA-standaardafwijking; m mag niet in de assen);
(2) goedkoopste manier om f = (p+q)/2 te vinden voor regime D (p ≈ 10⁷, q ≈ 10⁸, √n ≈ 10¹⁵) en voor RSA-formaat, in stappen én
    seconden, vergeleken met hyperbool, rho, SIQS (lopende RSA-100-run in results/siqs_rsa100.txt);
(3) nieuwe structuur in het veld (a, b) die niet uit de twee priemassen volgt.
Testsets, altijd: results/lijst_13861.json (rijen [a,b,m,p,q,flag]), de 7 puzzelrijen (m = 15, 21, 39, 65, 91, 115, 209) en alle
oneven semipriemen ≤ 3·10⁵ (52 682). Bekende theorie mag, maar benoem het. Mislukte claims eerlijk noteren.
Uitkomst per idee: ≤ 3 zinnen (uitkomst + formule + wat nieuw is + wat faalde) in scratchpad r19_pXX.md; code in code/r19_XX_*.py (of .c);
uitvoer in results/r19_XX.txt. Geen numpy/scipy beschikbaar: zuivere Python 3.14 of C (gcc).

## Front 1 — rechte lijn
1. **Optimum over álle monotone as-transformaties.** Zoek φ (op b) en ψ (op a), beide monotoon stijgend, die ψ(a) − φ(b) zo constant mogelijk
   maken (alternerende isotone regressie / pool-adjacent-violators op de eerste N = 100, 1000, 13 861 stippen en op een steekproef ≤ 3·10⁵).
   Rapporteer de bereikte relatieve strookbreedte en |ρ| tegenover (b², a²) en (b, a); fit de gevonden φ, ψ als macht (exponent?) — is het
   optimum wezenlijk beter dan kwadrateren, of is (b², a²) al (bijna) optimaal? Vermijd de tautologie (φ, ψ mogen niet van m afhangen).
2. **Ordening en venster.** In (b², a²) ligt een venster m ∈ [M, M+W] in een strook met relatieve breedte ≈ 36W/M² (afleiden en meten);
   vergelijk voor vaste N de strookbreedte van: eerste N op m, venster rond M, p-rij, kolom a, gesorteerd op θ, en meet ook de
   "rechtheid van de polylijn" (som van draaihoeken per stap) voor elke ordening. Welke ordening maakt met N stippen de smalste strook/rechtste lijn?
3. **Census van as-paren.** Grammatica van ~40 uitdrukkingen in (a, b) zonder m (machten ½, 1, 2, 3; ln; a±b (= q, p); ab; a²+b²; a/b; …);
   voor alle paren (X, Y) de |ρ| en relatieve strookbreedte op de eerste 100 en op alle 13 861; sluit tautologieën uit (residu van Y op X mag
   niet exact een functie van m zijn — toets numeriek); Pareto-front complexiteit (aantal symbolen) tegen strookbreedte.

## Front 2 — goedkoopste f
4. **Kaart van de goedkoopste methode over het veld.** Per stip (13 861, en per θ-bak voor ≤ 3·10⁵): stappen van proefdeling (index van p),
   hyperbool (d + 1 met d = a − ⌈√m⌉), Lehman/Hart (gemeten), Pollard-rho/Brent (gemeten, gemiddeld over 3 zaadjes), SQUFOF (gemeten).
   Beeld via code/raster_png.py: kleur = goedkoopste methode; fractie van het veld per methode; de 7 puzzelrijen erin.
5. **Regime D en RSA-formaat in seconden.** C-programma (of Python met tijdslimiet): hyperbool met restklassenzeef, rho/Brent, Lehman,
   proefdeling met wiel, op √n ≈ 10¹⁵ over een θ-raster van A (gebalanceerd) via D en B naar C, 5 getallen per θ, elk ≤ 1 s; kruispunten θ*
   per methodepaar; dan √n van 36, 42, 48 cijfers voor rho tegen code/siqs.py (48 cijfers 0,42 s gemeten): waar wint SIQS van rho?
6. **De RSA-100-run doorgelicht.** Uit results/siqs_rsa100.txt: relaties(t), aandeel volle/gecombineerde, fit relaties = αt + βt² (partiëlen
   combineren kwadratisch), voorspelde eindtijd en algebra-tijd (schaal van 84 cijfers: 133 s); kosten in zeefposities per relatie en totaal
   (polynomen × 2M); vergelijk met hyperbool 10⁴⁶, Lehman 10³³, rho 10²⁵ stappen; ligt de run op koers voor de 7–15 u-schatting?
7. **Verwachte kosten voor een willekeurige 30-cijferige semipriem.** Met de half-discrete θ-verdeling (ronde 18.10, trap per kleine p) de
   verwachte stappen van proefdeling, hyperbool, rho en de optimale portefeuille (proefdeling tot X, dan rho; of hyperbool eerst) als functie
   van de budgetten; welke volgorde minimaliseert de verwachte tijd en wat is die tijd op deze machine (ijk met gemeten stapkosten)?

## Front 3 — structuur in het veld
8. **Semipriemen in korte intervallen.** Alle oneven semipriemen ≤ 3·10⁵: variantie/gemiddelde van tellingen in vensters H = 10 … 10⁴ tegen
   Poisson (1) en tegen priemen; gatverdeling van opeenvolgende oneven semipriemen (2, 4, 6, 8, …) met mod-3-verklaring; tweelingen (m, m+2)
   tegen onafhankelijkheid; langste reeks opeenvolgende oneven semipriemen (91, 93, 95 is er één: puzzelrij 91).
9. **Kwadratische labels.** Stippen waar ab een kwadraat is (⇔ p = 2s+1, q = 2s²+2s+1: puzzelrijen 15 en 65?), waar a² + b² een kwadraat is
   (⇔ p² + q² = 2c², bv. (7, 17) → 12² + 5² = 13²), waar ab ± 1 een kwadraat is; parametriseer, tel in het veld en tot 3·10⁵, vergelijk met
   toevalsverwachting; cirkels a² + b² = c met ≥ 2 stippen (p² + q² = p′² + q′²): aantal tegen toeval, verklaring via sommen van twee kwadraten.
10. **De gaten van het veld.** Elk primitief roosterpunt (a, b) met a + b oneven, a − b ≥ 2 dat géén stip is, heeft een kleinste priem ℓ die a − b
    of a + b deelt; verdeling van dat label ℓ over de driehoek a ≤ 500 tegen de voorspelling (2/ℓ)∏_{ℓ′<ℓ}(1 − 2/ℓ′); aandeel stippen onder de
    primitieve punten als functie van a; zijn alle stippen primitief (ggd(a, b) = 1) en is dat de hele waarheid? Beeld van het gatenveld per ℓ.
