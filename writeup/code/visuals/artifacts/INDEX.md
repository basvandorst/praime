# Pages of 22 November to 18 December 2026

Thirty-eight interactive pages, galleries, games and reports on primes made in the thirty days before 21 December 2026. Each row names a per-page note (`<date>-<slug>.md`): what the page shows, the numbers and formulas it states, the conclusions it draws, and where its source lives in the repo. Pages about semiprimes and factoring are listed in the last table without a note; their code and data are in `../../study/semiprime/` (see its `README.md`), their session notes in `../../study/notes/memory-notes-dec2026/`.

## Distribution of the primes (explainers and reports)

| Date | Title | Note | Source in repo |
|---|---|---|---|
| 2026-12-18 | Priemgetallen: wat we ontdekten | `2026-12-18-wat-we-ontdekten.md` | |
| 2026-12-18 | Priemgetallen in beeld | `2026-12-18-priemgetallen-in-beeld.md` | |
| 2026-12-14 | De afgeleide van een getal | `2026-12-14-afgeleide-van-een-getal.md` | |
| 2026-12-14 | Drie lagen, een muur | `2026-12-14-drie-lagen-een-muur.md` | `../../../../LOGIC.md` |
| 2026-12-14 | Priemen zonder Riemann | `2026-12-14-priemen-zonder-riemann.md` | `../../study/notes/memory-notes-dec2026/priemen-zonder-riemann.md` |
| 2026-12-13 | De fysica van priemen | `2026-12-13-fysica-van-priemen.md` | `../../study/heatflow/`, `../../study/zerogas/` |
| 2026-12-10 | Tien experimenten | `2026-12-10-tien-experimenten.md` | `../../../../EXPERIMENTS.md`, `../../study/prereg/` |
| 2026-12-09 | Hoogtepunten | `2026-12-09-hoogtepunten.md` | |
| 2026-11-26 | Primes from Positivity | `2026-11-26-primes-from-positivity.md` | `../../study/bootstrap/` |
| 2026-11-22 | Wat verraadt een priemgetal? | `2026-11-22-wat-verraadt-een-priemgetal.md` | |

## Games and visuals of the primes

| Date | Title | Note | Source in repo |
|---|---|---|---|
| 2026-12-12 | Afkapbare priemen | `2026-12-12-afkapbare-priemen.md` | |
| 2026-12-11 | Deelpriemen | `2026-12-11-deelpriemen.md` | |
| 2026-12-11 | Priemmijden | `2026-12-11-priemmijden.md` | |
| 2026-12-11 | Priemen in 3D | `2026-12-11-priemen-in-3d.md` | `../priemen3d/` (first 10 variants) |
| 2026-12-11 | Priemgaten in 3D | `2026-12-11-priemgaten-in-3d.md` | |
| 2026-12-10 | Priemgatengalerij | `2026-12-10-priemgatengalerij.md` | `../priemgaten/` |
| 2026-11-28 | Getallenfilter | `2026-11-28-getallenfilter.md` | `../../../../LOGIC.md`, `../../../../STUDY.md` |
| 2026-11-25 | Priemstippen op ruitjespapier | `2026-11-25-priemstippen-op-ruitjespapier.md` | |
| 2026-11-25 | Priemgetallen met een etiket | `2026-11-25-priemgetallen-met-een-etiket.md` | |

## Semiprimes and factoring (listed only)

| Date | Title |
|---|---|
| 2026-12-14 | Factoriseren buiten de paden |
| 2026-12-13 | RSA-1024: muur en zwaktes |
| 2026-12-11 | Ontbindingslijnen |
| 2026-12-11 | 3233 = 53 x 61 |
| 2026-12-11 | Kwadratenverschil |
| 2026-12-09 | Rastergalerij III |
| 2026-12-09 | Rastergalerij II |
| 2026-12-08 | Rastergalerij |
| 2026-12-08 | Semipriem zoomraster |
| 2026-12-07 | Kwadraatregel |
| 2026-12-07 | Semipriem patroon |
| 2026-12-07 | Gebogen assen |
| 2026-12-06 | Semipriemwaaier |
| 2026-12-06 | Semipriem raster |
| 2026-12-06 | Getalregel Tester |
| 2026-12-05 | Semipriemen tot 250.000 |
| 2026-12-05 | Schuivend Venster |
| 2026-12-05 | Priemgetallen als verschil van twee kwadraten |
| 2026-11-29 | RSA-110 in cijfers |

## Digest of the insights across the pages

- **Residue classes explain almost every picture.** Spokes, arms and plates in the 3D shapes always number $\varphi(m)$ for the modulus $m$ the geometry picks out; what remains after the classes are removed is the singular series (Goldbach comet, gap histogram) or the zeta zeros (prime spectrum, critical-line helix).
- **Forbidden versus rare in the gaps.** Equal consecutive gaps not divisible by 3 and the pair $(4, 4)$ are impossible by arithmetic mod 3; everything else about consecutive gaps (the mod 6 checkerboard, the 0.82 factor for two sixes, the comb of neighbour ratios) is the singular series of pairs. The gap sequence is otherwise nearly uncorrelated.
- **The Bragg law of the primes.** Diffraction peaks sit at fractions with squarefree denominator only, with the exact weight $1/(q - 1)^2$ relative to the central peak (derived on the physics page, measured in the gap gallery).
- **Three layers.** Local (sieve and residue classes), archimedean (density $1 / \ln n$) and spectral (zeros) control the primes at three resolutions; the first two reach surprisingly far without naming a zero, and the ceiling of that reach is measured on the "without Riemann" page.
- **Two halves make a prime test.** Every exact pair of indicators found in the 1-256 table splits the definition into "prime power" and "squarefree"; Fermat and Lucas work together because their liars fail in opposite directions, not because each is good. PSW counterexamples very probably exist around a few thousand primes near $10^{10}$ but hide behind a knapsack of about 4800 bits.
- **Positivity pins the primes.** With the pole of $\zeta$ present, positivity of the explicit formula places the atoms at $\log 2, \log 3, \log 5, \ldots$ one by one; only $\zeta$ is sharp among the number fields tested. The convex formulation was already in print a month earlier.
- **Walks driven by $L$-functions.** A wave over $a^2 + b^2$ and a walk labelled by the roots of $x^3 - x - 1$ both show an excess that is the main term of a Hecke or Artin $L$-function, confirmed on pre-registered ranges to within one percent.
- **Small tables mislead.** Seven rules perfect to 256 break at 289, 323, 341, 2809 and 2,508,013; only the theorems survive.
- **Pre-registration works.** Of ten experiments with sealed predictions, six passed and four failed; the failures were as informative as the passes.
