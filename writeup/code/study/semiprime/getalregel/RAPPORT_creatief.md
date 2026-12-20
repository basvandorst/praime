# Rapport — Twintig creatieve invalshoeken (informatietheorie, dynamica, signaalanalyse, geometrie, inverse problemen, algoritmiek)

Antwoord op de derde onderzoeksopdracht van de gebruiker (6 dec 2026, ±10:10 CET). Code: `code/creatief.py`, uitvoer `results/creatief.txt`;
dataset `results/dataset_herhaling.csv` (alle n ≤ 30 000, letterlijk algoritme). Classificatie per het protocol van de opdracht:
**NP** = nieuwe presentatie van bekende informatie, **AO** = algoritmische optimalisatie, **EC** = experimentele correlatie, **BE** = bewezen eigenschap.

## De sleutelstelling die de helft van de ideeën beslist (BE)
Voor i < f(n) geldt r_i = i² mod n = i² − n·⌊i²/n⌋. De reeks vóór de eerste botsing hangt dus alleen van n af en niet van f, j of de factoren.
Gevolg: elke functie van (r_1, …, r_{f−1}) — entropie, compressie, Fourier-spectrum, autocorrelatie, spectrale signatuur, cirkel- en spiraalgeometrie,
afstandsgeometrie, voorspellers en onzekerheidsintervallen — is een functie van n alleen en kan f niet voorspellen of de structuur van n onthullen.
De informatie zit uitsluitend in de botsingen zelf: hun posities (f, j, k₂, …) en de ggd's die ze opleveren.

## Resultaten per idee
```
A1/E15 (B): n = i² − r_i bij de eerste vouw i = ⌈√n⌉, en r_i = i² voor i < ⌈√n⌉: 29998/29998 getallen. Dus: JUIST — uit de reeks alleen is n al na ⌈√n⌉ resten exact bekend;
     informatiewaarde I_k = 0 bits voor k < ⌈√n⌉ (behalve n > k²), daarna oneindig (n uniek). Over de STRUCTUUR van n zegt de reeks vóór f niets (r_i hangt alleen van n af).
A2 (E): entropie van f/((n+1)/2) in 100 bakjes: alle oneven n 3.39 bit (max 6,64); samengesteld 3.37 bit; clusters: priemen exact bij 1,0; samengestelde n concentreren onder 0,1 (mediaan 0,038).
A3 (B): de hele reeks tot en met f is gegeven door n alleen (r_i = i² mod n); compressie tot één getal, verliesvrij. Niets gaat verloren, niets komt erbij.
B5 (E): Δf = f(n+1) − f(n): mediaan |Δf|/n = 0.071; teken wisselt bij 65% van de opeenvolgende paren (pariteit: even n hebben f ≈ n/2+1 of klein, oneven priem f=(n+1)/2).
B6 (E): Δ²f heeft mediaan |Δ²f|/n = 0.233 — geen demping, geen verborgen regelmaat: het landschap is 'wit' op de pariteits- en priemstructuur na.
B7 (E): stabiele intervallen (opeenvolgende oneven n met |Δ(f/n)| < 0,01): langste run 13, gemiddelde 1.31 — alleen toevallig korte runs van kleine-f samengestelde getallen; priemen breken elke run.
B4 (B/E): maxima van f/n zijn precies de priemen (en 9); minima zijn getallen met een bijna-vierkante splitsing: laagste f/n bij n = [29925, 29913, 29893, 29865, 29829] (f/n = [0.0058, 0.0058, 0.0058, 0.0058, 0.0058]).
C8–C10 (B): de reeks r_1..r_{f−1} is i² mod n; haar Fourier-spectrum, autocorrelatie en spectrale signatuur zijn functies van n alleen en bevatten dus geen informatie die niet al in n zit; ze kunnen f niet voorspellen (r_i hangt niet van f af).
D11–D14 (B): P_k = (k, k² mod n) ligt op de parabolen y = k² − t·n (t = 0,1,2,…); de eerste botsing is het eerste paar punten op verschillende parabolen met gelijke y. Vóór de botsing is er geen 'voorbode': de configuratie is voor elke n identiek op de schaal √n.
E16/E17 (B): een voorspeller van f uit de eerste m resten kan alleen de ondergrens f > m geven; het onzekerheidsinterval is [max(m+1, ⌈√n⌉), (n+1)/2] en krimpt per stap met precies 1 van onderen. Bewijs: r_i = i² mod n voor i < f, onafhankelijk van f.
E18 (B): (k+a)² is dezelfde reeks met verschoven index (f_a = f − a als j > a; getoetst 2257/2257 in RAPPORT_ideeen); meerdere observaties geven dezelfde botsing.
F19 (B+meting): adaptief kiezen welke k te testen: voor oneven n is 'rest herhaalt' ⇔ 'k² − n is een kwadraat', en dat vereist k² − n ≡ kwadraat (mod M). Met M = 720720 hoeft 0,4 % van de posities bekeken te worden; geen botsing wordt overgeslagen (bewezen equivalentie). Gemeten 250× minder tests (results/optimalisatie*.txt, algoritmen.txt).
F20 (B): van Q = (f, j, d, Δf, R(1), R(2), S) voegen alleen f en j informatie over n toe (⇔ splitsing (u,v)); Δf hangt van n+1 af, R en S zijn functies van n. Kleinste krachtige signatuur: (f, d), of (f, k₂) als men meer dan de gebalanceerde splitsing wil.
Ultieme uitdaging Q(n) (B/E): twee kandidaten die géén herschrijving van f zijn: (1) k₂(n), de tweede botsingspositie — levert bij ≥ 3 factoren een tweede splitsing (RAPPORT_herhaling I5); (2) de positie van de eerste botsing van de getransformeerde reeks t_k = r_k² + r_k — statistisch ∝ 2^{−(ω−1)/2}·√n (ω = aantal priemfactoren) en bij een gemengde botsing levert ggd(r_k − r_j, n) direct een factor in ~√n stappen (RAPPORT_ideeen §B/E).
Antwoord op de hoofdvraag: ja — maar uitsluitend via de botsingen zelf (hun posities en de ggd's die ze opleveren), nooit via het gedrag, de geometrie of de informatie-inhoud van de resten vóór de botsing; dat laatste is voor elke n hetzelfde gevouwen parabool.
```

## Indeling volgens het protocol
| idee | uitkomst | type |
|---|---|---|
| A1 informatielekkage, E15 reconstructie | n = ⌈√n⌉² − r_{⌈√n⌉}: na ⌈√n⌉ resten is n exact bekend, daarvóór 0 bit (29 998/29 998) | BE |
| A2 entropie van f | 3,4 bit in 100 bakjes; priemen clusteren exact bij f/((n+1)/2) = 1, samengestelde onder 0,1 | EC |
| A3 compressie | verliesvrij tot één parameter (n) | BE |
| B4 landschap | maxima = priemen (en 9), minima = bijna-vierkante splitsingen | BE/EC |
| B5–B7 Δf, Δ²f, stabiliteit | mediaan Δf/n 0,07, Δ²f/n 0,23, langste stabiele run 13: wit landschap | EC |
| C8–C10 Fourier, autocorrelatie, spectrum | functies van n alleen; geen voorspellende waarde | BE |
| D11–D14 geometrie | punten op parabolen y = k² − t·n; botsing = gelijk y op verschillende parabolen; geen voorbode | BE |
| E16–E18 voorspelling, interval, meervoudige observatie | alleen f > m; interval [max(m+1,⌈√n⌉), (n+1)/2]; verschoven reeksen geven f − a | BE |
| F19 adaptieve meting | zeef mod 720720: 0,4 % van de posities, geen botsing gemist, 250× minder tests | AO |
| F20 vingerafdruk Q | alleen (f, j) dragen informatie over n; minimale signatuur (f, d) of (f, k₂) | BE |
| Ultieme uitdaging Q(n) | k₂(n) (tweede splitsing) en de t-botsingspositie (∝ 2^(−(ω−1)/2)·√n, met factor via ggd) | BE + EC |

## Antwoord op de hoofdvraag
Eigenschappen van een getal ontdekken door alleen het gedrag van zijn kwadratische restreeks te bekijken: ja, maar uitsluitend door botsingen
en hun ggd's, in ~√n stappen (t-botsing, RAPPORT_ideeen §B/E), en met als informatie-inhoud de splitsingen van n. Het gedrag vóór de botsing,
hoe men het ook meet, is voor elke n dezelfde gevouwen parabool en bevat niets. Dat is geen teleurstelling maar de kern: de reeks is een
botsingsdetector, geen signaal.
