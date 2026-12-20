# Extra blok 17 december 2026, 07:45-11:45 UTC

13 agents (X1-X13), steeds maximaal 2 tegelijk. Elk resultaat heb ik zelf gecontroleerd: de registratie ligt vóór de
testdata en de sha256-hashes kloppen. Het volledige logboek staat in NIGHT.md onder "Extra block".

## Belangrijkste uitkomsten

| # | resultaat | status |
|---|---|---|
| 1 | Model Z werkt ook voor gewone priemgetallen (X1): de vier-punts-HL alleen mist 6-7 sigma, met een extra term "3 per viertal" vallen 6/6 blinde x binnen de marge | geslaagd; de exacte grootte van die 3 is open (X5: c = 2,68 +- 0,17, onbeslist tussen constant en langzaam dalend) |
| 2 | Pariteitswet voor F(L) bij even q: artikelversie (x8_paper/PAPER.md), onafhankelijk gecontroleerd (X3: 6.440 L, 0 fouten) | bewezen, met formuleringscorrecties; nieuwheid onzeker (Kim-Koepf niet gelezen, de MR-review wijst op een methode voor karakteristiek 2) |
| 3 | Onontbindbaarheid van P(L): de dichtheid wordt c keer de naïeve, met c = 2 voor priem d en andere waarden bij speciale monodromie | bewezen formule; blind getoetst |
| 4 | Twist-polygoon NP >= TP voor elke q = p^r (X4), gecontroleerd door X6 | bewezen (een instantie van de bekende mu-gewone ongelijkheid; nieuw is de signatuurberekening) |
| 5 | G_q = L_BT (X7): het open stuk uit W9b, nu een gelijkheid | bewezen, door mij met de hand nagerekend |
| 6 | chi(b0) = (q/d) bij oneven d (X11), en de wet voor even d via de twee hoogste coëfficiënten (X12) | bewezen, en onafhankelijk gecontroleerd door X13 (312 L, 0 fouten); alleen even d met l_{d-1} = 0 is open |
| 7 | Exact criterium voor de "volledig voorspelbare" L als A kwadraatvrij is (X10) | blind d = 17: 536/536, d = 19: 1304/1304; het niet-kwadraatvrije deel is open |

## Wat faalde of niet blind was

- X2 C3: geraden telformule (96/224 voorspeld, 136/392 waar). X3 CONJ_1 (affiene deelruimte) faalde vanaf d = 10.
- X4 LAWS_2 M4: de dichtheid 1/q faalde bij q = 19 d = 3 (0 tegen 120) en bij q = 7 d = 6.
- X11 controle C: 63/90, door een verkeerde meetregel bij a = 0 (achteraf verklaard).
- X5: de beslisregel geeft "onbeslist"; c = 3 is niet bevestigd.
- Fouten in formuleringen, gevonden door de referees: Stelling 1 (letterlijk onjuist), de Euler-factor in Corollary S
  ((1 - chi(b0) u), niet (1 - u)), een onvolledige c-lijst, het C3-gat in X4.
- X5 vond een T3-bug in de code van X1 (effect 0,0003, de verdicten blijven staan).
- Ik heb vier logtijden eerst geschat in plaats van van de klok gelezen; ze zijn verbeterd aan de hand van de bestandstijden.

## Schijf

Extra blok samen ongeveer 63 MB (x4_twist 54 MB). Root 86%, 5,2 GB vrij.
