# Blok 7 (18 december 2026, 18:51 tot 19:37 UTC): distributie-onderzoek, vier lijnen, 1 agent

Vraag van het blok: is het tekort van 1,4 procent (a) een tweede vastgelegd totaal, (b) de spiegelsymmetrie van de
zeef rond 0, of (c) geen van beide? Agent X36, werkmap `x36_distributie/`, zeven vastgelegde cycli (vier uit het plan,
drie eigen vervolgcycli). Mislukte voorspellingen blijven staan.

## Controle door de hoofdsessie
| wat | uitkomst |
|---|---|
| sha256 van alle zeven registraties | alle bestanden OK |
| registratie vóór eerste data | ja, in alle zeven cycli (18 s tot 6,5 min ervoor) |
| registraties read-only | ja |
| achtergebleven processen | geen (zeven PIDs nagekeken) |
| schijf en werkmap | 1,5 MB, 5,0 GB vrij |
| eigen narekening | twee verschoven vensters (x = 2^16, y = 32340 en y = 64680) met een eigen programma zonder FFT (`chk36.c`, hieronder): psi, som E^2, som L^2, som L E, som Q^2 en de diagonaal gelijk op 12 cijfers |

Niet onafhankelijk nagerekend: de referentietermen in een verschoven venster (T3 met offset, Hd). Zie "Zwakke plekken".

## Uitslagen
| cyclus | vraag | uitkomst |
|---|---|---|
| 1 | Wat voorspellen (P) vast totaal en (O) oorsprong, vooraf als getal? | Afgeleid: een eindig aantal vaste totalen is hooguit 1/N_1 waard (0,004 procent van D bij 2^18). (P) in letterlijke vorm kan het tekort dus niet dragen. Voor (O) geen getal afgeleid, alleen vormen met drempels. |
| 2 | eps op [kx, (k+1)x], x = 2^18 | OORSPRONG, nipt (nabij 0,333 +- 0,238 tegen drempel 0,35; met 2^18 alleen: ONBESLIST). Ver (k = 64 tot 128): 0,10 +- 0,09, dat is 12,8 fouten onder de oorsprongswaarde 1,20. Midden (k = 4 tot 15): -0,01 +- 0,15. |
| 2b | Kleine verschuivingen y = x/8, x/4, x/2 | CONTINU. eps/eps(0) = 1,14 +- 0,04; 1,07 +- 0,10; 0,74 +- 0,05. Het tekort hangt niet aan "linkerrand precies op 0". |
| 2c | Heel ver, k = 1024 tot 1087 | GEEN TEKORT: -0,02 +- 0,09. |
| 3 | De munt op x^c-ruwe getallen (label: priem of product van twee) | Hypothese GEFAALD. Alle afstanden: kappa_g = 1,45 tot 1,67 (nul 1,000 +- 0,006; z tot +397). Op schone afstanden: 1,09 / 1,03 / 0,99 / 0,95 / 0,97 (2^20) en 1,14 / 1,04 / 1,00 / 0,97 / 0,97 (2^22) voor c = 0,34 tot 0,48; vlak in theta, niet 1 - theta. |
| 4 | Zelfde venstertest in F_3[t] (n = 9) en F_5[t] (n = 6) | ONBESLIST. phi = 0,0285 / 0,0163 / 0,0119 +- 0,0063 / -0,0082 +- 0,0024 bij N = 9, 10, 11, 13. q = 5: geen vaste rest in de oorsprong, geen oordeel. |
| 4b | Andere n over F_3 | ONBESLIST; voorspelling van de agent gefaald (n = 5 had niet in de pool gemogen). Achteraf, n = 7 tot 11: 0,0236 / 0,0156 / 0,0057 / -0,0073 bij N - n = 0, 1, 2, 4. |

Het tekort als functie van de verschuiving (in eenheden van de oorsprongswaarde, gemiddeld over x = 2^16, 2^17, 2^18):

| y/x | 1/8 | 1/4 | 1/2 | 1 | 2 | 3 | 4 tot 15 | 64 tot 128 | rond 1024 |
|---|---|---|---|---|---|---|---|---|---|
| eps/eps(0) | 1,14 | 1,07 | 0,74 | 0,77 +- 0,34 | -0,09 | 0,15 | 0 | 0,08 | 0 |

## Wat nu vaststaat
1. Ver van de oorsprong is er geen tekort. De volledige Hardy-Littlewood-voorspelling (vierpuntsterm plus het lineaire
   deel) klopt daar binnen 0,1 procent van D, op drie afstanden (k rond 10, 100, 1000).
2. Het tekort bestaat in vensters die bij de oorsprong beginnen of er dichtbij liggen: volledig tot y = x/4, daarna
   dalend, weg vanaf y = 2x.
3. De gesloten vorm van X34 voor het lineaire deel is hiermee indirect bevestigd: hij zit als vast getal in elk
   venster, en ver weg komt er nul uit.
4. In F_3[t], waar geen randfouten bestaan, zakt de rest op dezelfde manier met N - n. De richting is gelijk, de
   drempel is niet gehaald.

## Mijn voorspellingen
| voorspelling | uitslag |
|---|---|
| (hoofdsessie, vóór het plan) het tekort blijft op een verschoven venster, 1,3 tot 1,5 procent | GEFAALD |
| (plan, cyclus 3) kappa_g = 1 bij c = 0,34, dalend naar 0,48, profiel 1 - theta | GEFAALD: overschot op alle afstanden; op schone afstanden wel een daling door 1, maar vlak in theta |
| (plan) nabije vensters scheiden P en O | deels: O als mechanisme en P als gesteld zijn beide verworpen |

## Achteraf, niet getoetst (kandidaten voor een volgende registratie)
* Agent: het tekort leeft waar het aantal priemen in het venster nog absoluut vastligt (over Z tot ergens tussen
  y = x en 2x; in F_q[t] voor N <= n + 1).
* Hoofdsessie: het tekort volgt het aandeel getallen in het venster dat product is van twee priemen die allebei
  groter zijn dan wortel y. Ruwe maat (ln(1 + x/y))^2 / 2: 2,4 / 1,3 / 0,60 / 0,24 / 0,08 / 0,04 voor
  y/x = 1/8 tot 3. De vorm (vol tot x/4, weg bij 2x) past ruwweg, de verzadiging onder x/4 volgt er niet uit.
* Hoofdsessie: op schone afstanden kruist kappa_g de waarde 1 bij c rond 0,395 (lineair tussen 0,37 en 0,40, beide x).
  praime vond de diepte c = 0,4027 waar e^gamma omega(1/c) = 1 (de zeef-dan-munt-diepte). Het rooster in c is te grof
  om dit een overeenkomst te noemen.
* Klassegewicht van wat verdwijnt (3 deelt h niet tegen wel): 1,46, dichter bij de priemen (1,63) dan bij het
  zeefeffect van X35 (0,82), maar op 2,3 fouten.

## Zwakke plekken
* De referentie verschuift tussen oorsprong en ver venster met 26 procent van D (som Q^2 / D: 0,197 in de oorsprong,
  0,455 ver). Het effect is 1,2 procent. Er is geen toevalscontrole van de verschoven referentie met logaritmische
  gewichten gedraaid. Steun voor de referentie: drie ver uiteen liggende groepen geven alle drie nul.
* De oorsprongswaarde zelf is zacht: 1,38 (X34, met het l-bestand van X29), 1,20 (met de exacte som L^2), 0,96
  (met de gerealiseerde diagonaal).
* Het oordeel OORSPRONG van cyclus 2 hangt aan k = 2 en 3; de vensters k = 1 geven 1,13 / 0,15 / 1,57.
* Bug na data: het bevroren `verdict3.py` deelde door nul in een lege band. Eén regel hersteld in `verdict3_fix.py`;
  regel en data onveranderd.
* Midden- en verre groepen alleen bij x = 2^18. Geen F_9, geen oordeel bij q = 5.

## Voorstel voor het vervolg
1. Toevalscontrole van de verschoven referentie (random zeef met gewicht ln n, vensters k = 0, 1/4, 1, 2, 100).
2. De kromme eps(y/x) op een fijn rooster (y/x = 1/16 tot 4, twaalf punten, x = 2^17 tot 2^19) tegen twee vooraf
   vastgelegde vormen: "vast aantal" en "producten van twee priemen boven wortel y".
3. Cyclus 3 opnieuw met een fijn rooster in c (0,36 tot 0,44, stap 0,01) en vooraf de kruising 0,4027 vastleggen.

## Bestanden
* `x36_distributie/RESULTS_x36.md`, `CYCLES_x36.md`, `THEORY_x36.md`, `PRED_x36_*.md` (+ `.sha256`), `verdict_x36_*.txt`.
* Eigen narekening hoofdsessie: `x36_distributie/main_check/chk36.c` (direct, zonder FFT; `chk36 x y`).
