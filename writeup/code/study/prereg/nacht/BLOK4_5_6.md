# Blok 4, 5 en 6 (18 december 2026): samenvatting

Elke regel hieronder is door de hoofdsessie gecontroleerd (hashes, tijdstempels van vastlegging tegen data).
Mislukte voorspellingen blijven staan.

## Blok 4
| exp | vraag | uitkomst |
|---|---|---|
| X29 | Is c gelijk voor alle verschuivingen h (het F2-beeld)? | NEE. Vlak profiel verworpen (chi2 90, grens 11,3). c per band h/x: 3,40 / 3,10 / 2,49 / 1,90. Totaal c zakt van 3,00 (x rond 4e6) naar 2,71 (x rond 2e8). |
| X30 | Voorspelt HLc ook opeenvolgende priemgaten? | JA. 8 van 8 regels gehaald in 3 vensters tot 1,5e19 (correlatie van buurgaten -0,012233 gemeten, -0,012200 voorspeld). |

## Blok 5
| exp | vraag | uitkomst |
|---|---|---|
| Review | Wat hebben we gemist? | REVIEW_ANGLES.md: één vaste c is waarschijnlijk het verkeerde object; F2-brug nooit getoetst; fouten ongeveer 25% te klein opgegeven. |
| X31 | Snelle cycli: waar komt de 3 vandaan, en klopt de theorie voor korte vensters? | 5 gehaald, 1 gefaald, 1 niet gedraaid. De 3 over F2 is zes paren maal het paaroverschot 1/(2N). Voor oneven q is het 6q/(q-1), en het echte getal zakt daar onder (q = 3, 7). Variantie in korte vensters klopt op 0,3%; derde moment zonder vrije parameter klopt. |
| X32 | (hoofdsessie) Daalt c logaritmisch door een "som-kanaal"? | GEFAALD. Voorspelde helling -0,168 per ln x; gemeten -0,071 +- 0,011. |

## Blok 6
| exp | vraag | uitkomst |
|---|---|---|
| X34 | Welke term ontbreekt over Z? | 4 gehaald, 2 gefaald. De kruisterm is het niet (gemeten 0,008 W1 of minder). Het eerste-orde deel is 3,57 en begrepen. De rest is negatief en groeit: -0,33 (1e5), -0,61 (4e6), -0,9 (1e8). Gewicht S(h) en niet S(h)^2 (twee keer blind bevestigd). Achteraf gezien: 1,3 tot 1,5 procent van de diagonaalterm D. Niet afgeleid. |
| X33 | Dezelfde vraag over F_q[t] | Tussenstand: geen tekort zonder priemen van norm 3 (13 nieuwe punten, gehaald); drie wetten voor het tekort bij q = 3 en q = 5 gefaald. Achteraf: 2,7 procent van de Poisson-term bij q = 3. Loopt nog. |
| X35 | Controle: geeft de meetketen nul op een kunstmatige verzameling waar Hardy-Littlewood exact geldt? | Loopt. |

## Stand van het open probleem
c is geen constante. Wat vaststaat: (1) een lineair deel 3,57 dat volgt uit de nulpunten; (2) een negatieve rest die met x groeit en
die het gewicht en profiel van de diagonaalterm heeft. Of (2) echt is of een meetfout, beslist X35.
