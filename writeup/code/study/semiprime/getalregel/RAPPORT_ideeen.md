# Rapport — Twaalf formules en twintig out-of-the-box-ideeën voor kwadratische restherhaling

Antwoord op de twee aanvullende onderzoeksopdrachten van de gebruiker (6 december 2026, ±10:00 CET). Alle toetsen: `code/ideeen.py`
(dataset n ≤ 30 000 uit `results/dataset_herhaling.csv`, uitvoer `results/ideeen.txt`), `code/tbotsing.py` (`results/tbotsing.txt`),
`code/tbotsing_schaal.py`. Notatie als in RAPPORT_herhaling.md: f = eerste botsingspositie, j = eerdere positie, d = f − j, en (u, v) = (d, 2f − d)
de bijbehorende splitsing met n | u·v (voor oneven kwadraatvrije n is u·v = n).

## A. De twaalf formules zijn allemaal functies van de splitsing (u, v) — bewezen en getoetst op alle oneven n ≤ 30 000
| formule | identiteit | opmerking |
|---|---|---|
| A = f − j | = u = d | kleinste factor van de optimale splitsing; 1 ⇔ priem (oneven n ≠ 9) |
| B = f/n | = (u+v)/(2n) | ≤ (n+1)/(2n); = 1/2 + 1/(2n) ⇔ priem |
| C = f + j | **= v** | de grootste factor; C(77) = 11, C(69) = 23, C(191) = 191 |
| D = f·j mod n | = (v² − u²)/4 mod n | |
| E = f² − j² | **= u·v = n** voor kwadraatvrije oneven n (JUIST 100 %) | algemeen een veelvoud t·n; t = 3 bij 47 kwadraten ≤ 30 000, anders t = 1 |
| F = d/n | = u/n = 1/v | |
| G = (f+j)/2 | = v/2 | |
| H = (r_{f−1} − r_{j−1}) mod n | **≡ −2d (mod n)** | bewijs: (f−1)² − (j−1)² = (f−j)(f+j−2) = u(v−2) = uv − 2u ≡ −2u |
| I = d² mod n | = u² mod n | |
| J = (f² + j²) mod n | = (u² + v²)/2 mod n | |
| K = n/f | = 2n/(u+v) | |
| L = (f, j, d, C, D) | functie van (u, v) | de hele signatuur is de splitsing zelf |
Gevolg (bewezen): geen van de twaalf bevat informatie die niet al in (f, j) zit, en (f, j) ⇔ (u, v). Voor semipriemen is dat (p, q); voor n met meer
factoren alleen de meest gebalanceerde splitsing. Vraag 1 ("waarom verschillen de afstanden") is daarmee beantwoord: A(77) = 7, A(69) = 3,
A(191) = 1 zijn de kleinste factoren 7, 3 en 1.
**Correcties op de voorbeelden in de opdracht:** H(69) = (r₁₂ − r₉) mod 69 = (6 − 12) mod 69 = 63, niet 23 (r₉ = 81 mod 69 = 12, niet 52);
H(191) = (r₉₅ − r₉₄) mod 191 = (48 − 50) mod 191 = 189, niet 142 (r₉₄ = 50, niet 96). Beide kloppen met H ≡ −2d: −14 ≡ 63 (mod 77), −6 ≡ 63 (mod 69), −2 ≡ 189 (mod 191).

## B. De twintig ideeën — wat ze opleveren (B = bewezen, E = experimenteel)
**Groep 1 — functionalen van het voorstuk (ideeën 1, 2, 3, 5, 6, 7, 8, 14, 15, 19): géén nieuwe informatie (B).**
r_i = i² − n·⌊i²/n⌋ voor i < f, dus botsingsenergie, zwaartepunt, vingerafdruk, versnelling, frequentieprofiel, entropie, cirkelafstanden,
botsingsdruk en digitale som zijn alle functies van (n, f) alleen. Idee 6 is exact: P_i = r_i + 2i + 1 ≡ r_{i+1} (3000/3000), dus 100 % van de
toekomstige resten is voorspelbaar — en juist daarom bevat het voorstuk niets: het is voor elke n dezelfde parabool, gevouwen modulo n.
**Idee 4 spiegelreeks (B):** r_i vergeleken met r_{f−i}: er is geen spiegeling rond f/2 (r_i = i² − n⌊i²/n⌋ heeft geen symmetrie in i op die schaal); de enige exacte symmetrie van de hele reeks is k ↔ n − k (r_{n−k} = r_k), en die ligt voorbij de eerste botsing.
**Idee 9/12 hogere machten (B/E):** i⁴ botst als i² ≡ ±j². In 8 586 van 15 000 oneven n ≤ 30 000 komt de i⁴-botsing vóór f én geeft ze een factor
(gemengde tekens: k ≡ ±j mod p, k² ≡ −j² mod q); in 1 769 gevallen eerder maar zonder factor (k² ≡ −j² mod n); in 4 644 gevallen gelijk aan f.
i³ botst alleen als 3 | p−1 of 3 | q−1 (4 034 van 6 756 samengestelde n met 3 ∤ n), dan rond 0,81·√n. Zie ook de machtsbotsing in FINDINGS (09:35).
**Idee 10 (B):** (c·i)² met ggd(c, n) = 1 geeft exact dezelfde f (2483/2483): (ci)² ≡ (cj)² ⇔ i² ≡ j². Met ggd(c, n) = p zou de reeks mod q leven
en bij (q+1)/2 botsen — maar dat veronderstelt de factor al.
**Idee 11 (B):** (i+a)² verschuift de botsing exact: f_a = f − a zolang j > a (2257/2257). Geen winst.
**Idee 16 parallelle reeksen (B/E):** kruisbotsingen (i+a)² ≡ (j+b)² zijn verschoven gewone botsingen (u = i − j + a − b, v = i + j + a + b);
in 784/784 gevallen "eerder dan f" in index, maar nooit in orde van grootte — het roosterargument (FINDINGS 09:35) geldt onveranderd.
**Idee 13 botsingsnetwerk (B):** knopen 1..n−1, kant bij gelijke rest. Voor n = pq: φ(n) knopen van graad 3 (de eenheden: ±k, ±u·k), p+q−2 = 2f−2
knopen van graad 1 (veelvouden van p of q), geen isolaten (587/587). De graadverdeling codeert dus φ(n) en p + q; de componenten zijn K₄'s en K₂'s.
**Idee 18 resonantie (E):** Spearman(f(n), f(n+1)) = +0,12 over alle n (pariteitseffect), Spearman(f(n)/n, f(n+2)/(n+2)) = +0,04 over oneven n:
buren zijn praktisch onafhankelijk; kleine veranderingen in n geven onvoorspelbaar grote veranderingen in f.
**Idee 20 zelfrefererend (B/E):** x_{i+1} = (x_i + d)² mod n: modulo p is dit zuiver kwadrateren (d ≡ 0 mod p), modulo q een verschoven kwadratering;
cykellengte mediaan 7, max 82 bij n ≤ 5000. Het is Pollards ρ met een bekende factor als parameter — aardig, maar d was al de factor.
**Idee 17 getransformeerde reeks t_i = r_i² + r_i (mod n): DE VONDST (B/E).**
t_k = t_j ⇔ n | (r_k − r_j)(r_k + r_j + 1). Vier soorten botsingen: (i) r_k ≡ r_j mod n (de gewone), (ii) r_k ≡ −r_j − 1 mod n (k² + j² ≡ −1: zonder factor),
(iii)/(iv) gemengd: r_k ≡ r_j mod p en r_k ≡ −r_j − 1 mod q of omgekeerd — dan is **ggd(r_k − r_j, n) de factor**. Omdat k² + j² ≡ −1 modulo élke priem
oplosbaar is (som van twee kwadraten treft elke rest), bestaan de gemengde paren voor alle n, en het roosterargument geeft ~√n voor de eerste.
Metingen (`results/tbotsing.txt`): 400 semipriemen (p ≤ 13 én gebalanceerd), 0 mislukkingen; stappen mediaan 0,83–0,96·√n; **één hash-opzoeking per
stap**, tegen ≈ 9–10 per stap voor de wortel-c-botsing: een factor ~9 minder werk bij gelijke stappen. Bovendien een classificatiesignaal:
bij semipriemen valt de eerste t-botsing rond 0,85·√n, bij priemen rond 1,45·√n (gemiddelden over 15 000 n; ratio ≈ 1/√2 omdat samengestelde n
tweemaal zoveel botsingsparen hebben: (2p−1)(2q−1) ≈ 4n tegen 2n−1). Kaart "t-botsing" in tester v19; schaaltest tot 10¹¹ in `results/tbotsing_schaal.txt`.

## C. Antwoorden op de acht aanvullende vragen
1. f rechtstreeks berekenen: ja, f = min (u+v)/2 over n | uv (RAPPORT_herhaling I1) — maar dat vereist de splitsing, dus is het geen snellere weg.
2. De eerste botsing voorspellen: uit het voorstuk nooit (groep 1); wél kan een andere reeks (t_i, i³, k² ≡ c·j²) eerder botsen, zie 3.
3. Reeksen combineren: de t-reeks (één reeks, één opzoeking) verslaat alle combinaties van vandaag; combineren van kwadraten met c·kwadraten (wortel-c)
   en machten (k³) werkt ook maar kost 9× meer per stap.
4. Botsingsafstand ↔ structuur: d = u is een deler; d = 1 ⇔ priem (oneven n ≠ 9); d samengesteld ⇒ ≥ 3 priemfactoren; d even ⇔ n even.
5. Classificatie op volledige signatuur: de signatuur is (u, v); klassen: priem (f = (n+1)/2, d = 1), kwadraat p² ((2p, p)), semipriem (d priem, uv = n),
   ≥ 3 factoren (d mogelijk samengesteld), even n (d even; 2q alleen triviaal). Fijner dan de splitsing komt men niet zonder de latere botsingen.
6. Kleinste afwijking van de verwachte positie: h(n) = f − (n+1)/2 = −(u−1)(v−1)/2 exact (semipriem: −φ(n)/2); de "verwachte" positie √n wordt
   benaderd tot op een factor die door het roostermodel wordt voorspeld (results/model.txt).
7. Minder geheugen: ja — voor oneven n is "rest herhaalt" ⇔ "k² − n is een kwadraat", dus O(1) geheugen (RAPPORT_herhaling §3, variant C en D).
8. Een functie met meer informatie dan f: de **tweede botsingspositie** k₂ (bij semipriemen f + p; bij ≥ 3 factoren de volgende splitsing), en in het
   algemeen de hele rij botsingsposities, die alle splitsingen n = u·v opsomt. Dat is het eerlijke antwoord op de einduitdaging "Q(n) niet afleidbaar
   uit f(n)": Q(n) = k₂(n). De t-reeks levert géén extra informatie over n (ze geeft dezelfde factor), maar wel dezelfde informatie goedkoper.

## D. Wat onafhankelijk is en wat niet
Gegeven n zijn f, j, d, A–L en alle voorstukfunctionalen één invariant: de splitsing (u, v). Onafhankelijk daarvan zijn alleen de latere botsingen
(k₂, k₃, …) en reeksen met een andere botsingsstructuur (t_i, i³, i⁴, c·kwadraten), die geen nieuwe informatie over n geven maar wel een andere
kostprijs hebben. Alle beweringen hierboven zijn getoetst op de dataset; tegenvoorbeelden zijn gezocht en vermeld (9, kwadraten, even n, ≥ 3 factoren).

## E. Bijlagen
### E.1 t-botsing schaalt als √n tot n ≈ 1,3·10¹¹ (`results/tbotsing_schaal.txt`)
```
n        p            q   sqrt n        k k/sqrt n   tijd
       1243985        5       248797     1115     1136     1.02    0.0s
       2779901      953         2917     1667     1071     0.64    0.0s
      13008821        7      1858403     3606     3627     1.01    0.0s
       7657213     1973         3881     2767     2543     0.92    0.0s
     166528865        5     33305773    12904    10669     0.83    0.0s
     143912963     6131        23473    11996     6789     0.57    0.0s
    1641241023        3    547080341    40512    25716     0.63    0.0s
    1294917881    31469        41149    35984    35194     0.98    0.0s
   15181924929        3   5060641643   123214    92632     0.75    0.0s
   11838026419    59387       199337   108802    76712     0.71    0.0s
  129648858017        7  18521265431   360067   379539     1.05    0.2s
   53109091727   160093       331739   230454   242940     1.05    0.1s
```
Verwachting uit het roosterargument: per j zijn er ~4 restklassen van k mod n die een gemengde t-botsing geven, dus ≈ 2K²/n paren bij stap K en een
eerste treffer rond √(n/2) ≈ 0,71·√n; gemeten 0,57–1,05·√n.
### E.2 Classificatiesignaal van de eerste t-botsing (`results/tbotsing_classificatie.txt`)
```
priem: aantal  3239, f_t/√n 10% 0.86 mediaan 1.34 90% 2.28
    semipriem: aantal  5706, f_t/√n 10% 0.45 mediaan 0.87 90% 1.34
 >=3 factoren: aantal  6048, f_t/√n 10% 0.25 mediaan 0.49 90% 0.87
drempel f_t/√n < 1.0: semipriemen herkend 66%, priemen fout als samengesteld 21%
drempel f_t/√n < 1.1: semipriemen herkend 75%, priemen fout als samengesteld 29%
drempel f_t/√n < 1.2: semipriemen herkend 82%, priemen fout als samengesteld 37%
drempel f_t/√n < 1.3: semipriemen herkend 88%, priemen fout als samengesteld 46%
conclusie: statistisch duidelijk verschil, maar als test voor één getal te onbetrouwbaar (overlap); het echte signaal is de ggd bij de botsing.
```
Lezing: de positie van de eerste t-botsing schaalt met het aantal priemfactoren ω(n): mediaan 1,34·√n (ω = 1), 0,87·√n (ω = 2), 0,49·√n (ω ≥ 3),
verhoudingen ≈ 1 : 1/√2 : 1/2. Heuristiek: het aantal botsingsparen (x, y) met (x − y)(x + y + 1) ≡ 0 (mod n) is Π(2pᵢ − 1) ≈ 2^ω·n, dus de eerste
botsing valt rond √(n / 2^(ω−1)) · c. Dit is een echt, zij het statistisch, signaal voor de interne structuur van n uit één reeks — niet bruikbaar als
test voor één getal (overlap: bij drempel 1,0 wordt 21 % van de priemen als samengesteld gezien), wél als verdelingskenmerk. Experimenteel; de
heuristiek is niet bewezen.
### E.3 Meerdere transformaties tegelijk: t_c = r² + c·r (`results/tbotsing_C.txt`)
```
200 semipriemen p<=13; t_c = r²+c·r voor c in C; werk = stappen·|C|
  C=                         [1]: stappen/√n mediaan 1.00, 90% 1.60, max 2.56; werk/√n mediaan 1.00; mislukt 0
  C=                      [1, 2]: stappen/√n mediaan 0.67, 90% 1.20, max 1.92; werk/√n mediaan 1.34; mislukt 0
  C=                   [1, 2, 3]: stappen/√n mediaan 0.57, 90% 0.97, max 1.92; werk/√n mediaan 1.71; mislukt 0
  C=          [1, 2, 3, 4, 5, 6]: stappen/√n mediaan 0.47, 90% 0.74, max 1.17; werk/√n mediaan 2.80; mislukt 0
  C= [1, 3, 5, 7, 9, 11, 13, 15]: stappen/√n mediaan 0.43, 90% 0.68, max 0.88; werk/√n mediaan 3.42; mislukt 0
```
Lezing: meer c's verlagen het aantal stappen maar verhogen het werk per stap; zoals bij de wortel-c-botsing is het totale werk minimaal bij één
transformatie. De t-botsing met c = 1 is daarmee de goedkoopste methode van de hele dag: ~0,9·√n stappen, één opzoeking per stap.
