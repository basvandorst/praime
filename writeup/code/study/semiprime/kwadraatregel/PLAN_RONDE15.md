# Plan ronde 15: tien nieuwe richtingen (6 december 2026)

Status: UITGEVOERD op 6 dec 2026; alle tien getest, resultaten in BEVINDINGEN.md "Ronde 15" en results/r15_*.txt (elk < 5 s). Code code/r15_<nr>_<naam>.py/.c, uitvoer results/r15_<nr>.txt,
samenvatting in BEVINDINGEN.md "Ronde 15". Elk idee < 30 s. Niet herhaald: alles uit rondes 1–14 (identiteiten, hyperbool, Fermat, zeta, wet, dynamica, …).

1. **Rijen-ggd.** ggd(√n_i, √n_j) > 1 legt een gedeelde priem bloot en lost beide rijen direct op; dat is zwakker als eis dan de additiviteit van ronde 4/10
   (die drie rijen met een gesloten factorfamilie nodig had). Verwachting: 6 van 7 rijen (alles behalve 43681) in microseconden; 13225 wél afleidbaar (deelt 5 met 4225),
   wat ronde 10 ontkende. Simulatie: maker met priempool s, k willekeurige rijen: fractie oplosbare rijen en aantal rijen tot alles oplosbaar is.
2. **Equivalentieklassen op semipriemen.** Deel rekenkundige functies in: triviaal op pq (τ = 4, ω = Ω = 2, μ = 1, rad = m, #√1 mod m = 4), partieel (Jacobi-symbolen:
   (−1|m) geeft f mod 2, (2|m) geeft f mod 4 als m ≡ 3 mod 4; m ≡ 2 mod 3 ⇒ 3 | f) en puzzel-volledig (σ, φ, λ, J₂, σ₂, Σggd, #kwadraten, Kempner S, Leibniz-D, F): elk
   in O(1) rekenstappen naar f en terug (λ via gerandomiseerde wortel-van-1-reductie). Toets: alle reducties exact op 7 + 91 getallen, de partiële stellingen 98/98.
3. **Modelselectie op de maker.** Hypothesen voor het generatieproces: H1 uniform over paren uit de eerste N oneven priemen; H2 uniform over paren met q/p ≤ R; H3 uniform
   over paren met b ≤ B; H4 "kies f, neem kleinste b"; H5 uniform over paren met pq ≤ M. Maximale-aannemelijkheid per parameter, AIC-vergelijking; H4 moet op 1521 (b = 5 i.p.v. 3)
   stranden. Voorspellende verdeling voor een achtste rij onder het beste model.
4. **b-census.** Tel alle rijen met pq ≤ 10⁶ per b (priemparen op afstand 2b) en vergelijk met Hardy–Littlewood-gewicht w(b) = Π_{ℓ|b, ℓ oneven} (ℓ−1)/(ℓ−2): verwachting
   count(b)/w(b) ≈ constant, b = 3 en 9 (w = 2) populairder dan b = 1, 2, 4 (w = 1). De maker koos b = 1, 2, 5, 4, 3, 9, 4.
5. **Kettingbreuk van n^¼ = √(pq).** De volledige quotiënten Q_k van de kettingbreuk van √m: eerste k met ggd(Q_k, m) > 1 (het SQUFOF-beginsel, bekend) vergeleken met
   hyperboolstappen d + 1 en proefdeling p op 98 getallen, plus periodelengte; en de vier benchmarkregimes tot 2·10⁶ stappen. Vraag: wint de kettingbreuk ooit van de hyperbool?
6. **Hyperbool in C met restklassenzeef.** QR-tabellen mod 64, 63, 65, 11 als snelle verwerping vóór de isqrt; stappen/s meten; 30-secondengrens per regime A–D en de
   reikwijdtekromme b_max(m) = √(2√m · 30 s · snelheid). Verwachting: regime B (2,9·10⁸ stappen) valt binnen 30 s, C (3·10¹¹) niet.
7. **Fasediagram in q/p.** Exacte kosten: proefdeling p, hyperbool-f d = (√q − √p)²/2, hyperbool-b b = (q − p)/2, Fermat-op-n ≈ 2b². Grenzen schaalvrij in r = q/p:
   hyperbool-f wint van proefdeling ⇔ r < 3 + 2√2 ⇔ b² < √n ⇔ "f² heeft in grondtal √n twee cijfers 1, b²"; hyperbool-b wint nooit van hyperbool-f; Fermat-op-n wint nooit.
   Toets met exacte stappentellingen op 276 paren; alle 7 rijen hebben r ≤ 4,6 < 5,83.
8. **Aliquot-stap.** s(√n) = σ(√n) − √n = 2f + 1: de puzzel is de eerste aliquot-stap van √n. Aliquot-banen van de zeven rijen (lengte, eindpunt), en census: hoe vaak is
   2f + 1 = p + q + 1 priem onder alle rijen ≤ X tegenover de basislijn 2/ln.
9. **Hypotenusa-priemen.** a = f² + b² = (p² + q²)/2 is voor de zeven rijen 17, 29, 89, 97, 109, 277, 241: alle priem. Stelling: ggd(f, b) = 1, dus elke priemfactor van a is
   ≡ 1 mod 4 (a is nooit deelbaar door 3, 7, 11, 19, 23, …). Census: fractie rijen ≤ X met a priem, tegenover 2/ln a en tegenover de verhoogde basislijn voor sommen van twee
   kwadraten; kans op 7/7 onder de censusfractie bij pq ≤ 230.
10. **Dualiteit plus/min.** De tweelingpuzzel "gegeven a = f² + b², vind f" is voor priem a polynomiaal oplosbaar (√−1 mod a via Euler-criterium, dan Euclides: Cornacchia);
    de echte puzzel "gegeven (f² − b²)², vind f" is ontbinden. Toets: de zeven rijen uit a terug, en een instantie met p, q van 100 cijfers (a van 200 cijfers, priem) in
    milliseconden, waar de n-puzzel onbereikbaar is. Zelfde twee getallen, één teken verschil, de ene kant triviaal, de andere ontbinden.
