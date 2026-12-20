# Plan ronde 16: tien nieuwe richtingen (6 december 2026)

Status: UITGEVOERD op 6 dec 2026 (5 agenten); alle tien getest, resultaten in BEVINDINGEN.md "Ronde 16" en results/r16_*.txt (elk < 30 s, idee 10 27,5 s).
Elk idee < 30 s. Niet herhaald: alles uit rondes 1–15 (hyperbool, Fermat, zeta, wet, dynamica, ggd, klassen, fasediagram, Cornacchia, …).

1. **Vier-priemen-model en b-permutatie.** De vijf makerrijen zijn precies de paren uit {3,5,7,13} min één (35). De b-waarden 1,2,5,4,3 zijn een permutatie van 1..5
   en het weggelaten paar 35 heeft b = 1, het enige dubbele b. Bovendien Σf = 36, Σb = 15, Σ√n = 231, Σf² = 286, Σb² = 55 (allemaal figuratief) en Πf = (5!)².
   Toets: kansen van deze toevalligheden onder willekeurige 5-rijen-sets; welke andere 4-priemsets geven een distinct-b-vijftal; voorspelling voor rij 6.
2. **Collectief versus individueel.** Eén zeef berekent f voor álle semipriemen ≤ N in O(N) totaal: de puzzel is alleen in isolatie moeilijk. Meet ns per semipriem bij N = 10⁷,
   vergelijk met hyperbool/proefdeling per instantie, bepaal vanaf hoeveel vragen in [N/2, N] bulk wint.
3. **Congruente getallen.** Is √n = pq de oppervlakte van een rationale rechthoekige driehoek? Tunnell-telling A(m) = #{2x²+y²+8z² = m}, B(m) = #{2x²+y²+32z² = m}
   (A = 2B ⇔ congruent, onder BSD). Zeven rijen + gat 35 + 91 controles; correlatie met p, q mod 8, f, b; expliciete driehoek waar vindbaar.
4. **Pell-signatuur.** Veralgemeen f² − D·b² = m. D < 0 met klassengetal 1 (D = −1, −2, −3, −7): polynomiaal (Cornacchia-type). D > 0 (Pell): twee inequivalente
   oplossingen leveren de ontbinding (Euler-type), dus zo hard als ontbinden. Toets: D = −2, −3 op 100-cijferige a in ms; D = +2: uit twee oplossingen p, q terug op 98 getallen.
5. **RSA-100 in puzzelcoördinaten.** f, b, r = q/p, d = f − ⌈√m⌉, benodigde b-bits, fase, voor RSA-100 (product gecontroleerd) en 50 willekeurige 512-bit RSA-achtige moduli;
   verdeling van r voor gelijk-bits priemen (r ∈ (1,2): altijd hyperboolfase, toch b ≈ 0,1·√m).
6. **Derde fase: rho en p−1.** Pollard–Brent-rho en p−1 in C naast de hyperbool; kruisingswet hyperbool-stappen b²/(2√m) < √p ⇔ q/p < 1 + c·m^{−1/8}.
   Fasediagram opnieuw met drie methoden op regimes A–D; waar blijft de hyperbool winnen?
7. **Orde-index.** ord_m(a) | λ(m) = (m − 2f + 1)/ggd(p−1, q−1). Index I(a) = φ(m)/ord_m(a); gegeven de orde kost de puzzel I(a) + 1 stappen (f = (m+1−r·t)/2, t = 1, 2, …).
   Verdeling van I(a) over willekeurige a voor 98 getallen en m ~ 10⁶–10⁹; ord_m(2) voor de zeven rijen.
8. **Herkomst (web).** Zoek op internet/OEIS naar "225 441 1521 4225 8281" (en 15 21 39 65 91): bestaat de puzzel, wat is het bedoelde antwoord, klopt 1225 → 6?
9. **Vier kwadraten.** Jacobi: r₄(m) = 8σ(m) voor oneven m, dus f = (r₄(√n)/8 − √n − 1)/2: f telt roosterpunten op de 3-sfeer met straal n^¼. Brute-force telling op 98 getallen;
   ook r₈ = 16σ₃ en Hurwitz-quaternionontbindingen.
10. **Formule-census.** Tel alle korte uitdrukkingen in n (constanten 1–4, √, ⁴√, ⌊⌉, +−×÷ mod, ≤ k knopen) die de vijf makerrijen exact passen, dan 7 rijen, dan 98 getallen:
    hoeveel schijnformules passen vijf punten? Kwantificeert onderbepaaldheid van de puzzel.
