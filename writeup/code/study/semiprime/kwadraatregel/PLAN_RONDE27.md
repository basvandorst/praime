# Plan ronde 27 — 10 ideeën, voortbouwend op ronde 26 (nacht 6–7 dec 2026)

Status: UITGEVOERD (alle 10 ideeën, zie BEVINDINGEN.md Ronde 27)

Zelfde werkwijze en testsets als PLAN_RONDE19.md. Bouwt voort op: de makerlijn ln f = ¼ ln n + ln cosh θ (26.1); siqs_v2 met kleine-priem-variatie
(26.2); Python-ECM 20× (26.4, 26.5); ruiten = 165 × tweelingen (26.6); gatstaart half verklaard (26.7); D₁ (26.8); lange dracht (26.9).
Code code/r27_XX_*.py/.c, uitvoer results/r27_XX.txt, samenvatting ≤ 3 zinnen in scratchpad r27_pXX.md. Geen numpy. Bekende theorie benoemen;
mislukte claims eerlijk.

## Front 1 — de makerlijn
1. **De makerlijn als voorspeller en als toeval.** Fit ln f = α ln n + β op de 5 makerrijen (en op 7): α, β exact; voorspel 1225 (→ 6?), 3025, 3249 en de
   91 controlegetallen (p < q < 50): hoe vaak rond(e^β n^α) = f, tegen ⌈n^¼⌉ (4/5, 36/91)? Toevalstoets: voor 10⁵ willekeurige vijftallen semipriemen
   met dezelfde m-groottes (m ≤ 230) de verdeling van |ρ| in (ln n, ln f); P(|ρ| ≥ makerwaarde); hetzelfde voor vijftallen met d = 0 (makermodel 17.10).
2. **Het profiel van de strook.** Verdeling van ln cosh θ (de hoogte boven de lijn) voor alle oneven semipriemen ≤ 3·10⁵ per m-decade: percentielen,
   mediaan, en het aandeel onder de d = 0-grens ln cosh θ < ln(1 + 1/√m)…; waar zitten de 7 rijen (percentiel per rij); schaalwet van de mediaanhoogte met m.

## Front 2 — goedkoopste f
3. **72 cijfers met siqs_v2.** Eén run op het 72-cijferige getal van siqs_schaal (eerder 73,7 s) met de geïntegreerde v2 (skip 256, resieve 4096, struct-Gauss/Lanczos):
   gemeten factor, controle p·q = N; herziene fit t = C·L_N[½, c] over 48–72 cijfers en RSA-100-schatting (vergelijk 8,2 u).
4. **F en M opnieuw met v2.** Nu de algebra goedkoop is (Lanczos): raster F ∈ {×1, ×1,5, ×2}, M ∈ {×½, ×1, ×2} op 60 cijfers met siqs_v2 (≤ 9 runs, totaal < 60 s);
   nieuw optimum en extrapolatie naar de RSA-100-parameters; verwachte winst t.o.v. F = 30 000.
5. **Polynoomlus in C.** Prototype: K polynomen per ctypes-aanroep (Gray-code-wissel, wortelupdate, zeef, scan in C; alleen kandidaten terug naar Python);
   meet de Python-rest (16 % in 25.3) vóór en na op 60 cijfers; rel/s-winst en nieuwe RSA-100-schatting.
6. **Beslisregel 60–84 cijfers.** Met Python-ECM-kosten (26.4) en de v2-SIQS-tijden (60: 3,6 s, 66: 10,7 s, 72: idee 3, 78/84 geschaald): optimale ladder
   over de echte p-verdeling voor willekeurige semipriemen van 60–84 cijfers; verwachte winst op altijd-SIQS; voor gebalanceerde (RSA-)getallen expliciet 1,0.

## Front 3 — structuur in het veld
7. **Exacte autocorrelatie-identiteit.** Bewijs en controleer: voor het veld (priemen 3 … 997) is het aantal stippenparen met verschuiving (Δa, Δb) exact
   N_p(Δa − Δb) · N_q(Δa + Δb) met N(h) het aantal priemparen met verschil h binnen de grens, gecorrigeerd voor de randen a ≤ 500 / p < q; alle verschuivingen
   |Δ| ≤ 12 exact; daarmee de "0–4 %" van 18.4 herleid tot randeffecten.
8. **Markov-hazard mod 30.** Model de gatverdeling van semipriemen als Markov-keten op de restklasse mod 30 (of mod 3) met overgangs-hazards uit de data
   (gemeten per klasse tot 3·10⁹ met de zeef van 26.7); reproduceert dat de volledige staarthelling 1,31–1,46 × ρ/2, of blijft er afhankelijkheid over?
9. **D₁ in gesloten vorm.** Bepaal D₁ (26.8) numeriek op 4–5 cijfers via het li-model tot 5·10⁹ en toets kandidaten: combinaties van M (Mertens), γ, ln 2,
   Σ_p ln p/(p(p−1)), Σ_p 1/(p(p−1)), Σ_p ln(1 − 1/p) + 1/p …; geef de beste identificatie of zeg eerlijk dat er geen is.
10. **Lange dracht uit lagen.** Voorspel de semipriem-variantie bij H = 10³ … 10⁶ uit de laagontbinding (20.8): Var = Σ_p Var_priem(H/p) + kruisco variantie,
    met Montgomery–Soundararajan voor elke laag; vergelijk de voorspelde helling β met de gemeten 0,014–0,023 per e-voud (26.9); welk deel is lagen, welk deel
    kruisterm?
