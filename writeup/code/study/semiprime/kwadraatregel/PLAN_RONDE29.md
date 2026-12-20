# Plan ronde 29 — 10 ideeën, voortbouwend op ronde 28 (ochtend 7 dec 2026)

Status: UITGEVOERD (alle 10 ideeën; daarna gestopt op verzoek van de gebruiker, 7 dec 2026 ~06:15 UTC)

Zelfde werkwijze en testsets als PLAN_RONDE19.md. Bouwt voort op: M4RI-algebra maakt F × 2 rendabel (28.3); relatie-opbouw in C (28.2); bit-parallelle
hyperbool 7–10× (28.5); kruiscovariantie lagen × rest echt en open (28.6); positionele hazard orde 5–8 (28.8); c₂, c₃ gesloten (28.9); Riemann-nulpunten in
S(x) (28.10). RSA-100-run: 22 500/30 024 relaties bij 38 476 s (achter op de kwadratische fit; einde ≈ 08:00–08:30 UTC).
Code code/r29_XX_*.py/.c, uitvoer results/r29_XX.txt, samenvatting ≤ 3 zinnen in scratchpad r29_pXX.md. Geen numpy. Bekende theorie benoemen;
mislukte claims eerlijk.

## Front 1 — slot op de pagina
1. **Slotsectie "gebogen assen" publiceren.** Voeg aan gebogenassen_artifact.html een sectie "Slot (rondes 19–28)" toe met: de exacte strookbreedte
   w = W/(2(a_max² − a_min²)), γ(α), de twee optima (globaal (b², a²), lokaal (ln p, ln q)), MDL-gelijkheid, de makerlijn ln f = ¼ ln n + ln cosh θ met de
   7 rijen en de 26 RSA-getallen, en de eerlijke conclusie (0 bit over f); één inline-SVG met (b², a²)-strook en (ln n, ln f)-lijn naast elkaar; republiceer
   naar https://claude.ai/artifact/BUohN8DBhg6riiHpvzj6zq (eerst `read`, dan publish met die url). Getallen alleen uit results/r19_*…r28_*.

## Front 2 — goedkoopste f
2. **v3 = v2 + M4RI + F × 2.** Integreer code/r28_03_gf2_c.c (na gestructureerde voorreductie) in siqs_v2.py als algebra-optie en draai 60, 66, 72 cijfers
   met F × 1 en F × 2 (één run elk, ≤ 60 s per run): gemeten zeef- en algebratijden, factor gecontroleerd; herziene RSA-100-projectie met de echte F × 2-zeefwinst.
3. **RSA-100: fit bijstellen en vertraging verklaren.** Alle meetpunten uit results/siqs_rsa100.txt: waarom vlakt de kwadratische groei af (gecombineerde
   relaties: verjaardagsmodel verzadigt als partiëlen de bakken vullen?); nieuw model (bv. comb = B·(1 − e^{−partieel/B})-vorm) en nieuwe eindtijd;
   verwachte Gauss-tijd met de oude dichte Python-eliminatie (30 024 × 30 000); check-script klaar.
4. **Fasediagram met bit-parallelle hyperbool.** Beeld 14 opnieuw met hyperbool 0,16 ns/stap (28.5) en rho/ECM/SIQS uit 22.6/26.4: de haarlijn wordt 3×
   breder; hoeveel procent van alle semipriemen per cijferlengte valt er nu in (N₀-wet 17.10 met K ∝ √versnelling)? Oude versie bewaren als 14_fasediagram_v2.png.
5. **Bodem van de ladder: alle f in het veld en tot 3·10⁵ in ns.** Snelste manier om f voor álle 13 861 veldstippen en alle 52 682 semipriemen ≤ 3·10⁵ te
   berekenen: kleinste-priemfactor-zeef (16.2: 70 ns/f), bit-parallelle hyperbool per getal, proefdeling met wiel, rho; totale tijd en ns per f in C;
   welke wint collectief en welke individueel, en bij welk aantal vragen kantelt het (16.2 zei 70 %)?
6. **DLP met de C-pijplijn opnieuw.** Modus C (twee grote priemen) tegen B op 66 cijfers met relatie-opbouw in C (28.2) en MR-cofactortest (25.2):
   rel/s en kwadratische opbrengst; wordt DLP nu netto positief? Zo nee: hoeveel kandidaten per polynoom zouden nodig zijn (break-even)?

## Front 3 — structuur in het veld
7. **Kruiscovariantie via nulpunten getoetst.** Hypothese: de positieve covariantie lagen × rest (28.6) komt uit de expliciete formule — alle lagen delen
   dezelfde oscillaties x^{ρ}/ρ op schalen x/p. Simuleer priemtellingen als li + Σ_γ (30 nulpunten) oscillatie (zonder ruis) en bereken de covariantie tussen
   laag 3 en rest (p > 97) voor H = 10³ … 10⁶; vergelijk teken, grootte en H-afhankelijkheid met de meting (+0,13 bij 10⁵, +0,4 bij 10⁶).
8. **Schaal van de kruiscovariantie.** Meet corr(laag p, rest) fijnmazig voor H = 10³ … 10⁷ en voor x-bereiken 10⁸, 10⁹, 3·10⁹ (C-zeef): nulpunt H* waar het
   teken wisselt, maximum, en schaling van H* met x (ln x? x^α?); idem voor lagen p = 3, 5, 7, 11 apart.
9. **Klasse-afhankelijke staarthelling.** Uit de positionele hazard van orde 8 (28.8) per restklasse mod 30 de voorspelde staarthelling per klasse afleiden
   en vergelijken met de gemeten 1,14–1,48 × ρ/2; is de spreiding tussen klassen een gevolg van de 3- en 5-vouden op posities m+2, m+4, …?
10. **Asymptotische reeks van S(x) tot derde orde.** Met D₁∞, c₂, c₃ (27.9, 28.9) de volledige reeks S(x) = (x/L)Σ_k a_k(ln ln x)/L^k tot k = 2 (en de
    k = 3-term schatten); vergelijk tot 5·10⁹ met de C-telling (fout per decade), geef S(10^k) voor k = 10, 20, 30, 50, 100 met foutmarge en de klasse-0-fracties.
