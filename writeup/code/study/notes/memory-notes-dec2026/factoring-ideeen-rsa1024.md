---
name: factoring-ideeen-rsa1024
description: Validated exploration of factoring ideas (rho/ECM/Coppersmith forests) and why none reach RSA-1024
metadata:
  node_type: memory
  type: project
  originSessionId: 5720ae13-9555-4c38-aede-29f482713126
  modified: 2026-12-14T10:48:51.011Z
---

Verkenning (dec 2026) van factorisatie-ideeën n=p·q, aansluitend op de "polyboom"-intuïtie van de gebruiker (combinatie van polynomen met verschillende startparams). Alles pure-Python gevalideerd op klein formaat via subagents, daarna doorgerekend naar RSA-1024.

Gevalideerde bevindingen:
- **ECM-krommenbos**: slaagkans stapelt als 1−(1−q)^k (gemeten). Factorgrootte-wapen, caps ~50–80-bits factoren.
- **Gepoolde rho** (van Oorschot–Wiener, zelfde c + distinguished points, gcd op verschillen): totaal werk ≈ √(πp/2) ongeacht m → m machines ≈ m× sneller. Best-of (verschillende c) = alleen variantie (√m), verspilt werk. Detectiekost blijft O(p).
- **Coppersmith known-high-bits**: werkt; echte frontier ~55% bits bekend (niet 50%, eindige-dim-verlies). "Gok de top-bits zelf"-ladder is ~10^5× slechter dan rho → halverings-droom faalt.

RSA-1024 (512-bits factoren) kosten: rho 10^77, ECM 10^28, Coppersmith-ladder 10^77, GNFS 10^26 (enige subexponentiële, maar 10^2–10^6× boven publiek record RSA-250 van 2020). **Geen polyboom-idee komt in de buurt; alleen GNFS of quantum/Shor wijzen richting RSA-grootte.**

Echte frontiers voor "baanbrekend": GNFS-polynoomselectie (= polyboom als selectie-laag vóór de zeef), Coppersmith-grens verlagen (partiële-lek-aanvallen), Shor (wacht op hardware). Aangeboden vervolg: mini-GNFS op klein getal bouwen.

**Vier "buiten de paden"-routes gemeten (dec 2026), artifact https://claude.ai/artifact/4VVdyxRP3CmQiHrJgvmJCi:**
1. **Spin-glas/annealing** (energie |n−p·q|, D-Wave-stijl): werkt t/m 16-bits factoren; stappen 1761→18418→74715→3,19M→29,56M voor b=8..16 → fit ~1,75× kost per spin → RSA-1024 ~10²⁶⁷. Muur = glasachtig landschap, geen gradiënt.
2. **Schnorr's roosterfactorisatie** (LLL-geoogste gladde relaties, de "RSA destroyed"-claim): mechanisme werkt (101·103 gefactoriseerd via 25 relaties), maar opbrengst/LLL-call stort in 0,40→0,23→0,067→0,00 bij 14/20/27/34 bits. Verslaat GNFS nooit.
3. **ROCA** (CVE-2017-15361): de ENIGE echte RSA-1024-breuk in het wild. p=k·M+65537^a mod M → p mod M in kleine ondergroep → zoekruimte stort in (2⁵⁸→5,7×10⁷, winst 5×10⁹, hersteld in test). Alleen structurele Infineon-sleutels; detecteerbaar uit N.
4. **§19 √x-localisatie op N = Pollard rho**: gemeten stappen ≈ c·√p, c≈0,78 stabiel over 14..30-bits factoren → RSA-1024 c·2²⁵⁶≈10⁷⁷. Autocorrelatie van a^x mod N: C(√r)=0 → geen substructuur op √r, geen √(√p)-afkorting.

5. **Kettingbreuk-/kwadratische-vormen-factorisatie** (CFRAC-kern, A²≡(−1)^k Q_k mod n, wacht op kwadraat-Q): correct, schaal stappen/n^0,25 ≈ constant (~1) over 18..34-bits factoren → óók n^1/4, totaal andere wiskunde dan rho, zelfde 10⁷⁷. Bewijst: n^1/4 is UNIVERSEEL voor structuur-vrije methodes.
6. **ACD** (approximate common divisor, SDA-rooster): tweede echte zwakte naast ROCA. x_i=p·q_i+r_i, verborgen bijna-gedeelde p uit lage-entropie-RNG; exacte batch-GCD faalt maar rooster herstelt p onder scherpe ruisdrempel (p=24b, x=60b, 8 samples: herstel t/m ρ=18 bits, faalt bij ρ=20).

Meta (artifact v2, 6 routes): twee categorieën. Structuur-vrij → n^1/4 (rho+CF, verschillende wiskunde) of slechter (annealing exp, Schnorr instort). Entropie-lek → echt gebroken maar niet-algemeen (ROCA-structuur, ACD-bijna-deler). Geen algemeen alternatief voor GNFS/Shor. n^1/4 is de universele muur. Scripts (ephemeer): anneal_factor.py, anneal_scale.py, schnorr.py, schnorr_scale.py, roca.py, ctT_factor.py, cf.py, acd.py.

Sluit aan bij [[prime-polynomial-project]] en de overige priem-projecten. Code stond in session-scratchpad (ephemeer, /tmp/claude-1000/...): ecm.py, rho.py, coppersmith.py.
