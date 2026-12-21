---
name: getalregel-project
description: Overnight formula search (2026-12-05/06) for the puzzle 15→4, 21→5, 39→8, 55→8, 57→11; all work persisted in /home/bas/getalregel
metadata:
  type: project
---

Project started 2026-12-05 evening: find as many formulas/algebra ideas as possible for the mapping
15→4, 21→5, 39→8, 55→8, 57→11 (true rule: n = p·q, f = (p+q)/2). User wants prime-factor rules treated
as out of scope, prefers "no fake formulas" (few tuned constants, must generalize to hold-out semiprimes),
and wants everything documented on persistent disk, NOT /tmp (tmpfs). Max 2 subagents allowed.

Artifact (live tester page): https://claude.ai/artifact/SHoV2L74rGYmLWVbtJVg6W (source artifact/getalregel-tester.html).
Subagent output: agent_algebra.md (43 verified characterizations).
Location: /home/bas/getalregel — FINDINGS.md (main log, Dutch), code/ (enum.py, cenum.c, cenum2.c multi-target
enumerator, linfit.c, verify_real*.py), results/ (search outputs).

**Why:** user asked to run until at least 05:00 and document findings; they may want to resume or read results.
**How to apply:** continue appending to FINDINGS.md; hold-out set is 33,35,51,65,77,85,91,95,115,119.

Status 6 dec 2026 06:10 CET: nacht afgerond. FINDINGS.md begint met 'Eindoverzicht'. Artefact versie 4 (30 formules). Enumerators (≈8,2M uitdrukkingen) gaven 0 generaliserende gesloten formules; les: hold-out moet ook grote n bevatten (toeval8-casus). Geen processen meer actief.
Ronde 2 (6 dec 07:15 CET): gebruiker wil GEEN bekende technieken (Pell, Pollard, Kempner …) maar nieuwe formuleringen; artefact v5 heeft categorie 'nieuw' (7 kaarten: eerste herhaald kwadraat, cijfersommen alle grondtallen, cosinus-dubbelsom, veelhoeken in n-hoek, bitrijtjes, periode-2 grondtal, eenheidswortels). Favoriet: 'kwadrateer tot een rest herhaalt' = f.
Subagent-limiet: max 3 tegelijk (gebruiker, 6 dec 08:10).
Ronde 3 (6 dec 07:50–11:00): tester v18 (43 kaarten; grens 1e12 via BigInt; wortel-c met Jacobi-filter + kubus, 13 "nieuw"; wortel-c-botsing ~√n tot 1e11; driehoeksregel; spoor- en roosterpaneel). LET OP: gebruikerstijd = CET = UTC+1; controleer `date -u`, schat geen tijden (Ronde-3-stempels liepen 2 u voor).. Nieuw door redeneren: tweede herhaling geeft p; roosterbeeld; machtsbotsing (k^e, 90% van de n in ~½√n stappen). Agents: review_ronde2.md (I-kaart numeriek gefixt), agent_bases.md (elfproef, wortelsplitsing, structuurstelling), agent_events.md.
6 dec 09:30 CET: √n-grens voor botsingsregels vastgelegd (FINDINGS 09:30); gebruiker wil geen bekende technieken (zeef/ECM/NFS) als antwoord; code/zeef.py bestaat alleen als referentie (50 cijfers in 44 s).
6 dec ~10:10 CET: RAPPORT_herhaling.md en RAPPORT_ideeen.md (antwoorden op 3 onderzoeksopdrachten van de gebruiker). Beste methode nu: t-botsing (t_k = r_k²+r_k, ggd(r_k−r_j,n)), ~√n stappen, 1 opzoeking/stap; tester v19 (44 kaarten).
RAPPORT_creatief.md (derde opdracht). Tester v20. Drie rapporten + FINDINGS vormen de deliverables van 6 dec.
6 dec ~10:45: idee 20 → cykelbotsing (= Pollard rho; 30 cijfers 3 s, 32 cijfers 34 s); floor-som-formule met √n-evaluatie (tester v21, 45 kaarten). Gebruiker: 'no existing methods, no sieve, formula logic'. Sessie onderbroken ~10:50, logs aangevuld 11:45.
6 dec 11:50: tester v22 (46 kaarten) incl. cykelbotsing (idee 20). Schaalbaarheidsladder in FINDINGS 11:50; eindpunt binnen de regels = n^(1/4).
