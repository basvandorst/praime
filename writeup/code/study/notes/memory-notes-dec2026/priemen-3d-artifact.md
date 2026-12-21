---
name: priemen-3d-artifact
description: "Priemen in 3D" three.js artifact (40 shapes in 4 groups, Dutch); how variants are structured and where facts were checked
metadata:
  type: project
---
Artifact https://claude.ai/artifact/Wi7tpvtP7L8NZJfKqDqZQq "Priemen in 3D": 90 orbitable 3D prime shapes in 9 groups (as of 2026-12-11), Dutch text, each with a #id hash link. Groups V (10), H (10), H3 (10, ends with #etage Etagespiraal), and H4 (10, added 2026-12-11 for primes vs semiprimes: tweeetage, bruggen, semicil, semirace, trio, fermat, chen, chenhelix, erdoskac, ulam2).

Groups 5–9 (H5–H9, ids 41–90): combinaties, hoeken en graden, groter en kleiner, natuurkunde, wiskunde. Thumbnails render progressively. Number labels: dot-sized bubbles that appear only when zoomed in, each number once per view (user asked: number inside the dot, small, no sums/formulas, each prime once).

Each variant is {id,name,sub,params,text,cam,build(p),info,legend}; group 4 uses a lazy Ω/ω sieve `omega()` → OM/OW arrays up to NMAX=2M.

**Why:** the user keeps asking for variants on specific shapes (e.g. "#etage", then semiprimes vs one prime factor).
**How to apply:** read the live artifact, add a new array + thumbs nav, check every number in the texts with Python first, and render headless with ~/.cache/ms-playwright/chromium-1228/chrome-linux64/chrome --headless=new --screenshot (PIL is not installed). Related: [[kwadraatregel-project]] (the semiprime/(p+q)/2 link used in #fermat), [[tien-experimenten]].

Review 2026-12-11: 9 subagents reviewed all 90 variants (5 auto configs each + extras); fixes applied (alphaTest×opacity bug hid translucent points; races invisible → lead in radius; ζ zeros refined via Euler–Maclaurin to 1e-9 for t≤60; ~60 legends). Review tooling in scratchpad/review: render.mjs (one Chrome via CDP, flock'd render.sh, PAGE env override). Never run parallel Chromes: 2-core machine (load 40, 2 min/shot).
Separate artifact "Kwadratenverschil" https://claude.ai/artifact/XmKG8UCDoFAhWcpuYj7HsF: user's list a²−b² = odd squarefree semiprimes pq in order, a+b=q, a−b=p; built on same engine with V filtered to group 10.

Kwadratenverschil artifact (XmKG8UCDoFAhWcpuYj7HsF, v2, 2026-12-11): 7 variants (rooster, vier voeten, alle semipriemen, bogen, L-vorm, één of twee manieren, parabool) from scratchpad/review/nieuw/h10b.js spliced into scratchpad/kwadratenverschil.html. User expects each n visibly linked to a AND b (15→4,1; 119→12,5), not only to a+b. User also wants p·p (121, b=0) and even 2·q (122, half-integer a,b) included: 'all' checkbox. Click a dot = highlight (cur.pick). Label tag "text\u0001key" = same text, separate dedupe key (axes).

Ontbindingslijnen artifact (WwpYPKycMjKuqgGSfxHDd6, 2026-12-11): what the user "actually wants": ALL numbers, white = not prime, green = prime (dark stage forced in readTheme), lines n -> each prime factor with one line per repeat (16 = 2x2x2x2 -> 4 lines). 22 variants (v4): h11.js (8 base), h11b.js (7 more 3D), h11c.js (2D: kardioide, raster, poolspiraal, boogdiagram; 4D with rot4+spin4 rebuild: tesseract 2·3·5·7, delershyper, clifford). Filter param om (max Omega) added to all. Source of truth: scratchpad/ontbinding.html.

Priemgaten in 3D artifact (4SSAch7ZJdWGZRdVMsA2ZM, v3 = 36 variants, 2026-12-11; batch 3 in h12c.js: tunnel, landschap, verwacht, domino, draaihoek, lint, eindcijfers, parelsnoer, zeefval, mobius, knoop, pianorol (animated ones: tag null because labels use local coords); batch 2 in h12b.js: ulamveld, sacksbogen, gatenbol, veer, vullers, getallenkubus, driegaten, meerstaps, cramer, grotegaten, gatenrace, kikker (animated via userData.update, no rebuild)): user asked for a 3D variant of Priemgatengalerij where every gap between consecutive primes is its own visible object. 12 variants (group 12): blokken (rows, cube per gap, split over row ends), bogen (floor spiral, arcs lean out by size), wenteltrap, zesbanen, toren, wandeling, opvolgers (gap pair stacks), stapels, kroon, woud (records), gilbreath, honderdveld. Gap colour palette GP by size bucket (css --g0..--g8, --pg prime green), forced dark stage like Ontbindingslijnen; click a gap = highlight that size (param k). Source: session 227f9e8e scratchpad gaten/h12.js + build.py (splices into ontbinding.html; --test adds __V/__err hooks); render.sh there crops screenshots to #stage.
