# Visual pages (sources)

Sources of two published pages of 10–11 December 2026. Moved here from /home/bas/priemgaten and /home/bas/priemen3d. Both pages are in Dutch.

## priemgaten/ — Priemgatengalerij

https://claude.ai/artifact/P1bSb4zUzp3FJ6jcfQrzA3 : 20 prime-gap visuals on canvas, with a live sieve to 10⁷ in the page and a C sieve (gapstats.c) to 10¹¹ for the tables.

- priemgatengalerij.html: the published page; app.js its script; build.py splices data.json into the page.
- gapstats.c, stats.py: produce hist.txt (gap histograms per decade) and records.txt (maximal gaps to 4.3·10¹⁰: 1→2, 2→3, 4→7, …, 464→42652618343).

## priemen3d/ — Priemen in 3D (first version)

https://claude.ai/artifact/Wi7tpvtP7L8NZJfKqDqZQq : three.js shapes of the primes; this folder holds the first 10 variants plus helix variants and group 3 (the live page later grew to 90 variants in 9 groups; the sources of those later groups and of the spin-off pages Kwadratenverschil, Ontbindingslijnen, Priemgaten in 3D and 3233 = 53 × 61 lived in session scratchpads and are lost).

- priemen3d.html: the page; app3d.js, helix_variants.js, group3.js: variants ({id, name, sub, params, text, cam, build(p), info, legend}); build3d.py: build; smoke.js: smoke test.
- Render headless with Chromium (`chrome --headless=new --screenshot`); one Chrome at a time on this 2-core machine.

Other visual work in the repo: writeup/code/mersenne/prime*.html (MERSENNE.md), writeup/code/riemann/prime.html, and the semiprime galleries in writeup/code/study/semiprime/kwadraatregel/*_artifact.html (SEMIPRIME.md).
