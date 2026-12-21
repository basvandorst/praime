---
name: n3233-artifact
description: "3233 = 53 × 61" artifact — 20 three.js views of one semiprime (RSA textbook n), built on the Ontbindingslijnen engine
metadata:
  type: project
---
Artifact https://claude.ai/artifact/5Qg3xtXf5LWj6zfK6Y1gmF (v1, 2026-12-11), Dutch. User asked to see 3233 in Ontbindingslijnen (only #poolspiraal goes past 1000), then "20 more visuals" for 3233 = 53 × 61.

Group 13 (H13): rechthoek, verschil (57²−4² animated), fermat, klokken, kammen, tandwielen, torus (CRT, morph vel→torus), rsa (e=17, d=2753), machten, ordes, rho, wortels (794, 2439), gauss (32²+47², 23²+52²), ulam, sacks, buren, hyperbool, zeeftoren, lissajous, jacobi. Colours: 53 cyan --p53, 61 orange --p61, 3233 red --n33.

Source: session 2751c875 scratchpad n3233/{h13.js,build.py,facts.py,render.mjs}; build.py splices h13.js into the Ontbindingslijnen source ontbinding.html (see [[priemen-3d-artifact]]). All numbers in the texts were checked in facts.py first.
**Why:** the user keeps making spin-offs on one engine.
**How to apply:** edit h13.js, run build.py (--test for the render hooks), render with render.mjs (one Chrome at a time), and republish n3233.html to the same URL.
