---
name: siqs-rsa100-project
description: "Bas' SIQS-factorisatieproject (C+GMP+OpenMP) in /home/bas/siqs, gericht op RSA-100; machineprofiel en geleerde tuning"
metadata:
  node_type: memory
  type: project
  originSessionId: 23fc7530-c60d-485c-967c-0f30b3459ece
  modified: 2026-12-19T12:19:54.021Z
---

Project: zelfgeschreven SIQS (quadratic sieve) in C + GMP + OpenMP, map `/home/bas/siqs/`
(versies `ultimate_siqs.c` v1, `siqs_v2.c` bucket-sieve, `siqs_v3.c` 2LP cycle-graph).
De gebruiker plakt steeds een nieuwe, vaak afgekapte versie; Claude maakt het ontbrekende staartstuk af.
Doel (gestart 2026-12-19): RSA-100 factoriseren; logs `rsa100_v3.log` in die map.

**Why:** machine is krap: 2 cores, 3,8 GB RAM, en een `meilisearch`-dienst draait permanent mee (~25 % CPU, 850 MB).
Gemeten 2026-12-19: factorbasisgrens B is de hoofdknop (B=650k → 2,5M gaf 5,7× meer opbrengst op RSA-100);
dichte GF(2)-Gauss met `hist` past niet in RAM boven ~70k kolommen → getransponeerde Gauss zonder hist gebruiken.

**How to apply:** nieuwe versies eerst testen op 40/55/70-cijferige semipriemen (gen-script met Miller-Rabin in Python),
dan pas RSA-100 starten met `nohup setsid`; CLI-overrides (B, M, slack, lp_max, lp2_max) zitten al in v3.
