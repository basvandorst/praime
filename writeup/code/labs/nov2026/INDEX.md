# Lab and agent folders of November 2026

Moved here on 21 December 2026 from the former scratch area outside the repo. Copied as they were, except screenshots (`shots/`), `*.bak*` copies of pages and Python caches. Nothing in here is a write-up; the finished results live in `writeup/code/mersenne/`, `writeup/code/riemann/` and `writeup/code/study/`. This index says what each folder was for and where its result went.

## Page labs (the interactive prime pages, `writeup/code/mersenne/prime*.html`)

| Folder | What | Result in the repo |
|---|---|---|
| `prime2-lab/` | Build lab of `prime2.html` (layout patterns): `lx.js` + `gen*.json`, backtests, diffraction images, `ulam1023.npy`, `round6/` weight matrices | `../../mersenne/prime2.html`, `../../mersenne/strategies/ten/` |
| `prime3-lab/` | Build lab of `prime3.html` and the `tour/` section drafts (sections 20-55, validation notes), census outputs | `../../mersenne/prime3.html`, `../../../MERSENNE.md` |
| `prime38-lab/` | Lean/RH page lab: `data38.json`, `weil_ref.json`, `published.json`, tube checks | `../../riemann/lean/` |
| `prime39-lab/` | Fibonacci pseudoprime page: `ref39.py`, `fibpsp_1e+08.txt`, indices | `../../mersenne/strategies/ten/gears/fibself/` |
| `prime40-lab/` | Gap stacks page: `ref40*.py/json`, probes | `../../mersenne/strategies/ten/gapstacks/` |
| `prime41-lab/` | Gap heap page: `prime41.{v1,physics}.html`, probes | `../../mersenne/strategies/ten/gapheap/` |
| `prime-zero-decoder/` | Zeta-zero decoder tests for `prime.html`: zero tables (`zeros*.txt`, `.npy`), `lam_coef.txt`, `bench/` | `../../riemann/prime.html`, `../../riemann/certified/` |
| `fibcheck/` | Fibonacci pseudoprime lists to 10^6 and 10^8 | `../../mersenne/strategies/ten/gears/fibself/` |
| `polysearch/` | Prime-generating polynomial search: shape and base tables (`base*.json`, `shapes72.json`), `g1*` runs, `cal*.txt` | `../../study/polys/` |

## Agent folders of the seven-lines study (`STUDY.md`, `LOGIC.md`, 22-23 November 2026)

| Folder | What | Repo counterpart |
|---|---|---|
| `study-review*/` (1-35) | Adversarial review rounds of `STUDY.md`, each with its own code and `.out` files | `../../study/review*/` holds the versions that were taken over; 17, 18, 27, 33, 35 exist only here |
| `review-logic*/` (1-6) | Review rounds of `LOGIC.md` (`logic_v1.md`, `logic_v2.md`, identity checks) | `../../../LOGIC.md` |
| `skeptic-A/`, `stress-B/`, `rebuild-C/`, `null-D/` | The four parallel checks of the three-layer law: sceptic scan, stress test to 10^12, rebuild from data, null tests with fakes | `../../study/skeptic/`, `stresstest/`, `rebuild/`, `nulltest/` |
| `agent-tubes/`, `agent-finiteY/` | Tube constants and finite-Y envelope checks | `../../study/` rounds of 22 November |
| `start_logic.txt` | Time stamp of the LOGIC.md review start | |

The scratch copies and the repo counterparts differ in small ways (extra `.out` files, later edits in one or the other). Where they differ, the repo counterpart is the version the write-ups cite.
