# Number filter (Dutch: Getallenfilter)

Page of 28 November 2026. Kind: interactive experiment. Twenty variants of an iterative rule send a number through a chain of steps until it stops; the rules are drawn from the three layers of the prime distribution described in the repo's logic note (local: sieve, residue classes, twins, $k$-tuples, polynomials; archimedean: density $1 / \ln n$; spectral: zeta zeros). The result table (variant, whether it stops, end number, step chain) is generated at run time.

## What it shows

- A table of 20 rows: each variant applies its rule repeatedly and the page shows whether the chain stops and at which number.
- Machinery in the page: sieve to 5,000,000, deterministic Miller-Rabin with bases up to 37, a big-integer limit of $10^{3000}$, 30 zeta zeros for the spectral variants, and a budgeted Pollard-Brent rho for the variants that need a smallest prime factor (incidental, not the subject).
- The page links the repo's logic and study notes as its source for the three layers.

## Claims and numbers

- The variant definitions and their end numbers were not transcribed; the page is an experiment, with no claim beyond "these rules stop or do not stop on these inputs".

## Insights stated

- The three layers can be turned into concrete filters, and only the local layer gives rules that terminate predictably; the spectral rules with 30 zeros are too noisy to act as a filter.

## Relation to the repo

Layer map: `../../../../LOGIC.md`; the study behind it: `../../../../STUDY.md`.
