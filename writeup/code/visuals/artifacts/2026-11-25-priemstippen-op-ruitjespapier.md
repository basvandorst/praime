# Prime dots on graph paper (Dutch: Priemstippen op ruitjespapier)

Page of 25 November 2026. Kind: short results page with one figure and a status list. Primes $p = a^2 + b^2$ are drawn as the lattice points $(a, b)$, and a wave is laid over the plane.

## What it shows

- The wave $\cos\!\big(4\,\mathrm{atan2}(b, a) - 2\pi\sqrt{a^2 + b^2} + \tfrac{\pi}{4}\big) > 0$ colours half the plane; the figure shows the lattice points within radius 42 and which of them, and which prime points, sit on the positive side.
- The pattern holds for all lattice points, and about 1.6 times more strongly for the prime points.
- By direction: along the axes more prime points sit on the wave; along the 3-4-5 direction the effect is half as strong and of opposite sign; along the 7-24-25 direction almost nothing. These three were predicted before being measured.

## Claims and numbers

- Counted on the primes to 20 million; the error of the count against the prediction is about 1.4 (in units of the predicted standard deviation).
- Pre-registered test on the primes between 30 million and 1 billion: the measured excess is $1.000 \pm 0.009$ of the prediction; along the Pythagorean directions $0.991 \pm 0.007$.
- Status: proved (the lattice pattern; the exact formula linking the prime count on the wave to a Hecke $L$-function; the extra axis points, via a theorem from the literature); nearly proved (the per-direction preference, which relies on one 1990 result known second-hand); measured only (the factor 1.6 persists; the behaviour between the named directions is open).

## Insights stated

- The wave is the real part of a Hecke character of weight 4 times a radial oscillation; the "prime" excess is the main term of its Hecke $L$-function, so the pattern is an explicit formula seen in the plane, not a coincidence.

## Relation to the repo

Hecke equidistribution facts in `../../../../FACTS.md`; the pre-registered run is in the study folder `../../study/`.
