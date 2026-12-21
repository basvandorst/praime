# Curved axes (Dutch: Gebogen assen)

Page of 7 December 2026. Kind: static SVG report. Factoring-adjacent (semiprimes $m = a^2 - b^2$, a few puzzle rows and RSA numbers); benign.

## What it shows

- Sixteen axis transformations tested on a path of 100 line segments, 1807 list points and seven puzzle rows, each scored by a correlation $|\rho|$: the question is which change of axes makes the semiprime relation a straight line.
- Answer: no single straight line fits the whole series, because a product has two degrees of freedom $p, q$. Squaring both axes turns each hyperbola $a^2 - b^2 = m$ into a line $y = x + m$ (path $|\rho| = 0.997$); the log axes $(\ln p, \ln q)$ win on local straightness; a transform puts the puzzle rows on $y = x$.

## Claims and numbers

- Closing table: $\alpha = 2$ is the only power giving straight parallel edges; isotone regression overfits; by a Pexider argument the hyperbolas and the $p$-lines cannot both be straight with separable axes. The seven puzzle rows lie near one line in $(\ln n, \ln f)$ with slope about $\tfrac14$; 26 RSA numbers lie on the same lower line ($|\rho| = 0.9999985$, slope $\tfrac12$).

## Insights stated

- Straightening the picture is a change of coordinates, not a shortcut: the two free variables cannot be forced onto one line without losing the other family.

## Relation to the repo

Part of the semiprime series; study material under `../../study/semiprime/`.
