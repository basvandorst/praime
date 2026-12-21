# RSA-1024: the wall and the weaknesses (Dutch: RSA-1024: muur en zwaktes)

Page of 13 December 2026. Kind: interactive briefing, poster style. Factoring content, summarised abstractly here. It explains why a correctly generated 1024-bit modulus holds, and which key-generation mistakes make one fall.

## What it shows

- A log-scale "cost wall" chart of the number of basic operations each classical method needs for a 512-bit factor, with a line for what is feasible today; only the number field sieve comes near, and sits just above the line.
- A triage ladder from the cheapest weakness checks up to the sieve, each rung labelled "breaks a weak key" or "the wall".
- Four demonstrations on weak 1024-bit keys (close primes, a shared prime across keys, a small private exponent) that fall at once, against a strong key that passes every check and lands on the wall.
- A note on the one polynomial-time method, which waits on hardware that does not yet exist.

## Claims and conclusions

- For a correctly generated RSA-1024 key no method outside the sieve is anywhere close, and that is proved ground, not a matter of more computing power.
- In practice such keys fall only through weak generation (near or weak primes, shared factors, a small exponent, leaked bits), and those weaknesses break instantly regardless of the key size.

## Insights stated

- The wall is a theorem, not a hill: every structure-free method is bounded by the size of the smallest factor.
- The page is explicitly educational and defensive: understand why strong RSA holds and check your keys against the known weaknesses.

## Relation to the repo

Companion of the "off the beaten track" page of 14 December; study material under `../../study/semiprime/`.
