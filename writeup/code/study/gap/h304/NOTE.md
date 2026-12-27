h304 - section 349. Delta mod 2 via |S| parity.

Verdict: Delta's VALUE is consumed; the parity does not suffice. Dead at step 1
of the directive, so steps 2-4 are reported only as bounded side checks.

Files
  vlib.py        exact piece machinery (ints + Fractions, no floats)
  main.py        400 pieces at 10^8, 10^10, 10^12  -> main.json
  heldout.py     200 pieces at Y = 4836291750643   -> heldout.json
  firstpiece.py  the P6 post-mortem: c = Y - isqrt(Y)^2 controls the
                 first-piece effect                -> firstpiece.json
  sanity.py      three-piece check of the identity and the Delta+2 shift

Registration: PREDICTION.txt 19:28:10 UTC, VERDICT_BEFORE_HELDOUT.txt 19:30:07
UTC, both hashed in REGISTERED.sha256 before the runs they govern.

Clauses: P1 upheld but a near miss held out (phi -0.1300 vs band 0.15, 1.84 s.e.).
P2, P3, P4, P5 upheld. P6 FAILED held out (1.17x vs registered >= 2x); cause
found and reported - 334's first-piece effect needs c = Y - x0^2 = o(x0), and
10^(2k) are perfect squares with c = 0.

Not done: no primary-source reading; no attempt on |S| beyond the one cheap
predictor, since item 1's failure makes |S| moot whatever its cost.
