# h278 — adversarial referee of Theorem B (section 319)

Directive: referee the proof, not the phenomenon (the parent had already verified
|W|^2 = q^n exactly at (3,3), (5,2), (3,4), (7,2), (3,5) with its own cyclotomic reduction).

Verdict: **MINOR REVISION**. The cascade is correct, including at odd prime powers.
Two defects of record: a wrong spectral value at (2,4) in the characteristic-2 paragraph,
and an asserted-not-proved bridge from theta_n to section 239's S_1.

## Files
- `PREDICTION.txt`, `REGISTERED.sha256` — eight objections with my prior expectation for each,
  plus explicit pre-registered values for P_1..P_4, registered before any check.
- `VERDICT_BEFORE_HELDOUT.txt` — hashed into REGISTERED.sha256 before the held-out runs.
- `symb.py` -> `symb.json` — Lemmas 1-4 over Z[b] by own series inversion, n = 1..10.
- `fieldref.py` — own F_q arithmetic (irreducible polynomial, trace character for q = p^e) and
  exact Z[omega_p] as integer count vectors modulo Phi_p. No floats.
- `walshref.py` -> `walsh_main.json` — brute-force Walsh vs the closed form, element by element.
- `char2ref.py` -> `char2.json` — independent characteristic-2 spectra.
- `s1ref.py`, `multref.py` -> `mult.json` — section 239's S_1 implemented from h196's definition,
  and the value/multiplicity comparison against W.
- `heldout.py` -> `heldout.json` — (9,4) at 200 random y (seed 20261227) and (13,3) exhaustive.

## Dispositions
O1 withdrawn (25 (n,k) pairs, 0 violations; P_3, P_4, P_5 supplied; P_k universal in n).
O2 withdrawn (T = {n+1-k} exactly, n = 1..10).
O3 withdrawn (no T-degree 2 monomial; middle index never in T).
O4, O5 withdrawn (prime powers covered; (9,2), (9,3), (9,4) exact element-by-element).
O6 upheld in part: (2,4) nonzero |W|^2 is 64 with support 4 of 16, not 16; Parseval settles it.
O7 upheld: S_1's values are equidistributed (27,27,27 / 243,243,243 / 125x5) while W's are not
   (2,2,5 / 6,9,12 / 4,4,4,4,9), so the bridge cannot be a measure-preserving bijection; the
   value sets do coincide, which is why both have modulus q^{n/2}.
O8 upheld as registered.

## My own expectations that were wrong
- O7's second half. I registered that the S_1/theta_n identification was "TRUE but nowhere
  stated". The identification is not merely unstated: the multiplicity comparison shows it
  cannot be the bijection the wording implies. Section 239's claim is true (0 failures in my own
  run) and follows from Theorem B only given a containment of value sets that is observed at
  three small (q,n) and not proved.
- Nothing else: seven of eight dispositions matched my registration, and the registered
  P_1..P_4 matched the symbolic expansion exactly.

## Scope
A side identity from the F_q[t] test bed; section 319 itself claims no bearing on the prime gap
and neither does this referee pass. Score 47, unmoved.
