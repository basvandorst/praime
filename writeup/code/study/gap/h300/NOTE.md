# h300 — adversarial referee of the five propositions of 27 Dec 2026 evening (section 345)

Task: referee Proposition R/Corollary B (342), Proposition RL (340), Proposition F1 (331), the
wrap-class extension (338 item 4) and the mod-2 floor-sum law (338 item 1) **as mathematics**, and
test the composition claim "every elementary degree of freedom in the narrow-passage sum is priced,
and each is a constant".

Registration: `PREDICTION.txt`, nine numbered objections O1–O9 with expectations and falsifiers,
sha256 `98b656e4…ec1ab6` in `REGISTERED.sha256`, written 18:55:24 UTC before any computation.
`VERDICT_BEFORE_HELDOUT.txt` (sha256 `d2ec0063…3606a8`, 19:03:13 UTC) records every verdict before
the final held-out run. Seed 20261227.

Scripts: `constant2.py` (O5, the constant), `closedform.py` (O5, the zeta(-1/2) form), `o126.py`
(O1, O2, O6), `o34.py` (O3, O4), `o7.py` (O7, block variance), `heldout.py` (fresh
Y = 999 999 999 989 989).

Headline: four of five propositions are complete as stated; the fifth (RL) is stronger than its own
author's phrasing. One derived constant in 340 is wrong, its replacement has a closed form in
zeta(-1/2) verified to 8e-7 at a held-out Y, and the composition claim's four entries price
different axes but are not four constants.

**Disclosed process breach:** my registered held-out Y = 3 331 667 999 977 was NOT held out for O5
and O7 — I placed it in the same scripts as the training scales. The fresh Y in `heldout.py` is a
genuine hold-out for O5 and O6 only.
