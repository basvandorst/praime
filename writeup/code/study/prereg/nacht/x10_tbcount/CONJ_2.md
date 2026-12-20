# CONJ_2 (x10_tbcount): blind d = 19 test of Claim S and Claim R2 of CONJ_1.md

Registered after the d = 17 result (CONJ_1: P1, P2 passed). Same claims, no change, new degree.
Criterion counts from predict.py 19 (pred19.txt), computed without any sign test.

PREDICTION Q1 (d = 19): in the squarefree-A stratum (131072 L) exactly 1304 L are TB, and the TB set equals
the Claim S criterion set L for L.
PREDICTION Q2 (d = 19): all 1630 non-squarefree L satisfying R2 are TB (so TB(19) >= 2934).

Protocol: tb19.py tests every squarefree-A L and every R2-positive non-squarefree L at d = 19 with the
CONJ_1 sign test (40 random F per L, seed 1901). The remaining non-squarefree L are not tested (time).
PASS(Q1) iff squarefree TB count = 1304 with per-L agreement. PASS(Q2) iff 1630/1630 TB.
