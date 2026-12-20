# PRED_x36_2c (agent X36). Check of the shifted-window reference at much larger y, my own addition.
Written after cycles 2 and 2b (known: far group k = 64..128: eps_R = 0.10 +- 0.09) and before any window with k > 128 exists.
Why: the reference of cycle 2 has pieces that grow with ln y (T3 offset, Hd) and one piece I set to zero without a
check (the HL cross term). A bias of that kind would drift with ln y. No random control of these pieces exists.
Data (q2c.sh, one run): x = 2^18, k = 1024 .. 1087 (64 windows, y about 2.7e8, y/x = 1024 to 1087, theta = 0.64), same code
and statistic as cycle 2.
Rule (verdict2c.py, frozen): NO DEFICIT, NO DRIFT if |eps_R(very far)| <= 0.35 and the difference to the far group is
within 2.58 se; otherwise DRIFT or OFFSET. Expectation: NO DEFICIT, NO DRIFT (Hardy-Littlewood holds for y >> x).
This is a consistency check of the machinery on the primes themselves, not a null control.
