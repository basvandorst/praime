# W7a LAWS_3 (registered 2026-12-17 before any A*X^4 + c computation at m >= 8)

Family: F = A(t) X^4 + c, A in {t, t+1, t^2, t^2+1, t^2+t, t^2+t+1} (hex 2..7), c in hex 1..f, h monic of degree m.
Training table scanA_train.txt (sha256 40bd282e9efca9be7f1eaa539b876ac9a8f9ab3fd758de523ddde305966b0f03): for each (A, c) the symbol sign(eps * (-1)^m) at m = 5, 6, 7
('+++' or '---' = forced, 'xxx' = mixed, '...' = no squarefree values). eps = (-1)^N mu, N = 4m + deg A.
Expected mechanism (from Law R): the h-dependence of the Swan sign is (-1)^deg h times local symbols at the zeros of f'.

A1 For the 56 forced (A, c) pairs: every squarefree value at m = 8..14 has eps * (-1)^m equal to the training symbol.
   PASS iff zero exceptions over all 392 cells.
A2 Consequence: mu = (-1)^(deg A) * s * (-1)^m, so I = 0 in every forced cell with (-1)^(deg A) s (-1)^m = +1
   (196 cells). PASS iff zero irreducible values there.
A3 The 16 mixed pairs stay mixed (both signs occur) at every m = 8..14. PASS iff all 112 cells mixed.
A4 The 18 '...' pairs have no squarefree value at m = 8..14.
