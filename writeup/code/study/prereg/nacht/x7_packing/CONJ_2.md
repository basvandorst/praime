# X7 CONJ_2 (registered after CONJ_1 PASS, before running the algorithm check)
Claim R: the reduction of PROOF.md (while L >= 1: if c >= (p-1,...,p-1) remove that group; else fuse p units at a column j
with c_j >= p and floor(S_{(r-1-j) mod r}/(q-1)) >= L + 1, tracking constituent units) always finds a legal step, and
returns exactly L(c) disjoint groups of original units, each with weight sum a positive multiple of q-1.
Ranges: the same boxes as CONJ_1 (R1-R6). PASS rule: 0 failures (no stuck state, no invalid group, count == L(c)).
