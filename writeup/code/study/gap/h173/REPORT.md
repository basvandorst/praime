# h173: Lemma L folded into THEOREM_K_26DEC.md (loops 1071-1072)

Source: `writeup/code/study/notes/THEOREM_K_26DEC.md` (379 lines, after h166). Output: `THEOREM_K_26DEC.md` here (381 lines). Edits, each applied to a unique match:

1. Section 0, Farey-range bullet: input list now "the pair (1/6, 2/3) and Vaaler's majorant and minorant, the L^2 step being Lemma L of h169"; label "proved modulo the exponent pair (1/6, 2/3) and Vaaler's construction" (points 8 and the Section 0 instruction).
2. Heading 7.6.3: "(proved modulo Vaaler's construction; the L^2 step is Lemma L, h169)" (point 1).
3. Paragraph *Pairs and triples*: interval conditions in place of half-spaces; primitive Farey-neighbour indexing with C(N,2) = sum of 1_{R_p} by Lemma F3, no Möbius; the correct minorant formula; "sum minus 4" withdrawn (point 2). The lead-in to the display rewritten as P~ = C_2 + D~.
4. Display: L(P~) <= |B|^(1/2)(||C_2||_2 + ||D~||_2) = (1.77 + O(sqrt eps)) K_0/eps <= 4.2 K_0/eps for eps <= eps_0; the sentence on the outline-only sup-norm step deleted; the constants ||C_2||_2^2 = 0.02151 gamma^(1/3) (C_2^2 = C_2 + 6 C_3), ||D~||_1 = c_E eps rho, ||D~||_inf <= C_inf <= 10^3, eps_0 = 0.059/(C_inf c_E), triples (0.30 + O(sqrt eps)) K_0/eps added (point 3).
5. Status row "Farey route L^1 bookkeeping" (point 4).
6. Status row "Theorem K (Farey route)": "proved modulo the pair (1/6, 2/3) and Vaaler's construction (both recalled)" (point 5).
7. Open item 8 marked closed with the h169 text (point 6).
8. Addendum 2 last sentence: "written form of the L^2 step (open item 8)" removed; Addendum 3 added, pointing to ../gap/h169/LEMMA.md with the constants and the numerical check (point 7).

Section 7.6.5 carries no input list naming the L^2 step; nothing to change there (point 8 covered by Section 0).

Checks: no control bytes; all ../gap links resolve (h169/LEMMA.md exists in the repo copy); no remaining mention of "the written form of the L^2 step".
