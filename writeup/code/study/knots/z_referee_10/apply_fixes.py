# Referee fixes for KNOTS 9ww-10c (referee_10). Run from /home/bas/praime. Each replacement must match exactly once; aborts before writing otherwise.
import sys, pathlib
K = pathlib.Path('writeup/code/study/notes/KNOTS_23DEC.md')
P = pathlib.Path('writeup/code/study/notes/PLAN_NEXTLEVEL_23DEC.md')
fixes = {
 K: [
  # 9yy: the D4 formula in the note (and analyze4.py) omits the triple-and-single term; numerically irrelevant
  ('$D_4 = S^4 + 3P^2 - 10P - 6(P-2)S^2$, reported as',
   '$D_4 = S^4 - 6PS^2 + 8S^2 + 3P^2 - 6P$ (the note and `analyze4.py` used $S^4 + 3P^2 - 10P - 6(P-2)S^2$, which omits the triple-and-single term $4(S\\,S_3 - W_4)$; the difference $4(S^2 - P)$ shifts $R_4$ by $4V/P \\approx 6\\cdot10^{-4}$, below every error quoted here), reported as'),
  ('`PREDICTION.txt` registered 19:55 UTC with sha, `colsums4.py`', '`PREDICTION.txt` registered 19:58 UTC with sha, `colsums4.py`'),
  ('while $R_4$ stays at $0.5$, so this is a structural per-column effect, not a per-4-tuple kernel.',
   'while $R_4$ stays near $0.5$ (a referee\'s 1-in-4 subsample of $k$ gives $0.32 \\pm 0.08$ and $0.64 \\pm 0.09$ in the two bins: the quoted errors are prime-bootstrap only, and the $k$-scatter of this heavy-tailed statistic is about $\\pm 0.15$), so this is a structural per-column effect, not a per-4-tuple kernel.'),
  ('Class $5 \\bmod 8$: $-0.035 \\pm 0.025$ (Gaussian).', 'Class $5 \\bmod 8$: $-0.035 \\pm 0.025$ (referee subsample $-0.12 \\pm 0.05$ and $-0.07 \\pm 0.04$: zero within $0.1$).'),
  # 10a: the 0.3 % is the symmetric-window shortcut; the full local model gives 1.2 %
  ('derived to $0.3\\,\\%$ at a fresh cell; registered 8/10', 'derived to about $1\\,\\%$ at a fresh cell; registered 8/10'),
  ('registered within $10\\,\\%$, achieved $0.3\\,\\%$.**',
   'registered within $10\\,\\%$; achieved $0.3\\,\\%$ with the symmetric-window shortcut $(\\mathbb E N_1)^2 \\cdot 1.0790/P$ and $1.2\\,\\%$ ($0.3130$) with the full local model that keeps the $q \\equiv 3 \\bmod 4$ terms for an off-centre window and the $q \\mid k$ correction (referee, loop 159); the intrinsic accuracy of the derivation is a few percent (Poisson treatment of pairs within the core).**'),
  ('comes only from $q \\equiv 1 \\bmod 4$ (for $q \\equiv 3 \\bmod 4$ the boosts of $k + m^2$ and $k - m^2$ cancel): factor $1.0790$',
   'comes mainly from $q \\equiv 1 \\bmod 4$ (for $q \\equiv 3 \\bmod 4$ the boosts of $k + m^2$ and $k - m^2$ cancel when the window is symmetric about $k$; off-centre in the band they enter through $(A^+ - A^-)^2$): factor $1.0790$ in the symmetric shortcut'),
  ('confirmed at a fresh cell to $0.3\\,\\%$', 'confirmed at a fresh cell to about $1\\,\\%$'),
  # 10b: heading overclaims; even-b families exist
  ('the whole fine structure of the free half is the ladder of rationals $k/p = b$ with the congruence $k \\equiv b \\pmod 4$; registered 11/13',
   'the resonances of the free half are the ladder of integers $k/p = b$ with the congruence $k \\equiv b \\pmod 4$ (the dip and the $[0.5, 0.71]$ band are not: loops 156–157); registered 11/13'),
  ('**the deterministic family exists for $k \\equiv 1 \\bmod 4$ at $b = 1, 5, 9$ and for $k \\equiv 3 \\bmod 4$ at $b = 3, 7$.**',
   '**the core-1 family with even $m$ exists for $k \\equiv 1 \\bmod 4$ at $b = 1, 5, 9$ and for $k \\equiv 3 \\bmod 4$ at $b = 3, 7$;** at even $b$ the shifts are odd and weaker core-1 families ($|n| = m^2$ with $m$ odd, $k \\equiv bp \\pm 1 \\bmod 8$) exist for both classes (mean count $8$–$9$ per column at $b = 4$ against $16$ at $b = 5$; the model of the 10b addendum omits them).'),
  # 9zz heading: the zero-side identification was refuted in the addendum
  ('the split is the connected cross correlation between the zeros of $L(s,\\chi_{k^{\\ast}})$ and $L(s,\\chi_{-4k^{\\ast}})$ at form-factor time 1 (loop 151',
   'on one draw the split sits in the cross correlation between the zeros of $L(s,\\chi_{k^{\\ast}})$ and $L(s,\\chi_{-4k^{\\ast}})$ at form-factor time 1, not confirmed by the independent draw of loop 153 (loop 151'),
 ],
 P: [
  ('derived 0.310 vs 0.309 at a fresh cell (registered, 0.3 %)', 'derived 0.310 vs 0.309 at a fresh cell (registered; 0.3 % with the symmetric shortcut, 1.2 % with the full local model)'),
 ],
}
texts = {}
for f, reps in fixes.items():
    t = f.read_text()
    for old, new in reps:
        n = t.count(old)
        if n != 1: print('ABORT: %d occurrences of %r in %s' % (n, old[:70], f)); sys.exit(1)
        t = t.replace(old, new)
    texts[f] = t
for f, t in texts.items(): f.write_text(t); print('fixed', f)
