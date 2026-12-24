# Referee fixes for KNOTS 9oo-9vv. Run from /home/bas/praime. Each replacement must match exactly once; aborts before writing otherwise.
import sys, re, pathlib
K = pathlib.Path('writeup/code/study/notes/KNOTS_23DEC.md')
P = pathlib.Path('writeup/code/study/notes/PLAN_NEXTLEVEL_23DEC.md')
R = pathlib.Path('writeup/code/study/knots/z_psi/RESULT.md')
fixes = {
 K: [
  ('free; Gaussian closure fails at fourth order; the class mod 8 enters (loop 135, hand-off, 21:10 UTC)',
   'free; Gaussian closure fails at fourth order; the class mod 8 enters (loop 135, hand-off, 17:24 UTC)'),
  ('*Addendum to 9ee (loop 136, hand-off, 21:30 UTC):', '*Addendum to 9ee (loop 136, hand-off, 17:30 UTC):'),
  ('registered 4/4 with power (loop 137, hand-off, 18:30 UTC, after the usage pause)',
   'registered 4/4 with power (loop 137, hand-off, 18:13 UTC, after the usage pause)'),
  ('registered 15 passes and 2 fails (loop 138, hand-off, 18:35 UTC)', 'registered 18 passes and 2 fails (loop 138, hand-off, 18:13 UTC)'),
  ('the $k \\approx p$ peak per column (loop 139, hand-off, 18:35 UTC)', 'the $k \\approx p$ peak per column (loop 139, hand-off, 18:17 UTC)'),
  ('and the off-diagonal field is arithmetic and reproducible (loop 143, hand-off, 19:30 UTC)',
   'and the off-diagonal field is arithmetic and reproducible (loop 143, hand-off, 19:25 UTC)'),
  ('prime bootstrap: 15 passes, 2 fails. (B)', 'prime bootstrap: 20 checks, 18 passes, 2 fails. (B)'),
  ('(A) closure $|F - D - K_0|$ at $\\lambda = 2, 3, 4, 6$: $0.26, 0.37, 0.20, 0.12$ (bound $0.30$): **one fail**;',
   '(A) closure $|F - D - K_0|$ at $\\lambda = 2, 3, 4, 6$: $0.26, 0.37, 0.20, 0.12$ (bound $0.30$): **one fail**, and at $\\lambda = 1$ the residual $0.99$ exceeds its registered bound $0.9$ (a second, marginal fail; the ladder there stops at $a_{\\max} = 7$, shorter than the registration assumed);'),
  ('*(registered: five passes, one fail)*', '*(registered: five passes, two fails)*'),
  ('transfers to a cell 18 times larger: registered 25 of 29, the mod-8 sign structure 6/6',
   'transfers to a cell 18 times larger: registered 29 of 33, the mod-8 sign structure 6/6'),
  ('25 pass, 4 fail, refutation not triggered.', '29 of 33 clauses pass (A 19/21, B1 0/2, B2 3/3, B3 6/6, C 1/1), 4 fail, refutation not triggered.'),
  ('Score 90. *(registered: 25/29)*', 'Score 90. *(registered: 29/33)*'),
 ],
 P: [
  ('**Loop 135 (21:10 UTC).**', '**Loop 135 (17:24 UTC).**'),
  ('**Loop 136 (21:30 UTC).**', '**Loop 136 (17:30 UTC).**'),
  ('**Loops 137-138 (18:30-18:35 UTC, after the usage pause; earlier labels 21:10-21:35 were wrong by +3 h, true times ~17:00-17:40).**',
   '**Loops 137-138 (18:13 UTC, after the usage pause).**'),
  ('**Loop 139 (18:35 UTC).**', '**Loop 139 (18:17 UTC).**'),
  ('**Loop 143 (19:30 UTC).**', '**Loop 143 (19:25 UTC).**'),
 ],
 R: [('Tally: 29 clauses registered, 25 pass, 4 fail', 'Tally: 33 clauses registered (A 21, B1 2, B2 3, B3 6, C 1), 29 pass, 4 fail')],
}
m = re.search(r'\*\*Loop 142 \(19:13 UTC\)\.\*\*[^\n]*', P.read_text())
if m and '25/29' in m.group(0): fixes[P].append((m.group(0), m.group(0).replace('25/29', '29/33')))
texts = {}
for f, reps in fixes.items():
    t = f.read_text()
    for old, new in reps:
        n = t.count(old)
        if n != 1: print('ABORT: %d occurrences of %r in %s' % (n, old[:70], f)); sys.exit(1)
        t = t.replace(old, new)
    texts[f] = t
for f, t in texts.items(): f.write_text(t); print('fixed', f)
