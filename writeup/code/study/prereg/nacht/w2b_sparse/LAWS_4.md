# W2b round 4 (registered 2026-12-17 00:14 UTC; replication at larger degree; test sets below not computed yet)

Round-1 trinomial outcome used for calibration (already evaluated): coprime model constant on train+test
c1 = 1.0037 (1652 obs / 1645.9 model), gcd>1 constant c2 = 0.9926 (385 / 387.9).
Hashes: pred_tri_test2.json 7f13eeae5ad351f82cfe1e241370aaa538429f517cd260ded0876553043333ae (model-only, n = 701..1000; F lookups from
n <= 700 data), predict_tri2.py 6eb3f55ec69bf0e9290d331132c9efb987ddfc35969bef626873b627ddbc75cc.

Test sets: TRI2 = `./fpat tri 701 1000` (all k). PL1 = `python3 gen_multi.py 4242 500 1000 1 | ./fpat stdin`.
PL2 = `python3 gen_multi2.py 4243 502 1002 1 | ./fpat stdin`.

T3R. Coprime irreducible trinomial count, n = 701..1000: prediction 716.1, sd 44.7 (binomial * c1 plus 3.5%
calibration). Pass iff in [582, 850].
T4R. gcd>1 count: prediction 211.0, sd 14.8. Pass iff in [167, 255].
T6R. Degrees n in 701..1000, n != 0 mod 8, with no irreducible trinomial: prediction 106.9, sd 4.7.
Pass iff in [93, 121].
T1R, T2R. Swan parity and the Capelli consequence: 0 violations on TRI2.
P1R, P2R. Laws P1 and P2 (rule.py, rule2.py): 0 violations on PL1 and PL2 (degrees 500..1002, weights 3..13).

Candidates since LAWS_3: exact sub-law mining inside the b = 1 classes (mod 16 residues plus position: 4 constant
classes of 1912, spread wider than binomial but no clean rule; dropped). Running total: about 35 tried,
26 registered (T3R/T4R/T6R/T1R/T2R/P1R/P2R are replications and are not counted as new candidates).
