# Ten experiments: pre-registered predictions (written 2026-12-10, before any code ran)

Each line: what is measured, the prediction, the pass rule. Nothing below is changed after running;
deviations get reported, not edited away.

E1  F2[t] twin irreducibles. A(n) = #{monic f of degree n over F2 : f and f + (t^2+t) both irreducible}, n = 8..26.
    Prediction (Hardy-Littlewood analogue): A(n) ~ S(h) 2^n / n^2, S(h) = prod_P (1 - nu_P/|P|)/(1 - 1/|P|)^2,
    nu_P = 1 if P | h else 2.  PASS: ratio in [0.9, 1.1] for every n in 16..26.  (Fixed q = 2: this is open.)

E2  Large-q limit. Same count with shift h = 1, q in {3,5,7,11,13,17,19,23}, n = 4 and 5.
    Prediction (Bary-Soroker type theorem): A = S q^n/n^2 (1 + O(q^-1/2)).
    PASS: |ratio - 1| * sqrt(q) <= 2 for all q >= 7, and the S-corrected prediction beats S = 1 in the majority of cases.

E3  Keating-Rudnick variance in F_q[t] short intervals. N(A) = sum_{deg(f-A) <= h} Lambda(f), f monic deg n.
    Prediction: Var N = q^(h+1) (n - h - 2) (Poisson/Cramer would give q^(h+1) n).
    Runs: q=5 n=8, q=7 n=7 (h <= n-5);  q=2 n=24 exploratory.  PASS: Var/pred in [0.8, 1.2] for q = 5, 7.

E4  Siegel side of prime-rich quadratics. For n^2+n+A, d = 1-4A squarefree, |d| <= 4e6: L(1,chi_d) = pi h(d)/sqrt|d|.
    Prediction: prime count of n^2+n+A for n < 2e5 equals the Bateman-Horn count with C computed FROM h(d)
    (C = k_d/L(1,chi_d), k_d a convergent correction).  PASS: within 3% for all 60 test polynomials
    (20 smallest L, 20 largest L, 20 random).  Side bet (no pass rule): some |d| <= 4e6 has L(1,chi_d) < L(1,chi_-163) = 0.2461.

E5  Least split prime n+(d) (least p with chi_d(p) = +1), fundamental d < 0, |d| <= 4e6.
    Prediction: Heegner discriminants hold the records of n+/ln^2|d|; for 1e5 < |d| <= 4e6, n+/ln^2|d| < 1.
    Also: median n+ among the 100 smallest-L(1,chi) d is >= 5x the overall median.  PASS: all three.

E6  Beurling primes: jitter each real prime p <= 1e7 to p*exp(delta*u), u ~ U[-1,1], delta in {1e-3, 1e-2, 1e-1}.
    Count generalized integers N(x). Real primes: N(x) = floor(x), error O(1).
    Prediction: any jitter turns the error N(x) - c x into ~ x^theta with theta in [0.4, 0.6] (square-root noise). PASS: all three deltas.

E7  Parity / Chowla. lambda(n) Liouville, n <= 1e9. S1 = sum lambda(n)lambda(n+1), S2 = sum lambda(n)lambda(n+2),
    T = sum lambda(n)lambda(n+1)lambda(n+2), L = sum lambda(n).
    Prediction: |S1|,|S2|,|T| <= 5 sqrt(N) on the whole grid (square-root cancellation, no drift);
    L(N) first becomes positive at N = 906,150,257 (validation against Tanaka 1980).  PASS: both.

E8  Dummit-Granville-Kisilevsky bias for semiprimes pq <= x, p <= q odd.  D = #(3,3 mod 4) - #(1,1 mod 4), N = all odd pq.
    Prediction: D/N = -(B + B'/ln x)/(ln ln x + B1 - 1/2 + ...) with B = sum chi4(p)/p, B' = sum chi4(p) ln p/p.
    PASS: within 5% relative for x = 1e5 .. 1e9 (decades).

E9  Sathe-Selberg. pi_k(x) = #{n <= x : omega(n) = k}, x = 1e8.
    Prediction: pi_k ~ (x/ln x) L^(k-1)/(k-1)! G((k-1)/L), L = ln ln x, G(z) = 1/Gamma(1+z) prod_p (1+z/(p-1))(1-1/p)^z.
    PASS: SS within 10% for k = 1..7, and Landau (G = 1) off by > 20% for some k >= 4.

E10 Linnik: P(q) = max over a coprime to q of the least prime = a (mod q); q prime <= 3e4, plus all q <= 3000.
    Prediction (Wagstaff / Heath-Brown): max P(q)/(phi(q) ln^2 q) < 1, and P(q)/(phi(q) ln q ln phi(q)) has mean within 1 +- 0.3.
    PASS: both.
