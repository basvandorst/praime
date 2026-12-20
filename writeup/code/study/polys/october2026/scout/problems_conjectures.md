# Scout: primepuzzles.net Problems (1-93) and Conjectures (1-115)
Fetched 2026-10-28. A = beatable/provable by reasoning, B = known object may already settle it, C = pure search / closed / heuristic-only, skip.
Validation scripts: vC_056.py vC_071.py vC_076.py vC_080.py vC_081.py vC_081b.py vC_112.py (all < 60 s, nice 19).

## Problems
| id | title | status (best result, author, date) | class |
|---|---|---|---|
| P1 | Silverman: prod (p+1)/(p-1) integer for m=1,2,3,4,8 only? | no further m to 105,097,565 (McCranie 1998); heuristic only | C |
| P2 | Pomerance 210-p prime | answered (El Aidi 2000, primorial generalisation; DGN negative) | C closed |
| P3 | Erdos n-2^k all prime: only 4,7,15,21,45,75,105? | must be odd multiple of 558873012475635, >2^77 (Nash 2000) | C |
| P4 | Fortune conjecture | conditional heuristics (El Aidi 2000, Rodriguez 2003) | C |
| P5 | Woodall cofactor factoring | ECM records (Howell, Jo 1999) | C |
| P6 | Riddell-Taylor partition | solved (McCranie 1998, 319 least) | C closed |
| P7 | Lehmer parity of x,x' mod p | Vrba 2007 observations, no formula | C (known: Zhang asymptotic p/2+O(p^1/2 log^2 p)) |
| P8 | Motzkin-Strauss same prime sets | only (35,4374) Conway | C |
| P9 | f(n)=k consecutive-prime sums | k=9: 48205429 (Brennen 1998); k=10 open | C |
| P10 | Bernstein 500-digit p, 4^x-9, 4^y-25 | open, $100 | C |
| P11 | (p^r-1)/(p^d-1) two ways | 31, 8191 only known | C |
| P12 | prime producing polynomials | search (per briefing) | C |
| P13 | gap 666 first | 18691113008663 (Young-Potler); Andersen 2009 apocalypse variants | C closed |
| P14 | N, N^2-1 both powerful | none known | C |
| P15 | twin constant near 2/3 | no explanation | C |
| P16 | Keith 409992000041/999970000299999 | explained (Keith, Mead 1999) | C closed |
| P17 | consecutive reversible primes | 13-term runs to 1e14 (Resta 2011) | C |
| P18 | pi as concatenation of primes | Nash 1999, Andersen 2002 | C |
| P19 | N(d) least with d divisors | N(4000..4002) given | C closed |
| P20 | K consecutive same d(n) | K=16 run (Letsko 2017, 24 divisors) | C |
| P21 | sigma questions, sigma triplet | no triplet < 1.5e10 (Toublanc 2006) | C |
| P22 | aliquot 276 | c93 at index 1160 (Zimmermann 1999) | C |
| P23 | sociable numbers | Needham 6-cycle; Chowla 8-cycle | C |
| P24 | Carmichael consecutive primes / palindromes | 2nd palindrome 127665878878566721 (Vrba 2007) | C |
| P25 | Paulsen prime maze | all 4 questions unanswered | C |
| P26 | Cunningham chains | 1st kind len 16 (Carmody-Jobling 2003) | C |
| P27 | Erdos K contiguous products = 1 mod p | K=14: p=10428007 (Andersen 2007) | C |
| P28 | K consecutive non-squarefree | K=17: 23742453640900972 (A045882) | C |
| P29 | Brier numbers | 3316923598096294713661 (Clavier 2013) | C |
| P30 | stepladder to Ba | Keller/Shenton 2025 table | C |
| P31 | Fibonacci all-composite | Vsemirnov 2004 pair | C |
| P32 | permuted Fibonacci composites | Brier 2004 pair (181 digits) | C |
| P33 | extreme prime triplets | C3 of 9534 digits (Carmody 2004) | C |
| P34 | proving knowledge of factors | zero-knowledge discussion | C |
| P35 | odd Egyptian fractions | Watanabe 2020: 49 terms, max denom 589 | C |
| P36 | Liskovets-Gallot numbers | Gallot 2001 values, Rosa proofs | C |
| P37 | Liu Fengsui formula | discussion | C |
| P38 | Ruiz prime formulas | discussion | C |
| P39 | Sebastian function Newton | empty | C |
| P40 | Crump equation | solved (Brier 2022) | C closed |
| P41 | iso-Omega integers | Q1 solved; 5-nice prime unknown | C |
| P42 | floor exponent prime sequences | length 100 found (Terr) | C |
| P43 | Catalan numbers squarefree | C(n) never prime n>3; Q1-3 open | C |
| P44 | twin-prime producing quadratics | k=15 strict (Andersen); liberal k=25 | C (search) |
| P45 | follow-up to P8 | none < 5e11 (Rubin) | C |
| P46 | holes and crowds I | gap 5103138 (Smith 2016), merit 36.86 | C |
| P47 | holes and crowds II | s(24)=100 pattern, no instance | C |
| P48 | prime squared rectangles | 11/17 (Anderson); 15/29 | C |
| P49 | Sierpinski-like | Q3 answered (Wesolowski 2023, 19 digits) | C |
| P50 | Cullen prime with prime n | open; Firoozbakht congruence exclusions | C |
| P51 | prime fractions 1/prod = sum +-1/p | Delden 2007 partial | C |
| P52 | p +- 2^n composite | 23-digit prime (Wesolowski 2017) | C |
| P53 | consecutive powerful numbers | Q1 infinite family; triplet open | C |
| P54 | prime squares/cubes AP | 20x20 square (Wroblewski) | C |
| P55 | Fibonacci S_k divides P_k | proved (Noe) | C closed |
| P56 | prod of k consecutive primes = sum of k consecutive, k even | none to k=200 (Andersen) | C |
| P57 | Carmichael c, 2c+-1 | none < 1e21 (Pinch 2012) | C |
| P58 | Brier revisited | Clavier 22-digit record | C |
| P59 | Wieferich-non-Wilson | 2,3,14771 only to 5e7 (Cavegn 2021) | C |
| P60 | symmetric primes each side | n=26 tuples (Makarova 2024) | C |
| P61 | Problem 20 revisited, K>13 | K=13 (Letsko) listed; page asks K>13 | B (P20 page already lists K=14,15,16 runs, Letsko 2015-17; pure cross-reference, unverified here) |
| P62 | symmetric k-tuples consecutive primes | k<=18,20 minimal (dima2000, Wroblewski) | C |
| P63 | 3x3 magic square triangular | unsolved (Boyer, Wesolowski 2018) | C |
| P64 | prime convex quadrilateral | Q1 area 378; Q2 impossible (parity) | C closed |
| P65 | prime convex polygons | pentagon 9870; Q2 impossible | C |
| P66 | sum of 3 palindromes | Vantieghem 2017 partial | C |
| P67 | multigrade prime solutions | k=11 (Wroblewski 2023); k=10 open | C |
| P68 | Brier covering sets shared primes | 3 shared: 37 digits (Wesolowski 2025) | C |
| P69 | Brier with disjoint covers | none known | C |
| P70 | pairwise sums squares | K=5 record; Q2 (primes) settled negative mod 4/8 (van Delden) | C closed |
| P71 | n and pi(n) pandigital thrice | 1000112354597667 (Resta 2019) | C |
| P72 | 9x9 consecutive primes 3x3 sums | open | C |
| P73 | symmetric tuples of twin primes | k<=13 theoretical patterns | C |
| P74 | Hilbert curve prime islands | open | C |
| P75 | Castillo Toloza Q(x) | no theory | C |
| P76 | odd semiprime Egyptian fractions | 2587 terms (Vantieghem 2021) | C |
| P77 | 2-pan balance A332788 | open | C |
| P78 | a(10) in A177892 | 47-digit factor (Mathar 2020) | C |
| P79 | Egyptian fractions II | 688 terms (Vantieghem 2020) | C |
| P80 | twin product = concatenation | Q2 solutions n=396 (Volpatti 2025); Q1 open | C |
| P81 | Pythagorean triangular sides | one solution, none to 1.35e12 (Cleary 2021) | C |
| P82 | triangular/square/pentagonal triples | Vantieghem 2021 new triple | C |
| P83 | minimal primes bases 7-36 | Chen 2022 | C |
| P84 | PTE degree 10 | open in integers | C |
| P85 | A007506 a(7), A045345 a(17) | Dyson 2023 a(6), a(16) | C |
| P86 | Sierpinski divisible by 3 | 7592506760633776533 (Wesolowski 2023) | C |
| P87 | Brier integers | no Brier < 1e11 (Shenton 2025) | C |
| P88 | follow-up P63 | Pell explanation (van Delden 2023) | C |
| P89 | palindromic binary prime squares | 4 primes known (Jameel 2026) | C |
| P90 | first 8 in alternating prime reciprocal sum | Cavegn 2025, 20 digits | C |
| P91 | stronger Feit-Thompson counterexample | none p<7499,q<104729 (2025) | C (note: common prime factor must be = 1 mod pq) |
| P92 | multiple covering sets | 4 sets (Gurisatti 2026) | C |
| P93 | SG palprime magic squares | 16/18 (Volpatti 2026) | C |

## Conjectures
| id | title | status | class |
|---|---|---|---|
| C1 | Goldbach | verified 4e14 (Richstein 1998) | C |
| C2 | Chen: every even = prime - P2 | Jobling 2000 "Chen proved"; editor unsure (sum version only for large N) | B: settled. Chen (Sci. Sinica 16, 1973) proved for EVERY even h infinitely many primes p with p+h in P2; the "sufficiently large" caveat belongs to the sum form N=p+P2 only. Conjecture is a theorem. |
| C3 | twin primes | open | C |
| C4 | Fermat primes finite | open | C |
| C5 | n^2+1 primes | open | C |
| C6 | Opperman/Brocard/Schinzel | open | C |
| C7 | Cramer | open | C |
| C8 | Andrica | verified 1.3e16 (Ghory 2000) | C |
| C9 | Shanks | c in 0.70-0.82 | C |
| C10 | gap champions primorials | Odlyzko-Rubinstein-Wolf | C |
| C11 | odd perfect | open | C |
| C12 | Mersenne/Fermat squarefree | open | C |
| C13 | Sierpinski 78557 | open | C |
| C14 | Haga palprimes digit count | explained (McCranie) | C closed |
| C15 | New Mersenne | checked p<=1073741826 (Chen 2021) | C |
| C16 | n^n+1 | Sierpinski reduction; F70 undecided | C |
| C17 | Ludovicus SPD of x^2+x+A | proved (Nash 2000); minimal A tables | C |
| C18 | primorial partitions | Harvester bound false (McCranie 2000) | C |
| C19 | Carmichael pqr bound | solved (Pinch, Nash 2000) | C closed |
| C20 | Rivera's algorithm prime adjacent sums | to 25000; depends on twin-prime Bertrand | C |
| C21 | algebraic sums of consecutive primes | Conj1 proved (Nash 2000) | C |
| C22 | Goldbach-Knjzek | equivalent strength to GC | C |
| C23 | rare numbers not prime | 124 RNs < 1e22 (Gupta 2019) | C |
| C24 | Underwood x^n-x^k-1 | no counterexample < 1e200 (Noe 2006) | C |
| C25 | sopf(n)=sopf(n+k) | k<1936267 (McCranie 2001); Hickerson obstruction | C |
| C26 | calendar square | tested p<790000 | C |
| C27 | Ashbacher S(n) prime density 1 | Kastanas 1994 related proof | C |
| C28 | Buss Q(n,m) prime | m=1..5 to n~3734 (Jacobsen 2014) | C |
| C29 | Buss B(n) | 3334 terms (Jacobsen 2014) | C |
| C30 | Firoozbakht | open, claims withdrawn | C |
| C31 | Fermat-Catalan/Beal | open | C |
| C32 | ABC | 1.629911 (Reyssat) | C |
| C33 | Goldbach temptation | Q1-Q3 answered; Q5-8 open | C |
| C34 | triangular squares triangular | resolved (Rusin; Luo Ming) | C closed |
| C35 | Firoozbakht concatenation functions | heuristic | C |
| C36 | Sinisalo-Ludovicus | 1156 trials (Fettig-Sobh 2008) | C |
| C37 | Tutescu mu(n)!=mu(n+1) | to 1e9 (Weisstein 2004) | C |
| C38 | Stoica x+y=N, x^2+y^2 prime | to 1e6 (Wiesenbauer) | C |
| C39 | Ingala d(n)<2p | disproved (Knjzek, Calligy, Andersen) | C closed |
| C40 | Karama 3^p+... square | refuted/confirmed (Noe, Dima) | C closed |
| C41 | Pe prime squares differences | counterexample row 35408 | C closed |
| C42 | Severini prime matrix rank | to n=562 (Firoozbakht) | C |
| C43 | 1/p<1/q+1/r consecutive | proved (Ramanujan primes) | C closed |
| C44 | z=sqrt((p^2+q^2)/2-1) integer iff twins | equivalent to gap < 2sqrt(p)+1; verified 4.1e17 (Nicely) | C |
| C45 | 60n sum of 4 twin primes | heuristic | C |
| C46 | p-q=r-s with p<r<2p | fails q=3; conditional | C |
| C47 | p=2p1+3p2 | open | C |
| C48 | P=A+-B primorial | proved weak reading (Pebody) | C |
| C49 | n=pq+rs; sum of two semiprimes | reduces to Goldbach/Levy | C |
| C50 | n=pq-rs | Vrba/Dirichlet remarks | C |
| C51 | Devlin approximate relations | PNT re-expressions | C |
| C52 | floor((p^2+q^2)/2q)=p | equivalent q-p<sqrt(2q) (Hasler 2007) | C |
| C53 | floor(pq/r)=p+q-r | conditional (Firoozbakht) | C |
| C54 | reversible primes binary vs decimal | to 7e8 (Das) | C |
| C55 | n=m^2+p+d | 21679 largest exception conj. | C |
| C56 | SMR: (p_i-1) | (p_j+1) with n<j<=n^1.5 | no contributions | C after check: vC_056.py finds no counterexample for all n<=3000, all i<=n (Jmax=164317). Linnik-type statement, unprovable here. |
| C57 | every even = |P(i-1)-2P(i)+P(i+1)| | open | C |
| C58 | m^2+1 prime count 4m/(3 log m) | constant wrong (van Delden, Andersen) | C closed |
| C59 | n!+prime(n)=m^k impossible | ChatGPT proof invalid (Howell 2023) | C (Brocard-type, hard) |
| C60 | generalized Legendre k>=log127/log16 | open | C |
| C61 | mean maximum gap | equivalent to Cramer (Andersen) | C |
| C62 | k-tuple in [n,2n] | implies twin primes | C |
| C63 | consecutive prime powers sum to power | Rodriguez: item 3 heuristically false | C |
| C64 | twin count vs sum of upper twins | worse than HL (Jacobsen 2014) | C |
| C65 | non-Euclidean primes 1/4 | heuristic 1-2C_Artin=0.2520884 (Andersen) | C |
| C66 | twin gap ~0.45 (ln p)^3 | data to 2^32 | C |
| C67 | p/(p#)^(1/pi(p)) -> e | proved (Sandor-Verroken 2011; Kourbatov 2016) | C closed |
| C68 | x/(log N)^2 < 2 triangular | 1.57847 max to 1e9 (Vantieghem) | C |
| C69 | Rodriguez axiom | Dickson equivalent | C |
| C70 | consecutive primitive roots n,n+1 mod p, p>7 | verified to 20,000,000th prime (Vantieghem); Szalay for p>1e19 | B: THEOREM. Cohen, Proc. AMS 93 (1985) 189-197 + Proc. AMS 94 (1985) 605-611 + Mathematika 32 (1985) 276-285 together give consecutive primitive roots in F_q for every q>7 (as stated in Cohen-Oliveira e Silva-Trudgian, Bull. LMS 47 (2015) 418-426, arXiv:1410.6210). Conjecture is closed in the literature. |
| C71 | prod 1/(1-1/t) over lesser twins = pi | partial product 3.024374573 at t=23887065569 | A (heuristic disproof): vC_071.py: P(inf)=exp(S_L+E) with S_L=(B2+D)/2, D=sum 2/(t(t+2))=0.2159679498, E=sum[-ln(1-1/t)-1/t]=0.1028915072 (both from twins<=1e8, tails negligible), B2=1.902160583 (Nicely) gives P(inf)=3.19618, i.e. 1.74% above pi. Cross-check: page value 3.024374573 times HL tail exp(2C2/ln x)=1.0568 gives 3.19618 too. For P(inf)=pi one would need B2=1.8677, below the already-summed partial Brun sum (1.8310 at 1e16). Conjecture false under any standard twin-prime heuristic; not a rigorous disproof (needs twin-prime asymptotics). |
| C72 | Ghaffor twin count algorithm | verified n<=10000 (Schneider) | C |
| C73 | pi(3,7)>pi(1,9) | false at 2082927019 (Andersen) | C closed |
| C74 | M_{n+1}/M_n <= 2 | unreviewed (Nicholson 2022) | C |
| C75 | lambda(n!) formula | proved (Vantieghem, Kamenetsky, Resta 2015) | C closed |
| C76 | Meisami: P[n]^(1/n) op P[m]^(1/m) > P[nm or n+m]^(1/..) | Kourbatov 2016: follows from Firoozbakht, so only verified < 4e18 | A: all four plus the strengthened forms are UNCONDITIONAL theorems. Let x=p_n^(1/n), y=p_m^(1/m)>1. (i) p_k<2^k for k>=2 gives p_K^(1/K)<=2<x+y: Conj2, Conj4 done. (ii) Ishikawa p_{n+m}<p_n p_m gives p_{n+m}^(1/(n+m))<(x^n y^m)^(1/(n+m))<=(nx+my)/(n+m)<=max(x,y)<=min(xy, x+y-1): Conj3 and Stronger-Conj4 done. (iii) for n,m>=2, p_{nm}<(nm)^2<=(p_n)^m(p_m)^n (p_k<k^2 via Rosser p_k<k(ln k+ln ln k)) gives Conj1; p_n^m>p_{nm} (same bounds) gives Stronger-Conj2; m=1 cases trivial. vC_076.py: zero failures of c1,c2,c3,c4,s2,s4, Ishikawa, p_n^m>p_{nm} for all n,m<=3000 (6057 primes), max p_k^(1/k)=sqrt3 at k=2. |
| C77 | gaps in AP < phi(q) log^2 x | refuted strict (Kourbatov 2017) | C |
| C78 | Farhadian inequality | verified 1e17 (Greathouse) | C |
| C79 | Kurchan two palindromes | proved (Kamenetsky 2017) | C closed |
| C80 | Why 25? numerator of prod (p_i^2+1)/(p_i-1) ends in 25 | Vantieghem partial, labelled conjecture | A (structural half proved): every odd prime factor of p^2+1 is = 1 mod 4 (-1 is a QR), 2 never survives in the numerator (v2(prod)=(n-1)-sum v2(p_i-1)<=0), and 5 = 1 mod 4, so the reduced numerator N is a product of primes = 1 mod 4, hence N = 1 mod 4 always. Therefore N ends in 25 iff 25 | N (not 75, not 00). Remaining content: S(n)=sum v5(p_i^2+1)-sum v5(p_i-1) >= 2 for n>2. vC_080.py: N mod 4 = 1 for all n<=300 (0 failures), N ends in 25 for 3<=n<=300, and S(n)>=2 for all 2<n<=1,031,130 (primes to 1.6e7), minimum 2 attained only at n=3, S(1031130)=322415. S has positive drift 5/16 per prime (classes 2,3 mod 5 add, class 1 subtracts), so the conjecture is equivalent to a one-sided random-walk statement that is overwhelmingly likely but not provable; the "why 25 and never 75" part is a proof. |
| C81 | Lava: every prime p has k with p^k starting and ending in p | first k for 79 of first 100 primes; 21 marked ???, e.g. k(233)>125861 | A: PROOF. Tail: for gcd(p,10)=1, p^k = p mod 10^d iff k = 1 mod ord_{10^d}(p); p=2: k = 1 mod 4; p=5: all k. Head: p^k starts with p iff frac(k log10 p) in [frac(log10 p), frac(log10(p+1))), an interval of length log10(1+1/p)>0. log10 p irrational, so by Weyl the fractional parts along the AP k=1+t*ord are equidistributed and hit the interval infinitely often. Q3: fails for every n divisible by 10 and for n with 1<=v2(n)<digits(n) etc. (14^k never ends in 14). vC_081.py/vC_081b.py: missing k found: 233:138801 263:768301 353:108301 367:109301 373:193701 397:46301 409:41201 421:78701 431:62651 433:57801 457:1766101 461:119701 463:56801 467:174201 479:53651 491:33751 503:91201 509:104351 521:282076 523:59401 541:438501 (first k in the AP, so minimal). All 21 pass 60-digit log check (min boundary margin 5.9e-6) plus exact modular tail; 491,397,433,479,463,523 verified by exact big-integer expansion (90,827 to 161,482 digits). Table values 2:21, 3:41, 5:24, 7:33, 11:171, 13:361, 43:61, 251:609, 7499:9 reproduced. |
| C82 | average log Dn/log log Pn = 0.87708 | Rochelli; Cramer model gives 1-G/loglog p | C |
| C83 | 2p+q, 4p+q prime with q<p | to 1e4 | C |
| C84 | record gaps in AP bounds | Kourbatov 2019 | C |
| C85 | higher-order prime Goldbach | part 2 to 1e9 (Kamenetsky 2020) | C |
| C86 | twins between (2n-1)^2,(2n+1)^2 | to 1e9 (Azimi 2020) | C |
| C87 | partition of first 2n+1 primes equal sums | proved (Volpatti 2021) | C closed |
| C88 | 2n+p prime for all Goldbach parts: only n=4,6 | Nicholson mod-5 argument invalid | C (note: mod 3 forces 3 | n for any n>=5 with a partition avoiding 3; no proof possible without Goldbach-count lower bounds) |
| C89 | AVSQr/sqrt(log AV) -> 1 | Stinchcombe heuristic | C |
| C90 | semiprimes/primes -> log 2 | van Delden claims provable | C |
| C91 | strong primes gap sum -> Sp(N)/4 | data | C |
| C92 | Lava: n consecutive primes, adjacent sums divisible by m | tables n<=10, m<=50 | C (would follow from Dickson; Shiu's theorem gives same-class runs only; not settled here) |
| C93 | A103514 average -> e^-gamma | data (Cavegn 2022) | C |
| C94 | Buss variant 4k-1 | negative (Vantieghem) | C closed |
| C95 | (2,1)-Pascal triangle | proved (Fiorentini et al. 2023) | C closed |
| C96 | A360827 q=2uv+1 | false (Vantieghem 2023) | C closed |
| C97 | p+2^phi(p+1) composite unless Mersenne | proved (Volpatti 2023) | C closed |
| C98 | AI proof of C59 | invalid | C |
| C99 | strongly semiprimes/primes -> log 3 | data | C |
| C100 | Rn=An/Gn | Lehmer totient problem | C |
| C101 | primes in (n^2-n,n^2+n) gap < sqrt n | ratio 0.86312 at n=5123 | C |
| C102 | A359387 | false (Volpatti 2023) | C closed |
| C103 | (6 prime(n)-1)/n prime | false n=545855537 (Kalogeropoulos 2023) | C closed |
| C104 | Farhadian sharper conjecture | opinion request | C |
| C105 | pseudotwin base 3 test | ill-posed (Casini 2024) | C |
| C106 | Sum N/Sum D -> 3 | random model (Volpatti 2024) | C |
| C107 | square-free triangular triples | data | C |
| C108 | semiprime counting correction 0.08 | heuristic | C |
| C109 | SMR Gaussian test (1+i)^p, (1+2i)^p, p=3 mod 4 | tested p<1e9 (2026) | C (necessity is Frobenius; converse = pseudoprime search) |
| C110 | Underwood cubic composite test | verified n<200000 | C |
| C111 | shielded primes density 1/e^2 | heuristic | C |
| C112 | Rotondo LL-type test for N=2^(n-1)+3 | observations only, no contributions (July 2026) | A (necessity PROVED): with alpha=2+sqrt3, s(n-2)=alpha^((N-3)/2)+alpha^(-(N-3)/2). For N prime, n>=4: N = 3 mod 8 so (2/N)=-1; n odd gives N = 1 mod 3, (3/N)=-1, (1+sqrt3)^(N-1)=-alpha^-1, alpha^((N-1)/2)=(2/N)(1+sqrt3)^(N-1)=alpha^-1, so alpha^((N-3)/2)=alpha^-2 and s=alpha^2+alpha^-2=14, s/2=7; n even gives (3/N)=+1, alpha^((N-1)/2)=-1, s=-(alpha+alpha^-1)=-4, s/2=-2. Both match the conjectured residues (0 resp. -9 after adding 2^n-1 = -7 mod N). Sufficiency is NOT a consequence (order of alpha divides (N+1)/2=2^(n-2)+2, not a 2-power). vC_112.py: all 15 primes N with 4<=n<400 satisfy the residues; no composite N with n<400 passes (no pseudoprime found in that range). |
| C113 | d < prime(n) for largest prime d+prime(n)#/d | data n<=2000 | C |
| C114 | semiprime R(n) recursion | data 48 terms | C |
| C115 | triangle test G(n)/(G(k)G(n-k)) | data | C |

## Ranked A/B summary
1. C81 Lava (proof by Weyl equidistribution + all 21 missing exponents computed and checked).
2. C76 Meisami (unconditional proofs of all six inequalities; verified n,m<=3000).
3. C80 Why 25 (numerator = 1 mod 4 proved; reduces to 5-adic excess >= 2, verified to 1.03e6 primes).
4. C112 Rotondo (necessity proved via Legendre symbols; verified n<400).
5. C71 twin product = pi (Brun-constant extrapolation gives 3.19618; conjecture numerically false).
6. C70 consecutive primitive roots: theorem of Cohen 1985 (three papers), q>7.
7. C2 Chen difference form: theorem (Chen 1973) for every even h.
8. P61: P20 page already lists K=14,15,16 (Letsko), answering P61 Q2 by cross-reference (not verified here).
