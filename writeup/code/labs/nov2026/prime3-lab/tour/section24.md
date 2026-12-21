## 24. Prime race ([prime6.html](writeup/code/mersenne/prime6.html); the bias is literature, the backtest is computed)

A horse for every remainder a prime can leave after division by q (q = 3, 4, 5, 7, 8, 10, 11, 12, 24, 30; with 10 the horses are the last digits 1, 3, 7, 9). Every prime moves its own horse one step; the track shows each horse's count minus the average, the squares mod q are marked. Counted: the leader after every prime (a tie has no leader), the share of the time each horse led, the first lead of each horse, every change of the leader (a log of the primes at which it changed). The racers can also be the 52 Mersenne exponents.

Backtest ([ref6.py](writeup/code/mersenne/strategies/ten/race/ref6.py) independent of the page, [pagerun6.js](writeup/code/mersenne/strategies/ten/race/pagerun6.js) runs the page's code; all 40 races, primes and exponents, up to 5,000 and up to 10^6 (exponents: 20 and 52), agree in every count, lead time, first lead and the first 300 changes of the leader; [analysis6.json](writeup/code/mersenne/strategies/ten/race/analysis6.json) → [analysis6.txt](writeup/code/mersenne/strategies/ten/race/analysis6.txt)):
- The squares lag at both sizes. For q = 3, 5, 8, 10, 12, 24, 30 a square horse led 0.0 % of the time up to 10^6 (with 10 a square led for the first time at 72,269); for q = 7 and 11, where half of the horses are squares, they led 7.7 % and 4.5 % of the time, not 50 %. With q = 4 the square 1 leads first at 26,861 (Leech).
- Which of the other horses leads longest is not predictable from the run to 5,000: it changed for q = 5, 11, 12, 24, 30. Among the non-squares the race is close.
- The Mersenne exponents run the other way for q = 4 and 8: the square 1 takes the lead (the known tilt; 52 racers are few).

This is Chebyshev's bias in the form of Rubinstein and Sarnak (1994) and Granville and Martin (Prime number races, 2006); the page and the backtest show it, they add nothing to the theory.

