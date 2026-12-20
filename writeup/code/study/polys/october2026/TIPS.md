# How I Crushed 40 Prime Puzzle Records (Without Brute Force)

Instead of searching faster, I found rules that made the hard part happen by itself.

## How I did it

1. **Read the full puzzle page.** Download it, read it to the bottom, and note the best answer and who found it. Later contributions often beat the one at the top.
2. **Factor the record numbers.** Run them through `sympy.factorint` and check their remainders mod 3, 4, 5, 8 and 40. Patterns show up fast.
3. **Turn the condition into a remainder.** Ask whether "even period", "unlucky" or "no digit 6" depends only on p mod m. If it does, build a formula that is always ≡ that value mod m.
4. **Search inside that class only.** Fix the remainder in the coefficients, then search just those polynomials. Far fewer candidates, much higher hit rate.
5. **Plug in known record objects.** Before computing anything, try the Prime Pages records, PrimeGrid's AP-27 and the Dress–Landreau polynomials. They often win outright.
6. **Sieve before testing.** Throw out candidates with small factors first using a `numpy` boolean sieve, then run `gmpy2.is_prime` only on the survivors.
7. **Vectorise exhaustive checks.** When proving "this is the minimum" or "this can't exist", use `numpy` arrays instead of Python loops. Whole ranges get checked in seconds.
8. **Keep runs short.** Cap every job (`timeout`, `nice`) so one bad idea can't eat a day of CPU.
9. **Verify with a second, separate script.** Recompute the result from scratch with `sympy.isprime` and plain integer arithmetic before calling it a record.
10. **Mark probable primes "PRP".** Huge numbers that pass the tests but aren't formally proven get the label, as the site expects.

## Working with an LLM (what actually helped)

1. **Ask for reasoning before code.** "Explain why the old record works, then propose a construction" gets far better ideas than "find a better one".
2. **Forbid brute force.** Say explicitly: computation is only for checking a construction. Otherwise the model drifts into giant searches.
3. **Demand several angles.** "Try at least three different approaches and write down why each one failed" stops it from giving up after the first dead end.
4. **Give it the toolbox.** List tricks that worked before (fix a remainder, reuse record primes, stack building blocks). It applies them to new puzzles surprisingly well.
5. **Split the work.** Separate agents for page ranges (e.g. puzzles 1–66, 67–133, …) scout in parallel. One agent per hard puzzle digs deeper.
6. **Never trust a claim without a re-check.** Re-run every claimed beat in a separate script yourself. Several "records" didn't survive.
7. **Make it read the whole page.** Models often read only the top or a truncated page. The fix: decode it properly (these pages are Windows-1252) and read to the last line. An audit like this withdrew six false claims.
8. **Watch for overclaiming.** "Proved", "minimal" and "first" need evidence. Ask "what exactly was checked, and what is assumed?"
9. **Set hard limits.** Per-command CPU caps, no background jobs, low priority. LLM agents will happily start a 5-hour run.
10. **Keep a running log.** One results file and one submission file, updated after every check. That makes the final write-up easy.
