"""The numbers typed into the descriptions of machines 20 to 23 on the page, against early_sum.json and inherit_sum.json."""
import json
s = open('prime3.html', encoding='utf-8').read()
E = json.load(open('tour/early_sum.json')); I = json.load(open('tour/inherit_sum.json')); f = lambda n: format(n, ',')
sf = E['early']['self']; wk = E['work']; r10 = sf['rows'][9]; r30 = sf['rows'][29]; u = dict(I['upto5000'])
need = [
    'the 669 primes below 5,000 are lit at tick %d' % ((5000).bit_length() - 1),
    'With 10 gears every number below %s is decided (%s primes), with 30 gears every number below %s (%s primes); all 669 primes below 5,000 are lit at tick %d' % (f(r10[3]), f(r10[5]), f(r30[3]), f(r30[5]), sf['all_5000'][0]),
    'In our run of %d ticks the fewest were %d, at tick %d' % (sf['ticks'], sf['min_new'][0], sf['min_new'][1]),
    '(%s counters for 5,000 gears)' % f(2 * wk['N'] - 1),
    'the first counter ends at %s, the primes up to %s, after %s moves: more than six primes per move' % (f(wk['count_primes']), f(wk['N'] ** 2), f(wk['count_moves'])),
    '%d of them up to 5,000. Round 2 lights %d more and round 3 the last %d: all 669 primes below 5,000 in three rounds' % (u[1], u[2], u[3]),
    'Up to %s no prime needs more than %d rounds' % (f(I['c']['X']), I['c']['cnt'][-1][0]),
    '(10 gears decide every number below %s)' % f(r10[3]),
]
assert wk['count_primes'] / wk['count_moves'] > 6 and sorted(u) == [0, 1, 2, 3] and sum(u.values()) == 669
bad = [x for x in need if s.count(x) < 1]
assert not bad, bad
print('the numbers in the descriptions of machines 20 to 23 agree with the results: %d sentences checked' % len(need))
