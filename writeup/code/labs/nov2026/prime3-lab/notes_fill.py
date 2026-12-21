"""Rewrites the measured numbers in the description of machine 23 on the page from tour/inherit_sum.json."""
import json, re
s = open('prime3.html', encoding='utf-8').read()
I = json.load(open('tour/inherit_sum.json')); f = lambda n: format(n, ',')
c = I['c']; firsts = [x[2] for x in c['cnt']]; cm = I['c_minus']; b60 = [b for b in I['big'] if b['digits'] == 60][0]
m8 = [x for x in cm['cnt'] if x[0] == 8][0]
assert len(firsts) == 7 and c['cnt'][-1][0] == 6
r0 = I['deep']['stage2']['rows'][0]
un = I.get('unseen', [])
tried = (' Tried afterwards on primes of %s digits, sizes it was not made from: %s rounds on average, where the rule says %s%s.' % (', '.join(str(u['digits']) for u in un), ', '.join('%.2f' % (int(u['mean'] * 100 + 0.5) / 100) for u in un), ', '.join('%.2f' % (int(u['pred'] * 100 + 0.5) / 100) for u in un), (' (two samples for each size, taken together)' if all(len(u['parts']) > 1 for u in un) else ''.join(' (for %d digits two samples, %s, taken together)' % (u['digits'], ' and '.join('%.2f' % (int(p['mean'] * 100 + 0.5) / 100) for p in u['parts'])) for u in un if len(u['parts']) > 1)))) if un else ''
INH = ("Up to %s no prime needs more than %d rounds; the smallest primes that need 2, 3, 4, 5 and 6 rounds are %s and %s. A prime that needs 7 rounds is %s; we found it by building on primes of 6 rounds, and a smaller one may exist%s. Random primes of 60 digits needed %.1f rounds on average and never more than %d. A rule of thumb fits all our runs from 1,000 up to 60 digits: the number of rounds is about half a round more than log₄ of ln n, because one more round raises the size that can be reached to about its fourth power.%s With n − 1 alone, without n + 1, it takes more rounds (%s against %s on average for primes near 400 million): %s already needs %d."
       % (f(c['X']), c['cnt'][-1][0], ', '.join(f(x) for x in firsts[2:6]), f(firsts[6]), f(r0[0]), (', but not below %s' % f(I['second8']['no7'])) if I.get('second8') else '', b60['mean'], b60['worst'][0], tried, '%.1f' % dict((a, c2) for a, b, c2 in cm['mean'])[28], '%.1f' % dict((a, c2) for a, b, c2 in c['mean'])[28], f(m8[2]), m8[0]))
s2, k = re.subn(r'Up to [\d,]+ no prime needs more than \d+ rounds; the smallest primes that need 2, 3, 4, 5 and 6 rounds are .*? already needs \d+\.', lambda m: INH, s)
assert k == 1, k
open('prime3.html', 'w', encoding='utf-8').write(s2)
print(INH)
