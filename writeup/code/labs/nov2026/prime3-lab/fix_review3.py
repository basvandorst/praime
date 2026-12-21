def edit(fn, pairs):
    s = open(fn, encoding='utf-8').read()
    for a, b in pairs:
        assert s.count(a) == 1, (fn, a[:80], s.count(a))
        s = s.replace(a, b)
    open(fn, 'w', encoding='utf-8').write(s)

# lemma script: the count for 6 rounds up to 4 * B from the list up to B (B = 4.2e9), by the two-sided argument
s = open('tour/inherit_lemma.py').read()
s = s.rstrip('\n') + '''
# the same list from the primes of 5 or more rounds up to TOP / 4 only: a prime q <= TOP of 6 or more rounds has
# q - 1 = s r and q + 1 = s' r' with r, r' of 5 or more rounds. If both exceeded TOP / 4, then s = s' = 2 and
# r' = r + 1, two primes above 2 next to each other. So q = s r + 1 or s r - 1 with r <= TOP / 4.
small = [r for r in deep5 if r <= TOP // 4]
tried4 = 0
found4 = set()
for r in small:
    s = 2
    while s * r - 1 <= TOP:
        for q in (s * r - 1, s * r + 1):
            if q <= TOP:
                tried4 += 1
                if pari.ispseudoprime(q) and not atmost(q, 5):
                    found4.add(q)
        s += 2
print('candidates s r +- 1 up to %d with r one of the %d primes of 5 or more rounds up to %d: %d; primes of 6 or more rounds among them: %d, the same list: %s' % (TOP, len(small), TOP // 4, tried4, len(found4), sorted(found4) == sorted(found)))
'''
open('tour/inherit_lemma.py', 'w').write(s + '\n')

edit('tour/inherit_summary.py', [
 ("    S8.update(deep=d8, top2=int(re.search(r'primes of 6 or more rounds up to (\\d+)', L2).group(1)), six2=six2, no7=int(m7.group(1)))",
  "    m4 = re.search(r'candidates s r \\+- 1 up to (\\d+) with r one of the (\\d+) primes of 5 or more rounds up to (\\d+): (\\d+); primes of 6 or more rounds among them: (\\d+), the same list: True', L2)\n    assert m4 and int(m4.group(3)) == 4200000000 and int(m4.group(5)) == len(six2)\n    S8.update(deep=d8, top2=int(re.search(r'primes of 6 or more rounds up to (\\d+)', L2).group(1)), six2=six2, no7=int(m7.group(1)), cands4=int(m4.group(4)), small4=int(m4.group(2)))"),
 ("        pred = math.log(math.log(5.5 * 10 ** (b['digits'] - 1))) / math.log(4) + out['law']['both'][2]", "        pred = math.log(math.log(5.5 * 10 ** (b['digits'] - 1))) / math.log(4) + round(out['law']['both'][2], 2)"),
])
edit('tour/section20f.py', [
 ("One level up (' % (f(s8['lemma_cands']), len(s8['six'])) + L('inherit_lemma_2.txt') + ', with the %s primes of 5 or more rounds up to 8.4·10^9, ' % f(s8['deep']) + L('inherit_deep_8e9.txt') + '): there are %d primes of 6 rounds up to %s, and no prime up to %s needs 7 rounds.' % (len(s8['six2']), f(s8['top2']), f(s8['no7']))",
  "One level up (' % (f(s8['lemma_cands']), len(s8['six'])) + L('inherit_lemma_2.txt') + '): there are %d primes of 6 rounds up to %s, and no prime up to %s needs 7 rounds. This rests on the list up to 4.2·10^9 alone, the part on which both programs agree: a prime q up to 1.68·10^10 of 6 rounds has a helper r of 5 or more rounds in q − 1 = s · r and one in q + 1 = s′ · r′; if both were above 4.2·10^9, then s = s′ = 2 and r′ = r + 1, two primes next to each other. So q = s · r ± 1 with r from that list (%s candidates). The list of the %s primes of 5 or more rounds up to 8.4·10^9 from the second program (' % (len(s8['six2']), f(s8['top2']), f(s8['no7']), f(s8['cands4']), f(s8['deep'])) + L('inherit_deep_8e9.txt') + ') gives the same %d primes.' % len(s8['six2'])"),
 ("So the size of the effect is right within about a tenth in all four cases,", "So the size of the effect is right within about 10 % in all four cases,"),
 ("The curve there is a step: almost flat from 2^10 to 2^21 (%.2f to %.2f rounds) and rising after that, because nearly every prime needs 2 or 3 rounds. A second measure", "The curve there is a step: almost flat from 2^10 to 2^21 (%.2f to %.2f rounds) and rising after that. A second measure"),
 ("The lit part of N² + 1 is such a source (its proof step, a wheel of four cells, is literature and was not built here; only the rounds were counted, with helpers below N).", "The lit part of N² + 1 is such a source, and for k = 5 also those of N² + N + 1 and N² − N + 1 (the proof steps for these numbers, wheels of four, three and six cells, are literature and were not built here; only the rounds were counted, with helpers below N)."),
 ("The runs, by three programs.", "The runs."),
])
edit('gen_panel3.py', [
 ("Checked without the list: every odd number below 2<sup>32</sup> went on the wheel, and %s came home, the number machine 22 counts there.</li>", "Checked without the list: every odd number below 2<sup>32</sup> went on the wheel, and with the prime 2 that makes %s primes, the number machine 22 counts there.</li>"),
 ("<li><b>More primes than moves, if counting is enough.</b> Machine 22 with 5,000 gears ends at", "<li><b>More primes than moves, if counting is enough.</b> Machine 22 with the gears up to 5,000 ends at"),
 ("From %d gears on it always counts more primes than it makes moves (tried up to 2,999 gears).", "From %d wheels on it always counts more primes than it makes moves (tried up to 2,999 wheels)."),
 ("cross,f(box[1]),f(box[2]),box[1]//box[2],f(ic['X'])", "cross,f(box[1]),f(box[2]),round(box[1]/box[2]),f(ic['X'])"),
 ("'''%(f(box[1]),f(box[2]),box[1]//box[2],IS['upto5000'][-1][0],sfx['all_5000'][0])", "'''%(f(box[1]),f(box[2]),round(box[1]/box[2]),IS['upto5000'][-1][0],sfx['all_5000'][0])"),
 ("With n − 1 alone the rule becomes log<sub>2</sub>(ln n): twice as many rounds, %d below %s.@@UNSEEN@@</li>", "With n − 1 alone the rule becomes log<sub>2</sub>(ln n), and more rounds are needed: %s against %s on average for the primes between 2<sup>28</sup> and 2<sup>29</sup>, and up to %d below %s.@@UNSEEN@@</li>"),
 ("max(law['both'][2]-law['both'][0],law['both'][1]-law['both'][2]),icm['cnt'][-1][0],f(icm['X']))", "max(law['both'][2]-law['both'][0],law['both'][1]-law['both'][2]),'%.2f'%dict((a,c) for a,b,c in icm['mean'])[28],'%.2f'%dict((a,c) for a,b,c in ic['mean'])[28],icm['cnt'][-1][0],f(icm['X']))"),
 ("the curve is a step, because there almost every prime needs only 2 or 3 rounds. Over the whole range", "the curve is a step, flat at about 2 rounds up to two million and rising after that. Over the whole range"),
])
edit('notes_fill.py', [
 ("With n − 1 alone, without n + 1, it takes about twice as many rounds: %s already needs %d.\"", "With n − 1 alone, without n + 1, it takes more rounds (%s against %s on average for primes near 400 million): %s already needs %d.\""),
 ("tried, f(m8[2]), m8[0]))", "tried, '%.1f' % dict((a, c2) for a, b, c2 in cm['mean'])[28], '%.1f' % dict((a, c2) for a, b, c2 in c['mean'])[28], f(m8[2]), m8[0]))"),
])
edit('tour/findings20.py', [
 ("(for k = 5 a straight line is the wrong picture: nearly every prime up to 30 digits needs 2 or 3 rounds, the curve is a step, and from the first size class to the last it rises", "(for k = 5 a straight line is the wrong picture: the curve is a step, flat near 2 rounds up to 2^21, and from the first size class to the last it rises"),
])
for fn in ('prime3.html',):
    edit(fn, [("the 669 primes below 5,000", "the 669 primes below 5,000")] if False else [])
