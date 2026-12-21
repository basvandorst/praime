def edit(fn, pairs):
    s = open(fn, encoding='utf-8').read()
    for a, b in pairs:
        assert s.count(a) == 1, (fn, a[:80], s.count(a))
        s = s.replace(a, b)
    open(fn, 'w', encoding='utf-8').write(s)

# 5. guards in the C programs
for fn in ('tour/inherit_second.c', 'tour/inherit_third.c'):
    edit(fn, [("fprime[i][nf[i]]=p; fpw[i][nf[i]]=pe; nf[i]++; } }", "if(nf[i]>=MAXF){fprintf(stderr,\"more than %d prime factors: raise MAXF\\n\",MAXF);exit(7);} fprime[i][nf[i]]=p; fpw[i][nf[i]]=pe; nf[i]++; } }")])
edit('tour/inherit.c', [("fp[i][fc[i]]=p;fe[i][fc[i]++]=pe;}}", "if(fc[i]>=MF-1){fprintf(stderr,\"too many prime factors: raise MF\\n\");return 2;}fp[i][fc[i]]=p;fe[i][fc[i]++]=pe;}}")])

# 1. the samples of one size are kept apart as well
edit('tour/inherit_summary.py', [
 ("        e['files'].append(name)\n", "        e['files'].append(name)\n        e.setdefault('parts', []).append((name, b['count'], dict(b['hist'])))\n"),
 ("    un.append(dict(digits=dg, count=nn, mean=round(mu, 3), se=round(se, 3), pred=round(pred, 3), most=e['most'], hist=sorted(e['hist'].items()), files=e['files'], z=round((mu - pred) / se, 1)))",
  "    parts = []\n    for name, n1, h1 in e['parts']:\n        m1 = sum(int(k_) * v_ for k_, v_ in h1.items()) / n1\n        s1 = (sum(v_ * (int(k_) - m1) ** 2 for k_, v_ in h1.items()) / (n1 - 1) / n1) ** 0.5\n        parts.append(dict(file=name, count=n1, mean=round(m1, 3), se=round(s1, 3), z=round((m1 - pred) / s1, 1)))\n    un.append(dict(digits=dg, count=nn, mean=round(mu, 3), se=round(se, 3), pred=round(pred, 3), most=e['most'], hist=sorted(e['hist'].items()), files=e['files'], z=round((mu - pred) / se, 1), parts=parts))"),
 ("    newc = [dict(a=a, primes=b, mean=c, pred=", "    drift = [(a, round(c - math.log(math.log(1.5 * 2 ** a)) / math.log(4), 3)) for a, b, c in cl3 if 29 <= a and 2 ** (a + 1) - 1 <= X3]\n    newc = [dict(a=a, primes=b, mean=c, pred="),
 ("chain=ch3, classes=newc), no7=ch3['top7'])", "chain=ch3, classes=newc, drift=drift), no7=ch3['top7'])"),
])

q = open('tour/section20f.py', encoding='utf-8').read()
i = q.index("    NEWC = ((I.get('second8')"); j = q.index("SRC = ''")
new = '''    NEWC = ((I.get('second8') or {}).get('third') or {}).get('classes', [])
    DRIFT = ((I.get('second8') or {}).get('third') or {}).get('drift', [])
    zs = lambda z: ('%.1f' % z).replace('-', '−')
    rows = ''.join('| 2^%d to 2^%d, every prime | %s | %.3f | – | %.3f | – |\\n' % (e['a'], e['a'] + 1, f(e['primes']), e['mean'], e['pred']) for e in NEWC)
    singles = []
    twice = None
    for u in I['unseen']:
        if len(u['parts']) > 1:
            twice = u
            for k_, p_ in enumerate(u['parts']):
                rows += '| %d digits, random, %s sample | %d | %.3f | %.3f | %.3f | %s |\\n' % (u['digits'], ('first', 'second', 'third')[k_], p_['count'], p_['mean'], p_['se'], u['pred'], zs(p_['z']))
                singles.append(abs(p_['mean'] - u['pred']))
            rows += '| %d digits, the samples together | %d | %.3f | %.3f | %.3f | %s |\\n' % (u['digits'], u['count'], u['mean'], u['se'], u['pred'], zs(u['z']))
        else:
            rows += '| %d digits, random | %d | %.3f | %.3f | %.3f | %s |\\n' % (u['digits'], u['count'], u['mean'], u['se'], u['pred'], zs(u['z']))
            singles.append(abs(u['mean'] - u['pred']))
    UNSEEN = ('The rule tried on sizes it was not made from (computed; ' + L('inherit_runs.sh') + ' → ' + ', '.join(L(x) for u in I['unseen'] for x in u['files']) + '). The constant %.2f comes from the classes up to 2^31 and the random sizes up to 60 digits. Afterwards:\\n\\n| Size | Primes | Mean rounds | Standard error | The rule says | Difference in standard errors |\\n|---|---|---|---|---|---|\\n' % law['both'][2]
              + rows
              + '\\nNone of the random primes needed more than %d rounds.' % max(u['most'] for u in I['unseen'])
              + ((' One size has two samples, and the reason must be said: the first sample of %d digits lay %s standard errors from the rule, so a second one was drawn with another seed; it lies %s standard errors on the other side. A second sample drawn because the first stood out is not a clean test, so both are shown.' % (twice['digits'], zs(twice['parts'][0]['z']), zs(twice['parts'][1]['z']))) if twice else '')
              + ' Taken one by one, the samples of random primes differ from the rule by at most %.2f rounds.' % max(singles)
              + ((' The two whole classes come from the later scan (' + L('inherit_third_17e9.out') + '); the lower one was partly, up to 4.2·10^9, in the first version of the fit. They lie %s rounds above the rule, and that is not noise: the difference mean − log₄(ln N) rises slowly through the classes 2^%d to 2^%d (%s), and is still rising at the top of the scanned range. Over all classes it stays between %.2f and %.2f; the rule is a rule of thumb with that much play, not a law with a fixed constant.' % (' and '.join('%.2f' % (e['mean'] - e['pred']) for e in NEWC), DRIFT[0][0], DRIFT[-1][0] + 1, ', '.join('%.3f' % d[1] for d in DRIFT), min(law['both'][0], min(d[1] for d in DRIFT)), max(law['both'][1], max(d[1] for d in DRIFT)))) if NEWC else '')
              + '\\n\\n')
'''
q = q[:i] + new + q[j:]
for a, b in [
 ("A prime q up to 4B of g + 1 rounds has a helper r of g or more rounds in q − 1 = s · r and one in q + 1 = s′ · r′.", "A prime q up to 4B of g + 1 rounds has a prime factor r of g or more rounds in q − 1 = s · r and one in q + 1 = s′ · r′."),
 ("A wider first stage (' + L('inherit_deep_wide.out') + ', ' + L('inherit_deep_wide2.out') + '; every s up to the smaller of r and 3.9·10^13 / r:", "A wider first stage (' + L('inherit_runs.sh') + ' → ' + L('inherit_deep_wide.out') + ', ' + L('inherit_deep_wide2.out') + '; every even s up to the smaller of r and 3.9·10^13 / r:"),
 ("How the rounds grow ({L('inherit_big.sh')} → {L('inherit_big.out')}: random primes, factored with PARI).", "How the rounds grow ({L('inherit_big.sh')} → {L('inherit_big.out')}: random primes, factored with PARI)."),
]:
    assert q.count(a) == 1, a[:60]
    q = q.replace(a, b)
open('tour/section20f.py', 'w', encoding='utf-8').write(q)

# 4. page description
for fn in ('prime3.html', 'patch25.py'):
    edit(fn, [("When the parts they take out of n − 1 and n + 1 are together larger than the square root of n, the wheel can prove itself:", "When the parts they take out of n − 1 and n + 1, multiplied together with a shared factor 2 counted once, are larger than the square root of n, the wheel can prove itself:")])

g = open('gen_panel3.py', encoding='utf-8').read()
a = '''in standard errors the differences are %s."%(len(_un),'''
assert g.count(a) == 1
g = g.replace(a, '''in standard errors the differences are %s.%s"%(len(_un),''')
a = '''", ".join(("%.1f"%u['z']).replace("-","−") for u in _un))) if _un else "")'''
assert g.count(a) == 1
g = g.replace(a, '''", ".join(("%.1f"%u['z']).replace("-","−") for u in _un),"".join(" For %d digits two samples were drawn, the second because the first stood out: %s rounds; the figure above is the two together."%(u['digits']," and ".join("%.2f"%(int(p['mean']*100+0.5)/100) for p in u['parts'])) for u in _un if len(u['parts'])>1))) if _un else "")''')
open('gen_panel3.py', 'w', encoding='utf-8').write(g)
n = open('notes_fill.py', encoding='utf-8').read()
a = "rounds on average, where the rule says %s.' % ("
assert n.count(a) == 1
n = n.replace(a, "rounds on average, where the rule says %s%s.' % (")
a = "', '.join('%.2f' % (int(u['pred'] * 100 + 0.5) / 100) for u in un))) if un else ''"
assert n.count(a) == 1
n = n.replace(a, "', '.join('%.2f' % (int(u['pred'] * 100 + 0.5) / 100) for u in un), ''.join(' (for %d digits two samples, %s, taken together)' % (u['digits'], ' and '.join('%.2f' % (int(p['mean'] * 100 + 0.5) / 100) for p in u['parts'])) for u in un if len(u['parts']) > 1))) if un else ''")
open('notes_fill.py', 'w', encoding='utf-8').write(n)
