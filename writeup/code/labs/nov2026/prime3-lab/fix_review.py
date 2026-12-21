import re
def edit(fn, pairs, enc='utf-8'):
    s = open(fn, encoding=enc).read()
    for a, b in pairs:
        assert s.count(a) == 1, (fn, a[:70], s.count(a))
        s = s.replace(a, b)
    open(fn, 'w', encoding=enc).write(s)

# ---- summary: only whole classes; class 28 for the comparison; second program; chain and digit range from the box check
edit('tour/inherit_summary.py', [
 ("    mean = [(int(a), int(b), float(c)) for a, b, c in re.findall(r'primes in \\[2\\^(\\d+), 2\\^\\d+\\): (\\d+), mean depth ([\\d.]+)', t)]\n",
  "    mean = [(int(a), int(b), float(c)) for a, b, c in re.findall(r'primes in \\[2\\^(\\d+), 2\\^\\d+\\): (\\d+), mean depth ([\\d.]+)', t)]\n    mean = [m for m in mean if 2 ** (m[0] + 1) - 1 <= X]  # the last class of a run is cut off by X: leave it out\n"),
 ("say('  mean rounds for primes between 2^29 and 2^30: %.2f with both neighbours, %.2f with n - 1 alone' % (dict((a, c) for a, b, c in mean)[29], dict((a, c) for a, b, c in meanm)[29]))",
  "say('  mean rounds for primes between 2^28 and 2^29: %.2f with both neighbours, %.2f with n - 1 alone' % (dict((a, c) for a, b, c in mean)[28], dict((a, c) for a, b, c in meanm)[28]))\nout['fit_classes'] = [mean[0][0] if mean[0][0] >= 10 else 10, mean[-1][0]]"),
 ("X = open('inherit_box_check.txt').read()\n",
  "S2 = None\nif os.path.exists('inherit_second_4e9.out') and 'total primes' in open('inherit_second_4e9.out').read():\n    t2 = open('inherit_second_4e9.out').read()\n    c2 = [(int(a), int(b), int(c)) for a, b, c in re.findall(r'round (\\d+): (\\d+) primes, first (\\d+)', t2)]\n    deep2 = sorted(int(b) for a, b in re.findall(r'deep (\\d+) (\\d+)', t2))\n    deep1 = sorted(int(l.split()[1]) for l in open('inherit_deep_4e9.txt'))\n    assert c2 == [tuple(x) for x in cnt] and deep2 == deep1, 'second program differs'\n    S2 = dict(X=int(re.search(r'X2 (\\d+)', t2).group(1)), deep=len(deep2))\n    say('second C program, written separately (primes from a sieve): up to %d the primes per round and the %d primes of 5 or 6 rounds are the same' % (S2['X'], S2['deep']))\nout['second'] = S2\nX = open('inherit_box_check.txt').read()\n"),
 ("out['boxcheck'] = dict(primes=int(m.group(1)), partial=int(m.group(3)))",
  "mc = re.search(r'helpers of 2223990533 on the page, largest first: ([\\d, ]+)', X)\nmd = re.search(r'they have (\\d+) to (\\d+) digits', X)\nout['boxcheck'] = dict(primes=int(m.group(1)), partial=int(m.group(3)), chain=[int(x) for x in mc.group(1).split(', ')], digits=[int(md.group(1)), int(md.group(2))])"),
 ("assert 'four primes of 7 rounds' in X7", "assert 'four primes of 7 rounds' in X7 and out['boxcheck']['chain'][0] == 555997633"),
])
s = open('tour/inherit_summary.py').read()
assert "import os\nun = []" in s
s = s.replace("import os\nun = []", "un = []").replace('import json, re, math\n', 'import json, re, math, os\n')
open('tour/inherit_summary.py', 'w').write(s)

# ---- box check: the extra numbers come from make; chain and digit range are printed
edit('tour/inherit_box_check.py', [
 ("    L += [21767, 1688173, 2223990533, 3053740441, 3859111517, 944569134151125699012274669297]\n",
  "    L += [21767, 1688173, 2223990533, 3053740441, 3859111517, 944569134151125699012274669297]\n    L += [76175908868713, 76790843706589, 299410817655227, 318142460798927, 38087954434357, 3173996202863]\n"),
 ("    B = json.load(open(sys.argv[2]))['box']\n", "    J = json.load(open(sys.argv[2]))\n    B = J['box']\n    pd = []\n"),
 ("        elif p:\n            part += 1\n", "        elif p:\n            part += 1\n            pd.append(len(t))\n"),
])
s = open('tour/inherit_box_check.py').read()
s = s.rstrip('\n') + "\n    print('the primes where the page says so: they have %d to %d digits' % (min(pd), max(pd)))\n    print('helpers of 2223990533 on the page, largest first: ' + ', '.join(str(x) for x in J['chain']))\n"
open('tour/inherit_box_check.py', 'w').write(s)
edit('inherit_node.js', [
 ("fs.writeFileSync(process.argv[3],JSON.stringify(out));",
  "{const ch=[],seen=new Set(),walk=N=>{if(N===2n||seen.has(N))return;seen.add(N);const nd=api.inNode(N);for(const h of nd.hs){ch.push(h);walk(h);}};walk(2223990533n);out.chain=[...new Set(ch.map(String))].sort((a,b)=>Number(BigInt(b)-BigInt(a))).concat(['2']);}\nfs.writeFileSync(process.argv[3],JSON.stringify(out));"),
])
