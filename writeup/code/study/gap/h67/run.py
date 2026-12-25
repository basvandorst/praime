# Sample starting points uniform in [X, X + X^0.6], run ./winpar nextlog, parse per-call DH lines.
import subprocess, random, json, sys, time
X = int(float(sys.argv[1])); n = int(sys.argv[2]); seed = int(sys.argv[3]); z = 31
rng = random.Random(seed)
out = []
for i in range(n):
    p0 = X + rng.randrange(int(X**0.6))
    t0 = time.time()
    res = subprocess.run(['./winpar', 'nextlog', str(p0), str(z)], capture_output=True, text=True)
    wall = time.time() - t0
    calls = []; nxt = None
    for line in res.stdout.splitlines():
        f = line.split()
        if f[0] == 'DH': calls.append([int(f[1]), int(f[2]), int(f[3]), int(f[4]), int(f[5])])  # N eseg eunit ops evert
        elif f[0] == 'NEXT':
            d = dict(kv.split('=') for kv in f[2:]); nxt = dict(prime=int(f[1]), queries=int(d['queries']), eseg=int(d['eseg']), eunit=int(d['eunit']), ops=int(d['ops']), sec=float(d['sec']))
    out.append(dict(p0=p0, next=nxt, wall=wall, calls=calls))
json.dump(out, open(f'run_{sys.argv[1]}_{seed}.json', 'w'))
print(X, n, 'done', sum(r['wall'] for r in out), 's')
