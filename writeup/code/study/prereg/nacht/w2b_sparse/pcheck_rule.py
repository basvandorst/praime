from rule import rule_parity
cov = 0; viol = 0; tot = 0; nsq_cov = 0
for fn in ('pent_train.txt', 'pent_samp_train.txt'):
    with open(fn) as fh:
        for line in fh:
            n, a, b, c, r, c1, c2 = map(int, line.split())
            p = rule_parity(n, (a, b, c))
            tot += 1
            if p is None: continue
            if r < 0: nsq_cov += 1; continue
            cov += 1
            if r % 2 != p: viol += 1
print('pentanomial training rows', tot, 'covered squarefree', cov, 'violations', viol, 'covered non-squarefree', nsq_cov)
