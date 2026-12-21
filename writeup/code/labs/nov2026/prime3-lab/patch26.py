import json
s=open('prime3.html',encoding='utf-8').read()
I=json.load(open('tour/inherit_sum.json')); f=lambda n:format(n,',')
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(a[:70],s.count(a))
    s=s.replace(a,b)
c=I['c']; firsts=[x[2] for x in c['cnt']]; cm=I['c_minus']; b60=[b for b in I['big'] if b['digits']==60][0]
m8=[x for x in cm['cnt'] if x[0]==8][0]
INH=("Up to %s no prime needs more than %d rounds; the smallest primes that need 2, 3, 4, 5 and 6 rounds are %s and %s. Random primes of 60 digits needed %.1f rounds on average and never more than %d. A rule of thumb fits all our runs from 1,000 up to 60 digits: the number of rounds is about half a round more than log₄ of ln n, because one more round raises the size that can be reached to about its fourth power. With n − 1 alone, without n + 1, it takes about twice as many rounds: %s already needs %d."
     %(f(c['X']),c['cnt'][-1][0],', '.join(f(x) for x in firsts[2:6]),f(firsts[6]),b60['mean'],b60['worst'][0],f(m8[2]),m8[0]))
assert len(firsts)==7 and c['cnt'][-1][0]==6
rep('__INH__',INH)
rep('''machine 18 writes a receipt, so that a test of 2^p − 1 can be checked without doing it again, and machine 19 is one small wheel that is settled for every number below 2^64: <a href="#decides">the contest</a>, <a href="#winners">who wins where</a> and <a href="#proved">what each wheel can and cannot do</a>.''','''machine 18 writes a receipt, so that a test of 2^p − 1 can be checked without doing it again, and machine 19 is one small wheel that is settled for every number below 2^64: <a href="#decides">the contest</a>, <a href="#winners">who wins where</a> and <a href="#proved">what each wheel can and cannot do</a>. Machines 20 to 23 do not wait for tick n. Squaring wheels decide every wheel below 2^(T+1) at tick T, a sieve makes its gears from its own lamps, counters count more primes than they make moves, and wheels that light each other have all 669 primes below 5,000 on after three rounds: <a href="#early">primes before their tick</a>.''')
open('prime3.html','w',encoding='utf-8').write(s); print(INH)
