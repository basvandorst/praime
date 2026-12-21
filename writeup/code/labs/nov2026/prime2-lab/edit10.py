s=open('lx.js').read()
def rep(a,b,c=1):
    global s
    assert s.count(a)==c,(a[:60],s.count(a)); s=s.replace(a,b)
rep(r'''${pc(p.hi,p.m)} of the towers are taller above, ${pc(p.lo,p.m)} taller below, ${pc(p.eq,p.m)} level.''',r'''${pc(p.hi,p.m)} of the towers are taller above and ${pc(p.lo,p.m)} taller below (none is level from 3 on: a gap holds an odd number of numbers).''')
rep(r'''and besides them only 1, 2, 4 and powers of such primes (''',r'''and besides them only 1, 2, 4 and odd powers of such primes (''')
open('lx.js','w').write(s)
