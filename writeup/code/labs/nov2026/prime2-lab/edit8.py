s=open('lx.js').read()
a=r'''With a small y the next primes still show: for y = 7 try a width of 48 (the 48 survivors of every 210 numbers), where the multiples of 11, 13 and 17 run through as slanted dark lines.'''
b=r'''With a small y the next primes still show, as a rhythm: for y = 7 try a width of 48 (the 48 survivors of every 210 numbers), where a column is one remainder mod 210 and the multiples of 11 are every 11th dot of it, the multiples of 13 every 13th.'''
assert s.count(a)==1; s=s.replace(a,b); open('lx.js','w').write(s)
