s=open('lx.js').read()
def rep(a,b,c=1):
    global s
    assert s.count(a)==c,(a[:60],s.count(a)); s=s.replace(a,b)
NEW='"record","target","mosaic","hourglass","accordion","pinwheel","classbands","helicoid","rainbow"'
rep('"fishbone","tuned","fermat"]','"fishbone","tuned","fermat",'+NEW+']',2)
rep('"mobius","cone","vase","trefoil"]','"mobius","cone","vase","trefoil","record","target","mosaic","hourglass","pinwheel","classbands","helicoid","rainbow"]')
rep('"glue","shield","lucky","road"]','"glue","shield","lucky","road","accordion"]')
rep('Green dots by j, from 1 to 10: ${h.jc.slice(1,11).map(f).join(", ")}; larger: ${f(h.jc[11])}. This is the pattern the backtest found: for pairs of numbers whose distance is tied to √n, sieve-and-coin is off by about 1%, because the composites with two large factors are placed by this rule and not by chance.','Green dots by j, from 1 to 10: ${h.jc.slice(1,11).map(f).join(", ")}; larger: ${f(h.jc[11])}. The lines are too thin to see by eye, but they count: for pairs of numbers whose distance is tied to √n, sieve-and-coin is off by about 1%. A separate count up to 20 million shows the cause: take out only the green numbers with j = 1 (2.4% of them) and the error falls from 0.47% to 0.17%, the level of the noise.')
br=r'''  else if(name==="record"){const pit=Pm+3;for(let n=1;n<=N;n++){const c=n%Pm,L=Math.floor(n/Pm)+40,th=Math.sqrt(4*Math.PI*L/pit),r=pit*th/TAU+c;X[n]=r*Math.cos(th);Y[n]=-r*Math.sin(th);}fit(1500,4);out.dw=1;}
  else if(name==="target"||name==="rainbow"){const K=Math.ceil(N/Pm),wr=Math.max(3,Math.floor(660/Pm)),half=name==="rainbow";for(let n=1;n<=N;n++){const c=n%Pm,k=Math.floor(n/Pm),tr=Math.floor(k*wr/K),per=K/wr,a=(half?Math.PI:TAU)*((k-tr*per)/per),r=(half?260:40)+c*(wr+1)+tr;X[n]=r*Math.cos(a);Y[n]=-r*Math.sin(a);}fit(1500,4);out.dw=1;}
  else if(name==="mosaic"||name==="classbands"){const K=Math.ceil(N/Pm);if(name==="mosaic"){const cs=Math.ceil(Math.sqrt(Pm*1.3)),sd=Math.ceil(Math.sqrt(K));for(let n=1;n<=N;n++){const c=n%Pm,k=Math.floor(n/Pm);X[n]=(c%cs)*(sd+4)+k%sd;Y[n]=Math.floor(c/cs)*(sd+4)+Math.floor(k/sd);}}else{const bh=Math.max(2,Math.round(Math.sqrt(K/(1.4*Pm)))),wb=Math.ceil(K/bh);for(let n=1;n<=N;n++){const c=n%Pm,k=Math.floor(n/Pm);X[n]=Math.floor(k/bh);Y[n]=c*(bh+2)+k%bh;}}fit(1400,4);out.dw=1;}
  else if(name==="hourglass"){const tl=0.3,ct=Math.cos(tl),st=Math.sin(tl);for(let n=1;n<=N;n++){const t=n/N,y=t<0.5?-Math.sqrt(1-2*t):Math.sqrt(2*t-1),r=0.62*Math.abs(y),a=TAU*(n%Pm)/Pm+0.3;X[n]=r*Math.cos(a);Y[n]=1.25*y*ct+r*Math.sin(a)*st;}fit(1400,4);}
  else if(name==="accordion"){const W=Math.max(8,Math.min(w,N)),pw=Math.max(2,Math.ceil(W/8));for(let n=1;n<=N;n++){const col=(n-1)%W,row=Math.floor((n-1)/W),pi=Math.floor(col/pw),u=col%pw,z=pi%2?pw-u:u;X[n]=(pi*pw+u)*0.8;Y[n]=row+z*0.45;}fit(1400,4);out.dw=1;out.sh.W=W;}
  else if(name==="pinwheel"){const K=Math.ceil(N/Pm),W0=0.92*Math.sin(Math.PI/Pm);for(let n=1;n<=N;n++){const c=n%Pm,k=Math.floor(n/Pm),t=Math.pow((k+0.5)/K,0.6),a=TAU*c/Pm+1.6*t,u=(k*0.6180339887498949%1-0.5)*2*W0*t;X[n]=t*Math.cos(a)-u*Math.sin(a);Y[n]=-(t*Math.sin(a)+u*Math.cos(a));}fit(1400,4);}
  else if(name==="helicoid"){for(let n=1;n<=N;n++){const t=n/N,a=TAU*4*t,r=0.2+0.8*((n%Pm)+0.5)/Pm;X[n]=r*Math.cos(a);Y[n]=-(2.4*(1-t)+0.42*r*Math.sin(a))+2.4;}fit(1400,4);}
  else if(name==="tuned"){'''
rep('  else if(name==="tuned"){',br)
notes=r'''  record:()=>`A record. The numbers are written on a tape ${h.P} wide (the period P; try 30) that is wound into a spiral, so each remainder mod ${h.P} is a groove. The grooves of the primes are bright; next to each other in a groove sit numbers ${h.P} apart.`,
  target:()=>`A target: one ring for every remainder mod ${h.P} (the period P; try 30), and inside its ring a remainder's numbers run round and round. Whole rings are bright or dark.`,
  rainbow:()=>`A rainbow: one band for every remainder mod ${h.P} (the period P; try 30), its numbers running from left to right in a few arcs. Bright and dark bands are the remainders with and without primes.`,
  mosaic:()=>`A mosaic: one tile for every remainder mod ${h.P} (the period P; try 30 or 210), each tile filled in rows with the numbers of that remainder. Most tiles are dark; inside a bright tile the next primes draw their own stripes.`,
  classbands:()=>`One band for every remainder mod ${h.P} (the period P; try 30), each filled column by column with its numbers. A bright band is a remainder that primes can have; inside it the dots thin out to the right as the numbers grow.`,
  hourglass:()=>`An hourglass: two cones tip to tip. The numbers run from the top rim through the waist to the bottom rim, each on the line of its remainder mod ${h.P} (the period P; try 30), so every lane crosses the waist.`,
  accordion:()=>`Plain rows of width ${f(h.W||0)} (set the width) on a sheet folded like an accordion and seen from the side. A straight lane of the rows becomes a zigzag over the folds.`,
  pinwheel:()=>`A pinwheel: one curved blade for every remainder mod ${h.P} (the period P; try 30), the numbers moving outwards along it.`,
  helicoid:()=>`A spiral staircase seen from the side: the numbers climb four turns, each at the distance from the axis that belongs to its remainder mod ${h.P} (the period P; try 30). Every remainder is its own helix, nested inside the others.`,'''
rep('  curlicue:()=>`A curlicue:',notes+'\n  curlicue:()=>`A curlicue:')
open('lx.js','w').write(s)
o=open('opts.txt').read().rstrip('\n')+'\nrecord|Record (grooves = remainders mod P)\ntarget|Target (rings = remainders mod P)\nrainbow|Rainbow (bands = remainders mod P)\nmosaic|Mosaic (a tile per remainder mod P)\nclassbands|Bands by remainder mod P\nhourglass|Hourglass (lines = remainders mod P)\naccordion|Rows on a folded sheet\npinwheel|Pinwheel (blades = remainders mod P)\nhelicoid|Spiral staircase (helices = remainders mod P)\n'
open('opts.txt','w').write(o)
