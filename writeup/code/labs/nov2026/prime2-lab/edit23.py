s=open('lx.js').read()
def rep(a,b,c=1):
    global s
    assert s.count(a)==c,(a[:60],s.count(a)); s=s.replace(a,b)
NEW='"leftsacks","leftulam","leftklauber","tornado","ball","flowerrows","eight","leaf"'
rep('"accordion","pinwheel","classbands","helicoid","rainbow"]','"accordion","pinwheel","classbands","helicoid","rainbow",'+NEW+']',2)
rep('"hourglass","pinwheel","classbands","helicoid","rainbow"]','"hourglass","pinwheel","classbands","helicoid","rainbow","tornado","eight"]',1)
br=r'''  else if(name==="leftsacks"||name==="leftulam"||name==="leftklauber"){const y0=Math.round(Math.pow(N,0.4027)),sf=new Int32Array(N+1);for(let i=2;i<=N;i++)if(!sf[i])for(let j=i;j<=N;j+=i)if(!sf[j])sf[j]=i;out.parity=new Uint8Array(N+1);let ns=0,nc=0,near=0;X.fill(NaN);
   for(let n=y0+1;n<=N;n++){if(sf[n]<=y0&&sf[n]!==n)continue;ns++;const cp=sf[n]!==n;if(cp){nc++;out.parity[n]=2;const q=sf[n],c=n/q;if((q+c)/2-Math.floor(Math.sqrt(n))<=3)near++;}
    if(name==="leftsacks"){const r=Math.sqrt(n),a=TAU*r;X[n]=r*Math.cos(a);Y[n]=-r*Math.sin(a);}
    else if(name==="leftulam"){const k=Math.ceil((Math.sqrt(n)-1)/2);let t=2*k+1,m=t*t;t-=1;if(n>=m-t){X[n]=k-(m-n);Y[n]=k;}else{m-=t;if(n>=m-t){X[n]=-k;Y[n]=k-(m-n);}else{m-=t;if(n>=m-t){X[n]=-k+(m-n);Y[n]=-k;}else{X[n]=k;Y[n]=-k+(m-n-t);}}}}
    else{const r=Math.ceil(Math.sqrt(n));X[n]=n-(r-1)*(r-1)-r;Y[n]=r;}}
   fit(1420,4);out.dw=name==="leftsacks"?2:1;out.sh.y0=y0;out.sh.ns=ns;out.sh.nc=nc;out.sh.near=near;out.tip=n=>out.parity[n]===2?` = ${sf[n]} × ${n/sf[n]} = ${(sf[n]+n/sf[n])/2}² − ${(n/sf[n]-sf[n])/2}²`:"";}
  else if(name==="tornado"){const tl=0.3,ct=Math.cos(tl),st=Math.sin(tl);for(let n=1;n<=N;n++){const t=n/N,r=0.08+0.9*Math.pow(1-t,2.2),a=TAU*(n%Pm)/Pm+3*t;X[n]=r*Math.cos(a);Y[n]=1.5*t*ct+r*Math.sin(a)*st;}fit(1400,4);}
  else if(name==="ball"){for(let n=1;n<=N;n++){const z=Math.cos(n*0.0031415926*TAU/TAU*2.0001),a=n*2.399963229728653,zz=1-2*((n*0.6180339887498949)%1),cl=Math.sqrt(1-zz*zz),b=n*0.7548776662466927%1*TAU;const x=cl*Math.cos(b),y=cl*Math.sin(b);if(y>=0){X[n]=x;Y[n]=-zz;}else{X[n]=2.15-x;Y[n]=-zz;}}fit(1400,4);}
  else if(name==="flowerrows"||name==="leaf"){const IN=name==="leaf"?(x,y)=>(x-0.62)**2+y*y<=1.384&&(x+0.62)**2+y*y<=1.384:(x,y)=>{const r=Math.hypot(x,y),a=Math.atan2(y,x);return r<=0.45+0.55*Math.abs(Math.cos(3*a));};let c0=0;for(let j=-260;j<=260;j++)for(let i=-260;i<=260;i++)if(IN(i/200,j/200))c0++;const sc=Math.sqrt(N/(c0/40000))*1.006;let n=1;X.fill(NaN);const B=Math.ceil(1.3*sc);for(let j=B;j>=-B&&n<=N;j--)for(let i=-B;i<=B&&n<=N;i++){if(!IN(i/sc,j/sc))continue;X[n]=i;Y[n]=-j;n++;}fit(1400,4);out.dw=1;}
  else if(name==="eight"){for(let n=1;n<=N;n++){const u=TAU*n/N,v=((n%Pm)+0.5)/Pm-0.5,d=1+Math.sin(u)*Math.sin(u),cx0=1.6*Math.cos(u)/d,cy0=1.6*Math.sin(u)*Math.cos(u)/d,tx=-Math.sin(u)*(1+Math.sin(u)**2)-2*Math.cos(u)**2*Math.sin(u),ty=Math.cos(2*u)*(1+Math.sin(u)**2)-Math.sin(2*u)*Math.sin(u)*Math.cos(u),tl=Math.hypot(tx,ty)||1;X[n]=cx0-ty/tl*v*0.42;Y[n]=-(cy0+tx/tl*v*0.42);}fit(1400,4);}
  else if(name==="tuned"){'''
rep('  else if(name==="tuned"){',br)
notes=r'''  leftsacks:()=>`What the sieve leaves, on Sacks's spiral (the squares lie on the ray to the right). Only the ${f(h.ns)} numbers with no prime factor up to ${h.y0} are drawn: primes dark, and green the ${f(h.nc)} composites that are left, each a product of two primes above ${h.y0}. A product (t − s)(t + s) = t² − s² lies a fraction s²/2t of a turn before the ray of squares, so products of two nearly equal primes gather in a wedge just below the ray, on one curve for every s: ${f(h.near)} green dots have t within 3 of √n. Elsewhere green and dark look mixed at random, and that is what a coin model of the primes assumes everywhere.`,
  leftulam:()=>`What the sieve leaves, on Ulam's spiral: the ${f(h.ns)} numbers with no prime factor up to ${h.y0}; primes dark, the ${f(h.nc)} leftover composites green. The squares lie on two diagonals of the spiral, and the green products of two nearly equal primes (${f(h.near)} with t within 3 of √n) lie on lines beside them.`,
  leftklauber:()=>`What the sieve leaves, in Klauber's triangle (row r ends at r²): the ${f(h.ns)} numbers with no prime factor up to ${h.y0}; primes dark, the ${f(h.nc)} leftover composites green. The right edge is the squares, and the green numbers r² − s² lie at the fixed distances s² from it, on lines parallel to the edge (${f(h.near)} with t within 3 of √n).`,
  tornado:()=>`A funnel: wide at the top, narrow below. The numbers sink from the rim, each on the line of its remainder mod ${h.P} (the period P; try 30), and the lines twist half a turn on the way down.`,
  ball:()=>`A ball of yarn, front and back: every number at a point of a sphere, spread evenly by two golden ratios. Nothing arithmetic steers the place, so this is how primes look when the layout knows nothing about them.`,
  flowerrows:()=>`Plain rows inside a flower with six petals. Rows are cut into pieces where the petals part, so lanes break at the notches.`,
  leaf:()=>`Plain rows inside a leaf (two arcs). The rows grow and shrink smoothly, so every lane bends into a curve that follows the outline.`,
  eight:()=>`A band laid in a figure of eight. The numbers go once along the curve, each in the lane of its remainder mod ${h.P} across the band (the period P; try 30); at the crossing the band lies over itself.`,'''
rep('  curlicue:()=>`A curlicue:',notes+'\n  curlicue:()=>`A curlicue:')
open('lx.js','w').write(s)
o=open('opts.txt').read().rstrip('\n')+'\nleftsacks|What the sieve leaves on Sacks’s spiral\nleftulam|What the sieve leaves on Ulam’s spiral\nleftklauber|What the sieve leaves in Klauber’s triangle\ntornado|Funnel (lines = remainders mod P)\nball|Ball of yarn (a neutral sphere)\nflowerrows|Rows inside a flower\nleaf|Rows inside a leaf\neight|Figure of eight band (lanes = remainders mod P)\n'
open('opts.txt','w').write(o)
