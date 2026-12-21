s=open('lx.js').read()
def rep(a,b,c=1):
    global s
    assert s.count(a)==c,(a[:60],s.count(a)); s=s.replace(a,b)
NEW='"hexrows","crossrows","droprows","bowl","spring","cantor","clocks","ziggurat"'
rep('"flowerrows","eight","leaf","struck"]','"flowerrows","eight","leaf","struck",'+NEW+']',2)
rep('"helicoid","rainbow","tornado","eight"]','"helicoid","rainbow","tornado","eight","bowl","spring"]')
rep('["starrows","moon","letterm","yinyang","ringrows"].includes(name)','["starrows","moon","letterm","yinyang","ringrows","hexrows","crossrows","droprows"].includes(name)')
rep('ringrows:(x,y)=>{const q=x*x+y*y;return q<=1&&q>=0.3;},','ringrows:(x,y)=>{const q=x*x+y*y;return q<=1&&q>=0.3;},hexrows:(x,y)=>Math.abs(x)<=1&&Math.abs(y)<=0.866&&Math.abs(y)<=1.732*(1-Math.abs(x)),crossrows:(x,y)=>(Math.abs(x)<=0.36&&Math.abs(y)<=1)||(Math.abs(y)<=0.36&&Math.abs(x)<=1),droprows:(x,y)=>x*x+(y+0.3)**2<=0.6||(y>=0&&y<=1.25&&Math.abs(x)<=0.7*(1.25-y)/1.25),')
rep('["hexaflake","pentaflake","carpet","vicsek"].includes(name)','["hexaflake","pentaflake","carpet","vicsek","cantor","clocks"].includes(name)')
rep('vicsek:[5,1/3,[[0,0],[2/3,0],[0,2/3],[-2/3,0],[0,-2/3]]]}','vicsek:[5,1/3,[[0,0],[2/3,0],[0,2/3],[-2/3,0],[0,-2/3]]],cantor:[4,1/3,[[-2/3,-2/3],[2/3,-2/3],[-2/3,2/3],[2/3,2/3]]],clocks:[12,0.2,[0,1,2,3,4,5,6,7,8,9,10,11].map(k=>[0.78*Math.sin(k*TAU/12),0.78*Math.cos(k*TAU/12)])]}')
br=r'''  else if(name==="bowl"){const tl=0.5,ct=Math.cos(tl),st=Math.sin(tl);for(let n=1;n<=N;n++){const r=0.9*Math.sqrt(n/N),a=TAU*(n%Pm)/Pm+0.3;X[n]=r*Math.cos(a);Y[n]=-(0.9*r*r*ct)+r*Math.sin(a)*st;}fit(1400,4);}
  else if(name==="spring"){for(let n=1;n<=N;n++){const t=n/N,a=TAU*12*t,c=(n%Pm)/Pm;X[n]=3.2*t+0.2*c+0.1*Math.cos(a);Y[n]=-0.55*Math.sin(a);}fit(1400,4);}
  else if(name==="ziggurat"){let n=1,k=1,row=0;X.fill(NaN);while(n<=N){const wk=60*k;for(let rr=0;rr<12&&n<=N;rr++,row++)for(let j=0;j<wk&&n<=N;j++,n++){X[n]=j-wk/2;Y[n]=row;}k++;}fit(1400,4);out.dw=1;out.sh.k=k-1;}
  else if(name==="tuned"){'''
rep('  else if(name==="tuned"){',br)
notes=r'''  hexrows:()=>`Plain rows inside a hexagon: the rows grow to the middle and shrink again, so lanes lean one way in the upper half and the other way in the lower.`,
  crossrows:()=>`Plain rows inside a cross: short rows in the upright, long rows in the bar. Each part has rows of one fixed length, so lanes are straight inside a part and jump where the width changes.`,
  droprows:()=>`Plain rows inside a drop: from the tip, where a row holds a few numbers, to the round belly.`,
  bowl:()=>`A bowl seen from the side: the numbers spiral up from the bottom, each on the curve of its remainder mod ${h.P} (the period P; try 30).`,
  spring:()=>`A spring of twelve coils: the numbers run along the wire, and across it each sits in the lane of its remainder mod ${h.P} (the period P; try 30).`,
  cantor:()=>`Cantor dust: four squares in the corners, each again four squares. The last digit of n in base 4 picks the corner, the digit before it the corner inside. Odd numbers end in 1 or 3, so the primes fill two of the four large squares, and inside those every smaller square alike.`,
  clocks:()=>`A clock of clocks. The remainder of n mod 12 picks the hour on the large dial; the next digit in base 12 picks the hour on the small dial that stands there, and so on. Primes stand only at 1, 5, 7 and 11 o'clock of the large dial; on the smaller dials every hour is used.`,
  ziggurat:()=>`A ziggurat of ${h.k} terraces: twelve rows of width 60, then twelve of width 120, of 180, and so on, each terrace centred. Every width is a multiple of 30, so the lanes of the wheel run straight down through all the terraces.`,'''
rep('  curlicue:()=>`A curlicue:',notes+'\n  curlicue:()=>`A curlicue:')
open('lx.js','w').write(s)
o=open('opts.txt').read().rstrip('\n')+'\nhexrows|Rows inside a hexagon\ncrossrows|Rows inside a cross\ndroprows|Rows inside a drop\nbowl|Bowl (curves = remainders mod P)\nspring|Spring (lanes = remainders mod P)\ncantor|Cantor dust (base 4)\nclocks|Clock of clocks (base 12)\nziggurat|Ziggurat (terraces of width 60, 120, 180, …)\n'
open('opts.txt','w').write(o)
