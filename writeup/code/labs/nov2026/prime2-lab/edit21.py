s=open('lx.js').read()
def rep(a,b,c=1):
    global s
    assert s.count(a)==c,(a[:60],s.count(a)); s=s.replace(a,b)
NEW='"cone","vase","trefoil","starrows","moon","letterm","yinyang","ringrows","wheels","fishbone"'
rep('"fibword","collatz","sunrays"]','"fibword","collatz","sunrays",'+NEW+']',2)
rep('"curlicue","daisy","mobius"]','"curlicue","daisy","mobius","cone","vase","trefoil"]')
br=r'''  else if(name==="cone"||name==="vase"){const tl=0.35,ct=Math.cos(tl),st=Math.sin(tl);for(let n=1;n<=N;n++){const t=name==="cone"?Math.sqrt(n/N):n/N,r=name==="cone"?0.6*t:0.3+0.2*Math.sin(t*5.4+0.5)+0.08*t,a=TAU*(n%Pm)/Pm+0.3,x=r*Math.cos(a),z=r*Math.sin(a),h=name==="cone"?1.3*t:1.7*(1-t);X[n]=x;Y[n]=h*ct+z*st;}fit(1400,4);}
  else if(name==="trefoil"){const tl=0.5,ct=Math.cos(tl),st=Math.sin(tl);for(let n=1;n<=N;n++){const u=TAU*n/N,v=((n%Pm)+0.5)/Pm-0.5,cx0=Math.sin(u)+2*Math.sin(2*u),cy0=Math.cos(u)-2*Math.cos(2*u),cz0=-Math.sin(3*u),rr=Math.hypot(cx0,cy0)||1,ca=Math.cos(1.5*u),sa=Math.sin(1.5*u),x=cx0+v*0.9*ca*cx0/rr,y=cy0+v*0.9*ca*cy0/rr,z=cz0+v*0.9*sa;X[n]=x;Y[n]=-(y*ct+z*st);}fit(1400,4);}
  else if(["starrows","moon","letterm","yinyang","ringrows"].includes(name)){const s36=Math.sin(Math.PI/5),c36=Math.cos(Math.PI/5),IN={starrows:(x,y)=>{const r=Math.hypot(x,y);let a=Math.atan2(x,y);a=((a%(TAU/5))+TAU/5)%(TAU/5);if(a>Math.PI/5)a=TAU/5-a;return r<=0.42*s36/(0.42*s36*Math.cos(a)-(0.42*c36-1)*Math.sin(a));},moon:(x,y)=>x*x+y*y<=1&&(x-0.42)**2+y*y>0.72,letterm:(x,y)=>Math.abs(x)<=1&&Math.abs(y)<=1&&(Math.abs(x)>=0.64||(y>=-0.62&&Math.abs(Math.abs(x)-0.82*(y+0.38)/1.38)<=0.2&&Math.abs(x)<0.64)),ringrows:(x,y)=>{const q=x*x+y*y;return q<=1&&q>=0.3;},yinyang:(x,y)=>x*x+y*y<=1}[name];
   const yin=(x,y)=>{const t=x*x+(y-0.5)**2,b=x*x+(y+0.5)**2;if(t<0.018)return true;if(b<0.018)return false;if(t<0.25)return false;if(b<0.25)return true;return x<0;};
   let c0=0;for(let j=-260;j<=260;j++)for(let i=-260;i<=260;i++)if(IN(i/200,j/200))c0++;const sc=Math.sqrt(N/(c0/40000))*1.003;let n=1;X.fill(NaN);const B=Math.ceil(1.3*sc);
   for(const ph of name==="yinyang"?[1,2]:[0])for(let j=B;j>=-B&&n<=N;j--)for(let i=-B;i<=B&&n<=N;i++){const x=i/sc,y=j/sc;if(!IN(x,y))continue;if(ph&&yin(x,y)!==(ph===1))continue;X[n]=i;Y[n]=-j;n++;}fit(1400,4);out.dw=1;}
  else if(name==="wheels"){const lv=[[2,1],[3,0.5],[5,0.22],[7,0.085],[11,0.03]];for(let n=1;n<=N;n++){let x=0,y=0;for(const [p,r] of lv){const a=TAU*(n%p)/p+Math.PI/2;x+=r*Math.cos(a);y+=r*Math.sin(a);}const m=Math.floor(n/2310),rr=0.0105*Math.sqrt((m+0.5)/(N/2310)),a=m*2.399963229728653;X[n]=x+rr*Math.cos(a);Y[n]=-(y+rr*Math.sin(a));}fit(1800,4);out.dw=1;}
  else if(name==="fishbone"){const pr=[];for(let n=2;n<=N;n++)if(isP(n))pr.push(n);X.fill(NaN);X[1]=0;Y[1]=0;const per=1150,RH=64;for(let i=0;i<pr.length;i++){const p=pr[i],g=(i+1<pr.length?pr[i+1]:N+1)-p,x=(i%per)*1.2,y=Math.floor(i/per)*RH,sg=i%2?1:-1;for(let j=0;j<g&&p+j<=N;j++){X[p+j]=x+j*0.18;Y[p+j]=y+sg*j*0.5;}}fit(1400,4,true);out.dw=1;}
  else{const W=Math.max(2,Math.min(w,N)),rows=Math.ceil(N/W),kz=14/Math.max(1,rows);'''
rep('  else{const W=Math.max(2,Math.min(w,N)),rows=Math.ceil(N/W),kz=14/Math.max(1,rows);',br)
notes=r'''  cone:()=>`A cone, apex at the top. The numbers wind down from the apex, each on the straight line of its remainder mod ${h.P} (the period P; try 30), so the lanes of the wheel become the lines from the apex to the rim.`,
  vase:()=>`A vase. The numbers run from the foot to the lip, each on the meridian of its remainder mod ${h.P} (the period P; try 30). Where the vase is narrow the meridians crowd together.`,
  trefoil:()=>`A band tied into a trefoil knot. The numbers go once along the knot, each in the lane of its remainder mod ${h.P} across the band (the period P; try 30), and the band turns over one and a half times on the way.`,
  starrows:()=>`Plain rows inside a five-pointed star. Each row is as long as the star allows, so a lane of the rows is cut and shifted at every row; lanes turn into fans in the points and into arcs in the body.`,
  moon:()=>`Plain rows inside a crescent. The rows are short at the horns and long in the belly, and their left ends follow a circle: every lane bends.`,
  letterm:()=>`Plain rows inside the letter M, for Mersenne. In the two legs the rows have a fixed length, so lanes stay straight there; in the slanted strokes they shear.`,
  yinyang:()=>`Yin and yang. The first half of the numbers fills one half in rows, the second half the other, so the two halves show the same rows at two sizes of number: the half with the larger numbers is a little thinner in primes.`,
  ringrows:()=>`Plain rows inside a ring. Above and below the hole the rows are whole; beside it each row is two short pieces, so lanes break and start again.`,
  wheels:()=>`Wheels within wheels: the sieve drawn as it works. The remainder of n mod 2 picks one of two discs, its remainder mod 3 one of three inside that, then mod 5, mod 7 and mod 11. The 2,310 small discs are the remainders mod 2,310, and each holds the numbers with that remainder. At every level one place is the remainder 0, and nothing prime can live there, so only 480 of the 2,310 discs hold primes.`,
  fishbone:()=>`A fishbone: the primes are the spine, in order from left to right in ${Math.ceil(41538/1150)===0?"":""}bands, and the numbers up to the next prime are a rib, by turns up and down. The length of a rib is the gap.`,'''
rep('  curlicue:()=>`A curlicue:',notes+'\n  curlicue:()=>`A curlicue:')
rep('in ${Math.ceil(41538/1150)===0?"":""}bands','in bands')
open('lx.js','w').write(s)
o=open('opts.txt').read().rstrip('\n')+'\ncone|Cone (lines = remainders mod P)\nvase|Vase (meridians = remainders mod P)\ntrefoil|Trefoil knot band (lanes = remainders mod P)\nstarrows|Rows inside a star\nmoon|Rows inside a crescent\nletterm|Rows inside the letter M\nyinyang|Yin and yang (two halves of the numbers)\nringrows|Rows inside a ring\nwheels|Wheels within wheels (mod 2, 3, 5, 7, 11)\nfishbone|Fishbone: primes as spine, gaps as ribs\n'
open('opts.txt','w').write(o)
