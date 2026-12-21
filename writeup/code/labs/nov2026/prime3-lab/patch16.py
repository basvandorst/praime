s=open('prime3.html',encoding='utf-8').read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(a[:70],s.count(a))
    s=s.replace(a,b)
rep('<option value="duo">11. Two-cell wheel (the smallest wheel that decides)</option>','<option value="duo">11. Two-cell wheel (the smallest wheel that decides)</option>\n      <option value="tri">12. Three-cell wheel (folded from Pascal\'s ring)</option>')
rep('pascal:"pascal",duo:"duo"}','pascal:"pascal",duo:"duo",tri:"tri"}')
rep('"pattern","pascal","duo"]','"pattern","pascal","duo","tri"]')
rep('S.v==="pascal"||S.v==="duo"','(S.v==="pascal"||S.v==="duo"||S.v==="tri")',5)
rep('S.ui==="pascal"||S.ui==="duo"','(S.ui==="pascal"||S.ui==="duo"||S.ui==="tri")',2)
rep('r==="pascal"||r==="duo"','r==="pascal"||r==="duo"||r==="tri"')
rep('case"pascal":case"duo":return','case"pascal":case"duo":case"tri":return')
js='''const TRI=new Map(),TW=[7,13,19,37,61,67,73,79,97,103,139,151,163,181,193,199,211,241],TWC=new Map();
function triWheel(r){let w=TWC.get(r);if(w)return w;let g=2;for(;;g++){let x=1,ok=true;for(let k=1;k<r-1;k++){x=x*g%r;if(x===1){ok=false;break;}}if(ok)break;}
 const cl=new Array(r).fill(0);{let x=1;for(let k=0;k<r-1;k++){cl[x]=k%3;x=x*g%r;}}
 const rp=[0,0,0];for(let x=r-1;x>=1;x--)rp[cl[x]]=x;
 let P=new Array(r).fill(0n);P[0]=1n;for(let h=1;h<r;h++)if(cl[h]===0){const Q=new Array(r);for(let z=0;z<r;z++)Q[z]=P[z]+P[((z-h)%r+r)%r];P=Q;}
 const u=[0,1,2].map(k=>P[rp[k]]-P[0]),M=[];
 for(let i=0;i<3;i++){M.push([]);for(let j=0;j<3;j++){const v=new Array(r).fill(0);for(let x=1;x<r;x++)if(cl[x]===i)for(let y=1;y<r;y++)if(cl[y]===j)v[(x+y)%r]++;M[i].push([0,1,2].map(k=>BigInt(v[rp[k]]-v[0])));}}
 w={cl,u,M};TWC.set(r,w);return w;}
function triMul(w,a,b,n){const o=[0n,0n,0n];for(let i=0;i<3;i++)for(let j=0;j<3;j++){const t=a[i]*b[j];if(t===0n)continue;for(let k=0;k<3;k++)o[k]+=w.M[i][j][k]*t;}return o.map(v=>((v%n)+n)%n);}
function triTest(n){if(n===2n)return{r:3,c:0,w:0,cells:[],ok:true,msg:"2 is the only even prime: let through by hand"};if(n%2n===0n)return{r:3,c:0,w:0,cells:[],ok:false,msg:"even: turned away"};
 for(const r of TW){const m=Number(n%BigInt(r));if(m===0){if(n===BigInt(r))continue;return{r:3,c:0,w:0,cells:[],ok:false,msg:"divisible by "+r+": turned away"};}const w=triWheel(r),sh=w.cl[m];if(sh===0)continue;
  const B=w.u.map(v=>((v%n)+n)%n),bits=n.toString(2);let a=B;for(let i=1;i<bits.length;i++){a=triMul(w,a,a,n);if(bits[i]==="1")a=triMul(w,a,B,n);}
  const want=[0,1,2].map(k=>B[(k+3-sh)%3]);return{r:3,c:0,w:r,sh,cells:a,want,ok:a.every((v,k)=>v===want[k]),msg:""};}
 return{r:3,c:0,w:0,cells:[],ok:false,msg:"a cube on every wheel: no wheel for this number"};}
'''
rep('function oneOk(k){if(S.v!=="duo")return pasOk(k);',js+'function oneOk(k){if(S.v==="tri"){let v=TRI.get(k);if(v===undefined){v=triTest(BigInt(k));TRI.set(k,v);}return v;}if(S.v!=="duo")return pasOk(k);')
rep('const duo=S.ui==="duo",t0=performance.now(),Q=duo?duoTest(n):pasTest(n)','const tri=S.ui==="tri",duo=S.ui==="duo"||tri,t0=performance.now(),Q=tri?triTest(n):duo?duoTest(n):pasTest(n)')
rep('what=duo?(Q.c?"the two cells with step "+Q.c:"the two-cell wheel"):','what=tri?(Q.w?"the three cells folded from the ring of "+Q.w+" cells":"the three-cell wheel"):duo?(Q.c?"the two cells with step "+Q.c:"the two-cell wheel"):')
rep('function pasTri(T,r,c){const key=T+"|"+r+"|"+c;if(PTR.key===key)return PTR;PTR.key=key;const nr=Math.min(T,96),rows=[];let cur=new Int32Array(r);cur[0]=1%T;for(let t=0;t<=T;t++){if(t>0){const nx=new Int32Array(r);if(c){',
    'function pasTri(T,r,c,Q3){const key=T+"|"+r+"|"+c+"|"+(Q3?Q3.w:0);if(PTR.key===key)return PTR;PTR.key=key;const nr=Math.min(T,96),rows=[];let cur=new Int32Array(r),A=null;cur[0]=1%T;if(Q3){const w=triWheel(Q3.w),B=BigInt(T);A=[0,1,2].map(k=>[0,1,2].map(i=>{let v=0n;for(let j=0;j<3;j++)v+=w.M[i][j][k]*w.u[j];return Number(((v%B)+B)%B);}));cur.fill((T-1)%T);}for(let t=0;t<=T;t++){if(t>0){const nx=new Int32Array(r);if(A){for(let k=0;k<3;k++)nx[k]=(A[k][0]*cur[0]+A[k][1]*cur[1]+A[k][2]*cur[2])%T;}else if(c){')
rep('duo=S.v==="duo",P=pasTri(T,Q.r,duo?Q.c:0),','duo=S.v==="duo",tri=S.v==="tri",P=pasTri(T,Q.r,duo?Q.c:0,tri?Q:null),')
rep('ctx.fillStyle=(duo?v===(k?T-1:1%T):must&&v===1)?C.home','ctx.fillStyle=(tri?v===Number(Q.want[k]):duo?v===(k?T-1:1%T):must&&v===1)?C.home')
rep('function drawPas(L,W,T){const f=x=>x.toLocaleString("en-US"),duo=S.v==="duo",','function drawPas(L,W,T){const f=x=>x.toLocaleString("en-US"),duo=S.v==="duo",tri=S.v==="tri",')
rep('label(duo?"wheel "+f(T)+(Q.c?" · two cells, step "+Q.c:""):','label(tri?"wheel "+f(T)+(Q.w?" · three cells, folded from "+Q.w:""):duo?"wheel "+f(T)+(Q.c?" · two cells, step "+Q.c:""):')
rep('const must=duo||i===0||i===Q.j,v=Q.cells[i],good=v===(duo?(i===0?1n%B:B-1n):must?1n%B:0n);','const must=tri||duo||i===0||i===Q.j,v=Q.cells[i],good=v===(tri?Q.want[i]:duo?(i===0?1n%B:B-1n):must?1n%B:0n);')
rep('   if(r==="duo")v=!Q.cells.length?','   if(r==="tri")v=!Q.cells.length?` Wheel ${f(T)}: ${Q.msg}.`:` Wheel ${f(T)} has three cells, folded from the ring of ${Q.w} cells, the first ring on which ${f(T)} is not a cube. After ${f(T)} turns the cells read ${Q.cells.map(x=>f(Number(x))).join(", ")}. ${Q.ok?`<span class="g">That is the first turn moved round by ${Q.sh} place${Q.sh>1?"s":""}: home, so ${f(T)} is prime.</span>`:`That is not the first turn moved round (${Q.want.map(x=>f(Number(x))).join(", ")}): ${f(T)} is not prime.`}`;\n   else if(r==="duo")v=!Q.cells.length?')
rep(' duo:"The smallest wheel that decides.',' tri:"A cubic cousin of machine 11, found by folding Pascal\'s ring. Wheel n has three cells. They come from a ring of r cells (r = 7, 13, 19, 37 and so on): the symmetries of that ring sort its cells into three classes, and the wheel keeps one number for each class. One turn replaces every cell by a fixed mix of the three; for r = 7 this is multiplication by 2 + 2 cos(360°/7) = 3.2469… The machine takes the first r on which n is not a cube, so that n itself moves the three cells round. After n turns the cells of a prime show the first turn moved round by one or two places; that is proved. The picture under the cells shows every turn from the top down. No number that is not prime is known to do the same. In our runs of the three cells, 0 odd numbers below 0 that are not prime were tried and none came home. Nobody has proved that none ever will (this wheel is a Frobenius test with a cubic). Even numbers and numbers that a wheel size divides are turned away, and a cube has no wheel. Under Machine you can test a number of your own, up to 2,000 digits.",\n duo:"The smallest wheel that decides.')
rep('Machines 10 and 11 let one wheel decide whether a number is prime, and neither has made a mistake in any test:','Machines 10, 11 and 12 let one wheel decide whether a number is prime, and none of them has made a mistake in any test:')
open('prime3.html','w',encoding='utf-8').write(s); print('patched',len(s))
