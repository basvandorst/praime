const fs=require('fs');const html=fs.readFileSync('/tmp/claude-1000/-home-bas-praime/67f6a8f5-127c-4edb-b7cd-db53b12e74ae/scratchpad/new_prime.html','utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const grab=name=>{const i=js.indexOf('function '+name+'(');let d=0,j=js.indexOf('{',i);for(let k=j;k<js.length;k++){if(js[k]==='{')d++;if(js[k]==='}'){d--;if(!d)return js.slice(i,k+1);}}};
const m=new Function('$',grab('prime')+js.slice(a,b)+';return {zetaZeros,riemannDecode,riemannTwoPoint,riemannRecursion,riemannClass,riemannMod24,riemannMod840,riemannAuto,riemannPoint,riemannWheel6,golombNext,leastWitness};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(10000);const cnt=T=>{let k=0;while(k<G.length&&G[k]<=T)k++;return Math.min(10000,k+1);};
let seed=12345;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const M=[['131 recursion',0.4,(p,S,K)=>m.riemannRecursion(p,S,K),5,24000],['133 two-point',0.25,(p,S,K)=>m.riemannTwoPoint(p,S,K),500,12000],['134 left-sample',0.31,(p,S,K)=>m.riemannDecode(p,S,K,1,true),1,40000],['128 search',0.2,(p,S,K)=>m.riemannDecode(p,S,K),5,15000],['135 two sets',0.126,(p,S,K)=>m.riemannClass(p,S,K),100,17000],['136 eight sets',0.034,(p,S,K)=>m.riemannMod24(p,S,K),100,66000],['137 192 sets',0.0045,(p,S,K)=>m.riemannMod840(p,S,K),4000,79000],['138 automatic',0.31,(p,S,K)=>m.riemannAuto(p,S,K),1,40000],['139 coprime to 210',0.31,(p,S,K)=>m.riemannDecode(p,S,K,4,true),1,40000]];
for(const [name,need,f,minS,maxN] of M){let cfg=0,arrows=0,wrong=0,crash=0,worst='',t=Date.now();
 for(let it=0;it<60;it++){const C=100+Math.floor(rnd()*900),S=Math.max(1,Math.floor(rnd()*(Math.min(maxN,G[9999]/(need*Math.PI))-C-60))),N=S+C-1,K=cnt(need*Math.PI*(N+60)*1.02);cfg++;
  for(let p=Math.max(2,S);p<=N;p++){if(!isP(p))continue;let q=p+1;while(!isP(q))q++;let y;try{y=f(p,S,K);}catch(e){crash++;worst=String(e).slice(0,80);continue;}arrows++;if(y!==q){wrong++;if(!worst)worst=`S=${S} C=${C} K=${K}: ${p}->${y}`;}}}
 console.log(`${name.padEnd(16)} ${cfg} random circles (enough zeros for each), ${arrows} arrows, wrong ${wrong}, exceptions ${crash} ${worst}  [${Date.now()-t} ms]`);}
let ex=0;for(const K of [0,1,2,5]){for(const S of [1,7,97,1000,999999000]){for(const f of M.map(x=>x[2])){try{f(S+2,S,K);f(S+50,S,K);}catch(e){ex++;console.log('exception',K,S,String(e).slice(0,100));}}}}
console.log('edge settings (0 to 5 zeros, starts 1 to 999,999,000): exceptions',ex);
