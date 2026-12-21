const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const base=new Function('$',js.slice(a,b)+';return {zetaZeros};')($);const G=base.zetaZeros(4000).slice();
function score(tr,S,N,K){const src=js.slice(a,b).replace('function zeroCount','function zetaZerosX(){} function zeroCount')+';const _G='+JSON.stringify(tr)+';';
 const m=new Function('$',js.slice(a,b).replace(/function zetaZeros\(K\)\{[\s\S]*?\n\}\n/,'function zetaZeros(K){return ZZ;}\n').replace('const Z30=','const ZZ='+JSON.stringify(tr)+';const Z30=')+';return {riemannDecode};')($);
 let ok=0,tot=0;for(let p=S;p<=N;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,K)===q)ok++;}return ok+'/'+tot;}
let seed=7;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648-0.5;};
const S=5000,N=5400,K=3400;
console.log('real zeros                         ',score(G,S,N,K));
console.log('each zero moved by up to ±0.005    ',score(G.map(g=>g+0.01*rnd()),S,N,K));
console.log('each zero moved by up to ±0.05     ',score(G.map(g=>g+0.1*rnd()),S,N,K));
console.log('each zero moved by up to ±0.5      ',score(G.map(g=>g+rnd()),S,N,K));
console.log('all zeros stretched by 0.1 %       ',score(G.map(g=>g*1.001),S,N,K));
console.log('evenly spaced fake zeros, same count',score(G.map((g,i)=>G[0]+(G[K-1]-G[0])*i/(K-1)),S,N,K));
