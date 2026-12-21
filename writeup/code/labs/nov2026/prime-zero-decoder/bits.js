const fs=require('fs');const html=fs.readFileSync('$LIVE_SITE/public/prime.html','utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const src0=js.slice(a,b);const G=new Function('$',src0+';return zetaZeros(5000);')($).slice();
function mk(Z){return new Function('$',src0.replace(/function zetaZeros\(K\)\{[\s\S]*?\n\}\n/,'function zetaZeros(K){return ZZ;}\n').replace('const Z30=','const ZZ='+JSON.stringify(Z)+';const Z30=')+';return {riemannDecode};')($);}
const reach=(m,K)=>{let p=1,n=0;while(p<14000){let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,1,K,1,true)!==q)return [q,n];p=q;n++;}return [null,n];};
const K=5000,sp=(G[K-1]-G[K-501])/500;
console.log(`5000 zeros, mean spacing near the top ${sp.toFixed(3)}; exact zeros: first wrong prime ${reach(mk(G),K)[0]}`);
for(const d of [0.01,0.02,0.03,0.05,0.08,0.1,0.15,0.2,0.3]){const Z=G.map(g=>Math.round(g/d)*d);const r=reach(mk(Z),K);
 // bits per zero if each zero is stored as its distance to the previous one on this grid (entropy of the rounded gaps)
 const cnt=new Map();for(let i=1;i<K;i++){const k=Math.round((Z[i]-Z[i-1])/d);cnt.set(k,(cnt.get(k)||0)+1);}let H=0;for(const v of cnt.values()){const p=v/(K-1);H-=p*Math.log2(p);}
 console.log(`zeros rounded to a grid of ${d}: first wrong prime ${r[0]} after ${r[1]} primes; gap entropy ${H.toFixed(2)} bits per zero → ${(H*K/Math.max(1,r[1])).toFixed(1)} bits per prime read`);}
