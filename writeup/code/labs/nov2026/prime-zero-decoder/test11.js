const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,riemannPoint,riemannWheel6,riemannNext};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(10000);
function reach(f,K,lim){let p=1,cnt=0;while(p<lim){let q=p+1;while(!isP(q))q++;const y=f(p,K);if(y!==q)return [q,cnt];p=q;cnt++;}return [null,cnt];}
console.log('zeros  gamma_K   decoder: first wrong prime (primes right before it)   6k±1 detector   odd spikes   step');
for(const K of [1,2,3,5,10,20,30,50,100,200,300,500,1000,2000,3000,5000]){
 const d=reach((p,k)=>m.riemannDecode(p,1,k),K,40000),w=reach(m.riemannWheel6,K,40000),o=reach(m.riemannPoint,K,40000),st=reach(m.riemannNext,K,40000);
 console.log(`${String(K).padStart(5)} ${G[K-1].toFixed(1).padStart(8)}   ${String(d[0]).padStart(6)} (${String(d[1]).padStart(4)} primes, ${(d[1]/K).toFixed(2)} per zero, n/gamma = ${(d[0]/G[K-1]).toFixed(2)})   ${String(w[0]).padStart(6)}   ${String(o[0]).padStart(6)}   ${String(st[0]).padStart(6)}`);}
