const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1500});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,zeroSum,ZS,riemannDecode,riemannAuto,lambdaHat};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(1000000),K=G.length;let seed=5;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
let w=0;for(let it=0;it<400;it++){const x=Math.floor(50+rnd()*(it%2?1200000:60000)),L=Math.log(x),T=(it%3?0.15:0.5)*Math.PI*x;let sr=0,i=0;for(;i<K&&G[i]<=T;i++)sr+=Math.cos(G[i]*L);w=Math.max(w,Math.abs(sr-m.zeroSum(G,K,T,L)));if(i!==m.ZS.i)console.log('index mismatch');}
console.log('largest error vs direct sum, mixed heights and sizes:',w.toExponential(2));
for(const S of [1,1000,5000,20000,60000,300000,1200000]){let t=Date.now(),bad=0,tot=0;for(let p=S;p<=S+400;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(S>=5&&m.riemannDecode(p,S,K,1,true)!==q)bad++;if(m.riemannAuto(p,S,K)!==q)bad++;m.lambdaHat(p,K);}
 console.log(`circle at ${S}, slider at 1,000,000 zeros: ${bad} wrong of ${tot}, ${Date.now()-t} ms`);}
