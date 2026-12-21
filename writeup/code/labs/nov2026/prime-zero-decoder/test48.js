const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,zeroSumTaper,riemannDecode};')($);
const K=1000000,G=m.zetaZeros(K);let seed=3;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};let w=0,t1=0,t2=0;
for(let it=0;it<300;it++){const x=Math.floor(700+rnd()*(it%3?1800000:80000)),L=Math.log(x),T=0.1*Math.PI*x;let s=0;let t=process.hrtime.bigint();
 for(let i=0;i<K&&G[i]<=T;i++){const u=G[i]/T;s+=(u<0.9?1:0.5*(1+Math.cos(Math.PI*(u-0.9)/0.1)))*Math.cos(G[i]*L);}t1+=Number(process.hrtime.bigint()-t);t=process.hrtime.bigint();
 const v=m.zeroSumTaper(G,K,T,L);t2+=Number(process.hrtime.bigint()-t);w=Math.max(w,Math.abs(v-s));}
console.log('tapered sum: largest error vs direct',w.toExponential(2),'direct ms',(t1/1e6).toFixed(0),'fast ms (random jumps, worst case)',(t2/1e6).toFixed(0));
const isP=n=>{if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return n>1};
for(const S of [5000,100000,1000000,1890000]){const t=Date.now();let bad=0,tot=0;for(let p=S;p<=S+400;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,K,4,true)!==q)bad++;}console.log(`circle ${S}: ${bad} wrong of ${tot}, ${Date.now()-t} ms`);}
