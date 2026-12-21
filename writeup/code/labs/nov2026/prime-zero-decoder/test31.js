const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');let zv=1500;const $=id=>({value:zv});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,zeroCount,riemannDecode,riemannAuto};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
let t=Date.now();const K=m.zeroCount();const G=m.zetaZeros(K);console.log(`slider at the top: ${K} zeros in ${Date.now()-t} ms, height ${G[K-1].toFixed(0)}`);
for(const [S,N2] of [[300000,300400],[600000,600400],[900000,900400],[1140000,1140400]]){t=Date.now();let ok=0,ok2=0,tot=0;for(let p=S;p<=N2;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,K,1,true)===q)ok++;if(m.riemannAuto(p,S,K)===q)ok2++;}
 console.log(`circle ${S}-${N2}: 134 ${ok}/${tot}, automatic ${ok2}/${tot} [${Date.now()-t} ms]`);}
const reach=K2=>{let p=1;while(p<80000){let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,1,K2,1,true)!==q)return q;p=q;}return null;};
console.log('regression, first wrong prime: '+[100,1000,10000].map(k=>`${k}: ${reach(k)}`).join('   '));
