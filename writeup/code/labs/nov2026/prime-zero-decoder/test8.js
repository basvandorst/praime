const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');let zval=575;const $=id=>({value:zval});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,zeroCount};')($);
const G=m.zetaZeros(300);
for(const K of [1,2,3,5,8,10,20,50,100,200]){let x=1,seq=[];for(let i=0;i<24;i++){x=m.riemannDecode(x,1,K);if(x===null)break;seq.push(x);}
 console.log(`K=${String(K).padStart(3)} (gamma<=${G[K-1].toFixed(1)}, rule covers n<=${Math.floor(G[K-1]/(0.2*Math.PI))}): ${seq.join(' ')}`);}
