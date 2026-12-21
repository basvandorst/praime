const fs=require('fs');
const load=f=>{const html=fs.readFileSync(f,'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1425});return new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode};')($)};
const o=load(process.argv[2]),n=load(process.argv[3]);const A=o.zetaZeros(100),B=n.zetaZeros(100);let md=0,at=0;for(let i=0;i<100;i++){const d=Math.abs(A[i]-B[i]);if(d>md){md=d;at=i}}
console.log('first 100 zeros: largest difference',md,'at',at,A[at],B[at],'lengths',A.length,B.length);
for(const p of [727,733,739,743,811,821])console.log(p,o.riemannDecode(p,1,100,1,true),n.riemannDecode(p,1,100,1,true));
