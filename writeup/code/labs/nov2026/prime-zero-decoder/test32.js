const fs=require('fs');
const load=f=>{const html=fs.readFileSync(f,'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1250});return new Function('$',js.slice(a,b)+';return {zetaZeros,Zt:(typeof Zt!=="undefined"?Zt:null)};')($)};
const o=load(process.argv[2]),n=load(process.argv[3]);
const A=o.zetaZeros(100000).slice(0,100000),B=n.zetaZeros(100000).slice(0,100000);
const N=T=>T/(2*Math.PI)*Math.log(T/(2*Math.PI*Math.E))+7/8;
console.log('old last',A[99999],'new last',B[99999],'N(T) old',N(A[99999]).toFixed(2),'new',N(B[99999]).toFixed(2));
let i=0,j=0,onlyA=[],onlyB=[];
while(i<A.length&&j<B.length){const d=A[i]-B[j];if(Math.abs(d)<1e-6){i++;j++}else if(d<0){onlyA.push(A[i]);i++}else{onlyB.push(B[j]);j++}}
console.log('only in old',onlyA.length,'only in new',onlyB.length);
console.log('old-only sample',onlyA.slice(0,6));console.log('new-only sample',onlyB.slice(0,6));
const Z=n.Zt;if(Z){let badA=0,badB=0;for(const t of onlyA)if(Math.abs(Z(t))>1e-4)badA++;for(const t of onlyB)if(Math.abs(Z(t))>1e-4)badB++;console.log('|Z|>1e-4 at old-only',badA,'at new-only',badB);
for(const t of onlyB.slice(0,4))console.log(t,Z(t-1e-4),Z(t),Z(t+1e-4));for(const t of onlyA.slice(0,4))console.log('old',t,Z(t-1e-4),Z(t),Z(t+1e-4));}
