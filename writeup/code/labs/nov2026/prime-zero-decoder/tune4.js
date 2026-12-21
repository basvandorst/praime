const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const src0=js.slice(a,b);const G=new Function('$',src0+';return zetaZeros(10000);')($).slice();
function build(ed){let src=src0.replace(/function zetaZeros\(K\)\{[\s\S]*?\n\}\n/,'function zetaZeros(K){return ZZ;}\n').replace('const Z30=','const ZZ='+JSON.stringify(G)+';const Z30=');
 for(const [x,y] of ed){if(!src.includes(x))throw new Error('missing '+x);src=src.replace(x,y);}return new Function('$',src+';return {riemannDecode};')($);}
function run(m,S,N){let bad=[],tot=0;for(let p=S;p<=N;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,10000,1,true)!==q)bad.push(p);}return `${bad.length}/${tot}${bad.length?' (first '+bad[0]+')':''}`;}
for(const cfg of process.argv.slice(3)){const [L,U,lam,d0,band]=cfg.split(',');
 const ed=[['const U=12,fut','const U='+U+',fut'],['for(let d=1;d<=40;d++)','for(let d='+(d0||1)+';d<='+L+';d++)'],['M[j][j]+=0.03','M[j][j]+='+lam],['st.keep=linear?48:','st.keep=linear?'+(Number(L)+8)+':']];
 if(band)ed.push(['om:depth===1?0.2*Math.PI:','om:depth===1?'+band+'*Math.PI:']);
 const m=build(ed);const t=Date.now();
 console.log(`samples n−${d0||1}…n−${L}, ${U} unknowns, ridge ${lam}, band ${band||0.2}π: 100-1600 ${run(m,100,1600)} | 500-3000 ${run(m,500,3000)} | 3000-9000 ${run(m,3000,9000)} | 9000-${band&&band>0.2?12400:15600} ${run(m,9000,band&&band>0.2?12400:15600)}  [${Date.now()-t} ms]`);}
