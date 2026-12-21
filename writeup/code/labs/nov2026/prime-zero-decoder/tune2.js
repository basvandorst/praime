const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const src0=js.slice(a,b);
const G=new Function('$',src0+';return zetaZeros(2000);')($).slice();
function build(edits){let src=src0.replace(/function zetaZeros\(K\)\{[\s\S]*?\n\}\n/,'function zetaZeros(K){return ZZ;}\n').replace('const Z30=','const ZZ='+JSON.stringify(G)+';const Z30=');
 for(const [x,y] of edits){if(!src.includes(x))throw new Error('missing '+x);src=src.replace(x,y);}
 return new Function('$',src+';return {riemannDecode};')($);}
function reach(m,K,lim=9000){let p=1;while(p<lim){let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,1,K)!==q)return q;p=q;}return lim;}
const Ks=[100,200,300,500,700,1000,1500];
for(const cfg of process.argv.slice(3)){const [J,lead,decay]=cfg.split(',');const ed=[['DEC_J=12','DEC_J='+J]];if(lead)ed.push(['DEC_LEAD=24','DEC_LEAD='+lead]);if(decay)ed.push(['DEC_DECAY=0.25','DEC_DECAY='+decay]);
 const m=build(ed);const r=Ks.map(K=>reach(m,K));console.log(`window of ${String(J).padStart(2)} numbers (${2**J} patterns), lead ${lead||24}, decay ${decay||0.25}: mean n/γ ${(r.reduce((s,v,i)=>s+v/G[Ks[i]-1],0)/Ks.length).toFixed(2)}   ${r.join(' ')}`);}
