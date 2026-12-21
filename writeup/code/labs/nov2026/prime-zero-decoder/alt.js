const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('function zeroCount');
const G=new Function(js.slice(a,b)+';return zetaZeros(10000);')();
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const lam=n=>{for(let p=2;p<=n;p++)if(n%p===0){let m=n;while(m%p===0)m/=p;return m===1?Math.log(p):0;}return 0;};
function F(x,K){const u=Math.log(x);let acc=0;for(let i=0;i<K;i++){const g=G[i];acc+=(0.5*Math.cos(g*u)+g*Math.sin(g*u))/(0.25+g*g);}return x-Math.log(2*Math.PI)-0.5*Math.log(1-1/(x*x))-2*Math.sqrt(x)*acc;}
const cnt=T=>{let k=0;while(k<G.length&&G[k]<=T)k++;return k;};
function est(n,T,kind){const L=Math.log(n);let s=0;for(let i=0;i<G.length&&G[i]<=T;i++){const g=G[i],w=kind==='fejer'?1-g/T:kind==='rc'?(g<T/2?1:0.5*(1+Math.cos(Math.PI*(g-T/2)/(T/2)))):1;s+=w*Math.cos(g*L);}
 const g0=kind==='fejer'?T/(2*Math.PI):kind==='rc'?0.75*T/Math.PI:T/Math.PI;return (Math.sqrt(n)-2*s)/(g0*Math.sqrt(n))*n;}
function run(lo,hi){
 const variants=[['fejer T=pi n',n=>est(n,Math.PI*n,'fejer'),n=>cnt(Math.PI*n)],['sharp T=pi n/2',n=>est(n,Math.PI*n/2,'rect'),n=>cnt(Math.PI*n/2)],['sharp T=pi n',n=>est(n,Math.PI*n,'rect'),n=>cnt(Math.PI*n)],['taper T=pi n',n=>est(n,Math.PI*n,'rc'),n=>cnt(Math.PI*n)],['taper T=0.75 pi n',n=>est(n,0.75*Math.PI*n,'rc'),n=>cnt(0.75*Math.PI*n)],
  ['step same zeros as pi n/2',n=>{const K=cnt(Math.PI*n/2);return F(n+.5,K)-F(n-.5,K);},n=>cnt(Math.PI*n/2)],['step same zeros as pi n',n=>{const K=cnt(Math.PI*n);return F(n+.5,K)-F(n-.5,K);},n=>cnt(Math.PI*n)],['step 2pi n',n=>{const K=cnt(2*Math.PI*n);return F(n+.5,K)-F(n-.5,K);},n=>cnt(2*Math.PI*n)]];
 for(const [name,f,kc] of variants){let err=0,tot=0,worstP=9,worstC=-9,rms=0;for(let n=lo|1;n<=hi;n+=2){const v=f(n),t=lam(n),L=Math.log(n);tot++;rms+=(v-t)*(v-t);const pr=isP(n);if((v>0.75*L)!==pr)err++;if(pr)worstP=Math.min(worstP,v/L);else worstC=Math.max(worstC,(v-t)/L);}
  console.log(`${lo}-${hi} ${name.padEnd(26)} zeros@hi ${String(kc(hi)).padStart(5)} errors ${String(err).padStart(3)}/${tot} rms ${Math.sqrt(rms/tot).toFixed(3)} min prime v/ln n ${worstP.toFixed(2)} max composite excess/ln n ${worstC.toFixed(2)}`);}
}
run(3,1000);run(2000,3000);
