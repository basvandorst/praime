const B=require('./core.js');const K=60000;B.zeros(K);const {Dec,isP}=B;
const lamOf=m=>{for(let d=2;d*d<=m;d++){if(m%d===0){let t=m;while(t%d===0)t/=d;return t===1?Math.log(d):0;}}return Math.log(m);};
let seed=17;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const starts=[];for(let i=0;i<14;i++)starts.push(Math.floor(20000+rnd()*60000));
const W=Number(process.env.W||96),SIG=Number(process.env.SIG||0.01);
function chol(K,n){for(let i=0;i<n;i++){const ri=K[i];for(let k=0;k<=i;k++){let acc=ri[k];const rk=K[k];for(let t=0;t<k;t++)acc-=ri[t]*rk[t];ri[k]=k===i?Math.sqrt(Math.max(acc,1e-300)):acc/rk[k];}}}
function quad(K,n,r){let q=0;const y=new Float64Array(n);for(let i=0;i<n;i++){let acc=r[i];const ri=K[i];for(let t=0;t<i;t++)acc-=ri[t]*y[t];y[i]=acc/ri[i];q+=y[i]*y[i];}return q;}
for(const om of process.argv[2].split(',').map(Number)){let out=`height ${om}:`;
 for(const lag of process.argv[3].split(',').map(Number)){let n=0,wrongFlip=0,nT=0,wrongSwap=0,floor=0,fn=0;
  for(const S of starts){const d=new Dec(S,{om:om*Math.PI,taper:'tukey7',fill:'mu',P:1000});
   for(let h=S+150;h<=S+330;h+=7){let hh=h;while(!d.cand(hh)||(lamOf(hh)>0&&!isP(hh)))hh++;const F=hh+lag+1;
    for(const m of [...d.dec.keys()])d.undo(m);d.D.clear();for(let m=d.lo;m<F;m++)if(d.cand(m))d.commit(m,lamOf(m));
    const xs=[];for(let x=hh-W;x<F;x++)xs.push(x);const nx=xs.length,C=[];for(let i=0;i<nx;i++){const r=new Float64Array(nx);r[i]=SIG;C.push(r);}
    const col=new Float64Array(nx);for(let m=F;m<=F+300;m++){if(!d.cand(m))continue;const L=Math.log(m),p=Math.min(0.95,d.mu/L),s2=p*(1-p)*L*L;for(let i=0;i<nx;i++)col[i]=d.R(xs[i],m,d.o.om);for(let i=0;i<nx;i++){const ci=s2*col[i];for(let k=0;k<=i;k++)C[i][k]+=ci*col[k];}}
    chol(C,nx);const r0=Float64Array.from(xs,x=>d.sample(x,0));const q0=quad(C,nx,r0);
    if(lag>=60){for(let i=0;i<W;i++){floor+=r0[i]*r0[i];fn++;}}
    const vt=lamOf(hh),dv=vt>0?vt:-Math.log(hh);const r1=Float64Array.from(xs,(x,i)=>r0[i]+dv*d.R(x,hh,d.o.om));n++;if(quad(C,nx,r1)<q0)wrongFlip++;
    if(d.cand(hh+2)&&hh+2<F&&(lamOf(hh+2)>0)!==(vt>0)&&!(lamOf(hh+2)>0&&!isP(hh+2))){const v2=lamOf(hh+2),dv2=v2>0?v2:-Math.log(hh+2);const r2=Float64Array.from(xs,(x,i)=>r0[i]+dv*d.R(x,hh,d.o.om)+dv2*d.R(x,hh+2,d.o.om));nT++;if(quad(C,nx,r2)<q0)wrongSwap++;}
   }}
  out+=`  look right ${lag}: flips ${wrongFlip}/${n}, twin swaps ${wrongSwap}/${nT}`+(fn?` (noise floor ${Math.sqrt(floor/fn).toFixed(3)})`:'');}
 console.log(out);}
