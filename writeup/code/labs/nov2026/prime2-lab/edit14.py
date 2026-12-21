s=open('lx.js').read()
def rep(a,b,c=1):
    global s
    assert s.count(a)==c,(a[:50],s.count(a)); s=s.replace(a,b)
rep('"lean","sqwalk","curve"]','"lean","sqwalk","curve","famplus","famminus"]')
br=r''' else if(name==="famplus"||name==="famminus"){const sh=name==="famplus"?1:-1,M=N+1,gp=new Int32Array(M+1),pr=[];for(let i=2;i<=M;i++)if(!gp[i]){if(i<=N)pr.push(i);for(let j=i;j<=M;j+=i)gp[j]=i;}else if(gp[i]===i&&i<=N)pr.push(i);
  const par=new Int32Array(N+1),sz=new Int32Array(N+1),st=new Int32Array(N+1),cur=new Int32Array(N+1),dep=new Int16Array(N+1),fo=new Int32Array(N+1),se=new Int32Array(N+1),fi=new Int32Array(N+1),si=new Int32Array(N+1);
  for(const q of pr){if(q>2)par[q]=gp[q+sh];sz[q]=1;}for(let i=pr.length-1;i>0;i--)sz[par[pr[i]]]+=sz[pr[i]];
  const fl=[],dc=[];let mxd=0,mxq=2,n2=0;cur[2]=1;
  for(const q of pr){if(q===2)continue;const p=par[q];st[q]=cur[p];cur[p]+=sz[q];cur[q]=st[q]+1;dep[q]=dep[p]+1;if(dep[q]===1){fo[q]=q;fi[q]=fl.length;fl.push(q);}else{fo[q]=fo[p];fi[q]=fi[p];}if(dep[q]===2){se[q]=q;si[q]=n2++;}else if(dep[q]>2){se[q]=se[p];si[q]=si[p];}if(dep[q]>mxd){mxd=dep[q];mxq=q;}dc[dep[q]]=(dc[dep[q]]||0)+1;}
  const tot=pr.length,G=tot/70,Wt=tot+G*Math.max(0,fl.length-1),Hb=1000/(mxd+1),lN=Math.log(N);out.parity=new Uint8Array(N+1);for(const q of pr)out.parity[q]=dep[q]<2?2:si[q]%2?1:0;
  out.dw=2;hid(1400,1000,n=>n<2||gp[n]!==n?null:[(st[n]+fi[n]*G)/Wt*1392+2,(dep[n]+0.06+0.88*Math.log(n)/lN)*Hb]);
  const ex=MEXP.filter(e=>e>2&&e<=N),eb={};for(const e of ex)eb[fo[e]]=(eb[fo[e]]||0)+1;
  out.fa={sh,tot,fl:fl.map(q=>({q,n:sz[q]})),dc,mxd,mxq,ex:ex.length,eb};
  out.tip=n=>{if(n<3||gp[n]!==n)return "";const ch=[n];let x=n;while(x>2&&ch.length<14){x=par[x];ch.push(x);}return ` · family of ${fo[n]}: ${ch.join(" → ")}`;};}
 return out;}'''
rep(' return out;}',br,1)
notes=r''' if((L==="famplus"||L==="famminus")&&o.fa){const a=o.fa,pl=a.sh>0,top=a.fl.slice().sort((x,y)=>y.n-x.n),shr=top.slice(0,6).map(x=>`${f(x.q)}: ${pc(x.n,a.tot-1)}`).join(", "),exs=top.filter(x=>a.eb[x.q]).map(x=>`${f(x.q)}: ${a.eb[x.q]} (${(a.ex*x.n/(a.tot-1)).toFixed(1)} expected)`).join(", "),txt=`Every odd prime q points to a smaller prime: the largest prime factor of q ${pl?"+":"−"} 1. Follow the pointers and you always end at 2. The last prime before 2 is one whose q ${pl?"+":"−"} 1 is a power of 2, and that is a ${pl?"Mersenne prime (3, 7, 31, 127, 8,191, …)":"Fermat prime (3, 5, 17, 257 and 65,537 are the only ones known)"}. So every odd prime belongs to the family of exactly one ${pl?"Mersenne":"Fermat"} prime. The picture is that family tree for the ${f(a.tot)} primes up to ${NN}: 2 at the top, the ${a.fl.length} founders below it (green), and every prime one band below the prime it points to; inside a band larger primes lie lower. Each family is as wide as its number of members, with a gap between families; light and dark mark the branches of the founders' children (here light does not mean prime: every dot is a prime, and the other numbers are hidden). The families by size: ${shr}. `+(pl?`These shares barely move with N (computed separately: the family of 7 holds 24.4%, 23.6%, 23.9% and 24.1% of the primes up to 10⁴, 10⁵, 10⁶ and 10⁷); no formula for them is known to us. `:`These shares barely move with N (computed separately: the family of 3 holds 52.3%, 53.3%, 53.0% and 52.9% of the primes up to 10⁴, 10⁵, 10⁶ and 10⁷); no formula for them is known to us. `)+`The longest chain has ${a.mxd} steps to 2 and starts at ${f(a.mxq)}; primes per band, from the founders down: ${a.dc.slice(1).map(v=>f(v||0)).join(", ")}. The ${a.ex} odd Mersenne exponents up to N by family: ${exs}; they follow the sizes of the families.`;return {[L]:txt};}
 return {};}'''
i=s.rindex(' return {};}'); s=s[:i]+notes+s[i+len(' return {};}'):]
open('lx.js','w').write(s)
o=open('opts.txt').read().rstrip('\n')+'\nfamplus|Family tree: every prime under a Mersenne prime\nfamminus|Family tree: every prime under a Fermat prime\n'
open('opts.txt','w').write(o)
