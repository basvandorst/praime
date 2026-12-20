#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint32_t u32; typedef uint64_t u64;
static int q,n; static u64 N; static u64 pw[40];
static int fp,fm; static unsigned char ADD[64][64],SUB[64][64],MUL[64][64]; static int DELTA[64];
static void field_init(void){
  int red[4]={0,0,0,0}; fp=q; fm=1;
  if(q==9){fp=3;fm=2;red[0]=2;} else if(q==25){fp=5;fm=2;red[0]=2;} else if(q==27){fp=3;fm=3;red[0]=1;red[1]=1;} else if(q==49){fp=7;fm=2;red[0]=6;}
  for(int a=0;a<q;a++) for(int b=0;b<q;b++){ int x[4],y[4],z[8]; int ta=a,tb=b; for(int i=0;i<4;i++){x[i]=ta%fp;ta/=fp;y[i]=tb%fp;tb/=fp;} 
    int sa=0,sb=0,mul=1; for(int i=0;i<fm;i++){ sa+=((x[i]+y[i])%fp)*mul; sb+=((x[i]-y[i]+fp)%fp)*mul; mul*=fp; } ADD[a][b]=sa; SUB[a][b]=sb;
    for(int i=0;i<8;i++) z[i]=0; for(int i=0;i<fm;i++) for(int j=0;j<fm;j++) z[i+j]=(z[i+j]+x[i]*y[j])%fp;
    for(int d=2*fm-2;d>=fm;d--){ int c=z[d]; z[d]=0; for(int i=0;i<fm;i++) z[d-fm+i]=(z[d-fm+i]+c*red[i])%fp; }
    int mm=0; mul=1; for(int i=0;i<fm;i++){ mm+=z[i]*mul; mul*=fp; } MUL[a][b]=mm; }
  for(int a=0;a<q;a++) DELTA[a]=SUB[(a+1)%q][a];
}
/* irreducibles: irr[d] = list of digit-indices (lower d digits) of monic irreducibles of degree d */
static u32 *irr[40]; static u64 nirr[40];
static unsigned char *ind;
/* odometer over m digits adding P(deg dp, digits pd[0..dp]) * t^i ; product digits pr[0..L-1]; idx = sum_{k<Lidx} pr[k] q^k */
typedef void (*visit_fn)(u64 idx, void *ctx);
static void multiples(const int *pd,int dp,int m,int *pr,int Lidx,visit_fn f,void *ctx){
  int cnt[40]; for(int i=0;i<m;i++) cnt[i]=0;
  u64 idx=0; for(int k=0;k<Lidx;k++) idx+=(u64)pr[k]*pw[k];
  for(;;){ f(idx,ctx); int i=0;
    while(i<m){ int dl=DELTA[cnt[i]]; for(int k=0;k<=dp;k++){ int o=pr[i+k], w=ADD[o][MUL[dl][pd[k]]]; pr[i+k]=w; if(i+k<Lidx) idx+=(int64_t)(w-o)*(int64_t)pw[i+k]; }
      cnt[i]++; if(cnt[i]<q) break; cnt[i]=0; i++; }
    if(i==m) break; }
}
static void digits_of(u64 idx,int d,int *out){ for(int k=0;k<d;k++){ out[k]=idx%q; idx/=q; } }
static void v_mark(u64 idx,void*ctx){ ((unsigned char*)ctx)[idx]=1; }
typedef struct { double *a; double f; u64 lim; } mulctx;
static void v_mul(u64 idx,void*ctx){ mulctx*c=ctx; if(idx<c->lim) c->a[idx]*=c->f; }
/* monic multiples of pi (deg dp) of degree D: mark in array of size q^D */
static void monic_mult(u32 pidx,int dp,int D,visit_fn f,void*ctx){
  int pd[40],pr[41]; digits_of(pidx,dp,pd); pd[dp]=1; for(int k=0;k<=D;k++) pr[k]=0; for(int k=0;k<=dp;k++) pr[D-dp+k]=pd[k];
  multiples(pd,dp,D-dp,pr,D,f,ctx); }
/* all multiples of pi of degree < L (including 0) */
static void all_mult(u32 pidx,int dp,int L,visit_fn f,void*ctx){
  if(L-dp<=0){ return; } int pd[40],pr[41]; digits_of(pidx,dp,pd); pd[dp]=1; for(int k=0;k<=L;k++) pr[k]=0;
  multiples(pd,dp,L-dp,pr,L,f,ctx); }
static void build_irr(void){
  for(int d=1;d<=n;d++){ unsigned char *comp=calloc(pw[d],1);
    for(int i=1;i<=d/2;i++) for(u64 k=0;k<nirr[i];k++) monic_mult(irr[i][k],i,d,v_mark,comp);
    if(d<n){ u64 c=0; for(u64 u=0;u<pw[d];u++) c+=!comp[u]; irr[d]=malloc((c+1)*4); nirr[d]=0; for(u64 u=0;u<pw[d];u++) if(!comp[u]) irr[d][nirr[d]++]=(u32)u; free(comp); }
    else { ind=comp; for(u64 u=0;u<N;u++) ind[u]=!ind[u]; } }
}
/* FFT over Z_q^n */
static double cw[64],sw[64];
static void fft(double *re,double *im,int sign){
  double xr[64],xi[64];
  u64 s=1; for(int k=0;k<n*fm;k++,s*=fp){ u64 blk=s*fp;
    for(u64 b=0;b<N;b+=blk) for(u64 o=b;o<b+s;o++){
      for(int j=0;j<fp;j++){ xr[j]=re[o+j*s]; xi[j]=im[o+j*s]; }
      for(int m=0;m<fp;m++){ double ar=0,ai=0; for(int j=0;j<fp;j++){ int e=(j*m)%fp; double c=cw[e], sn=sign*sw[e]; ar+=xr[j]*c-xi[j]*sn; ai+=xr[j]*sn+xi[j]*c; } re[o+m*s]=ar; im[o+m*s]=ai; } } }
}
static long double irrcount(int d){ long double s=0; for(int e=1;e<=d;e++){ if(d%e) continue; int mu=1,x=e; for(int p=2;p*p<=x;p++){ if(x%p) continue; x/=p; if(x%p==0){mu=0;break;} mu=-mu; } if(mu&&x>1) mu=-mu; if(!mu) continue; s+=(long double)mu*powl((long double)q,(long double)(d/e)); } return s/d; }
static int degidx(u64 g){ int d=-1; while(g){ d++; g/=q; } return d; }
/* HL4 machinery */
static double *Afull,*Bfull2,*Ae,*Be; static uint16_t *addT,*subT; static u64 Qh; static int hh;
static double al[40],be[40],wpi[40];  /* by degree */
static long double H4cls[40]; static long double HL4sum;
static u32 epr[64]; static int eprd[64]; static int nepr;
static double *Kx,*H4r; static long double *Ktot; static u32 *mule; static u64 mcount;
static double *esym,*epsE,*Rrow; static u32 *T3g;
static void v_app(u64 idx,void*ctx){ mule[mcount++]=(u32)idx; }
static void process_e(int de,long double We){
  int ne=n-de; if(ne<1) return; u64 M=pw[ne];
  memcpy(Ae,Afull,M*8); memcpy(Be,Bfull2,M*8);
  for(int i=0;i<nepr;i++){ mulctx c; c.lim=M; c.a=Ae; c.f=1.0/al[eprd[i]]; all_mult(epr[i],eprd[i],ne,v_mul,&c);
    if(eprd[i]>=2){ c.a=Be; c.f=1.0/be[eprd[i]]; all_mult(epr[i],eprd[i],ne,v_mul,&c); } }
  for(u64 k=0;k<nirr[1];k++){ int in=0; for(int i=0;i<nepr;i++) if(eprd[i]==1&&epr[i]==irr[1][k]) in=1; if(in) continue;
    mulctx c; c.lim=M; c.a=Be; c.f=be[1]; all_mult(irr[1][k],1,ne,v_mul,&c); }
  Ae[0]=0; Be[0]=0;
  { int ed[90],tmp[90],pd[41]; ed[0]=1; int dd=0; for(int i=0;i<nepr;i++){ int d=eprd[i]; digits_of(epr[i],d,pd); pd[d]=1; for(int t=0;t<=dd+d;t++) tmp[t]=0; for(int x=0;x<=dd;x++) for(int y=0;y<=d;y++) tmp[x+y]=ADD[tmp[x+y]][MUL[ed[x]][pd[y]]]; dd+=d; for(int t=0;t<=dd;t++) ed[t]=tmp[t]; }
    u64 eidx=0; for(int t=0;t<de;t++) eidx+=(u64)ed[t]*pw[t]; mcount=0; all_mult((u32)eidx,de,n,v_app,0); }
  for(u64 x=0;x<M;x++) epsE[x]=esym[mule[x]];
  u64 nhi=M>Qh?M/Qh:1, lim=M>Qh?Qh:M;
  for(u64 g=1;g<M;g++){ double a1=Ae[g]; if(a1==0.0) continue; u64 t=g; while(t>=(u64)q) t/=q; if(t!=1) continue;
    u64 h1=g/Qh,l1=g%Qh; const uint16_t *rowa=addT+l1*Qh,*rows=subT+l1*Qh; double acc=0,acce=0;
    for(u64 hi2=0;hi2<nhi;hi2++){ u64 sh=(u64)addT[h1*Qh+hi2]*Qh, dh=(u64)subT[h1*Qh+hi2]*Qh; const double *A2=Ae+hi2*Qh,*Bs=Be+sh,*Bd=Be+dh,*E2=epsE+hi2*Qh,*Es=epsE+sh,*Ed=epsE+dh;
      double a=0,ae=0; double *Ks=Kx+sh; for(u64 lo=0;lo<lim;lo++){ u64 ra=rowa[lo],rs=rows[lo]; double t=A2[lo]*Bs[ra]*Bd[rs]; a+=t; ae+=t*(2*E2[lo]+Es[ra]+Ed[rs]); Ks[ra]+=a1*t; } acc+=a; acce+=ae; }
    H4r[mule[g]]+=(double)(We*a1*acc); Rrow[mule[g]]+=(double)(We*a1*acce);
    long double v=We*(long double)(q-1)*a1*acc; HL4sum+=v; H4cls[de+degidx(g)]+=v; }
  for(u64 x=0;x<M;x++){ Ktot[mule[x]]+=We*Kx[x]; Kx[x]=0; }
}
static int pmul_idx_ok; 
static void dfs(int startdeg,u64 startk,int de,long double We){
  process_e(de,We);
  for(int d=startdeg;d<=n-1-de;d++){ if(d>n-1) break; for(u64 k=(d==startdeg?startk:0);k<nirr[d];k++){
      if(de+d>n-1) break; epr[nepr]=irr[d][k]; eprd[nepr]=d; nepr++; dfs(d,k+1,de+d,We*wpi[d]); nepr--; } }
}
int main(int argc,char**argv){
  q=atoi(argv[1]); n=atoi(argv[2]); int doHL=argc>3?atoi(argv[3]):0;
  pw[0]=1; for(int k=1;k<40&&pw[k-1]<(1ull<<58)/q;k++) pw[k]=pw[k-1]*q; N=pw[n];
  field_init(); for(int j=0;j<fp;j++){ cw[j]=cos(2*M_PI*j/fp); sw[j]=sin(2*M_PI*j/fp); }
  build_irr(); u64 I=0; for(u64 u=0;u<N;u++) I+=ind[u];
  long double Imob=irrcount(n);
  /* singular series arrays */
  double *sP=malloc(N*8), *sG=malloc(N*8); for(u64 g=0;g<N;g++){ sP[g]=1.0; sG[g]=1.0; }
  for(int d=1;d<=n-1;d++){ double nm=(double)pw[d]; mulctx c; c.lim=N; c.f=(nm-1)/(nm-2);
    for(u64 k=0;k<nirr[d];k++){ c.a=sP; all_mult(irr[d][k],d,n,v_mul,&c); c.a=sG; monic_mult(irr[d][k],d,n,v_mul,&c); } }
  { double nm=(double)N; for(u64 u=0;u<N;u++) if(ind[u]) sG[u]*=(nm-1)/(nm-2); }
  long double lS0=0,lC4=0; for(int d=1;d<=200;d++){ long double nm=powl((long double)q,d), Id=irrcount(d); if(nm>1e30L) break; lS0+=Id*log1pl(-1.0L/((nm-1)*(nm-1)));
     long double z4=(-6*nm*nm+4*nm-1)/powl(nm-1,4); lC4+=Id*(z4<-0.5L?logl(fabsl(1+z4)):log1pl(z4)); }
  long double S0=expl(lS0); int sgn4=1; { long double l4=(1-4.0L/q); if(l4<0 && (q%2)) sgn4=-1; } /* q degree-1 primes, odd count => sign */
  long double C4=sgn4*expl(lC4);
  /* FFT */
  double *wr=malloc(N*8),*wi=malloc(N*8),*ar=malloc(N*8),*ai=malloc(N*8);
  for(u64 u=0;u<N;u++){ wr[u]=ind[u]; wi[u]=0; } fft(wr,wi,-1);
  for(u64 v=0;v<N;v++){ ar[v]=wr[v]*wr[v]+wi[v]*wi[v]; ai[v]=0; } fft(ar,ai,+1);
  double *A=malloc(N*8); for(u64 g=0;g<N;g++) A[g]=floor(ar[g]/N+0.5);
  for(u64 v=0;v<N;v++){ double x=wr[v],y=wi[v]; ar[v]=x*x-y*y; ai[v]=2*x*y; } fft(ar,ai,+1);
  double *r=malloc(N*8); for(u64 s=0;s<N;s++) r[s]=floor(ar[s]/N+0.5);
  free(wr); free(wi); free(ar); free(ai);
  long double E4=0,E4g=0,sAall=0; for(u64 g=0;g<N;g++){ E4+=(long double)A[g]*A[g]; E4g+=(long double)r[g]*r[g]; sAall+=A[g]; }
  long double base=(long double)I*I/N;
  printf("q %d n %d N %llu I %llu Imob %.1Lf A0 %.0f sumA-I^2 %.0Lf E4 %.0Lf E4gold-E4 %.0Lf S0 %.15Lg C4 %.15Lg\n",q,n,(unsigned long long)N,(unsigned long long)I,Imob,A[0],sAall-(long double)I*I,E4,E4g-E4,S0,C4);
  /* index maps: twice (digitwise 2u), half */
  int inv2=0; for(int a=1;a<q;a++) if(MUL[a][ADD[1][1]]==1) inv2=a;
  /* twin sums by class */
  long double tSE[40]={0},tS2[40]={0},tA2[40]={0},tA[40]={0},tS[40]={0};
  for(u64 g=1;g<N;g++){ int j=degidx(g); long double S=S0*sP[g], a=A[g]; tSE[j]+=S*(a-base*S); tS2[j]+=S*S; tA2[j]+=a*a; tA[j]+=a; tS[j]+=S; }
  /* goldbach: s_low index s; m = s/2 monic index: digits * inv2 */
  long double gSE=0,gS2=0,gS=0,gdiag=0; long double T3fft=0;
  { u32 *half=malloc(N*4); /* half[s] = index of digitwise s*inv2 */
    u64 Q1=pw[(n+1)/2]; u32 *hs=malloc(Q1*4); for(u64 x=0;x<Q1;x++){ u64 t=x,o=0; for(int k=0;k<(n+1)/2;k++){ o+=(u64)MUL[inv2][t%q]*pw[k]; t/=q; } hs[x]=(u32)o; }
    for(u64 s=0;s<N;s++) half[s]=hs[s%Q1]+(u32)(hs[s/Q1]*Q1);
    for(u64 s=0;s<N;s++){ u32 mth=half[s]; long double S=S0*sG[mth]; long double rr=r[s]-(ind[mth]?1:0); gSE+=S*(rr-base*S); gS2+=S*S; gS+=S; if(ind[mth]){ T3fft+=r[s]-1; gdiag+=S; } }
    free(half); free(hs); }
  printf("gold gSE %.12Lg gS2 %.12Lg gS %.12Lg T3fft %.0Lf gdiagS %.12Lg\n",gSE,gS2,gS,T3fft,gdiag);
  /* T3 per class via O(I^2) */
  hh=(n+1)/2; Qh=pw[hh]; addT=malloc(Qh*Qh*2); subT=malloc(Qh*Qh*2);
  { int dx[40],dy[40]; for(u64 x=0;x<Qh;x++){ digits_of(x,hh,dx); for(u64 y=0;y<Qh;y++){ digits_of(y,hh,dy); u64 a=0,s=0; for(int k=0;k<hh;k++){ a+=(u64)ADD[dx[k]][dy[k]]*pw[k]; s+=(u64)SUB[dx[k]][dy[k]]*pw[k]; } addT[x*Qh+y]=(uint16_t)a; subT[x*Qh+y]=(uint16_t)s; } } }
  long double T3cls[40]={0}; long double T3tot=0; T3g=calloc(N,4);
  { u32 *il=malloc((I+1)*4); u64 c=0; for(u64 u=0;u<N;u++) if(ind[u]) il[c++]=(u32)u;
    for(u64 i=0;i<I;i++){ u64 b=il[i], bh=b/Qh, bl=b%Qh; for(u64 k=0;k<I;k++){ if(k==i) continue; u64 a=il[k], ah=a/Qh, alo=a%Qh;
        u64 gh=subT[ah*Qh+bh], gl=subT[alo*Qh+bl]; /* g = a-b ; third = b - g */
        u64 th=subT[bh*Qh+gh], tl=subT[bl*Qh+gl]; if(ind[th*Qh+tl]){ int j=degidx(gh*Qh+gl); T3cls[j]+=1; T3tot+=1; T3g[gh*Qh+gl]++; } } }
    free(il); }
  printf("T3tot %.0Lf (fft %.0Lf)\n",T3tot,T3fft);
  long double Ltw=0,sS2=0; for(int j=0;j<n;j++){ Ltw+=2*base*tSE[j]; sS2+=tS2[j]; }
  long double LG=2*base*gSE;
  long double nd=E4-(2.0L*I*I-I)-2*T3tot;
  printf("ksr_tw %.6Lf ksr_G %.6Lf  Ltw %.10Lg LG %.10Lg nd %.0Lf base2S2 %.10Lg\n",(long double)N*(Ltw/(2*base))/(base*sS2),(long double)N*gSE/(base*gS2),Ltw,LG,nd,base*base*sS2);
  for(int j=0;j<n;j++) printf("class %d tSE %.14Lg tS2 %.14Lg tA2 %.0Lf tA %.0Lf tS %.14Lg T3 %.0Lf\n",j,tSE[j],tS2[j],tA2[j],tA[j],tS[j],T3cls[j]);
  if(doHL){
    for(int d=1;d<n;d++){ long double nm=powl((long double)q,d); long double l1=(1-1/nm),l2=(1-2/nm),l3=(1-3/nm),l4=(1-4/nm);
      al[d]=(double)(l2/l4); be[d]=(double)(l3/l4); wpi[d]=(double)(l1/l4-(l2/l4)*(l2/l4)*(l3/l4)*(l3/l4)); }
    Afull=malloc(N*8); Bfull2=malloc(N*8); Ae=malloc(N*8); Be=malloc(N*8);
    for(u64 g=0;g<N;g++){ Afull[g]=1.0; Bfull2[g]=1.0; }
    for(int d=1;d<=n-1;d++){ mulctx c; c.lim=N; for(u64 k=0;k<nirr[d];k++){ c.a=Afull; c.f=al[d]; all_mult(irr[d][k],d,n,v_mul,&c); if(d>=2){ c.a=Bfull2; c.f=be[d]; all_mult(irr[d][k],d,n,v_mul,&c); } } }
    Kx=calloc(N,8); H4r=calloc(N,8); Ktot=calloc(N,sizeof(long double)); mule=malloc(N*4);
    esym=calloc(N,8); epsE=calloc(N,8); Rrow=calloc(N,8);
    { double *eps0=malloc(N*8); eps0[0]=0; for(u64 g=1;g<N;g++){ long double S=S0*sP[g]; eps0[g]=(double)((A[g]-base*S)/(base*S)); }
      int dg[40]; for(u64 x=1;x<N;x++){ digits_of(x,n,dg); double es=0; for(int c=1;c<q;c++){ u64 y=0; for(int k=0;k<n;k++) y+=(u64)MUL[c][dg[k]]*pw[k]; es+=eps0[y]; } esym[x]=es; } free(eps0); }
    nepr=0; HL4sum=0; dfs(1,0,0,1.0L);
    long double rho4N=(long double)I*I*I*I/((long double)N*N*N);
    long double HL4=rho4N*C4*HL4sum;
    printf("HL4sumS4 %.15Lg HL4 %.15Lg bias %.10Lg c_tot %.6Lf lam_tw %.6Lf lam_G %.6Lf r %.6Lf\n",C4*HL4sum,HL4,nd-HL4,(long double)N*(nd-HL4)/HL4,(long double)N*Ltw/HL4,(long double)N*LG/HL4,(long double)N*(nd-HL4-2*Ltw-LG)/HL4);
    { long double sK=0,sH=0,LdK=0,LtK=0,LdU=0; double *eps=malloc(N*8); eps[0]=0; for(u64 g=1;g<N;g++){ long double S=S0*sP[g]; eps[g]=(double)((A[g]-base*S)/(base*S)); }
      int dg[40]; for(u64 x=1;x<N;x++){ digits_of(x,n,dg); long double es=0; for(int c=1;c<q;c++){ u64 y=0; for(int k=0;k<n;k++) y+=(u64)MUL[c][dg[k]]*pw[k]; es+=eps[y]; }
        sK+=Ktot[x]; sH+=H4r[x]; LdK+=Ktot[x]*es; LtK+=(long double)H4r[x]*es; }
      long double f=rho4N*C4; long double ebar=0; for(u64 g=1;g<N;g++) ebar+=eps[g]; ebar/=(N-1);
      printf("kirk gateK %.3Le gateH %.3Le lam_tw_ex %.6Lf lam_diag %.6Lf r_K %.6Lf epsbarN %.6Lf\n",(q-1)*sK/HL4sum-1,(q-1)*sH/HL4sum-1,(long double)N*2*f*LtK/HL4,(long double)N*2*f*LdK/HL4,
        (long double)N*(nd-HL4-4*f*LtK-2*f*LdK)/HL4,ebar*N); }
    { long double f=rho4N*C4; long double cls[40]={0},clsH[40]={0},blk[64]={0},tot=0,sR=0,sA2=0,sq=0; int dg[40];
      FILE *fo=NULL; if(argc>4) fo=fopen(argv[4],"w");
      for(u64 g=1;g<N;g++){ u64 t=g; while(t>=(u64)q) t/=q; if(t!=1) continue; digits_of(g,n,dg);
        long double ndg=0,a2=0; for(int c=1;c<q;c++){ u64 y=0; for(int k=0;k<n;k++) y+=(u64)MUL[c][dg[k]]*pw[k]; ndg+=(long double)A[y]*A[y]-A[y]-2.0L*T3g[y]; a2+=(long double)A[y]*A[y]; }
        long double hl=f*(q-1)*H4r[g], lin=f*(2*esym[g]*H4r[g]+Rrow[g]); long double rho=ndg-hl-lin; int j=degidx(g);
        cls[j]+=rho; clsH[j]+=hl; tot+=rho; sR+=Rrow[g]; sA2+=a2; sq+=rho*rho; u64 hsh=(g*0x9E3779B97F4A7C15ull)>>58; blk[hsh]+=rho;
        if(fo) fprintf(fo,"%llu %d %.8g %.8g %.8g %.8g %.8g\n",(unsigned long long)g,j,(double)(S0*sP[g]),(double)A[g],(double)rho,(double)hl,(double)lin); }
      if(fo) fclose(fo);
      long double mb=tot/64,vb=0; for(int k=0;k<64;k++) vb+=(blk[k]-mb)*(blk[k]-mb);
      printf("rows r_K_rows %.6Lf sd_blk %.6Lf sd_gauss %.6Lf sd_rms %.6Lf sumR %.12Lg\n",(long double)N*tot/HL4,(long double)N*sqrtl(vb*64.0L/63.0L)/HL4,(long double)N*2*sqrtl(sA2)/HL4,(long double)N*sqrtl(sq)/HL4,sR);
      for(int j=0;j<n;j++) printf("rowcls %d Hfrac %.6Lf rK_contrib %.6Lf rK_local %.5Lf\n",j,clsH[j]/HL4,(long double)N*cls[j]/HL4,(long double)N*cls[j]/clsH[j]);
      printf("blk"); for(int k=0;k<64;k++) printf(" %.4Lf",(long double)N*blk[k]/HL4); printf("\n"); }
    for(int j=0;j<n;j++){ long double Hj=rho4N*C4*H4cls[j]; long double bj=tA2[j]-tA[j]-2*T3cls[j]-Hj; long double lj=2*base*tSE[j];
      printf("prof %d Hfrac %.6Lf c_raw %.5Lf lam_own %.5Lf cq %.5Lf\n",j,Hj/HL4,(long double)N*bj/Hj,(long double)N*lj/Hj,(long double)N*(bj-lj)/Hj); }
  }
  return 0; }
