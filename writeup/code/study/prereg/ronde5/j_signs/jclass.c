#include "f2common.h"
typedef int32_t i32;
static int n; static u64 N;
static u64 rs=88172645463325252ull;
static u64 rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int adm(u64 x){ return x && !(x&1) && !(__builtin_popcountll(x)&1); }
static void fwht_d(double *D){ for(u64 len=1; len<N; len<<=1) for(u64 i=0;i<N;i+=len<<1) for(u64 j=i;j<i+len;j++){ double x=D[j],y=D[j+len]; D[j]=x+y; D[j+len]=x-y; } }
static void fwht_f(float *D){ for(u64 len=1; len<N; len<<=1) for(u64 i=0;i<N;i+=len<<1) for(u64 j=i;j<i+len;j++){ float x=D[j],y=D[j+len]; D[j]=x+y; D[j+len]=x-y; } }
typedef struct { char typ; u64 K,Q; char name[32]; } fam;
static fam F[64]; static int nf; static unsigned char *divflag; static u64 flagQ[2]; static int nflag;
static int partner(int f,u64 h,u64 *hp){
  if(!adm(h)) return 0;
  if(F[f].typ=='m'){ u64 x=clmul(h,F[f].K); if(x>=N) return 0; *hp=x; return 1; }
  u64 x=h^F[f].K; if(x==0) return 0;
  if(F[f].typ=='r' || F[f].typ=='s'){ int bit=(F[f].Q==flagQ[0])?1:2; int dv=(divflag[h]&bit)!=0; if(F[f].typ=='r' && !dv) return 0; if(F[f].typ=='s' && dv) return 0; }
  *hp=x; return 1; }
static void famcorr(const double *E,double *out){
  for(int f=0;f<nf;f++){ long double sxy=0,sxx=0,syy=0; u64 hp;
    for(u64 h=1;h<N;h++){ if(!partner(f,h,&hp)) continue; double a=E[h],b=E[hp]; sxy+=(long double)a*b; sxx+=(long double)a*a; syy+=(long double)b*b; }
    out[f]=(double)(sxy/sqrtl(sxx*syy)); } }
static u32 *peak; static u64 npeak; static float *Sh;
static void spec(double *W,double *out){
  fwht_d(W);
  long double sp=0,sp2=0,spk=0,sps=0,ss=0,ss2=0,sps2=0,sq=0,sq2=0;
  for(u64 a=0;a<N;a++){ long double p=(long double)W[a]*W[a], s=Sh[a], s2=s*s; sp+=p; sp2+=p*p; sps+=p*s; ss+=s; ss2+=s2; sps2+=p*s2; sq+=s2; sq2+=s2*s2; }
  for(u64 i=0;i<npeak;i++){ double w=W[peak[i]]; spk+=(long double)w*w; }
  long double m=sp/N, var=sp2/N-m*m;
  out[0]=(double)(sqrtl(var)/m);
  out[1]=(double)((spk/npeak)/m);
  long double cs=(sps/N-m*ss/N)/sqrtl(var*(ss2/N-(ss/N)*(ss/N)));
  long double cq=(sps2/N-m*sq/N)/sqrtl(var*(sq2/N-(sq/N)*(sq/N)));
  out[2]=(double)cs; out[3]=(double)cq; }
int main(int argc,char**argv){ (void)rnd;
  n=atoi(argv[1]); N=1ull<<n; int R=atoi(argv[2]); rs^=strtoull(argv[3],0,10)*0x9E3779B97F4A7C15ull;
  for(int a=4;a<argc;a++){ char *s=argv[a]; fam *g=&F[nf++]; g->typ=s[0]; strncpy(g->name,s,31);
    if(s[0]=='a'||s[0]=='m') g->K=strtoull(s+2,0,10); else { char *p=s+2; g->K=strtoull(p,&p,10); g->Q=strtoull(p+1,0,10); } }
  u64 mask=N-1;
  for(int f=0;f<nf;f++) if(F[f].typ=='r'||F[f].typ=='s'){ int seen=0; for(int i=0;i<nflag;i++) if(flagQ[i]==F[f].Q) seen=1; if(!seen) flagQ[nflag++]=F[f].Q; }
  divflag=calloc(N,1);
  for(int i=0;i<nflag;i++){ int dq=degree(flagQ[i]); for(u64 m=1;m<(1ull<<(n-dq));m++) divflag[clmul(flagQ[i],m)]|=(unsigned char)(1<<i); }
  build_small(n-1);
  i32 *Fi=malloc(N*sizeof(i32));
  for(u64 i=0;i<N;i++) Fi[i]=1;
  for(int d=1; d<=n/2; d++){ int k=n-d;
    for(u64 a=0;a<nirr[d];a++){ u64 gb=irrlist[d][a], idx=(gb<<k)&mask, cnt=1ull<<k;
      for(u64 s=0;s<cnt;s++){ Fi[idx]=0; if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(gb<<j)&mask; } } } }
  u64 I=0; for(u64 i=0;i<N;i++) I+=Fi[i];
  u64 Ib=0; { long double t=0; for(int e=1;e<=n;e++) if(n%e==0){ int m=n/e,mu=1,x=m; for(int p=2;p<=x;p++){ if(x%p==0){ x/=p; if(x%p==0){mu=0;break;} mu=-mu; } } t+=mu*powl(2.0L,e); } Ib=(u64)llroundl(t/n); }
  u64 mods0[64]; int nm0=0; for(int a=4;a<argc;a++) mods0[nm0++]=strtoull(argv[a],0,10);
  double *ratio[64];
  for(int i=0;i<nm0;i++){ u64 P=mods0[i]; int dp=degree(P); u64 R=1ull<<dp; double *Na=calloc(R,8);
    for(u64 x=0;x<N;x++) if(Fi[x]) Na[pmod(x|N,P)]+=1;
    ratio[i]=calloc(R,8);
    double tot=0,nz=0; for(u64 a=0;a<R;a++){ tot+=Na[a]; if(Na[a]>0) nz++; }
    double u=tot/nz;
    printf("RES %llu:",(unsigned long long)P); for(u64 a=0;a<R;a++) printf(" %.4f",Na[a]/u-1.0*(Na[a]>0)); printf("\n");
    for(u64 r=0;r<R;r++){ double s1=0,cnt=0; for(u64 a=0;a<R;a++){ if(Na[a]==0||Na[a^r]==0) continue; s1+=Na[a]*Na[a^r]; cnt++; } ratio[i][r]=cnt>0? s1/(cnt*u*u)-1.0 : 0; }
    free(Na); }
  for(u64 len=1; len<N; len<<=1) for(u64 i=0;i<N;i+=len<<1) for(u64 j=i;j<i+len;j++){ i32 x=Fi[j],y=Fi[j+len]; Fi[j]=x+y; Fi[j+len]=x-y; }
  double *E=malloc(N*sizeof(double));
  for(u64 a=0;a<N;a++){ double v=Fi[a]; E[a]=v*v; }
  free(Fi);
  fwht_d(E);
  for(u64 h=0;h<N;h++) E[h]/=(double)N;
  E[0]-=(double)I;
  double *S=malloc(N*sizeof(double));
  for(u64 h=0;h<N;h++) S[h]=adm(h)?1.0:0.0;
  for(int d=2; d<=n-1; d++){ double fac=((double)(1ull<<d)-1.0)/((double)(1ull<<d)-2.0); u64 lim=1ull<<(n-d);
    for(u64 i=0;i<nirr[d];i++){ u64 P=irrlist[d][i]; for(u64 m=1;m<lim;m++){ u64 h=clmul(P,m); if(S[h]!=0.0) S[h]*=fac; } } }
  for(u64 h=0;h<N;h++) S[h]*=S0C;
  long double sA=0; u64 badinadm=0, nonint=0;
  for(u64 h=1;h<N;h++){ sA+=E[h]; if(!adm(h) && E[h]!=0.0) badinadm++; if(E[h]!=floor(E[h])) nonint++; }
  double base=(double)I*(double)I/(double)N;
  printf("n %d I %llu Iformula %llu base %.6f sumA %.1Lf I(I-1) %.1f diff %.3Lf inadm_nonzero %llu nonint %llu\n",n,(unsigned long long)I,(unsigned long long)Ib,base,sA,(double)I*(I-1),sA-(long double)I*(I-1),(unsigned long long)badinadm,(unsigned long long)nonint);
  u64 nadm=0;
  for(u64 h=1;h<N;h++){ if(!adm(h)){ E[h]=0; continue; } E[h]-=base*S[h]; nadm++; }
  E[0]=0;
  u64 mods[64]; int nm=0;
  for(int a=4;a<argc;a++) mods[nm++]=strtoull(argv[a],0,10);
  for(int i=0;i<nm;i++){ u64 P=mods[i]; int dp=degree(P); u64 R=1ull<<dp;
    double *s1=calloc(R,8),*s2=calloc(R,8),*sw=calloc(R,8),*ss=calloc(R,8); u64 *c=calloc(R,8);
    for(u64 h=1;h<N;h++){ if(!adm(h)) continue; u64 r=pmod(h,P); double e=E[h]/base; c[r]++; s1[r]+=e; s2[r]+=e*e; sw[r]+=e/S[h]; ss[r]+=S[h]; }
    printf("MOD %llu\n",(unsigned long long)P);
    for(u64 r=0;r<R;r++){ if(!c[r]) continue; double m=s1[r]/c[r], v=s2[r]/c[r]-m*m; printf("  r %3llu n %9llu meanE/base %+.6f se %.6f z %+7.2f  meanS %.5f  mean(E/(base S)) %+.6f  APmodel %+.6f\n",(unsigned long long)r,(unsigned long long)c[r],m,sqrt(v/c[r]),m/sqrt(v/c[r]),ss[r]/c[r],sw[r]/c[r],ratio[i][r]); }
  }
  return 0;
}
