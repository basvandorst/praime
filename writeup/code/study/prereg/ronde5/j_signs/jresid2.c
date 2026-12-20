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
int main(int argc,char**argv){
  n=atoi(argv[1]); N=1ull<<n; int R=atoi(argv[2]); rs^=strtoull(argv[3],0,10)*0x9E3779B97F4A7C15ull; int Dmax=atoi(argv[4]);
  for(int a=5;a<argc;a++){ char *s=argv[a]; fam *g=&F[nf++]; g->typ=s[0]; strncpy(g->name,s,31);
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
  int npr=0; for(int d=2; d<=0; d++) npr+=nirr[d];
  u64 *PL=malloc(sizeof(u64)*(npr+1)); float **eps=malloc(sizeof(float*)*(npr+1)); int ip=0;
  for(int d=2; d<=0; d++) for(u64 i=0;i<nirr[d];i++){ u64 P=irrlist[d][i]; u64 Rr=1ull<<d; double *Na=calloc(Rr,8);
    for(u64 x=0;x<N;x++) if(Fi[x]) Na[pmod(x|N,P)]+=1;
    double tot=0,nz=0; for(u64 a=0;a<Rr;a++){ tot+=Na[a]; if(Na[a]>0) nz++; } double u=tot/nz;
    eps[ip]=malloc(sizeof(float)*Rr);
    for(u64 r=0;r<Rr;r++){ double s1=0,cnt=0; for(u64 a=0;a<Rr;a++){ if(Na[a]==0||Na[a^r]==0) continue; s1+=Na[a]*Na[a^r]; cnt++; } eps[ip][r]=(float)(cnt>0? s1/(cnt*u*u)-1.0 : 0); }
    PL[ip++]=P; free(Na); }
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
  u64 nadm=0; long double sE=0,sE2=0;
  for(u64 h=1;h<N;h++){ if(!adm(h)){ E[h]=0; continue; } E[h]-=base*S[h]; nadm++; sE+=E[h]; sE2+=(long double)E[h]*E[h]; }
  E[0]=0;
  { u64 L=(u64)Dmax; int dl=degree(L); u64 RL=1ull<<dl; double *cm=calloc(RL,8); double *cc=calloc(RL,8); u32 *rr=malloc(sizeof(u32)*N);
    for(u64 h=1;h<N;h++){ if(!adm(h)) continue; u64 r=pmod(h,L); rr[h]=(u32)r; cm[r]+=E[h]; cc[r]+=1; }
    long double rem=0,tot=0; for(u64 h=1;h<N;h++){ if(!adm(h)) continue; tot+=(long double)E[h]*E[h]; E[h]-=cm[rr[h]]/cc[rr[h]]; rem+=(long double)E[h]*E[h]; }
    free(rr); free(cm); free(cc);
    printf("RESID L %llu deg %d  sumE^2 before %.6Le after %.6Le  fraction removed %.5Lf\n",(unsigned long long)L,dl,tot,rem,1-rem/tot); }
  printf("nadm %llu sumE/base %.6Lf kappa %.6Lf\n",(unsigned long long)nadm,sE/base,sE2/(nadm*base));
  for(int f=0;f<nf;f++){ long double sxy=0,sxx=0,syy=0,saa=0,X=0,Y=0,ES=0,SE=0; u64 nh=0,hp;
    for(u64 h=1;h<N;h++){ if(!partner(f,h,&hp)) continue; nh++;
      double a=E[h],b=E[hp], Aa=a+base*S[h], Ab=b+base*S[hp];
      sxy+=(long double)a*b; sxx+=(long double)a*a; syy+=(long double)b*b; saa+=(long double)Aa*Ab;
      X+=(long double)Aa*S[hp]+(long double)Ab*S[h]; Y+=(long double)S[h]*S[hp]; ES+=(long double)a*S[hp]; SE+=(long double)b*S[h]; }
    double Ak=0; if(F[f].typ=='a') Ak=E[F[f].K]+base*S[F[f].K];
    printf("FAM %s nh %llu corr %.8Lf rho %.8Lf kappaF %.6Lf kappaFp %.6Lf SAA %.10Le X %.10Le Y %.10Le ES %.6Le SE %.6Le Ak %.1f Sk %.10f\n",F[f].name,(unsigned long long)nh,sxy/sqrtl(sxx*syy),sxy/(base*nh),sxx/(base*nh),syy/(base*nh),saa,X,Y,ES,SE,Ak,F[f].typ=='a'?S[F[f].K]:0.0);
  }
  fflush(stdout);

  uint16_t *key=malloc(N*sizeof(uint16_t));
  for(u64 h=0;h<N;h++) key[h]=adm(h)?(uint16_t)lround(S[h]*100.0):0;
  Sh=malloc(N*sizeof(float));
  { long double m=0; for(u64 h=0;h<N;h++) if(adm(h)) m+=S[h]; m/=nadm; for(u64 h=0;h<N;h++) Sh[h]=adm(h)?(float)(S[h]-m):0.0f; }
  free(S);
  fwht_f(Sh);
  {
    npeak=N/100; peak=malloc(npeak*sizeof(u32));
    float *tmp=malloc(N*sizeof(float)); for(u64 a=0;a<N;a++) tmp[a]=Sh[a]*Sh[a];
    float lo=0,hi=0; for(u64 a=0;a<N;a++) if(tmp[a]>hi) hi=tmp[a];
    for(int it=0;it<60;it++){ float mid=0.5f*(lo+hi); u64 c=0; for(u64 a=0;a<N;a++) if(tmp[a]>mid) c++; if(c>npeak) lo=mid; else hi=mid; }
    u64 c=0; for(u64 a=0;a<N && c<npeak;a++) if(tmp[a]>hi) peak[c++]=a;
    for(u64 a=0;a<N && c<npeak;a++) if(tmp[a]<=hi && tmp[a]>lo) peak[c++]=a;
    npeak=c; free(tmp);
  }
  u32 *ord=malloc(nadm*sizeof(u32)); u64 *cstart=calloc(65537,sizeof(u64));
  for(u64 h=0;h<N;h++) if(adm(h)) cstart[key[h]+1]++;
  for(int i=0;i<65536;i++) cstart[i+1]+=cstart[i];
  { u64 *fp=malloc(65537*sizeof(u64)); memcpy(fp,cstart,65537*sizeof(u64)); for(u64 h=0;h<N;h++) if(adm(h)) ord[fp[key[h]]++]=h; free(fp); }
  free(key);
  double *W=malloc(N*sizeof(double));
  if(R<0){ memcpy(W,E,N*sizeof(double)); fwht_d(W); long double m=0; for(u64 a=0;a<N;a++) m+=(long double)W[a]*W[a]; m/=N;
    for(int t=0;t<-R;t++){ u64 best=0; double bv=-1; for(u64 a=0;a<N;a++){ double p=W[a]*W[a]; if(p>bv){ bv=p; best=a; } }
      printf("TOP a=%llu bin=",(unsigned long long)best); for(int b=n-1;b>=0;b--) putchar('0'+((best>>b)&1)); printf(" power/mean %.2f Shat2 %.3g\n",bv/(double)m,(double)Sh[best]*Sh[best]);
      for(u64 v=0;v<4;v++){ } W[best]=0; u64 b1=best^1, b2=best^((1ull<<n)-1); (void)b1;(void)b2; }
    return 0; }
  double obs[64], sp[8];
  famcorr(E,obs);
  memcpy(W,E,N*sizeof(double)); spec(W,sp);
  double sgs[4]; for(u64 h=0;h<N;h++) W[h]=(E[h]>0)?1.0:((E[h]<0)?-1.0:0.0); spec(W,sgs);
  double sgc[64]; for(u64 h=0;h<N;h++) W[h]=(E[h]>0)?1.0:((E[h]<0)?-1.0:0.0); famcorr(W,sgc);
  printf("SPEC E cv %.6f peakratio %.6f corrPS %.6e corrPS2 %.6e npeak %llu\n",sp[0],sp[1],sp[2],sp[3],(unsigned long long)npeak);
  printf("SPEC sgn cv %.6f peakratio %.6f corrPS %.6e corrPS2 %.6e\n",sgs[0],sgs[1],sgs[2],sgs[3]);
  for(int f=0;f<nf;f++) printf("SGNCORR %s %.8f\n",F[f].name,sgc[f]);
  fflush(stdout);
  double *vals=malloc(nadm*sizeof(double));
  for(int r=0;r<R;r++){
    for(u64 i=0;i<nadm;i++) vals[i]=E[ord[i]];
    for(int c=0;c<65536;c++){ u64 a=cstart[c], b=cstart[c+1]; for(u64 i=b; i>a+1; i--){ u64 j=a+rnd()%(i-a); double t=vals[i-1]; vals[i-1]=vals[j]; vals[j]=t; } }
    memset(W,0,N*sizeof(double)); for(u64 i=0;i<nadm;i++) W[ord[i]]=vals[i];
    double pc[64]; famcorr(W,pc);
    double ps[4], pg[4], pgc[64];
    double *W2=W; spec(W2,ps);
    memset(W,0,N*sizeof(double)); for(u64 i=0;i<nadm;i++) W[ord[i]]=(vals[i]>0)?1.0:-1.0;
    famcorr(W,pgc); spec(W,pg);
    printf("PERM %d",r); for(int f=0;f<nf;f++) printf(" %.8f",pc[f]); printf(" | %.6f %.6f %.6e %.6e | %.6f %.6f %.6e %.6e |",ps[0],ps[1],ps[2],ps[3],pg[0],pg[1],pg[2],pg[3]);
    for(int f=0;f<nf;f++) printf(" %.8f",pgc[f]); printf("\n"); fflush(stdout);
  }
  return 0;
}
