#include "stats.h"
typedef unsigned long long u64;
typedef long double complex lc;
#define MX 13
static int K, DLO, PONLY, STRIDE=1; static long VIS;
static u64 prm[4000]; static int pdeg[4000], np;
static int *logt[4000]; static u64 ordp[4000];
static long nfail, nok;
static double complex XA[3][NMAXN+1][NCLS][MX]; static double XN[3][NMAXN+1][NCLS];
static double GS[NMAXN+1][NCLS][MX], GN[NMAXN+1][NCLS];
static const long double TP=6.28318530717958647692528676655900577L;

static int deg(u64 a){ return 63-__builtin_clzll(a); }
static u64 pmod(u64 a,u64 p){ int dp=deg(p); while(a && deg(a)>=dp) a^=p<<(deg(a)-dp); return a; }
static u64 mulmod(u64 a,u64 b,u64 p){ u64 r=0; while(b){ if(b&1) r^=a; b>>=1; a<<=1; if(a>>deg(p)&1) a^=p; } return r; }
static u64 powmod(u64 a,u64 e,u64 p){ u64 r=1; while(e){ if(e&1) r=mulmod(r,a,p); a=mulmod(a,a,p); e>>=1; } return r; }
static u64 gcdu(u64 a,u64 b){ while(b){ u64 t=a%b; a=b; b=t; } return a; }

static void build_primes(void){
  np=0;
  for(int e=2;e<=K;e++) for(u64 f=1ull<<e; f<(2ull<<e); f++){
    int ok=1; for(int i=0;i<np && 2*pdeg[i]<=e;i++) if(pmod(f,prm[i])==0){ ok=0; break; }
    if(ok && pmod(f,2)==0) ok=0;
    if(ok && pmod(f,3)==0) ok=0;
    if(ok){ prm[np]=f; pdeg[np]=e; np++; }
  }
  for(int i=0;i<np;i++){
    u64 N=(1ull<<pdeg[i])-1, g;
    for(g=2;;g++){ int good=1; u64 m=N; for(u64 q=2;q<=m;q++) if(m%q==0){ if(powmod(g,N/q,prm[i])==1) good=0; while(m%q==0) m/=q; } if(good) break; }
    logt[i]=malloc((N+1)*sizeof(int)); u64 x=1;
    for(u64 l=0;l<N;l++){ logt[i][x]=(int)l; x=mulmod(x,g,prm[i]); }
    ordp[i]=N;
  }
}

static int unit_zeros(lc *b,int N,double *x){
  lc z[NMAXN];
  for(int k=0;k<N;k++) z[k]=0.7L*cexpl(I*(0.4L+TP*k/N));
  for(int it=0;it<3000;it++){
    long double mv=0;
    for(int k=0;k<N;k++){
      lc pv=b[N]; for(int i=N-1;i>=0;i--) pv=pv*z[k]+b[i];
      lc den=b[N]; for(int j=0;j<N;j++) if(j!=k) den*=(z[k]-z[j]);
      lc dz=pv/den; z[k]-=dz; if(cabsl(dz)>mv) mv=cabsl(dz);
    }
    if(mv<1e-18L) break;
  }
  for(int k=0;k<N;k++){
    for(int it=0;it<6;it++){
      lc pv=b[N], dv=0; for(int i=N-1;i>=0;i--){ dv=dv*z[k]+pv; pv=pv*z[k]+b[i]; }
      if(cabsl(dv)<1e-30L) break; z[k]-=pv/dv;
    }
    if(fabsl(cabsl(z[k])-sqrtl(0.5L))>1e-7L) return 0;
    x[k]=(double)(-atan2l(cimagl(z[k]),creall(z[k]))/TP);
  }
  return 1;
}

static int is_lift(u64 m,int e){ if(m==1) return 0; for(int k=1;k<e;k++) if(e%k==0 && ((1ull<<k)-1)%m==0) return 1; return 0; }

static void do_modulus(int *idx,int r,int D){
  u64 Nf[12], Lc=1, Phi=1;
  for(int i=0;i<r;i++){ Nf[i]=ordp[idx[i]]; Phi*=Nf[i]; Lc=Lc/gcdu(Lc,Nf[i])*Nf[i]; }
  long double *ct=malloc(Lc*sizeof(long double)), *sn=malloc(Lc*sizeof(long double));
  for(u64 p=0;p<Lc;p++){ ct[p]=cosl(TP*(long double)p/Lc); sn[p]=sinl(TP*(long double)p/Lc); }
  long double *cr=calloc(Phi*D,sizeof(long double)), *ci=calloc(Phi*D,sizeof(long double));
  u64 a[12], fac[12]; for(int i=0;i<r;i++) fac[i]=Lc/Nf[i];
  for(u64 f=1; f<(1ull<<D); f++){
    int k=deg(f), skip=0;
    for(int i=0;i<r;i++){ u64 res=pmod(f,prm[idx[i]]); if(!res){ skip=1; break; } a[i]=((u64)logt[idx[i]][res]*fac[i])%Lc; }
    if(skip) continue;
    u64 j[12]={0}, p=0;
    for(u64 c=0;c<Phi;c++){
      cr[c*D+k]+=ct[p]; ci[c*D+k]+=sn[p];
      for(int i=0;i<r;i++){ j[i]++; p+=a[i]; if(p>=Lc) p-=Lc; if(j[i]<Nf[i]) break; j[i]=0; p=(p+Lc-(Nf[i]*a[i])%Lc)%Lc; }
    }
  }
  int N=D-2;
  double complex *sm=calloc(Phi*MX,sizeof(double complex)); char *prim=calloc(Phi,1);
  int cls = r>1 ? 2 : 0;
  double complex tot[MX]={0}; double np2=0;
  for(u64 c=1;c<Phi;c++){
    u64 t=c, ord=1; int pr=1;
    for(int i=0;i<r;i++){ u64 e=t%Nf[i]; t/=Nf[i]; if(!e) pr=0; u64 o=Nf[i]/gcdu(e,Nf[i]); ord=ord/gcdu(ord,o)*o; }
    if(!pr) continue;
    lc b[NMAXN+1]; lc acc=0;
    for(int k=0;k<=N;k++){ acc+=cr[c*D+k]+I*ci[c*D+k]; b[k]=acc; }
    double x[NMAXN];
    if(!unit_zeros(b,N,x)){ nfail++; continue; }
    nok++;
    int cl = cls; if(r==1 && is_lift(ord,D)) cl=1;
    add_zeros(x,N,cl,1.0);
    prim[c]=1+cl;
    for(int m=1;m<MX;m++){ double complex s=0; for(int j=0;j<N;j++) s+=cexp(I*TWOPI*m*x[j]); sm[c*MX+m]=s; tot[m]+=s; }
    np2++;
  }
  for(u64 c=1;c<Phi;c++){ if(!prim[c]) continue; int cl=prim[c]-1;
    for(int kk=2;kk<=4;kk++){
      u64 t=c, cc=0, mul=1; for(int i=0;i<r;i++){ u64 e=t%Nf[i]; t/=Nf[i]; cc+=((e*kk)%Nf[i])*mul; mul*=Nf[i]; }
      if(!prim[cc] || cc==c) continue;
      for(int m=1;m<MX;m++) XA[kk-2][N][cl][m]+=sm[c*MX+m]*conj(sm[cc*MX+m]);
      XN[kk-2][N][cl]+=1;
    }
  }
  if(r>1 || 1){ int cl=cls; if(np2>1 && r>1){ for(int m=1;m<MX;m++){ double sq=0; for(u64 c=1;c<Phi;c++) if(prim[c]) sq+=creal(sm[c*MX+m]*conj(sm[c*MX+m])); GS[N][cl][m]+=creal(tot[m]*conj(tot[m]))-sq; } GN[N][cl]+=np2*np2-np2; }
    if(r==1 && np2>1){ for(int m=1;m<MX;m++){ double sq=0; for(u64 c=1;c<Phi;c++) if(prim[c]) sq+=creal(sm[c*MX+m]*conj(sm[c*MX+m])); GS[N][0][m]+=creal(tot[m]*conj(tot[m]))-sq; } GN[N][0]+=np2*np2-np2; } }
  free(ct); free(sn); free(cr); free(ci); free(sm); free(prim);
}

static long nmod[20];
static void rec(int start,int *idx,int r,int D){
  if(r>0 && D>=DLO && (!PONLY || (PONLY==1 && r==1) || (PONLY==2 && r>=2)) && (VIS++ % STRIDE)==0){ do_modulus(idx,r,D); nmod[D]++; }
  for(int i=start;i<np;i++){ if(D+pdeg[i]>K) continue; if(PONLY==1 && r>0) break; idx[r]=i; rec(i+1,idx,r+1,D+pdeg[i]); }
}

int main(int argc,char**argv){
  DLO=atoi(argv[1]); K=atoi(argv[2]); PONLY=argc>4?atoi(argv[4]):0; STRIDE=argc>5?atoi(argv[5]):1;
  build_primes();
  int idx[16]; rec(0,idx,0,0);
  FILE *f=fopen(argv[3],"w");
  dump_stats(f);
  for(int N=1;N<=NMAXN;N++) for(int c=0;c<NCLS;c++){
    for(int kk=0;kk<3;kk++) if(XN[kk][N][c]>0){ fprintf(f,"XA %d %d %d %.10g",N,c,kk+2,XN[kk][N][c]); for(int m=1;m<MX;m++) fprintf(f," %.12g %.12g",creal(XA[kk][N][c][m]),cimag(XA[kk][N][c][m])); fprintf(f,"\n"); }
    if(GN[N][c]>0){ fprintf(f,"XG %d %d %.10g",N,c,GN[N][c]); for(int m=1;m<MX;m++) fprintf(f," %.12g",GS[N][c][m]); fprintf(f,"\n"); }
  }
  for(int D=0;D<20;D++) if(nmod[D]) fprintf(f,"MODS %d %ld\n",D,nmod[D]);
  fprintf(f,"WEIL ok %ld fail %ld\n",nok,nfail);
  fclose(f);
  return 0;
}
