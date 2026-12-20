#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef unsigned long long u64;
typedef long double complex lc;

static int K, NMIN, NMAX;
static u64 prm[2000]; static int pdeg[2000], np;
static int *logt[2000]; static u64 ordp[2000];

static int deg(u64 a){ return 63-__builtin_clzll(a); }
static u64 pmod(u64 a,u64 p){ int dp=deg(p); while(a && deg(a)>=dp) a^=p<<(deg(a)-dp); return a; }
static u64 mulmod(u64 a,u64 b,u64 p){ u64 r=0; while(b){ if(b&1) r^=a; b>>=1; a<<=1; if(a>>deg(p)&1) a^=p; } return r; }
static u64 powmod(u64 a,u64 e,u64 p){ u64 r=1; while(e){ if(e&1) r=mulmod(r,a,p); a=mulmod(a,a,p); e>>=1; } return r; }

static int mobius(int n){ int r=1; for(int q=2;q*q<=n;q++) if(n%q==0){ n/=q; if(n%q==0) return 0; r=-r; } if(n>1) r=-r; return r; }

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

static u64 gcdu(u64 a,u64 b){ while(b){ u64 t=a%b; a=b; b=t; } return a; }


static FILE *charf; static int FULL;
static long hist[40]; static long n5_ok, n5_bad; static FILE *aggf; static long npairs, nrat, ndouble, nzero_rat;
static long double maxacc, minrej=1;
static const long double TWO_PI=6.28318530717958647692528676655900577L;

static long double ratcheck(long double x,int *den){
  long double y=x; long long p0=0,q0=1,p1=1,q1=0; long double best=1; *den=0;
  for(int it=0;it<40;it++){
    long long a=(long long)floorl(y);
    long long p2=a*p1+p0, q2=a*q1+q0;
    if(q2>1000) break;
    long double e=fabsl(x-(long double)p2/q2);
    best=e; *den=(int)q2;
    p0=p1; q0=q1; p1=p2; q1=q2;
    long double fr=y-a; if(fr<1e-15L) break; y=1/fr;
  }
  return best;
}

static int polish_roots(long double *re,long double *im,int D,long double *th){
  lc c[16]; int dg=D-1;
  for(int k=0;k<D;k++) c[k]=re[k]+I*im[k];
  while(dg>0 && cabsl(c[dg])<1e-9) dg--;
  lc z[16];
  for(int k=0;k<dg;k++) z[k]=0.7L*cexpl(I*(0.4L+TWO_PI*k/dg));
  for(int it=0;it<3000;it++){
    long double mv=0;
    for(int k=0;k<dg;k++){
      lc pv=c[dg]; for(int i=dg-1;i>=0;i--) pv=pv*z[k]+c[i];
      lc den=c[dg]; for(int j=0;j<dg;j++) if(j!=k) den*=(z[k]-z[j]);
      lc dz=pv/den; z[k]-=dz; if(cabsl(dz)>mv) mv=cabsl(dz);
    }
    if(mv<1e-19L) break;
  }
  int nz=0;
  for(int k=0;k<dg;k++){
    for(int it=0;it<8;it++){
      lc pv=c[dg], dv=0; for(int i=dg-1;i>=0;i--){ dv=dv*z[k]+pv; pv=pv*z[k]+c[i]; }
      if(cabsl(dv)<1e-30L) break; z[k]-=pv/dv;
    }
    long double a=cabsl(z[k]);
    if(fabsl(a-sqrtl(0.5L))<1e-6L){ long double t=-atan2l(cimagl(z[k]),creall(z[k]))/TWO_PI; t-=floorl(t); th[nz++]=t; }
  }
  return nz;
}

static void do_modulus(int *idx,int r,u64 d,int D){
  u64 Nf[12], Lc=1, Phi=1;
  for(int i=0;i<r;i++){ Nf[i]=ordp[idx[i]]; Phi*=Nf[i]; Lc=Lc/gcdu(Lc,Nf[i])*Nf[i]; }
  long double *ct=malloc(Lc*sizeof(long double)), *st=malloc(Lc*sizeof(long double));
  for(u64 p=0;p<Lc;p++){ ct[p]=cosl(TWO_PI*(long double)p/Lc); st[p]=sinl(TWO_PI*(long double)p/Lc); }
  long double *cr=calloc(Phi*D,sizeof(long double)), *ci=calloc(Phi*D,sizeof(long double));
  u64 a[12], fac[12]; for(int i=0;i<r;i++) fac[i]=Lc/Nf[i];
  for(u64 f=1; f<(1ull<<D); f++){
    int k=deg(f), skip=0;
    for(int i=0;i<r;i++){ u64 res=pmod(f,prm[idx[i]]); if(!res){ skip=1; break; } a[i]=((u64)logt[idx[i]][res]*fac[i])%Lc; }
    if(skip) continue;
    u64 j[12]={0}, p=0;
    for(u64 c=0;c<Phi;c++){
      cr[c*D+k]+=ct[p]; ci[c*D+k]+=st[p];
      for(int i=0;i<r;i++){ j[i]++; p+=a[i]; if(p>=Lc) p-=Lc; if(j[i]<Nf[i]) break; j[i]=0; p=(p+Lc-(Nf[i]*a[i])%Lc)%Lc; }
    }
  }
  if(FULL && charf){ fprintf(charf,"M %llu %d",d,D); for(int i=0;i<r;i++) fprintf(charf," %llu",Nf[i]); fprintf(charf,"\n"); }
  long mp=0, mr=0;
  for(u64 c=1;c<Phi;c++){
    u64 t=c, ord=1; for(int i=0;i<r;i++){ u64 e=t%Nf[i]; t/=Nf[i]; u64 o=Nf[i]/gcdu(e,Nf[i]); ord=ord/gcdu(ord,o)*o; }
    long double th[16]; int nz=polish_roots(cr+c*D,ci+c*D,D,th);
    for(int k=0;k<nz;k++){ int dn; if(ratcheck(th[k],&dn)<1e-13L) nzero_rat++; }
    if(FULL && charf){ fprintf(charf,"C %llu %llu %d",c,ord,nz); for(int k=0;k<nz;k++) fprintf(charf," %.21Lf",th[k]); fprintf(charf,"\n"); }
    for(int j=0;j<nz;j++) for(int k=j+1;k<nz;k++){
      long double ph=th[j]-th[k]; ph-=floorl(ph);
      int dn; long double e=ratcheck(ph,&dn);
      npairs++; mp++;
      if(fminl(ph,1-ph)<1e-7L){ ndouble++; continue; }
      int b=(e<=0)?39:(int)(-log10l(e)); if(b>39) b=39; if(b<0) b=0; hist[b]++;
      if(e<1e-13L){ nrat++; mr++; if(e>maxacc) maxacc=e; if((2*Lc)%dn==0) n5_ok++; else { n5_bad++; fprintf(stderr,"N5 EXCEPTION d=%llu chi=%llu ord=%llu den=%d exp=%llu\n",d,c,ord,dn,Lc); } if(aggf) fprintf(aggf,"%llu %d %llu %d\n",d,D,ord,dn); } else if(e<minrej) minrej=e;
    }
  }
  printf("%llu %d %llu %ld %ld\n",d,D,Phi,mp,mr); fflush(stdout);
  free(ct); free(st); free(cr); free(ci);
}

static void rec(int start,int *idx,int r,u64 d,int D){
  if(r>0) do_modulus(idx,r,d,D);
  for(int i=start;i<np;i++){ if(D+pdeg[i]>K) continue; u64 nd=0; u64 a=d?d:1, b=prm[i];
    while(b){ if(b&1) nd^=a; b>>=1; a<<=1; }
    idx[r]=i; rec(i+1,idx,r+1,nd,D+pdeg[i]); }
}

int main(int argc,char**argv){
  K=atoi(argv[1]); FULL=atoi(argv[2]); if(argc>3 && FULL) charf=fopen(argv[3],"w"); if(argc>4) aggf=fopen(argv[4],"w");
  build_primes();
  int idx[16];
  rec(0,idx,0,0,0);
  fprintf(stderr,"pairs %ld rational %ld double %ld zeros_with_rational_angle %ld maxacc %.3Le minrej %.3Le\n",npairs,nrat,ndouble,nzero_rat,maxacc,minrej);
  fprintf(stderr,"N5 ok %ld bad %ld\n",n5_ok,n5_bad); fprintf(stderr,"hist -log10(err):"); for(int b=0;b<40;b++) if(hist[b]) fprintf(stderr," %d:%ld",b,hist[b]); fprintf(stderr,"\n");
  return 0;
}
