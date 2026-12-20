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
static FILE *rootf; static u64 dumpd;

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

static double maxdev, maxdev_half, maxdev_one; static long nroot_half, nroot_one, nbad, nbad_half;

static void roots(long double *re,long double *im,int D,u64 d,u64 ch){
  lc c[16]; int dg=D-1;
  for(int k=0;k<D;k++) c[k]=re[k]+I*im[k];
  while(dg>0 && cabsl(c[dg])<1e-9) dg--;
  lc z[16];
  for(int k=0;k<dg;k++) z[k]=0.7L*cexpl(I*(0.4L+2.0L*M_PI*k/dg));
  for(int it=0;it<2000;it++){
    long double mv=0;
    for(int k=0;k<dg;k++){
      lc pv=c[dg]; for(int i=dg-1;i>=0;i--) pv=pv*z[k]+c[i];
      lc den=c[dg]; for(int j=0;j<dg;j++) if(j!=k) den*=(z[k]-z[j]);
      lc dz=pv/den; z[k]-=dz; if(cabsl(dz)>mv) mv=cabsl(dz);
    }
    if(mv<1e-18L) break;
  }
  for(int k=0;k<dg;k++){
    long double a=cabsl(z[k]); double d1=fabsl(a-1.0L), d2=fabsl(a-sqrtl(0.5L));
    if(d1<d2){ nroot_one++; if(d1>maxdev_one) maxdev_one=d1; } else { nroot_half++; if(d2>maxdev_half) maxdev_half=d2; }
    if(d1>1e-8 && d2>1e-8){ nbad++; if(d2<d1) nbad_half++; }
    if(rootf && d==dumpd) fprintf(rootf,"%llu %llu %.15Lf %.15Lf\n",d,ch,1.0L/a,atan2l(cimagl(z[k]),creall(z[k])));
  }
}

static void do_modulus(int *idx,int r,u64 d,int D){
  u64 Nf[12], Lc=1, Phi=1;
  for(int i=0;i<r;i++){ Nf[i]=ordp[idx[i]]; Phi*=Nf[i]; Lc=Lc/gcdu(Lc,Nf[i])*Nf[i]; }
  long double *ct=malloc(Lc*sizeof(long double)), *st=malloc(Lc*sizeof(long double));
  for(u64 p=0;p<Lc;p++){ ct[p]=cosl(2*3.14159265358979323846264338327950288L*(long double)p/Lc); st[p]=sinl(2*3.14159265358979323846264338327950288L*(long double)p/Lc); }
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
  lc *psi=malloc(Phi*(NMAX+1)*sizeof(lc));
  for(int m=0;m<=NMAX;m++){ long double v=ldexpl(1.0L,m); for(int i=0;i<r;i++) if(m%pdeg[idx[i]]==0) v-=pdeg[idx[i]]; psi[m]=v; }
  for(u64 c=1;c<Phi;c++){
    lc cv[16]; for(int k=0;k<D;k++) cv[k]=cr[c*D+k]+I*ci[c*D+k];
    lc *ps=psi+c*(NMAX+1); ps[0]=0;
    for(int m=1;m<=NMAX;m++){ lc s=(m<D)?m*cv[m]:0; for(int i=1;i<m && i<D;i++) s-=cv[i]*ps[m-i]; ps[m]=s; }
    roots(cr+c*D,ci+c*D,D,d,c);
  }
  printf("%llu %d %llu",d,D,Phi);
  for(int n=NMIN;n<=NMAX;n++){
    long double V=0;
    for(u64 c=1;c<Phi;c++){
      u64 e[12], t=c; for(int i=0;i<r;i++){ e[i]=t%Nf[i]; t/=Nf[i]; }
      lc s=0;
      for(int jj=1;jj<=n;jj++){ if(n%jj) continue; int mu=mobius(jj); if(!mu) continue;
        u64 cc=0, mul=1; for(int i=0;i<r;i++){ cc+=((e[i]*jj)%Nf[i])*mul; mul*=Nf[i]; }
        s+=mu*psi[cc*(NMAX+1)+n/jj]; }
      s/=n; V+=creall(s)*creall(s)+cimagl(s)*cimagl(s);
    }
    printf(" %.18Le",V/Phi);
  }
  printf("\n"); fflush(stdout);
  free(ct); free(st); free(cr); free(ci); free(psi);
}

static void rec(int start,int *idx,int r,u64 d,int D){
  if(r>0) do_modulus(idx,r,d,D);
  for(int i=start;i<np;i++){ if(D+pdeg[i]>K) continue; u64 nd=0; u64 a=d?d:1, b=prm[i];
    while(b){ if(b&1) nd^=a; b>>=1; a<<=1; }
    idx[r]=i; rec(i+1,idx,r+1,nd,D+pdeg[i]); }
}

int main(int argc,char**argv){
  K=atoi(argv[1]); NMIN=atoi(argv[2]); NMAX=atoi(argv[3]);
  if(argc>4){ dumpd=strtoull(argv[4],0,10); rootf=fopen(argv[5],"w"); }
  build_primes();
  fprintf(stderr,"primes %d\n",np);
  int idx[16];
  printf("1 0 1"); for(int n=NMIN;n<=NMAX;n++) printf(" 0"); printf("\n");
  rec(0,idx,0,0,0);
  fprintf(stderr,"weil: |rho|=sqrt2 %ld (maxdev %.3e, off>1e-8 %ld), |rho|=1 %ld (maxdev %.3e, off>1e-8 %ld)\n",nroot_half,maxdev_half,nbad_half,nroot_one,maxdev_one,nbad-nbad_half);
  return 0;
}
