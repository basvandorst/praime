#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef long double complex lc;

static int Q, E, NQ;
static int qpow[16];
static const long double TWO_PI=6.28318530717958647692528676655900577L;

static void to_digits(int x,int *d,int n){ for(int i=0;i<n;i++){ d[i]=x%Q; x/=Q; } }
static int from_digits(const int *d,int n){ int x=0; for(int i=n-1;i>=0;i--) x=x*Q+d[i]; return x; }

static int P[16];

static int mulmod(int a,int b){
  int da[16],db[16],r[32]={0};
  to_digits(a,da,E); to_digits(b,db,E);
  for(int i=0;i<E;i++) if(da[i]) for(int k=0;k<E;k++) r[i+k]=(r[i+k]+da[i]*db[k])%Q;
  for(int i=2*E-2;i>=E;i--){ int c=r[i]; if(!c) continue; r[i]=0; for(int k=0;k<E;k++) r[i-E+k]=((r[i-E+k]-c*P[k])%Q+Q)%Q; }
  return from_digits(r,E);
}
static int powmod(int a,long long e){ int r=1; while(e){ if(e&1) r=mulmod(r,a); a=mulmod(a,a); e>>=1; } return r; }

static int polydivides(const int *g,int dg,const int *f,int df){
  int r[32]; memcpy(r,f,(df+1)*sizeof(int));
  for(int i=df;i>=dg;i--){ int c=r[i]; if(!c) continue; for(int k=0;k<=dg;k++) r[i-dg+k]=((r[i-dg+k]-c*g[k])%Q+Q)%Q; }
  for(int i=0;i<dg;i++) if(r[i]) return 0;
  return 1;
}

static int irr_lo[4000][16], irr_deg[4000], nirr;

static void build_small_irreducibles(int maxd){
  nirr=0;
  for(int d=1;d<=maxd;d++) for(int lo=0;lo<qpow[d];lo++){
    int f[16]; to_digits(lo,f,d); f[d]=1;
    int ok=1; for(int i=0;i<nirr && 2*irr_deg[i]<=d;i++) if(polydivides(irr_lo[i],irr_deg[i],f,d)){ ok=0; break; }
    if(ok){ memcpy(irr_lo[nirr],f,(d+1)*sizeof(int)); irr_deg[nirr]=d; nirr++; }
  }
}

static int is_irreducible(const int *f,int d){
  for(int i=0;i<nirr && 2*irr_deg[i]<=d;i++) if(polydivides(irr_lo[i],irr_deg[i],f,d)) return 0;
  return 1;
}

static long double ratcheck(long double x,int *den,int *num){
  long double y=x; long long p0=0,q0=1,p1=1,q1=0; long double best=1; *den=0; *num=0;
  for(int it=0;it<40;it++){
    long long a=(long long)floorl(y);
    long long p2=a*p1+p0, q2=a*q1+q0;
    if(q2>1000) break;
    long double e=fabsl(x-(long double)p2/q2);
    best=e; *den=(int)q2; *num=(int)p2;
    p0=p1; q0=q1; p1=p2; q1=q2;
    long double fr=y-a; if(fr<1e-15L) break; y=1/fr;
  }
  return best;
}

static long bad_count, bad_circle, bad_trivial, bad_l1;
static long double min_odd_l1=1e30L, max_even_l1=0;

static int roots(lc *c,int D,long double *th,int even){
  int dg=D-1;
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
  int nz=0, ntriv=0, noff=0;
  long double rad=sqrtl(1.0L/Q);
  for(int k=0;k<dg;k++){
    for(int it=0;it<8;it++){
      lc pv=c[dg], dv=0; for(int i=dg-1;i>=0;i--){ dv=dv*z[k]+pv; pv=pv*z[k]+c[i]; }
      if(cabsl(dv)<1e-30L) break; z[k]-=pv/dv;
    }
    long double a=cabsl(z[k]);
    if(fabsl(a-rad)<1e-6L){ long double t=-atan2l(cimagl(z[k]),creall(z[k]))/TWO_PI; t-=floorl(t); th[nz++]=t; }
    else if(cabsl(z[k]-1)<1e-6L) ntriv++;
    else noff++;
  }
  int want = even ? E-2 : E-1;
  if(dg!=E-1) bad_count++;
  if(noff) bad_circle++;
  if(ntriv!=(even?1:0)) bad_trivial++;
  if(nz!=want) bad_count++;
  return nz;
}

#define MAXM 7000
static long cls_chars[MAXM], cls_withpair[MAXM], cls_pairs[MAXM], cls_rat[MAXM], cls_double[MAXM], cls_chardouble[MAXM], cls_zerorat[MAXM];
static long hist[40];

static long gcdl(long a,long b){ while(b){ long t=a%b; a=b; b=t; } return a; }

int main(int argc,char**argv){
  Q=atoi(argv[1]); E=atoi(argv[2]);
  double sample_frac = argc>3 ? atof(argv[3]) : 1.0;
  FILE *ratf=fopen(argv[4] ? argv[4] : "rat.txt","w");
  unsigned long long rng=88172645463325252ull + (unsigned)E*1000003u + (unsigned)Q;
  qpow[0]=1; for(int i=1;i<16;i++) qpow[i]=qpow[i-1]*Q;
  NQ=qpow[E];
  int N=NQ-1;
  build_small_irreducibles(E/2);
  int *logt=malloc(NQ*sizeof(int));
  long double *ct=malloc(N*sizeof(long double)), *st=malloc(N*sizeof(long double));
  for(int p=0;p<N;p++){ ct[p]=cosl(TWO_PI*(long double)p/N); st[p]=sinl(TWO_PI*(long double)p/N); }
  int D=E;
  int nmon=(NQ-1)/(Q-1);
  int *mdeg=malloc(nmon*sizeof(int)), *mcode=malloc(nmon*sizeof(int)), *mlog=malloc(nmon*sizeof(int));
  { int t=0; for(int n=0;n<E;n++) for(int r=0;r<qpow[n];r++){ mdeg[t]=n; mcode[t]=qpow[n]+r; t++; } }
  int primes_done=0;
  long chars_done=0;
  int pf[32], npf=0; { int m=N; for(int r=2;r<=m;r++) if(m%r==0){ pf[npf++]=r; while(m%r==0) m/=r; } }
  for(int lo=0;lo<qpow[E];lo++){
    int f[16]; to_digits(lo,f,E); f[E]=1;
    if(!is_irreducible(f,E)) continue;
    memcpy(P,f,E*sizeof(int));
    int g;
    for(g=2;g<NQ;g++){ int good=1; for(int i=0;i<npf;i++) if(powmod(g,N/pf[i])==1){ good=0; break; } if(good) break; }
    int x=1; for(int l=0;l<N;l++){ logt[x]=l; x=mulmod(x,g); }
    for(int t=0;t<nmon;t++) mlog[t]=logt[mcode[t]];
    for(int j=1;j<N;j++){
      int m=N/gcdl(j,N);
      if(sample_frac<1.0){
        rng^=rng<<13; rng^=rng>>7; rng^=rng<<17;
        if((double)(rng>>11)/9007199254740992.0 >= sample_frac) continue;
      }
      lc c[16]; for(int k=0;k<D;k++) c[k]=0;
      long double cr[16]={0}, ci[16]={0};
      for(int t=0;t<nmon;t++){ int p=(int)(((long long)j*mlog[t])%N); cr[mdeg[t]]+=ct[p]; ci[mdeg[t]]+=st[p]; }
      for(int k=0;k<D;k++) c[k]=cr[k]+I*ci[k];
      int even = (j%(Q-1))==0;
      lc l1=0; for(int k=0;k<D;k++) l1+=c[k];
      if(even){ if(cabsl(l1)>max_even_l1) max_even_l1=cabsl(l1); if(cabsl(l1)>1e-12L) bad_l1++; }
      else { if(cabsl(l1)<min_odd_l1) min_odd_l1=cabsl(l1); }
      long double th[16]; int nz=roots(c,D,th,even);
      cls_chars[m]++; chars_done++;
      int got=0, gotdouble=0;
      for(int k=0;k<nz;k++){ int dn,nm; if(ratcheck(th[k],&dn,&nm)<1e-13L){ cls_zerorat[m]++; fprintf(ratf,"Z %s %d %d %d %d %d/%d\n",argv[1],E,lo,j,m,nm,dn); } }
      for(int a=0;a<nz;a++) for(int b=a+1;b<nz;b++){
        long double ph=th[a]-th[b]; ph-=floorl(ph);
        cls_pairs[m]++;
        if(fminl(ph,1-ph)<1e-7L){ cls_double[m]++; gotdouble=1; continue; }
        int dn,nm; long double er=ratcheck(ph,&dn,&nm);
        int bb=(er<=0)?39:(int)(-log10l(er)); if(bb>39) bb=39; if(bb<0) bb=0; hist[bb]++;
        if(er<1e-13L){ cls_rat[m]++; got=1; fprintf(ratf,"R %d %d %d %d %d %d/%d %.2Le\n",Q,E,lo,j,m,nm,dn,er); }
      }
      if(got) cls_withpair[m]++;
      if(gotdouble) cls_chardouble[m]++;
    }
    primes_done++;
  }
  fclose(ratf);
  printf("# q=%d e=%d primes=%d chars=%ld sample=%g\n",Q,E,primes_done,chars_done,sample_frac);
  printf("# validation: bad_count=%ld bad_circle=%ld bad_trivial=%ld bad_L1=%ld max|L(1)|even=%.3Le min|L(1)|odd=%.3Le\n",bad_count,bad_circle,bad_trivial,bad_l1,max_even_l1,min_odd_l1);
  printf("# hist -log10(err):"); for(int b=0;b<40;b++) if(hist[b]) printf(" %d:%ld",b,hist[b]); printf("\n");
  printf("# m chars withpair pairs rational double chars_with_double zeros_rat\n");
  for(int m=1;m<=N && m<MAXM;m++) if(cls_chars[m]) printf("%d %ld %ld %ld %ld %ld %ld %ld\n",m,cls_chars[m],cls_withpair[m],cls_pairs[m],cls_rat[m],cls_double[m],cls_chardouble[m],cls_zerorat[m]);
  return 0;
}
