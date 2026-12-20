#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
typedef uint32_t u32;
typedef uint64_t u64;
static int n;
static u32 MASK;

static inline u32 lo(u64 c){ return (u32)(c & MASK); }
static inline u32 hi(u64 c){ return (u32)(c >> n); }
static inline u64 mk(u32 l, u32 h){ return (u64)l | ((u64)h << n); }
static inline u64 add3(u64 a, u64 b){
  u32 al=lo(a), ah=hi(a), bl=lo(b), bh=hi(b);
  u32 t=(al|bh)^(ah|bl);
  return mk((ah|bh)^t, (al|bl)^t);
}
static inline u64 neg3(u64 a){ return mk(hi(a), lo(a)); }
static inline u64 shl3(u64 a, int i){ return mk((lo(a)<<i)&MASK, (hi(a)<<i)&MASK); }
static int deg3(u64 a){ u32 m=lo(a)|hi(a); return m? 31-__builtin_clz(m) : -1; }
static int trit(u64 a, int i){ return ((lo(a)>>i)&1) ? 1 : (((hi(a)>>i)&1) ? 2 : 0); }
static int evalp(u64 a, int x){ int r=0, p=1; for(int i=0;i<n;i++){ r=(r+trit(a,i)*p)%3; p=(p*x)%3; } return r; }

static u64 *irr[40]; static long nir[40];

static u64 mulpoly(u64 a, u64 b){
  u64 r=0;
  for(int i=0;i<n;i++){ int c=trit(b,i); if(!c) continue; u64 s=shl3(a,i); r=add3(r,s); if(c==2) r=add3(r,s); }
  return r;
}

static long pw3(int k){ long r=1; while(k--) r*=3; return r; }

static void multiples(u64 P, int dP, void (*cb)(u64, void*), void *ctx){
  int k=n-dP; if(k<=0) return;
  long cnt=pw3(k);
  int dig[40]; memset(dig,0,sizeof dig);
  u64 sh[40]; for(int i=0;i<k;i++) sh[i]=shl3(P,i);
  u64 cur=0;
  for(long s=1;s<cnt;s++){
    int i=0;
    while(1){ cur=add3(cur,sh[i]); if(++dig[i]==3){ dig[i]=0; i++; } else break; }
    cb(cur, ctx);
  }
}

static double *ALPHA, *BETA, *SF, *S3F;
static unsigned char *EV;
static double gmul;
static double *gtab;
static void cb_mul(u64 c, void *ctx){ (void)ctx; gtab[c]*=gmul; }

int main(int argc, char **argv){
  n=atoi(argv[1]);
  MASK=(1u<<n)-1;
  u64 N4=1ull<<(2*n);
  for(int d=1; d<n; d++){
    long cnt=pw3(d);
    unsigned char *comp=calloc(cnt,1);
    u64 *all=malloc(cnt*sizeof(u64));
    for(long i=0;i<cnt;i++){ long v=i; u32 l=0,h=0; for(int j=0;j<d;j++){ int t=v%3; v/=3; if(t==1) l|=1u<<j; if(t==2) h|=1u<<j; } all[i]=mk(l,h); }
    for(int e=1;e<=d/2;e++) for(long a=0;a<nir[e];a++){
      long cnt2=pw3(d-e);
      for(long b=0;b<cnt2;b++){
        long v=b; u32 l=0,h=0; for(int j=0;j<d-e;j++){ int t=v%3; v/=3; if(t==1) l|=1u<<j; if(t==2) h|=1u<<j; }
        u64 m=mk(l|(1u<<(d-e)),h);
        u64 pr=mulpoly(irr[e][a], m);
        u32 pl=lo(pr)&((1u<<d)-1), ph=hi(pr)&((1u<<d)-1);
        long idx=0, p=1; for(int j=0;j<d;j++){ int t=((pl>>j)&1)?1:(((ph>>j)&1)?2:0); idx+=t*p; p*=3; }
        comp[idx]=1;
      }
    }
    irr[d]=malloc(cnt*sizeof(u64)); nir[d]=0;
    for(long i=0;i<cnt;i++) if(!comp[i]) irr[d][nir[d]++]=add3(all[i], mk(1u<<d,0));
    free(comp); free(all);
  }
  ALPHA=malloc(N4*sizeof(double)); BETA=malloc(N4*sizeof(double)); SF=malloc(N4*sizeof(double)); S3F=malloc(N4*sizeof(double));
  EV=malloc(N4);
  for(u64 c=0;c<N4;c++){ ALPHA[c]=1; BETA[c]=1; SF[c]=1; S3F[c]=1; EV[c]=0; }
  for(u32 l=0;l<=MASK;l++) for(u32 h=0;h<=MASK;h++){ if(l&h) continue; u64 c=mk(l,h); EV[c]=(unsigned char)(evalp(c,0)+3*evalp(c,1)+9*evalp(c,2)); }
  long double logC4=0, logS0=0, logS3=0;
  for(int d=1; d<200; d++){
    long double u=powl(3.0L,-d);
    long double In;
    if(d<n) In=nir[d]; else { In=0; for(int e=1;e<=d;e++) if(d%e==0){ int mu=1, m=e, ok=1; for(int p=2;p*p<=m;p++) if(m%p==0){ m/=p; if(m%p==0){ok=0;break;} mu=-mu; } if(!ok) continue; if(m>1) mu=-mu; In+=mu*powl(3.0L,d/e); } In/=d; }
    long double den=powl(1-u,4);
    if(d>=2) logC4+=In*log1pl((-6*u*u+4*u*u*u-u*u*u*u)/den);
    logS0+=In*log1pl(-u*u/((1-u)*(1-u)));
    if(d>=2) logS3+=In*log1pl((-3*u*u+u*u*u)/((1-u)*(1-u)*(1-u)));
  }
  double C4=(double)expl(logC4), S0=(double)expl(logS0), C3=(double)expl(logS3);
  for(int d=2; d<n; d++){
    double Q=pow(3.0,d), u=1.0/Q, den=pow(1-u,4);
    double f0=(1-u)/den, f1=(1-2*u)/den, f2=(1-3*u)/den, f3=(1-4*u)/den;
    for(long a=0;a<nir[d];a++){
      gtab=ALPHA; gmul=f1/f3; multiples(irr[d][a], d, cb_mul, NULL);
      gtab=BETA; gmul=f2/f3; multiples(irr[d][a], d, cb_mul, NULL);
    }
  }
  for(int d=1; d<n; d++){
    double Q=pow(3.0,d), u=1.0/Q;
    for(long a=0;a<nir[d];a++){
      gtab=SF; gmul=(Q-1)/(Q-2); multiples(irr[d][a], d, cb_mul, NULL);
      if(d>=2){ gtab=S3F; gmul=(1-u)/(1-3*u); multiples(irr[d][a], d, cb_mul, NULL); }
    }
  }
  double lin[27][27];
  for(int vh=0;vh<27;vh++) for(int vk=0;vk<27;vk++){
    double p=1; int a=vh, b=vk;
    for(int x=0;x<3;x++){
      int ha=a%3, kb=b%3; a/=3; b/=3;
      int seen[3]={0,0,0}; seen[0]=1; seen[ha]=1; seen[kb]=1; seen[(ha+kb)%3]=1;
      int nu=seen[0]+seen[1]+seen[2];
      double u=1.0/3, den=pow(1-u,4);
      p*=(1-nu*u)/den;
    }
    lin[vh][vk]=p;
  }
  long double sS2=0, sS=0, sS3=0;
  for(u32 l=0;l<=MASK;l++) for(u32 h=0;h<=MASK;h++){
    if(l&h) continue; if(!l && !h) continue;
    u64 c=mk(l,h);
    long double s=S0*SF[c]; sS+=s; sS2+=s*s;
    int v=EV[c];
    if(v==0) sS3+=(long double)C3*S3F[c]*powl(2.25L,3);
  }
  int maxe=n-1;
  typedef struct { u64 e; int d; double eps; } E_t;
  long cap=1000000; E_t *es=malloc(cap*sizeof(E_t)); long ne=0;
  es[ne].e=mk(1,0); es[ne].d=0; es[ne].eps=1.0; ne++;
  for(int d=2; d<=maxe; d++){
    double Q=pow(3.0,d), u=1.0/Q, den=pow(1-u,4);
    double f0=(1-u)/den, f1=(1-2*u)/den, f2=(1-3*u)/den, f3=(1-4*u)/den;
    double ep=f0*f3*f3*f3/(f1*f1*f2*f2)-1.0;
    for(long a=0;a<nir[d];a++){
      long cur=ne;
      for(long j=0;j<cur;j++){
        if(es[j].d+d>maxe) continue;
        if(ne>=cap){ cap*=2; es=realloc(es,cap*sizeof(E_t)); }
        es[ne].e=mulpoly(es[j].e, irr[d][a]); es[ne].d=es[j].d+d; es[ne].eps=es[j].eps*ep; ne++;
      }
    }
  }
  long double Q4=0;
  u64 *H=malloc(pw3(n)*sizeof(u64));
  for(long j=0;j<ne;j++){
    int k=n-es[j].d; long cnt=pw3(k);
    int dig[40]; memset(dig,0,sizeof dig);
    u64 sh[40]; for(int i=0;i<k;i++) sh[i]=shl3(es[j].e,i);
    u64 cur=0; H[0]=0;
    for(long s=1;s<cnt;s++){ int i=0; while(1){ cur=add3(cur,sh[i]); if(++dig[i]==3){ dig[i]=0; i++; } else break; } H[s]=cur; }
    long double tot=0;
    for(long x=1;x<cnt;x++){
      u64 h=H[x]; double ah=ALPHA[h]; int vh=EV[h]; u64 nh=neg3(h);
      double acc=0;
      for(long y=1;y<cnt;y++){
        u64 kk=H[y];
        if(kk==h || kk==nh) continue;
        u64 s=add3(h,kk), dd=add3(h,neg3(kk));
        acc+=ALPHA[kk]*BETA[s]*BETA[dd]*lin[vh][EV[kk]];
      }
      tot+=ah*acc;
    }
    Q4+=es[j].eps*tot;
  }
  Q4*=C4;
  long double qn=powl(3.0L,n);
  printf("n %d C4 %.17g S0 %.17g C3 %.17g sumS %.12Lf sumS2 %.12Lf sumS3 %.12Lf Q4 %.15Le Dqn %.12Lf\n", n, C4, S0, C3, sS, sS2, sS3, Q4, Q4/qn-sS2);
  return 0;
}
