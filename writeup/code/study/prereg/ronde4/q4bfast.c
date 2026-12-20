#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
typedef uint64_t u64;
typedef long double ld;

static u64 *irrlist[64]; static u64 nirr[64];

static int degree(u64 a){ return a? 63-__builtin_clzll(a) : -1; }

static u64 clmul(u64 a,u64 b){ u64 r=0; while(b){ int i=__builtin_ctzll(b); r^=a<<i; b&=b-1; } return r; }

static void build_small(int maxd){
  for(int d=1; d<=maxd; d++){
    u64 cap=1ull<<d, nw=(d>=6)?(cap>>6):1, mask=cap-1;
    u64 *bs=malloc(nw*8); for(u64 i=0;i<nw;i++) bs[i]=~0ull;
    for(int e=1;e<=d/2;e++) for(u64 i=0;i<nirr[e];i++){
      u64 gb=irrlist[e][i]; int k=d-e; u64 idx=(gb<<k)&mask, cnt=1ull<<k;
      for(u64 s=0;s<cnt;s++){ bs[idx>>6]&=~(1ull<<(idx&63)); if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(gb<<j)&mask; } } }
    u64 c=0; for(u64 i=0;i<nw;i++) c+=__builtin_popcountll(bs[i]);
    irrlist[d]=malloc((c?c:1)*8); nirr[d]=0;
    for(u64 low=0; low<cap; low++) if((bs[low>>6]>>(low&63))&1) irrlist[d][nirr[d]++]=(1ull<<d)|low;
    free(bs);
  }
}

static int mobius(int m){
  int s=1;
  for(int p=2;(long)p*p<=m;p++){
    if(m%p) continue;
    m/=p; if(m%p==0) return 0; s=-s;
  }
  if(m>1) s=-s;
  return s;
}

static ld irrcount(int d){
  __int128 s=0;
  for(int e=1;e<=d;e++){
    if(d%e) continue;
    int mu=mobius(e); if(!mu) continue;
    s += (__int128)mu * ((__int128)1<<(d/e));
  }
  return (ld)(s/d);
}

static ld base_log(int d){
  ld q=powl(2.0L,(ld)d);
  return log1pl(-4.0L/q) - 4.0L*log1pl(-1.0L/q);
}

static ld tail_log(int from, int to){
  ld s=0;
  for(int d=from; d<=to; d++) s += irrcount(d)*base_log(d);
  return s;
}

static u64 pgcd(u64 a, u64 b){
  while(b){
    int db=degree(b);
    for(;;){ int da=degree(a); if(da<db) break; a^=b<<(da-db); }
    u64 t=a; a=b; b=t;
  }
  return a;
}

int main(int argc, char**argv){
  int n=atoi(argv[1]);
  int dmax=argc>2?atoi(argv[2]):60;
  struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);

  ld logC3=tail_log(3,dmax);
  ld C3=expl(logC3);
  printf("n %d\n", n);
  printf("C3 (deg 3..%d) = %.18Lg   log = %.18Lg\n", dmax, C3, logC3);
  for(int d=6; d<=42; d+=6) printf("  C3 truncated at deg %2d = %.18Lg\n", d, expl(tail_log(3,d)));

  int pdeg = n-3;
  build_small(pdeg<1?1:pdeg);
  for(int d=1; d<=pdeg; d++){
    ld f=irrcount(d);
    printf("  I(%d) sieved %llu  formula %.0Lf  %s\n", d, (unsigned long long)nirr[d], f,
           (ld)nirr[d]==f?"ok":"MISMATCH");
  }
  for(int d=pdeg+1; d<=24; d++) printf("  I(%d) formula %.0Lf\n", d, irrcount(d));

  u64 M=1ull<<(n-2);
  ld *A=malloc(M*sizeof(ld)), *G=malloc(M*sizeof(ld));
  for(u64 i=0;i<M;i++){ A[i]=1.0L; G[i]=1.0L; }
  for(int d=3; d<=pdeg; d++){
    ld q=powl(2.0L,(ld)d);
    ld alpha=(q-2.0L)/(q-4.0L);
    ld w=(q-1.0L)*(q-4.0L)*(q-4.0L)/((q-2.0L)*(q-2.0L)*(q-2.0L));
    u64 lim=1ull<<(n-2-d);
    for(u64 i=0;i<nirr[d];i++){
      u64 P=irrlist[d][i];
      for(u64 m=1;m<lim;m++){ u64 a=clmul(P,m); A[a]*=alpha; G[a]*=w; }
    }
  }

  unsigned char *R=malloc(M);
  for(u64 a=0;a<M;a++){ u64 f=a; while(degree(f)>=2) f^=7ull<<(degree(f)-2); R[a]=(unsigned char)f; }

  ld F2[16];
  for(int ra=0;ra<4;ra++) for(int rb=0;rb<4;rb++){
    int nd[4]={0,ra,rb,ra^rb}, nu=0;
    for(int i=0;i<4;i++){ int seen=0; for(int j=0;j<i;j++) if(nd[j]==nd[i]) seen=1; if(!seen) nu++; }
    F2[ra*4+rb] = (1.0L - (ld)nu/4.0L)/powl(1.0L-1.0L/4.0L,4.0L);
  }

  ld total=0; u64 nz=0;
#pragma omp parallel for reduction(+:total) reduction(+:nz) schedule(dynamic,256)
  for(u64 a=1;a<M;a++){
    int ra=R[a];
    const ld *f2row=F2+ra*4;
    ld sa=0; u64 c=0;
    for(u64 b=1;b<M;b++){
      ld f=f2row[R[b]];
      if(f==0.0L) continue;
      if(b==a) continue;
      sa += f * A[b] * A[a^b] * G[pgcd(a,b)];
      c++;
    }
    total += A[a]*sa; nz+=c;
  }
  ld Q4 = 64.0L*C3*total;
  clock_gettime(CLOCK_MONOTONIC,&t1);
  double secs=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
  printf("nonzero pairs %llu\n",(unsigned long long)nz);
  printf("Q4(%d) = %.18Lg\n", n, Q4);
  printf("Q4/2^(2n) = %.18Lg\n", Q4/powl(2.0L,(ld)(2*n)));
  printf("seconds %.2f\n", secs);
  return 0;
}
