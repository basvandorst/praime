#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
typedef uint64_t u64;
typedef __int128 i128;

static u64 *irrlist[33]; static u64 nirr[33];

static int degree(u64 a){ return a? 63-__builtin_clzll(a) : -1; }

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

static u64 *B; static u64 nwords;

static void sieve(int n){
  nwords=(n>=6)? (1ull<<(n-6)) : 1;
  B=malloc(nwords*8);
  memset(B,0xff,nwords*8);
  u64 mask=(1ull<<n)-1;
  for(int d=1; d<=n/2; d++){
    int k=n-d;
    for(u64 a=0;a<nirr[d];a++){
      u64 gb=irrlist[d][a];
      u64 idx=(gb<<k)&mask;
      u64 cnt=1ull<<k;
      for(u64 s=0;s<cnt;s++){
        B[idx>>6] &= ~(1ull<<(idx&63));
        if(s+1<cnt){ int i=__builtin_ctzll(s+1); idx^=(gb<<i)&mask; }
      }
    }
  }
}

static const u64 SW[6]={0x5555555555555555ull,0x3333333333333333ull,0x0F0F0F0F0F0F0F0Full,
                        0x00FF00FF00FF00FFull,0x0000FFFF0000FFFFull,0x00000000FFFFFFFFull};

static inline u64 xorperm(u64 x, int lo){
  while(lo){ int j=__builtin_ctz(lo); int s=1<<j; u64 m=SW[j];
    x=((x&m)<<s)|((x>>s)&m); lo&=lo-1; }
  return x;
}

static u64 *shift;

static void build_shifts(u64 N){
  shift=malloc(N*nwords*8);
  for(u64 h=0;h<N;h++){
    u64 hi=h>>6; int lo=(int)(h&63); u64 *row=shift+h*nwords;
    for(u64 w=0; w<nwords; w++) row[w]=xorperm(B[w^hi],lo);
  }
}

static u64 twins(u64 h){
  const u64 *r=shift+h*nwords; u64 c=0;
  for(u64 w=0; w<nwords; w++) c+=__builtin_popcountll(B[w]&r[w]);
  return c;
}

static u64 n4(u64 h, u64 k){
  const u64 *rh=shift+h*nwords, *rk=shift+k*nwords, *rx=shift+(h^k)*nwords;
  u64 c=0;
  for(u64 w=0; w<nwords; w++) c+=__builtin_popcountll(B[w]&rh[w]&rk[w]&rx[w]);
  return c;
}

static void p128(const char*lab, i128 v){
  char buf[48]; int i=47; buf[i--]=0;
  int neg = v<0; if(neg) v=-v;
  if(!v) buf[i--]='0';
  while(v){ buf[i--]='0'+(int)(v%10); v/=10; }
  if(neg) buf[i--]='-';
  printf("%s%s", lab, buf+i+1);
}

int main(int argc, char**argv){
  int n=atoi(argv[1]);
  struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  build_small(n/2);
  sieve(n);
  u64 N=1ull<<n;
  u64 I=0; for(u64 w=0;w<nwords;w++) I+=__builtin_popcountll(B[w]);
  printf("n %d  I(n) %llu\n", n, (unsigned long long)I);
  build_shifts(N);

  i128 lhs=0;
  for(u64 h=1;h<N;h++){ u64 a=twins(h); lhs += (i128)a*a; }

  i128 sn4=0;
  for(u64 h=1;h<N;h++) for(u64 k=1;k<N;k++){ if(k==h) continue; sn4 += n4(h,k); }

  i128 rhs = (i128)2*I*(I-1) + sn4;
  p128("  sum_h A^2            = ", lhs); printf("\n");
  p128("  2 I (I-1)            = ", (i128)2*I*(I-1)); printf("\n");
  p128("  sum_{h,k} N4         = ", sn4); printf("\n");
  p128("  rhs                  = ", rhs); printf("\n");
  p128("  lhs - rhs            = ", lhs-rhs); printf("\n");
  printf("  %s\n", lhs==rhs?"IDENTITY HOLDS":"IDENTITY FAILS");
  clock_gettime(CLOCK_MONOTONIC,&t1);
  printf("seconds %.2f\n",(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec));
  return 0;
}
