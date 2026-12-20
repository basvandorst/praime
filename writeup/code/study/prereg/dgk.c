// E8: semiprimes pq<=x, p<=q odd primes: counts by class mod 4; also B, B', B'' constants
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static uint32_t *P1,*P3; static long n1,n3;
static long ub(uint32_t*a,long n,uint64_t v){ long lo=0,hi=n; while(lo<hi){ long m=(lo+hi)/2; if(a[m]<=v) lo=m+1; else hi=m;} return lo; }
int main(){ uint64_t XM=1000000000ULL; uint64_t M=XM/3+1;
  uint8_t*s=calloc(M/16+2,1); // odd-only bits: bit for (2i+1)
  for(uint64_t i=3;i*i<=M;i+=2) if(!(s[i>>4]&(1<<((i>>1)&7)))) for(uint64_t j=i*i;j<=M;j+=2*i) s[j>>4]|=1<<((j>>1)&7);
  P1=malloc(4*12000000L); P3=malloc(4*12000000L); n1=n3=0;
  double B=0,B1=0,B2=0, chk[]={1e4,1e5,1e6,1e7,1e8,3.3e8}; int ci=0;
  for(uint64_t i=3;i<=M;i+=2) if(!(s[i>>4]&(1<<((i>>1)&7)))){ int c=(i%4==1)?1:-1; if(c==1)P1[n1++]=i; else P3[n3++]=i;
      double l=log((double)i); B+=c/(double)i; B1+=c*l/i; B2+=c*l*l/i;
      if(ci<6 && i>chk[ci]){ fprintf(stderr,"partial y=%.0e B=%.6f B'=%.5f B''=%.4f\n",chk[ci],B,B1,B2); ci++; } }
  printf("B %.8f %.6f %.5f\n",B,B1,B2);
  for(int e=4;e<=9;e++){ uint64_t x=1; for(int k=0;k<e;k++) x*=10;
    long c11=0,c33=0,c13=0;
    for(int cls=1;cls<=3;cls+=2){ uint32_t*Pp=cls==1?P1:P3; long np=cls==1?n1:n3;
      for(long a=0;a<np;a++){ uint64_t p=Pp[a]; if(p*p>x) break; uint64_t lim=x/p;
        // q in [p, lim]
        long q1=ub(P1,n1,lim)-ub(P1,n1,p-1), q3=ub(P3,n3,lim)-ub(P3,n3,p-1);
        if(cls==1){ c11+=q1; c13+=q3; } else { c33+=q3; c13+=q1; } } }
    printf("x %lu N %ld c11 %ld c33 %ld c13 %ld\n",x,c11+c33+c13,c11,c33,c13); fflush(stdout); }
}
