#include <stdio.h>
#include "q4dpoly.h"
int main(void){
  for(int d=1; d<=12; d++){
    long long c=0;
    for(uint64_t f=(1ULL<<d); f<(1ULL<<(d+1)); f++) if(pirred(f)) c++;
    printf("d=%2d enum=%8lld formula=%8lld\n", d, c, irrcount(d));
  }
  return 0;
}
