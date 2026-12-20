#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef struct { int _mp_alloc; int _mp_size; void *_mp_d; } __mpz_struct; typedef __mpz_struct mpz_t[1];
void __gmpz_init(mpz_t); int __gmpz_set_str(mpz_t,const char*,int); int __gmpz_probab_prime_p(const mpz_t,int); void __gmpz_clear(mpz_t);
int K,E,EXTRA,LMIN; int S[10]; int pid[10][10]; int deg[10]; int path[64]; long nodes,cap; char found[64]; mpz_t z;
static int popc(long x){return __builtin_popcountl(x);}
int feasible(int c,int r,long cov){
  int o=0; for(int v=0;v<K;v++) o+=deg[v]&1;
  int need=(deg[c]&1)?(o-2)/2:o/2; if(need<0)need=0; if(need>r) return 0;
  int seen=0,comps=0;
  for(int v=0;v<K;v++){ if(deg[v]==0||(seen>>v&1)) continue; comps++; int st[10],sp=0; st[sp++]=v; seen|=1<<v;
    while(sp){int x=st[--sp]; for(int y=0;y<K;y++) if(y!=x&&!(seen>>y&1)&&!(cov>>pid[x][y]&1)){seen|=1<<y;st[sp++]=y;}}}
  if(deg[c]==0&&comps>0) comps++;
  int m=need>comps-1?need:comps-1; return m<=r;
}
void dfs(int c,int steps,long cov){
  if(found[0]||nodes>cap) return; nodes++;
  int R=LMIN-1-steps, U=E-popc(cov);
  if(R==0){ if(U==0){ char s[64]; for(int i=0;i<=steps;i++) s[i]='0'+S[path[i]]; s[steps+1]=0; char l=s[steps];
      if(l=='1'||l=='3'||l=='7'||l=='9'){ __gmpz_set_str(z,s,10); if(__gmpz_probab_prime_p(z,25)) strcpy(found,s);} } return; }
  if(U>R) return; if(!feasible(c,R-U,cov)) return;
  for(int v=0;v<K;v++){ if(v==c) continue; int e=pid[c][v]; int nw=!(cov>>e&1); if(!nw&&R-U==0) continue;
    if(nw){deg[c]--;deg[v]--;} path[steps+1]=v; dfs(v,steps+1,nw?cov|(1L<<e):cov); if(nw){deg[c]++;deg[v]++;} if(found[0]) return; }
}
int main(int argc,char**argv){ K=atoi(argv[1]); cap=argc>2?atol(argv[2]):2000000; E=K*(K-1)/2; EXTRA=(K%2)?0:(K-2)/2; LMIN=E+EXTRA+1; if(argc>3) LMIN=atoi(argv[3]); __gmpz_init(z);
  char best[64]=""; 
  for(int mask=0;mask<1024;mask++){ if(popc(mask)!=K) continue; int n=0; for(int d=0;d<10;d++) if(mask>>d&1) S[n++]=d;
    int id=0; for(int i=0;i<K;i++) for(int j=i+1;j<K;j++){pid[i][j]=pid[j][i]=id++;}
    nodes=0; found[0]=0; { int d1=-1,d2=-1; for(int i=0;i<K;i++) if(S[i]!=0){d1=S[i];break;} for(int i=0;i<K;i++) if(S[i]!=d1){d2=S[i];break;} char pf[3]={(char)(48+d1),(char)(48+d2),0}; if(best[0]&&strncmp(pf,best,2)>0) continue; }
    for(int s0=0;s0<K&&!found[0];s0++){ if(S[s0]==0) continue; if(K%2==1&&!(S[s0]==1||S[s0]==3||S[s0]==7||S[s0]==9)) continue;
      for(int v=0;v<K;v++) deg[v]=K-1; path[0]=s0; dfs(s0,0,0); }
    if(nodes>cap) fprintf(stderr,"cap hit set mask %d\n",mask);
    if(found[0]&&(!best[0]||strcmp(found,best)<0)){strcpy(best,found); fprintf(stderr,"K %d set %d -> %s nodes %ld\n",K,mask,found,nodes);} }
  printf("K %d Lmin %d best %s\n",K,LMIN,best); return 0; }
