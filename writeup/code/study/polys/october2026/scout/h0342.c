#include <stdio.h>
#include <string.h>
#define MAXS 4000
char isp[MAXS*3];
int main(int argc,char**argv){
  int lo=atoi(argv[1]); /* smallest base allowed: 0 or 1 */
  int N=3*MAXS; memset(isp,1,N); isp[0]=isp[1]=0;
  for(int i=2;i*i<N;i++) if(isp[i]) for(int j=i*i;j<N;j+=i) isp[j]=0;
  int best=1331; int bs[6];
  int sq[64]; for(int i=0;i<64;i++) sq[i]=i*i;
  /* choose a<b<c<d<e<f bases, then 15 pairings */
  for(int a=lo;a<37;a++) for(int b=a+1;b<37;b++) for(int c=b+1;c<37;c++)
  for(int d=c+1;d<37;d++) for(int e=d+1;e<37;e++) for(int f=e+1;f<37;f++){
    int v[6]={sq[a],sq[b],sq[c],sq[d],sq[e],sq[f]};
    int tot=v[0]+v[1]+v[2]+v[3]+v[4]+v[5]; if(tot>best) continue;
    /* pairings: v0 with v_i, remaining 4 into 2 pairs */
    for(int i=1;i<6;i++){
      int r[4],k=0; for(int j=1;j<6;j++) if(j!=i) r[k++]=j;
      int pp[3][4]={{r[0],r[1],r[2],r[3]},{r[0],r[2],r[1],r[3]},{r[0],r[3],r[1],r[2]}};
      for(int q=0;q<3;q++){
        int A[2]={v[0],v[i]},B[2]={v[pp[q][0]],v[pp[q][1]]},C[2]={v[pp[q][2]],v[pp[q][3]]};
        int s[8],ok=1,n=0;
        for(int x=0;x<2&&ok;x++)for(int y=0;y<2&&ok;y++)for(int z=0;z<2&&ok;z++){
          int t=A[x]+B[y]+C[z]; if(!isp[t]){ok=0;break;}
          for(int m=0;m<n;m++) if(s[m]==t){ok=0;break;} s[n++]=t; }
        if(ok && tot<=best){ if(tot<best) printf("new best %d\n",tot); best=tot;
          printf("%d: pairs (%d,%d) (%d,%d) (%d,%d)\n",tot,A[0],A[1],B[0],B[1],C[0],C[1]); }
      }
    }
  }
  printf("final best %d\n",best);
}
