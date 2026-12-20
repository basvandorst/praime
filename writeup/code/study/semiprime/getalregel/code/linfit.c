// y = a*g1 + b*g2 + c exactly (rational) on 5 data points; report hold-out score. Cramer with __int128.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define NP 15
static const __int128 Y[NP]={4,5,8,8,11,7,6,10,9,9,11,10,12,14,12};
typedef struct{int64_t v[NP];char*e;}Feat;
static Feat*F;static int nf=0,cap=0;
static __int128 det3(__int128 m[3][3]){return m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]);}
int main(int argc,char**argv){FILE*fp=fopen(argv[1],"r");char line[4096];
 while(fgets(line,sizeof line,fp)){if(nf>=cap){cap=cap?cap*2:1024;F=realloc(F,cap*sizeof(Feat));}
  char*tab=strchr(line,'\t');*tab=0;char*p=line;for(int i=0;i<NP;i++)F[nf].v[i]=strtoll(p,&p,10);
  char*e=tab+1;e[strcspn(e,"\n")]=0;F[nf].e=strdup(e);nf++;}
 fprintf(stderr,"%d features\n",nf);long ns=0;
 // single feature: y = a g + c
 for(int i=0;i<nf;i++){__int128 g0=F[i].v[0],g1=F[i].v[1];if(g0==g1)continue;
  // a = (Y1-Y0)/(g1-g0); c = Y0 - a g0 ; check: (Yk-Y0)*(g1-g0) == (Y1-Y0)*(gk-g0)
  int ok=1;for(int k=2;k<5;k++)if((Y[k]-Y[0])*(g1-g0)!=(Y[1]-Y[0])*((__int128)F[i].v[k]-g0)){ok=0;break;}
  if(!ok)continue;int h=0;for(int k=5;k<NP;k++)if((Y[k]-Y[0])*(g1-g0)==(Y[1]-Y[0])*((__int128)F[i].v[k]-g0))h++;
  ns++;printf("LIN1 hold %d/10 : y = a*%s + c  with a=%lld/%lld\n",h,F[i].e,(long long)(Y[1]-Y[0]),(long long)(g1-g0));}
 for(int i=0;i<nf;i++)for(int j=i+1;j<nf;j++){
  // unknowns a,b,c: rows k=0,1,2 solve; verify k=3,4
  __int128 M[3][3],D;for(int r=0;r<3;r++){M[r][0]=F[i].v[r];M[r][1]=F[j].v[r];M[r][2]=1;}
  D=det3(M);if(D==0)continue;
  __int128 Ma[3][3],Mb[3][3],Mc[3][3];memcpy(Ma,M,sizeof M);memcpy(Mb,M,sizeof M);memcpy(Mc,M,sizeof M);
  for(int r=0;r<3;r++){Ma[r][0]=Y[r];Mb[r][1]=Y[r];Mc[r][2]=Y[r];}
  __int128 A=det3(Ma),B=det3(Mb),C=det3(Mc); // a=A/D etc. check D*Y[k] == A*g1k + B*g2k + C
  int ok=1;for(int k=3;k<5;k++)if(D*Y[k]!=A*F[i].v[k]+B*F[j].v[k]+C){ok=0;break;}
  if(!ok)continue;int h=0;for(int k=5;k<NP;k++)if(D*Y[k]==A*F[i].v[k]+B*F[j].v[k]+C)h++;
  ns++;if(h>=3||ns<=400000)printf("LIN2 hold %d/10 : y = (%lld*%s + %lld*%s + %lld)/%lld\n",h,(long long)A,F[i].e,(long long)B,F[j].e,(long long)C,(long long)D);}
 fprintf(stderr,"%ld solutions\n",ns);return 0;}
