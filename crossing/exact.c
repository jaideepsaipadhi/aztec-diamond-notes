/* exact sequential sampling: choose partner of each white vertex from the conditional law, rank-one update of the inverse. */
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[2]; static inline double U(){uint64_t a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return ((s[1]+b)>>11)*0x1.0p-53;}
void seed(long k){s[0]=88172645463325252ULL^(k*7919ULL);s[1]=1181783497276652981ULL+k;for(int i=0;i<50;i++)U();}
/* G[x*N+y]=K^-1(x,y); nb[4*y+k], kv[4*y+k]; order[]; out[y]=x. returns max |sum p -1| */
double sample(int N,const double*G0,double*G,const int*nb,const double*kv,const int*ord,int*out){
 memcpy(G,G0,sizeof(double)*N*N); double err=0; char*du=calloc(N,1),*dx=calloc(N,1); double*r=malloc(sizeof(double)*N); int*ix=malloc(sizeof(int)*N);
 for(int t=0;t<N;t++){int y=ord[t]; double p[4],S=0; for(int k=0;k<4;k++){int x=nb[4*y+k]; p[k]=(x>=0&&!dx[x])?kv[4*y+k]*G[(long)x*N+y]:0; S+=p[k]; if(p[k]<0)p[k]=0;}
  if(fabs(S-1)>err)err=fabs(S-1); double u=U()*(p[0]+p[1]+p[2]+p[3]); int k=0; while(k<3&&u>=p[k]){u-=p[k];k++;} int x0=nb[4*y+k]; out[y]=x0; dx[x0]=1; du[y]=1;
  double*g=G+(long)x0*N,piv=g[y]; int m=0; for(int j=0;j<N;j++)if(!du[j]){ix[m]=j;r[m++]=g[j]/piv;}
  for(int x=0;x<N;x++)if(!dx[x]){double*h=G+(long)x*N,c=h[y]; if(c!=0)for(int j=0;j<m;j++)h[ix[j]]-=c*r[j];} }
 free(du);free(dx);free(r);free(ix);return err;}
