// Random search for a counterexample to (O): some minimum value of F_x on O above some maximum value, x in the gas region.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#define N 720
double P[3][2*N],L[3][2*N];
double lt(double q,double u,double y){complex double s=0;for(int k=0;k<12;k++)s+=(k%2?-2:2)*exp(-M_PI*q*(k+.5)*(k+.5)+0)*csin((2*k+1)*M_PI*(u+I*y));return log(cabs(s));}
double U(){return rand()/(RAND_MAX+1.);}
int main(int c,char**v){srand(atoi(v[1]));int T=atoi(v[2]);double ang[3]={1/6.,.5,5/6.};int used=0;long pts=0,bad=0;double worst=9,wr[6]={0};
 for(int r=0;r<T;r++){double tau=.12+.8*U(),a[3]={1,.4+.6*U(),.4+.6*U()};if(r%2){a[1]=1-.25*U()*tau;a[2]=1-.25*U()*tau;}
  static double F[2*N],l1[2*N],l2[2*N];int sc=0;
  for(int i=0;i<2*N;i++){double u=(i+.37)/N;F[i]=0;for(int k=0;k<3;k++){double p=lt(tau/2,(u-ang[k])/2,tau/4)-lt(tau/2,(u-ang[k]-1)/2,tau/4);F[i]+=(k==1?-1:1)*a[k]*p;L[k][i]=lt(tau,u-ang[k],tau/2);}l1[i]=L[0][i]-L[2][i];l2[i]=L[1][i]-L[2][i];}
  for(int i=0;i<2*N;i++)sc+=(F[i]>0)!=(F[(i+1)%(2*N)]>0);if(sc!=6)continue;used++;
  double sF=0,s1=0,s2=0;for(int i=0;i<2*N;i++){if(fabs(F[i])>sF)sF=fabs(F[i]);}
  // points of G: solve F'+x l1'+y l2'=0 at two random places, or random rays from 0
  for(int s=0;s<4000;s++){double x,y;int i=rand()%(2*N),j=rand()%(2*N);int ip=(i+1)%(2*N),jp=(j+1)%(2*N);double A=l1[ip]-l1[i],B=l2[ip]-l2[i],C=l1[jp]-l1[j],D=l2[jp]-l2[j],e=F[i]-F[ip],f=F[j]-F[jp],d=A*D-B*C;if(fabs(d)<1e-14)continue;x=(e*D-B*f)/d;y=(A*f-C*e)/d;if(fabs(x)>4||fabs(y)>4)continue;
   double mx[8],mn[8];int nx=0,nn=0;static double G[2*N];for(int k=0;k<2*N;k++)G[k]=F[k]+x*l1[k]+y*l2[k];
   for(int k=0;k<2*N;k++){double p=G[(k+2*N-1)%(2*N)],q=G[(k+1)%(2*N)];if(G[k]>=p&&G[k]>q&&nx<8)mx[nx++]=G[k];if(G[k]<=p&&G[k]<q&&nn<8)mn[nn++]=G[k];}
   if(nx!=3||nn!=3)continue;pts++;double m=9,M=-9;for(int k=0;k<3;k++){if(mx[k]<m)m=mx[k];if(mn[k]>M)M=mn[k];}
   double w=(m-M)/sF;if(w<0)bad++;if(w<worst){worst=w;wr[0]=tau;wr[1]=a[1];wr[2]=a[2];wr[3]=x;wr[4]=y;wr[5]=sF;}}}
 printf("seed %s hexagons with (S): %d of %d, gas points %ld, order fails at %ld, smallest (min max - max min)/max|F| %.3e at tau %.3f a (1,%.3f,%.3f) x (%.3f,%.3f)\n",v[1],used,T,pts,bad,worst,wr[0],wr[1],wr[2],wr[3],wr[4]);}
