// complex-twist banded log-det in quad precision: entries v*exp(z*co), z = l_re + i l_im. Output per twist: log|det|, arg(det) (unwrapped sum).
#include <stdio.h>
#include <stdlib.h>
#include <quadmath.h>
typedef __complex128 C;
int main(){ int h[3]; if(fread(h,4,3,stdin)!=3) return 1; int n=h[0],z=h[1],nl=h[2];
 int*r=malloc(4*z),*c=malloc(4*z); double*v=malloc(8*z),*co=malloc(8*z),*l=malloc(16*nl);
 size_t k=fread(r,4,z,stdin)+fread(c,4,z,stdin)+fread(v,8,z,stdin)+fread(co,8,z,stdin)+fread(l,8,2*nl,stdin);(void)k;
 int lo=0,up=0; for(int i=0;i<z;i++){int d=c[i]-r[i]; if(d>up)up=d; if(-d>lo)lo=-d;} int W=2*lo+up+1, H=lo+1; double*out=calloc(2*nl,8);
 int*st=calloc(n+1,4),*ix=malloc(4*z),*f=malloc(4*n); for(int i=0;i<z;i++)st[r[i]+1]++; for(int i=0;i<n;i++)st[i+1]+=st[i]; for(int i=0;i<n;i++)f[i]=st[i]; for(int i=0;i<z;i++)ix[f[r[i]]++]=i;
 #pragma omp parallel for schedule(dynamic)
 for(int q=0;q<nl;q++){ C zz=l[2*q]+l[2*q+1]*1.0Qi; C*A=calloc((size_t)H*W,sizeof(C)); C**R=malloc(H*sizeof(C*)); for(int i=0;i<H;i++)R[i]=A+(size_t)i*W;
  __float128 ld=0,ar=0;
  #define LOAD(slot,row,j) if((row)<n) for(int a=st[row];a<st[(row)+1];a++){int I_=ix[a]; R[slot][c[I_]-(j)]+=v[I_]*cexpq(zz*co[I_]);}
  for(int i=0;i<H;i++) LOAD(i,i,0)
  for(int j=0;j<n;j++){ int m=n-j<H?n-j:H,p=0; for(int i=1;i<m;i++) if(cabsq(R[i][0])>cabsq(R[p][0]))p=i; if(p){ar+=M_PIq; C*t=R[0];R[0]=R[p];R[p]=t;}
   ld+=logq(cabsq(R[0][0])); ar+=cargq(R[0][0]);
   for(int i=1;i<m;i++){ C x=R[i][0]/R[0][0]; for(int t=1;t<W;t++) R[i][t]-=x*R[0][t]; for(int t=1;t<W;t++)R[i][t-1]=R[i][t]; R[i][W-1]=0; }
   C*t0=R[0]; for(int i=1;i<H;i++)R[i-1]=R[i]; R[H-1]=t0; for(int t=0;t<W;t++)t0[t]=0; LOAD(H-1,j+H,j+1) }
  out[2*q]=(double)ld; out[2*q+1]=(double)fmodq(ar,2*M_PIq); free(A); free(R);}
 fwrite(out,8,2*nl,stdout); return 0;}
