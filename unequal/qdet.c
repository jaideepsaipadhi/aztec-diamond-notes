// log|det| and sign of a banded matrix in quadruple precision, partial pivoting. stdin: int n,nnz,nl; int r[],c[]; double v[]; double co[nnz]; double l[nl]. entries v*exp(l*co)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <quadmath.h>
typedef __float128 Q;
int main(){ int h[3]; if(fread(h,4,3,stdin)!=3) return 1; int n=h[0],z=h[1],nl=h[2]; int*r=malloc(4*z),*c=malloc(4*z); double*v=malloc(8*z),*co=malloc(8*z),*l=malloc(8*nl);
 size_t k=fread(r,4,z,stdin)+fread(c,4,z,stdin)+fread(v,8,z,stdin)+fread(co,8,z,stdin)+fread(l,8,nl,stdin); (void)k; int lo=0,up=0; for(int i=0;i<z;i++){ int d=c[i]-r[i]; if(d>up)up=d; if(-d>lo)lo=-d; } int W=2*lo+up+1; fprintf(stderr,"n %d band %d %d\n",n,lo,up);
 double out[2*64];
 #pragma omp parallel for schedule(dynamic)
 for(int q=0;q<nl;q++){ Q*A=calloc((size_t)n*W,sizeof(Q)); // row i: column j at j-i+lo ; up to lo+up right of diagonal after pivoting
  for(int i=0;i<z;i++) A[(size_t)r[i]*W+c[i]-r[i]+lo]+=(Q)v[i]*expq((Q)l[q]*co[i]);
  Q ld=0; int s=1;
  for(int j=0;j<n;j++){ int e=j+lo<n-1?j+lo:n-1,p=j; Q m=0; for(int i=j;i<=e;i++){ Q a=fabsq(A[(size_t)i*W+j-i+lo]); if(a>m){m=a;p=i;} } int R=j+lo+up<n-1?j+lo+up:n-1;
   if(p!=j){ s=-s; for(int t=j;t<=R;t++){ Q*a=&A[(size_t)j*W+t-j+lo]; int o=t-p+lo; Q b=o<W?A[(size_t)p*W+o]:0; Q w=*a; *a=b; if(o<W) A[(size_t)p*W+o]=w; } }
   Q d=A[(size_t)j*W+lo]; ld+=logq(fabsq(d)); if(d<0) s=-s;
   for(int i=j+1;i<=e;i++){ Q f=A[(size_t)i*W+j-i+lo]; if(f==0) continue; f/=d; A[(size_t)i*W+j-i+lo]=0; for(int t=j+1;t<=R;t++){ Q u=A[(size_t)j*W+t-j+lo]; if(u!=0) A[(size_t)i*W+t-i+lo]-=f*u; } } }
  out[2*q]=(double)(ld); out[2*q+1]=s; free(A); }
 // print with 30 digits is unnecessary: differences of order >= 1e-10
 fwrite(out,8,2*nl,stdout); return 0; }
