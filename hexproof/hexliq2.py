"""Stated before the run: (a) tau=1.8: centre error does not fall noticeably for N<=30 (gap .0017); (b) tau=.8, .9 (gap .2, .12): centre error and liquid block means both fall, block means at N=36 below 1/3 of N=12."""
from hexliq import *
def job3(a):
    _,n,r,b=job2(a); tau,t,N=a; h,D,_=build(tau,t,N); c=max(abs(md(delta(D,N,(0,0,0),i,j)-pred(h,N,.1+1j*tau/2,i,j))) for i in range(3) for j in range(3)); return a,n,r,b,c
if __name__=='__main__':
    with ProcessPoolExecutor(2) as ex:
        for a,n,r,b,c in ex.map(job3,[(1.8,.2,10),(1.8,.2,22)]+[(tau,.2,N) for N in (12,18,24,30,36) for tau in (.8,.9)]): print("tau,t,N",a,"centre error %.1e"%c,"| liquid faces",n,"rms %.4f rms*sqrt N %.3f block means %.4f"%(r,r*a[2]**.5,b),flush=True)
