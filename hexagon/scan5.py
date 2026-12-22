import numpy as np,sys,fastpmf
from concurrent.futures import ProcessPoolExecutor
fastpmf.robust_ks=[3]
def job(q):
    W,s=q; wh,wv=np.load(W+'.npy'); a,b,c=s; X=((b+c)//2-4+1)//3*3; Y=((a+c)//2-4+1)//3*3
    return -2*np.log(abs(fastpmf.pmf(wh,wv,a,b,c,X,Y,robust=600)[3]))*(81/2/np.pi)**2
G={'kc_4.0':(0,16,18,19,20,21,22,24,28,-30,-36,-38,-40,-42,-44),'kc_1.5':(0,4,6,7,8,9,10,12,-14,-17,-19,-20,-22,-26)}
if __name__=='__main__':
    for W in sys.argv[1:]:
        D=G[W]; V={}
        for n in (54,108):
            with ProcessPoolExecutor(2) as ex: V[n]=list(ex.map(job,[(W,(n,n,n+d*n//54)) for d in D]))
        for i,d in enumerate(D): print(W,"%+d excess variance  N=54 %.4f  N=108 %.4f"%(d,V[54][i]-V[108][0],V[108][i]-V[108][0]),flush=True)
