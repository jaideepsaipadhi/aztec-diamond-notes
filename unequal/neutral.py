"""Neutral pulls: Lambda(l;L) = log E exp(l (h(f)-h(f'))), f=(0,0), f'=(L,0) (even L=0 mod 4: same class). Prediction: Lambda(l;L) - Lambda(l;infinity) = O(e^{-cL}), and
 four charges (l,-l,l,-l) at distance L give twice the value, up to O(e^{-cL}). Also independence of n."""
import sys; sys.argv=['x']
import subprocess,math,numpy as np
from aztec_macro import T4
def E(n,t,b,ch,ls,bits=250):
    V=[(x,y) for x in range(-n,n+2) for y in range(-n,n+2) if abs(x-.5)+abs(y-.5)<=n]; V.sort(); B={v:i for i,v in enumerate([v for v in V if (v[0]+v[1])%2==0])}; W={v:i for i,v in enumerate([v for v in V if (v[0]+v[1])%2])}; r,c,v,C=[],[],[],[]
    for p in V:
        for q,f,g,sg in (((p[0]+1,p[1]),(p[0],p[1]),(p[0],p[1]-1),1),((p[0],p[1]+1),(p[0],p[1]),(p[0]-1,p[1]),(-1)**(p[0]%2))):
            if q in B or q in W:
                bl,wh=(p,q) if p in B else (q,p); r.append(W[wh]); c.append(B[bl]); v.append(sg/(T4(*f,t,b)*T4(*g,t,b))); a=0.
                if q[0]==p[0] and p[1]==0: a=-(1 if p[0]%2==0 else -1)*sum(z for x,z in ch if x>=p[0])
                C.append(a)
    L=np.array([0.]+list(ls)); buf=np.array([len(W),len(r),len(L)],np.int32).tobytes()+np.array(r,np.int32).tobytes()+np.array(c,np.int32).tobytes()+np.array(v,float).tobytes()+np.array(C,float).tobytes()+L.tobytes(); o=np.frombuffer(subprocess.run(['/tmp/mdet',str(bits)],input=buf,capture_output=True).stdout).reshape(-1,2); return o[1:,0]-o[0,0]
ls=(.5,1.5)
for b,n in ((.3,64),(.4,72),(.5,80)):
    x0=-8; D={L:E(n,.1,b,[(x0,1),(x0+L,-1)],ls) for L in (4,8,12,16)}; ref=D[16]
    F={L:E(n,.1,b,[(x0,1),(x0+L,-1),(x0+2*L,1),(x0+3*L,-1)],ls) for L in (4,)}; M=E(n-8,.1,b,[(x0,1),(x0+16,-1)],ls)
    print("RES b",b,"n",n,"l=.5,1.5 | value at L=16:",ref.round(6),"| difference to L=16: L=4 %.1e %.1e, 8 %.1e %.1e, 12 %.1e %.1e"%tuple(z for L in (4,8,12) for z in D[L]-ref),"| four charges, L=4, minus twice: %.1e %.1e"%tuple(F[4]-2*ref),"| n-8 minus n: %.1e %.1e"%tuple(M-ref),flush=True)
