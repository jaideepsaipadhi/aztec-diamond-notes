"""Exploratory. Decay of K_l^{-1} inside the window |x|,|y|<=R under the tilt e^{l S}, l=(2 pi/b) delta n. Gauge invariant quantity: |K_l^{-1}(b,w) K_l(w',b)... | replaced by
 C(d)=|K_l^{-1}(b_d,w_0) K_l^{-1}(b_0,w_d)|, b_d ~ w_d neighbours at distance d from b_0 ~ w_0 (gauge factors of neighbours differ by a bounded amount). Exact arithmetic (flint)."""
import sys,math
from flint import arb,arb_mat,ctx
ctx.prec=300
from shuffle_law import th4,tf
def run(n,t,b,R,deltas):
    B_,T=arb(b[0])/b[1],arb(t[0])/t[1]; c={}
    def w(x,y):
        k=(x%4,y%4)
        if k not in c: c[k]=1/th4(T+arb(round(tf(x%4,y%4,0.)*4))/4,B_)
        return c[k]
    V=[(x,y) for x in range(-n,n+2) for y in range(-n,n+2) if abs(x-.5)+abs(y-.5)<=n]; V.sort(); Bk={v:i for i,v in enumerate([v for v in V if (v[0]+v[1])%2==0])}; W={v:i for i,v in enumerate([v for v in V if (v[0]+v[1])%2])}; N=len(W); out=[]
    ds=[d for d in range(2,R+1,2)]; pb=[(d,0) for d in [0]+ds]; pw=[(d+1,0) for d in [0]+ds]
    for de in deltas:
        l=2*math.pi/(b[0]/b[1])*de*n; K=arb_mat(N,N); nf=(2*R+1)**2
        for p in V:
            for q,f,g,sg in (((p[0]+1,p[1]),(p[0],p[1]),(p[0],p[1]-1),1),((p[0],p[1]+1),(p[0],p[1]),(p[0]-1,p[1]),(-1)**(p[0]%2))):
                if q in Bk or q in W:
                    bl,wh=(p,q) if p in Bk else (q,p); v=sg*w(*f)*w(*g)
                    if q[0]==p[0] and abs(p[1])<=R and p[0]<=R: v*=arb(-l*(1 if (p[0]+p[1])%2==0 else -1)*(R-max(p[0],-R)+1)/nf).exp()
                    K[W[wh],Bk[bl]]=v
        Rh=arb_mat(N,len(pw))
        for j,x in enumerate(pw): Rh[W[x],j]=1
        X=K.solve(Rh); C=[float(abs(X[Bk[pb[i]],0]*X[Bk[pb[0]],i]).log())/2 for i in range(len(pw))]; out.append((de,C))
    return [0]+ds,out
if __name__=='__main__':
    for b,n in (((3,10),32),((2,5),32),((2,5),40)):
        R=n//4; d,o=run(n,(1,10),b,R,(0,.02,.04,.07)); print("b",b[0]/b[1],"n",n,"R",R,"distances",d)
        for de,C in o: print("   delta %.2f: half log C(d):"%de," ".join("%.2f"%v for v in C),"| mean slope per unit %.3f"%((C[-1]-C[1])/(d[-1]-d[1])),flush=True)
