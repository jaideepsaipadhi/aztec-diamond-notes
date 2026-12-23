import sys,math,itertools,subprocess,numpy as np
sys.path.insert(0,'../code'); from bn_frame import sampler_weights
from scipy.optimize import least_squares
al,be,ga=np.load('../code/bn23_t20_weights.npy'); WU,WV=sampler_weights(al,be,ga,2,3); B=np.load('../code/bn23_theory.npy')[0]; Mx,My=WU.shape
def data(n,Ls):
    V=[(x,y) for x in range(-n,n+2) for y in range(-n,n+2) if abs(x-.5)+abs(y-.5)<=n]; V.sort(); Bk={v:i for i,v in enumerate([v for v in V if (v[0]+v[1])%2==0])}; W={v:i for i,v in enumerate([v for v in V if (v[0]+v[1])%2])}; CC=((round(.24*n),round(.24*n)),(-round(.23*n),-round(.21*n))); co=[{},{}]
    for s,(cx,cy) in enumerate(CC):
        for y in range(cy-6,cy+6):
            for x in range(-n-1,cx+5): co[s][((x+1,y),(x+1,y+1))]=-(1 if (x+1+y)%2==0 else -1)*(cx+5-max(x+1,cx-6)+1)/144
    r,c,v,C=[],[],[],[[],[]]
    for p in V:
        for o,w,sg in (((p[0]+1,p[1]),WU[p[0]%Mx][p[1]%My],1),((p[0],p[1]+1),WV[p[0]%Mx][p[1]%My],(-1)**(p[0]%2))):
            if o in Bk or o in W:
                b_,w_=(p,o) if p in Bk else (o,p); r.append(W[w_]); c.append(Bk[b_]); v.append(sg*w)
                for s in (0,1): C[s].append(co[s].get((p,o),0.))
    r,c,v,C=np.array(r,np.int32),np.array(c,np.int32),np.array(v,float),np.array(C); G=[]
    def one(l): return subprocess.Popen(['/tmp/mdet','200'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,env={'OMP_NUM_THREADS':'1'}),np.array([len(W),len(r),1],np.int32).tobytes()+r.tobytes()+c.tobytes()+v.tobytes()+(l@C).tobytes()+np.array([1.]).tobytes()
    from concurrent.futures import ThreadPoolExecutor
    def go(l): p,b=one(l); return np.frombuffer(p.communicate(b)[0])
    with ThreadPoolExecutor(2) as ex: o=np.array(list(ex.map(go,[np.zeros(2)]+list(Ls))))
    return o[1:,0]-o[0,0],(o[:,1]==o[0,1]).all()
K=np.array(list(itertools.product(range(-12,13),repeat=2)))
def model(p,Ls,Bm):
    c,v,e=p[:2],p[2:4],p[4:6]; Q=np.linalg.inv(Bm); d=K-e; w=-math.pi*np.einsum('ij,jk,ik->i',d,Q,d); f=lambda a:a.max()+np.log(np.exp(a-a.max()).sum()); return np.array([l@c+(l*l)@v/2+f(w+K@l)-f(w) for l in Ls])
def fit(G,Ls,free=False,Bm=B):
    best=None
    for e in itertools.product((.1,.35,.6,.85),repeat=2):
        g=lambda p:model(p[:6],Ls,Bm if not free else np.array([[Bm[0,0],p[6]],[p[6],Bm[1,1]]]))-G
        A=np.array(Ls); c0=np.linalg.lstsq(np.c_[A,A[:,0]**2,A[:,1]**2,A[:,0]*A[:,1]],G,rcond=None)[0][:2]
        s=least_squares(g,[*(c0-np.array(e)),.002,.002,*e]+([.15] if free else []),x_scale='jac')
        if best is None or s.cost<best.cost: best=s
    return best,math.sqrt(2*best.cost/len(G))
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):
        Ls=[np.array(v,float) for v in [(4,0),(-4,0),(0,4),(0,-4),(8,0),(-8,0),(0,8),(0,-8)]+[(a*x,a*y) for a in (4,8) for x in (1,-1) for y in (1,-1)]]; G,s=data(n,Ls); np.save('genus2b_%d.npy'%n,np.c_[np.array(Ls),G]); a,ra=fit(G,Ls); f,rf=fit(G,Ls,True); z,rz=fit(G,Ls,False,np.diag(np.diag(B)))
        print("RES n",n,"positive",s,"max |G| %.1f"%abs(G).max(),"| rms %.2e"%ra,"v %.5f %.5f"%tuple(a.x[2:4]),"e",(a.x[4:6]%1).round(4),"| free off-diagonal entry: %.5f (theory %.5f), rms %.2e"%(f.x[6],B[0,1],rf),"| off-diagonal 0: rms %.2e"%rz,flush=True)
