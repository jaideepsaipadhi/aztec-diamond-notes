import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sys
def build(n,a,align):
    cells=[(x,y) for x in range(-n,n) for y in range(-n,n) if abs(x+.5)+abs(y+.5)<=n]
    B=[c for c in cells if (c[0]+c[1])%2==0]; W=[c for c in cells if (c[0]+c[1])%2]
    bi={c:i for i,c in enumerate(B)}; wi={c:i for i,c in enumerate(W)}
    S=set(cells); r,cc,v=[],[],[]; E={}
    def wt(c1,c2):
        if c2[0]==c1[0]+1: pts=[(c2[0],c1[1]),(c2[0],c1[1]+1)]   # vertical segment
        else: pts=[(c1[0],c2[1]),(c1[0]+1,c2[1])]
        p,q=[t for t in pts if (t[0]+t[1])%2==0][0]
        isa=(p%2==0)^(align==2)
        return a if isa else 1.0
    for c in cells:
        for d,ph in (((1,0),1.0),((0,1),1j)):
            c2=(c[0]+d[0],c[1]+d[1])
            if c2 in S:
                b,w=(c,c2) if c in bi else (c2,c)
                val=wt(c,c2)*ph; r.append(bi[b]); cc.append(wi[w]); v.append(val); E[(c,c2)]=(bi[b],wi[w],val)
    K=sp.csc_matrix((v,(r,cc)),shape=(len(B),len(W)))
    return K,E,bi
def prob(K,lu,E,c1,c2):
    b,w,val=E[(c1,c2)]
    e=np.zeros(K.shape[0],complex); e[b]=1
    x=lu.solve(e)   # x = K^{-T} e_b -> x[w]=Kinv[w,b]
    return (val*x[w]).real
def H(n,a,align):
    K,E,bi=build(n,a,align); lu=sla.splu(K)
    # path along q=0 from p=-n to 0, then corners (1,0),(0,1),(1,1)
    def seg_h(p,q,dirn):  # height increment moving from corner (p,q) +1 in dirn
        if dirn=='x': up,dn=(p,q),(p,q-1); left=up
        else: left,right=(p-1,q),(p,q); up,dn=right,left  # moving north: left cell is (p-1,q)
        c1,c2=(dn,up) if dirn=='x' else (left,right)
        key=(c1,c2) if (c1,c2) in E else (c2,c1)
        X=prob(K,lu,E,*key)
        s=1 if (left[0]+left[1])%2==0 else -1
        return s*(4*X-1)
    h=0.0
    for p in range(-n,0): h+=seg_h(p,0,'x')
    h00=h; h10=h+seg_h(0,0,'x'); h01=h+seg_h(0,0,'y'); h11=h10+seg_h(1,0,'y')
    return np.array([h00,h10,h01,h11])
if __name__=="__main__":
  a=float(sys.argv[1])
  for n in map(int,sys.argv[2:]):
      h1=H(n,a,1); h2=H(n,a,2)
      print(n, h1.mean(), h2.mean(), (h1.mean()-h2.mean())/4, flush=True)
