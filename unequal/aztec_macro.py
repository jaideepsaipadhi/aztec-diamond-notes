"""Equation (100) for the Aztec diamond, d proportional to n. Genus 1 Fock weights with angles 0,1/4,1/2,3/4 on the torus C/(Z+i b Z) and free parameter t (t=0, 1/4, 1/2, 3/4: the four alignments of the two-periodic
 weights of Berggren-Nicoletti 4.6). Edge weight = 1/(theta4(t_f) theta4(t_f')), f, f' the faces of the edge. Height d = (Thurston height)/4 averaged over a box, minus the value for uniform weights."""
import sys,math,numpy as np,subprocess
def th4(v,b): return 1+2*sum((-1)**m*math.exp(-math.pi*b*m*m)*math.cos(2*math.pi*m*v) for m in range(1,14))
def tf(x,y,t):  # face with lower left corner (x,y); t at (0,0). steps: right +-1/4, up +-1/4
    A=lambda X,Y: ((X+Y)%2==0)
    s=t
    for X in range(1,abs(x)+1):
        if x>0: s+=(-.25 if A(X,0) else -.75)
        else: s-=(-.25 if A(-X+1,0) else -.75)
    for Y in range(1,abs(y)+1):
        if y>0: s+=(.25 if A(x,Y) else .75)
        else: s-=(.25 if A(x,-Y+1) else .75)
    return s
_c={}
def T4(x,y,t,b):   # period 2 in each direction together with shifts by integers
    k=(x%4,y%4,t,b)
    if k not in _c: _c[k]=th4(tf(x%4,y%4,t),b)
    return _c[k]
def run(n,t,b,R,Ls,bits=300,uniform=False):
    V=[(x,y) for x in range(-n,n+2) for y in range(-n,n+2) if abs(x-.5)+abs(y-.5)<=n]; V.sort(); B={v:i for i,v in enumerate([v for v in V if (v[0]+v[1])%2==0])}; W={v:i for i,v in enumerate([v for v in V if (v[0]+v[1])%2])}
    box=[(x,y) for x in range(-R,R+1) for y in range(-R,R+1)]; cl=lambda f:(f[0]%2,f[1]%2); nc={}
    for f in box: nc[cl(f)]=nc.get(cl(f),0)+1
    co={}
    for y in range(-R,R+1):
        for x in range(-n-1,R):     # crossing the edge (x+1,y)-(x+1,y+1)
            w=sum(1/(4*nc[cl((X,y))]) for X in range(max(x+1,-R),R+1)); co[((x+1,y),(x+1,y+1))]=-(1 if (x+1+y)%2==0 else -1)*w
    r,c,v,C=[],[],[],[]
    for p in V:
        for q,f,g,sg in (((p[0]+1,p[1]),(p[0],p[1]),(p[0],p[1]-1),1),((p[0],p[1]+1),(p[0],p[1]),(p[0]-1,p[1]),(-1)**(p[0]%2))):
            if q in B or q in W:
                bl,wh=(p,q) if p in B else (q,p); r.append(W[wh]); c.append(B[bl]); v.append(sg*(1. if uniform else 1/(T4(*f,t,b)*T4(*g,t,b)))); C.append(co.get((p,q),0.))
    h=1e-3; L=np.array([0.,h,-h]+list(Ls)); buf=np.array([len(W),len(r),len(L)],np.int32).tobytes()+np.array(r,np.int32).tobytes()+np.array(c,np.int32).tobytes()+np.array(v,float).tobytes()+np.array(C,float).tobytes()+L.tobytes()
    o=np.frombuffer(subprocess.run(['/tmp/mdet',str(bits)],input=buf,capture_output=True).stdout).reshape(-1,2); G=o[:,0]-o[0,0]; return (G[1]-G[2])/(2*h),G[3:],(o[:,1]==o[0,1]).all()
def sfun(t,b): return -b*sum(math.sin(8*math.pi*m*t)/math.sinh(4*math.pi*m*b) for m in range(1,12))
if __name__=='__main__':
    for b in (.5,.7):
        for n in (12,13,14,15,16,24):
            u=run(n,0,b,4,[],uniform=True)[0]; print("b",b,"n",n," E d at t=0,.05,.1,.2,.3,.45:"," ".join("%.6f"%(run(n,t,b,4,[])[0]-u) for t in (0,.05,.1,.2,.3,.45)),flush=True)
        print("   t-s(t):"," ".join("%.6f"%(t-sfun(t,b)) for t in (0,.05,.1,.2,.3,.45)))
