"""Range of heights for the Aztec diamond, genus 1, angles 0,1/4,1/2,3/4. f(u)=G(u)-x.a(u)+lam on the inner oval; lam=(2 pi/b) d/n.
 delta_c: every (x,y) keeps two zeros on the inner oval. delta_g(rho): the box |x|,|y|<=rho stays in the gas region (four zeros). delta_r(rho): line tension round the box."""
import math,numpy as np
u=np.arange(4000)/4000
def ell(v,b): return -sum(np.cos(2*math.pi*m*v)/(m*math.sinh(math.pi*m*b)) for m in range(1,40))
def L(v,b): return 2*math.pi*sum(np.sin(2*math.pi*m*v)/math.sinh(math.pi*m*b) for m in range(1,40))
S0,SX,SY=(-1,1,-1,1),(1,1,-1,-1),(-1,1,1,-1)
comb=lambda g,s,b:.5*sum(k*g(u-j/4,b) for j,k in enumerate(s))
def rng(b,rho):
    f0,fx,fy=(comb(L,s,b) for s in (S0,SX,SY)); dc=1e9
    for x in np.linspace(-1,1,41):
        for y in np.linspace(-1,1,41):
            if abs(x)+abs(y)<=1: f=f0-x*fx-y*fy; dc=min(dc,f.max(),-f.min())
    dg=1e9
    for x in np.linspace(-rho,rho,9):
        for y in np.linspace(-rho,rho,9):
            f=f0-x*fx-y*fy; up=np.sort(f[(f>=np.roll(f,1))&(f>np.roll(f,-1))]); lo=np.sort(f[(f<=np.roll(f,1))&(f<np.roll(f,-1))]); dg=min(dg,max(0,min(up[0],-lo[-1])) if len(up)>=2 else 0)
    ex,ey=comb(ell,SX,b),comb(ell,SY,b); lr=2*rho*(ex.max()-ex.min()+ey.max()-ey.min()); k=b/2/math.pi; return dc*k,dg*k,lr*k
if __name__=='__main__':
    for b in (.3,.4,.5):
        for rho in (.05,.1,.15,.2): print("b",b,"rho",rho,"delta_c %.4f (2b/sinh(2 pi b)=%.4f)  delta_g %.4f  delta_r %.4f"%(rng(b,rho)[0],2*b/math.sinh(2*math.pi*b),*rng(b,rho)[1:]))
