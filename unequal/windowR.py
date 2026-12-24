"""Check of the inequalities in WINDOW.md for the genus 1 Aztec diamond (angles 0,1/4,1/2,3/4). V_z(u) = V0 - x Vx - y Vy + lam u on the inner oval, z=(x,y).
 Boundary of the gas region: double zeros of V'. g(z) = V at the double zero (lifted continuously). H(e) = max_u of -(e1 Vx+e2 Vy).
 For every pair of boundary points and the arc not enclosing the window W (box |x|,|y|<=rho): g(end)-g(start) <= H-length of the shortest path that leaves W on the right side."""
import sys,math,numpy as np
from aztec_range import ell,L,comb,S0,SX,SY,u
def setup(b):
    d=lambda s:comb(L,s,b); e=lambda s:comb(ell,s,b); D=lambda F:(np.roll(F,-1)-np.roll(F,1))/(2/len(u)); return e(S0),e(SX),e(SY),d(S0),d(SX),d(SY),D(d(S0)),D(d(SX)),D(d(SY))
def boundary(b,lam):   # f=f0+lam-x fx-y fy=0, f'=0
    V0,VX,VY,f0,fx,fy,g0,gx,gy=setup(b); det=fx*gy-fy*gx; x=((f0+lam)*gy-fy*g0)/det; y=(fx*g0-(f0+lam)*gx)/det; return x,y,V0-x*VX-y*VY+lam*u,VX,VY
def test(b,delta,rho,step=20):
    lam=2*math.pi*delta/b; x,y,g,VX,VY=boundary(b,lam); s=slice(None,None,step); X,Y,g=x[s],y[s],g[s]; n=len(X)
    H=lambda ex,ey:(-(ex[...,None]*VX[::8]+ey[...,None]*VY[::8])).max(-1)
    outside=max(0,(np.maximum(abs(X),abs(Y))).min()); dx,dy=X[None]-X[:,None],Y[None]-Y[:,None]   # path from i to j
    direct=H(dx,dy); I,J=np.meshgrid(np.arange(n),np.arange(n),indexing='ij'); per=lam       # going from u_i forward to u_j
    dg=np.where(J>=I,g[None]-g[:,None],g[None]+per-g[:,None])       # arc i->j in the direction of increasing u
    # side of the window: sign of cross product of chord with (0-X_i); arc winding: orientation of the boundary curve
    area=.5*np.sum(X*np.roll(Y,-1)-Y*np.roll(X,-1)); cr=dx*(0-Y[:,None])-dy*(0-X[:,None])   # >0: centre left of the chord
    C=[(sx*rho,sy*rho) for sx in (1,-1) for sy in (1,-1)]
    # a chord i->j: the forward arc and the chord bound a region; it contains the centre iff centre lies on the arc side
    arcside=(cr>0) if area<0 else (cr<0)    # curve counterclockwise (area>0): region between arc i->j and chord lies right of the chord
    cs=[dx*(cy-Y[:,None])-dy*(cx-X[:,None]) for cx,cy in C]; mn,mx=np.minimum.reduce(cs),np.maximum.reduce(cs); wrong=(mx>0) if area<0 else (mn<0)
    # straight chord allowed if no corner of W on the arc side; otherwise ignore pairs that need a detour, but count them with the detour over one corner (lower bound of the length)
    V0,VX0,VY0,f0,fx,fy=setup(b)[:6]; ins=np.ones((n,n),bool)      # chord inside the gas region: four sign changes of V' at interior points
    for q in (.02,.1,.25,.5,.75,.9,.98):
        px,py=X[:,None]+q*dx,Y[:,None]+q*dy; f=(f0+lam)[None,None,::4]-px[...,None]*fx[::4]-py[...,None]*fy[::4]; ins&=(np.sum(np.sign(f)!=np.sign(np.roll(f,1,-1)),-1)>=4)
    res=[]
    for sg,dgg,rev in ((1,dg,False),(-1,dg,True)):
        ln=direct if not rev else H(-dx,-dy); ok=~wrong&ins; sl=ln-(dgg if not rev else -dgg); off=I!=J; res.append(sl[ok&off].min())
    return outside,res,direct.max()
if __name__=='__main__':
    for b in (.3,.5):
        V0,VX,VY=setup(b)[:3]; per=lambda r:2*r*(np.ptp(VX)+np.ptp(VY))*b/2/math.pi
        for rho in (.05,.1):
            print("b",b,"rho",rho,"perimeter bound for delta %.4f"%per(rho)," smallest slack (two orientations), delta=0,.005,.01,.02,.03,.04:"," ".join("%.1e/%.1e"%tuple(test(b,d,rho)[1]) for d in (0,.005,.01,.02,.03,.04)),"| nearest boundary point %.3f"%test(b,.02,rho)[0])
