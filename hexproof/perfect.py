"""Finite-N check that F(b)=sum_j w^j K^-1(b,w_j), F(w)=mu sum_i w^i K^-1(b_i,w) (w=e^{2 pi i/3}, corner matrix gauged to a circulant) give a perfect t-embedding of the REDUCED hexagon. Reduced graph: merge the N+1 blacks n_i=-N+1 (after gauge they share one row of K^-1) and drop the degree-2 whites n_i=-N; same for whites n_j=N-1 and blacks n_j=N.
Checks: (i) boundary polygon: equal sides, tangential; (ii) bisector condition; (iii) proper: every vertex polygon of the t-embedding simple with one orientation and total area = area of boundary polygon."""
import numpy as np
from hexinv import *
def poly_area(z): z=np.array(z); return .5*np.imag(np.sum(np.conj(z)*np.roll(z,-1)))
def run(tau,t,N):
    h=Hx(tau,t); B,W=region(N); K=Kmat(h,N,B,W)      # rows whites, cols blacks
    G=np.linalg.inv(K); ib={b:k for k,b in enumerate(B)}; iw={w:k for k,w in enumerate(W)}
    # merge: black class i: b with b_i=-N+1 (not also in another class?); representative gauge from K^-1 rows
    Bi=[[k for k,b in enumerate(B) if b[i]==-N+1] for i in range(3)]; Wj=[[k for k,w in enumerate(W) if w[j]==N-1] for j in range(3)]
    dropW={k for k,w in enumerate(W) if min(w)==-N}; dropB={k for k,b in enumerate(B) if max(b)==N}
    m=N//2; rot=lambda v,k:tuple(v[(i-k)%3] for i in range(3)); rb=[ib[rot((-N+1,m,N-m),k)] if N-m<N else None for k in range(3)] if False else [Bi[i][len(Bi[i])//2] for i in range(3)]; rw=[Wj[j][len(Wj[j])//2] for j in range(3)]
    bulkW=[k for k,w in enumerate(W) if k not in dropW and all(k not in Wj[j] for j in range(3))]; bulkB=[k for k,b in enumerate(B) if k not in dropB and all(k not in Bi[i] for i in range(3))]
    ref_w=bulkW[len(bulkW)//2]; ref_b=bulkB[len(bulkB)//2]
    P=np.zeros((3+len(bulkB),len(B))); Q=np.zeros((len(W),3+len(bulkW)))
    for i in range(3):
        for k in Bi[i]: P[i,k]=G[k,ref_w]/G[rb[i],ref_w]
    for r,k in enumerate(bulkB): P[3+r,k]=1
    for j in range(3):
        for k in Wj[j]: Q[k,j]=G[ref_b,k]/G[ref_b,rw[j]]
    for r,k in enumerate(bulkW): Q[k,3+r]=1
    keepW=[k for k in range(len(W)) if k not in dropW]; keepB=[k for k in range(len(B)) if k not in dropB]
    Kr=Q[keepW].T@K[np.ix_(keepW,keepB)]@P[:,keepB].T; Kr[abs(Kr)<1e-9*abs(Kr).max()]=0; R=np.linalg.inv(Kr)      # rows blacks, cols whites
    M=R[:3,:3].copy(); lr=np.ones(3); lc=np.ones(3)
    # gauge to circulant: M_ij -> lr_i M_ij lc_j; b=diag, c=M_{i,i+1}, a=M_{i,i-1}
    s=np.log(abs(M)); A=[];y=[]
    for o in range(3):
        for i in range(2): r=np.zeros(6); r[i]+=1; r[3+(i+o)%3]+=1; r[i+1]-=1; r[3+(i+1+o)%3]-=1; A.append(r); y.append(-s[i,(i+o)%3]+s[i+1,(i+1+o)%3])
    x,res,_,_=np.linalg.lstsq(np.array(A),np.array(y),rcond=None); g=np.exp(x); M2=g[:3,None]*M*g[None,3:]
    best=None
    for bits in range(32):
        e=np.array([1]+[1-2*((bits>>q)&1) for q in range(5)]); M3=e[:3,None]*M2*e[None,3:]; d=max(abs(M3[i,(i+o)%3]-M3[0,o]) for o in range(3) for i in range(3))
        if best is None or d<best[0]: best=(d,e*g,M3)
    d,g,M3=best; w=np.exp(2j*np.pi/3); mu=M3[0,0]+M3[0,1]*w+M3[0,2]*w*w; xj=w**np.arange(3)*g[3:]; yi=mu*w**np.arange(3)*g[:3]; Fb=R[:,:3]@xj; Fw=yi@R[:3,:]; S=abs(mu)**2
    dT=(Fb[None,:]*Kr*Fw[:,None])/S; dO=(Fb[None,:]*Kr*np.conj(Fw)[:,None])/S; dO*=np.exp(-1j*np.angle(np.sum(dO[:,0])))
    eb=dT.sum(0)[:3]; ew=dT.sum(1)[:3]; ob=dO.sum(0)[:3]; ow=dO.sum(1)[:3]
    Bv=max(abs(dT.sum(0)[3:]).max(),abs(dT.sum(1)[3:]).max())
    # vertex polygons: each inner black/white is a polygon with edge vectors dT in cyclic order (order by geometry of neighbours)
    posb=[None]*3+[np.array(B[k],float) for k in bulkB]; posw=[None]*3+[np.array(W[k],float) for k in bulkW]; pr=lambda v:v[0]+v[1]*np.exp(2j*np.pi/3)+v[2]*np.exp(-2j*np.pi/3)
    pb=[2.0*N*(-1)*np.exp(2j*np.pi*i/3) for i in range(3)]+[pr(v) for v in posb[3:]]; pw=[2.0*N*np.exp(2j*np.pi*j/3) for j in range(3)]+[pr(v) for v in posw[3:]]
    ar=0; signs=[]
    for k in range(3,Kr.shape[1]): nb=sorted(np.nonzero(Kr[:,k])[0],key=lambda r:np.angle(pw[r]-pb[k])); e=dT[nb,k]; a=poly_area(np.cumsum(e)); ar+=abs(a); turn=np.angle(np.roll(e,-1)/e); signs.append((np.sign(a),abs(turn.sum()/(2*np.pi)),(np.sign(turn)==np.sign(a)).all()))
    for k in range(3,Kr.shape[0]): nb=sorted(np.nonzero(Kr[k])[0],key=lambda r:np.angle(pb[r]-pw[k])); e=dT[k,nb]; a=poly_area(np.cumsum(e)); ar+=abs(a); turn=np.angle(np.roll(e,-1)/e); signs.append((-np.sign(a),abs(turn.sum()/(2*np.pi)),(np.sign(turn)==np.sign(a)).all()))
    # boundary faces: black corner i with boundary edge; polygon = its dT edges closed by the outer edge
    for i in range(3):
        nb=sorted(np.nonzero(Kr[:,i])[0],key=lambda r:np.angle((pw[r]-pb[i])*np.exp(-1j*np.angle(-pb[i])))); ar+=abs(poly_area(np.r_[0,np.cumsum(dT[nb,i])])); nb=sorted(np.nonzero(Kr[i])[0],key=lambda r:np.angle((pb[r]-pw[i])*np.exp(-1j*np.angle(-pw[i])))); ar+=abs(poly_area(np.r_[0,np.cumsum(dT[i,nb])]))
    # boundary polygon: alternating edges eb, -ew arranged cyclically: b_i opposite w_i -> order b0,w2,b1,w0,b2,w1 or reverse
    cand=[]
    for order in ((0,2,1,0,2,1),(0,1,2,0,1,2)):
        e=[]; 
        for q in range(3): e+= [eb[order[2*q]],-ew[order[2*q+1]]] 
        cand.append((abs(sum(e)),e))
    e=[eb[0],-ew[2],eb[1],-ew[0],eb[2],-ew[1]]; e2=[eb[0],-ew[1],eb[2],-ew[0],eb[1],-ew[2]]; areas=[abs(poly_area(np.cumsum(z))) for z in (e,e2)]; phi=np.degrees(np.angle(-mu)); turns=[np.degrees(np.angle(np.roll(z,-1)/z)).round(1).tolist()[:2] for z in (e,e2)]
    return dict(circ="%.0e"%d,closed="%.0e"%Bv,sides=np.round(abs(np.r_[eb,ew]),6).tolist()[:2],Oline="%.0e"%max(abs(np.r_[ob,ow].imag)),phi=round(phi,1),turning=turns,area_faces=round(ar,5),area_polygon=np.round(areas,5).tolist(),orient=sorted(set(s[0] for s in signs)),winding1=all(abs(s[1]-1)<1e-6 for s in signs),convex=all(s[2] for s in signs))
if __name__=='__main__':
    for a in ((.6,.2,4),(.6,.2,5),(.6,0.,6),(1.2,.2,5),(1.2,.2,6),(3.,.2,6)): print(a,run(*a),flush=True)
