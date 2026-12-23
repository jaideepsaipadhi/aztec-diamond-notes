"""Topological check for the local terms. x on an interface cell (lam>c+), l=lam(x)-eps: P' = component of {F_x<l} with the merging pair p_i,p_j. y any point, k allowed, Q = component of q_k in {F_y>c-(y)+eps'}.
h=c-(y)+eps'-l, H=F_y-F_x (function on the base curve). Dual curves in {H>h}: (1) arc of the outer oval between two poles al_l,al_m with (y-x)_l,(y-x)_m<0 (short arc without the third pole), both lifts; (2) the inner oval, both lifts.
Net crossings of dQ inside P'. Claim: (1) +-1 if {l,m}={i,k} or {j,k}, k in the pair of the poles, and 0 otherwise (= the cone term); (2) 0."""
import collections
from merge import *
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
def graph(S):
    ny,nx=S.ny+1,S.nx; idx=np.arange(2*ny*nx).reshape(2,ny,nx); E=[]
    for dr,dc in ((1,0),(0,1),(1,1),(1,-1)):
        for r in range(ny-dr):
            c=np.arange(nx); b=c+dc; w=(b<0)|(b>=nx); sw=w&(max(r,r+dr)<S.jc)
            for sh in (0,1): E.append(np.stack([idx[sh,r,c],idx[np.where(sw,1-sh,sh),r+dr,b%nx]],1))
    S.E=np.concatenate(E); S.shape=(2,ny,nx)
def comp(S,F,lev,src):
    f=F.ravel()<lev; k=f[S.E[:,0]]&f[S.E[:,1]]; e=S.E[k]; n=f.size; _,lab=connected_components(sp.coo_matrix((np.ones(len(e)),(e[:,0],e[:,1])),shape=(n,n)),directed=False); L=lab.reshape(S.shape); return (L==L[src])&(F<lev)
def mlev(S,F,marks):        # merge levels by bisection on connected components
    f=F.ravel(); n=f.size; w=np.maximum(f[S.E[:,0]],f[S.E[:,1]]); id_=[np.ravel_multi_index(m,S.shape) for m in marks]; out={}
    for a,b in ((0,1),(0,2),(1,2)):
        lo,hi=-20.,20.
        for _ in range(22):
            m=(lo+hi)/2; e=S.E[w<m]; _,lab=connected_components(sp.coo_matrix((np.ones(len(e)),(e[:,0],e[:,1])),shape=(n,n)),directed=False); lo,hi=(lo,m) if lab[id_[a]]==lab[id_[b]] else (m,hi)
        out[a,b]=hi
    return out
def merge(S,x):
    F=S.F(x); lam=np.mean([F[0][S.jc,0],F[1][S.jc,0]]); m=mlev(S,F,[S.mark['p',l] for l in range(3)]); M=mlev(S,-F,[S.mark['q',l] for l in range(3)]); return lam,m,{k:-v for k,v in M.items()}
if __name__=='__main__':
    rng=np.random.default_rng(3); PS=(7/6,1/2,11/6); QS=(1/6,3/2,5/6)
    for tau,a in [((.4,(1.5,1.5,1.)),(.4,(2.,1.75,1.25)),(.65,(1.5,1.5,1.)))[int(sys.argv[1])]]:
        S=Lev(tau,a); graph(S); a=np.array(a); res=collections.Counter(); bad=0; n=0
        def pt():
            while 1:
                x=rng.uniform(-1,1,2)*a[:2]; x=np.array([x[0],x[1],-x.sum()])
                if abs(x[2])<a[2]*.99 and np.linalg.norm(x)>.2: return x
        while n<int(sys.argv[2]):
            x=pt(); lam,m,M=merge(S,x); p1,p2,po,_=split(m); 
            if not(abs(p2-lam)<abs(p1-lam) and p2-p1>.16): continue
            nn=po; pair=[l for l in range(3) if l!=nn]; l_=lam-.08; Fx=S.F(x); Pc=comp(S,Fx,l_,S.mark['p',pair[0]]); assert Pc[S.mark['p',pair[1]]] and not Pc[S.mark['p',nn]]
            y=pt(); lamy,m,M=merge(S,y); q1,q2,qo,_=split(M,False); cm=q2 if abs(q1-lamy)<abs(q2-lamy) else q1; ks=[qo] if cm<lamy-.06 else ([0,1,2] if cm>lamy+.06 else [])
            if not ks: continue
            k=int(rng.choice(ks)); Fy=S.F(y); lv=cm+.02; Qc=comp(S,-Fy,-lv,S.mark['q',k]); h=lv-l_; d=y-x; neg=[l for l in range(3) if d[l]<0]; H=(Fy-Fx)[0]; n+=1
            def net(path): t=0; ok=True; return sum((int(Qc[v])-int(Qc[u])) for u,v in zip(path,path[1:]) if Pc[u] and Pc[v])
            # (2) inner ovals
            if (H[-1]>h+.02).all():
                for sh in (0,1): c=net([(sh,S.ny,j) for j in list(range(S.nx))+[0]]); res['oval',c]+=1; bad+=c!=0
            # (1) arcs
            if len(neg)==2:
                l1,l2=neg; j1,j2=S.mark['p',l1][2],S.mark['p',l2][2]; j3=S.mark['p',3-l1-l2][2]; fw=[(j1+q)%S.nx for q in range((j2-j1)%S.nx+1)]; ar=fw if j3 not in fw else [(j2+q)%S.nx for q in range((j1-j2)%S.nx+1)]; rev_=ar is not fw
                if (H[0,ar]>h+.02).all():
                    tot=0; PATHS=[]
                    for sh0 in (0,1):
                        sh=sh0; path=[(sh,0,ar[0])]
                        for u,v in zip(ar,ar[1:]):
                            if u==S.nx-1 and v==0: sh=1-sh
                            path.append((sh,0,v))
                        PATHS.append(path); tot+=net(path)
                    want=int(k in neg and (3-l1-l2)!=k and [l for l in neg if l!=k][0] in pair); res['arc',want,abs(tot)]+=1; bad+=abs(tot)!=want
                    if abs(tot)!=want: loose=[sum((int(Qc[v])-int(Qc[u])) for u,v in zip(pp,pp[1:]) if Pc[u] or Pc[v]) for pp in PATHS]; print('RES   CASE x',np.round(x,3),'y',np.round(y,3),'k',k,'pair',pair,'neg',neg,'net if one end in P suffices',loose,'| min of H-h on the arc %.3f'%(H[0,ar]-h).min(),[(''.join(('B' if Pc[u] and Qc[u] else 'P' if Pc[u] else 'Q' if Qc[u] else '.') for u in pp)) for pp in PATHS],flush=True)
        print("RES tau",tau,"a",tuple(float(v) for v in a),"pairs (x,y)",n,"| counts (type, expected, found):",dict(res),"| violations",bad,flush=True)
