"""(A) Identity on a random graph with outer degree four: T, O of Berggren-Nicoletti-Russkikh Cor. 3.7 against expected height changes Delta_ij(f)=E_{G-w_i-b_j}h(f)-E_G h(f).
(B) Aztec diamond, Fock weights (genus 1; genus 2), NOT of the special (2 x l) form: Delta in the gas facets against m(z_n+u(.)-u(.))-m(z_n) mod Z, m = mean of the discrete Gaussian. Corner blacks: columns i=1, i=2n-1; corner whites: rows j=2, j=2n."""
import sys,itertools,numpy as np
sys.path.insert(0,'../crossing')
# ---------- (A) rectangular grid piece turned into outer degree four is awkward; use an even grid and a 4-cycle boundary by adding 4 outer vertices
def partA(seed,m=3):
    rng=np.random.default_rng(seed)
    # inner: 2m x 2m square grid; outer black/white merged vertices: bottom w0, right b0, top w1, left b1 joined to the grid boundary vertices of opposite colour, consecutive outer vertices joined
    N=2*m; V={(x,y):(x+y)%2 for x in range(N) for y in range(N)}; pos={v:np.array(v,float) for v in V}; E=[]
    for (x,y) in V:
        for d in ((1,0),(0,1)):
            if (x+d[0],y+d[1]) in V: E.append(((x,y),(x+d[0],y+d[1])))
    c=(N-1)/2; out={'w0':(1,(c,-3.)),'b0':(0,(N+2.,c)),'w1':(1,(c,N+2.)),'b1':(0,(-3.,c))}      # colour 1 = white
    for k,(col,p) in out.items(): V[k]=col; pos[k]=np.array(p)
    for v in list(V):
        if isinstance(v,tuple):
            x,y=v
            if y==0 and V[v]==0: E.append((v,'w0'))
            if y==N-1 and V[v]==0: E.append((v,'w1'))
            if x==N-1 and V[v]==1: E.append((v,'b0'))
            if x==0 and V[v]==1: E.append((v,'b1'))
    E+=[('w0','b0'),('b0','w1'),('w1','b1'),('b1','w0')]
    B=[v for v in V if V[v]==0]; W=[v for v in V if V[v]==1]; ib={v:i for i,v in enumerate(B)}; iw={v:i for i,v in enumerate(W)}
    # faces via rotation system
    nb={v:[] for v in V}
    for u,v in E: nb[u].append(v); nb[v].append(u)
    for v in V: nb[v].sort(key=lambda u:np.arctan2(*(pos[u]-pos[v])[::-1]))
    face={}; F=[]
    for u in V:
        for v in nb[u]:
            if (u,v) not in face:
                f=len(F); cyc=[]; a,b=u,v
                while (a,b) not in face: face[a,b]=f; cyc.append((a,b)); L=nb[b]; a,b=b,L[(L.index(a)-1)%len(L)]
                F.append(cyc)      # face to the left of each directed edge
    outer=[f for f in range(len(F)) if set(x for e in F[f] for x in e)=={'w0','b0','w1','b1'} and len(F[f])==4][0]
    # Kasteleyn signs by solving mod 2
    ed={}; 
    for k,(u,v) in enumerate(E): ed[u,v]=ed[v,u]=k
    A=np.zeros((len(F),len(E)+1),int)
    for f,cyc in enumerate(F):
        for e in cyc: A[f,ed[e]]^=1
        A[f,-1]=(len(cyc)//2+1)%2
    A=np.delete(A,outer,0); r=0; piv=[]
    for c_ in range(len(E)):
        p=[i for i in range(r,len(A)) if A[i,c_]]
        if not p: continue
        A[[r,p[0]]]=A[[p[0],r]]
        for i in range(len(A)):
            if i!=r and A[i,c_]: A[i]^=A[r]
        piv.append(c_); r+=1
    s=np.zeros(len(E),int)
    for i,c_ in enumerate(piv): s[c_]=A[i,-1]
    wt=np.exp(rng.normal(0,.6,len(E))); K=np.zeros((len(B),len(W)))
    for k,(u,v) in enumerate(E): b,w=(u,v) if V[u]==0 else (v,u); K[ib[b],iw[w]]=wt[k]*(-1)**s[k]
    KI=np.linalg.inv(K); w=[iw['w0'],iw['w1']]; b=[ib['b0'],ib['b1']]
    prob=lambda KK,KKI:{k:0 for k in ()}
    # expected heights: increments along dual edges; reference flow = P_G(e). Delta increments = P'(e)-P_G(e), crossing with black on the right positive
    P0=KI.T*K; a=np.sqrt(-KI[w[0],b[0]]*KI[w[1],b[1]]/(KI[w[0],b[1]]*KI[w[1],b[0]]))
    # gauge at boundary vertices so that K^-1 corners = a,1,-1,a
    gw=np.ones(len(W)); gb=np.ones(len(B)); gw[w[0]]=1/KI[w[0],b[1]]; gw[w[1]]=a/KI[w[1],b[1]]; gb[b[0]]=a*KI[w[0],b[1]]/KI[w[0],b[0]]; KI2=gw[:,None]*KI*gb[None,:]; K2=K/gw[None,:]/gb[:,None]
    Fb=-np.sqrt(-a-1j)*KI2[w[0]]-np.sqrt(a+1j)*KI2[w[1]]; Fw=-np.sqrt(-a+1j)*KI2[:,b[0]]+np.sqrt(a-1j)*KI2[:,b[1]]
    dT=lambda i,j:Fb[i]*K2[i,j]*Fw[j]; dO=lambda i,j:Fb[i]*K2[i,j]*np.conj(Fw[j]); D={}
    for i in (0,1):
        for j in (0,1): kb=[x for x in range(len(B)) if x!=b[j]]; kw=[x for x in range(len(W)) if x!=w[i]]; P=np.zeros_like(P0); P[np.ix_(kb,kw)]=np.linalg.inv(K[np.ix_(kb,kw)]).T*K[np.ix_(kb,kw)]; D[i,j]=P-P0
    # integrate over the dual graph without crossing outer-face edges; compare edge by edge: dT = sum c_ij dDelta_ij (sign from one edge)
    S=np.sqrt(a*a+1); cT={(0,0):a*S,(0,1):1j*S,(1,0):-1j*S,(1,1):-a*S}; q=a+1j; cO={(0,0):-a*q,(0,1):1j*q,(1,0):1j*q,(1,1):-a*q}; inner=[(ib[x],iw[y]) for x in B for y in W if K[ib[x],iw[y]] and ib[x] not in b and iw[y] not in w]
    err=[]
    for sg in (1,-1): err.append(max(abs(dT(i,j)-sg*sum(cT[k]*D[k][i,j] for k in D))+abs(dO(i,j)-sg*sum(cO[k]*D[k][i,j] for k in D)) for i,j in inner))
    return a,min(err),max(abs(dT(i,j)) for i,j in inner)
# ---------- (B)
def delta_gas(f,Kfun,n,faces):
    K,W,B=Kfun(f,n); K=K.toarray(); KI=np.linalg.inv(K); mid=2*(n//4)+1; out={}
    cb={'L':B[1,mid],'R':B[2*n-1,mid]}; cw={'D':W[2*(n//4),2],'U':W[2*(n//4),2*n]}
    for x,bb in cb.items():
        for y,ww in cw.items():
            for fc in faces:        # face (i0+1/2 ... ) as in fock.K: cut below the face: vertical line between i0 and i0+1, j<j0
                i0,j0=fc; s=0.
                for (i,j),k in W.items():
                    for si,sj in ((1,1),(-1,1),(-1,-1),(1,-1)):
                        q=(i+si,j+sj)
                        if q in B and min(i,i+si)==i0 and (j+j+sj)/2<j0: s+=(1 if si>0 else -1)*(-KI[bb,k]*K[k,B[q]]*KI[B[q],ww]/KI[bb,ww])
                out[x+y,fc]=s
    return out
if __name__=='__main__':
    print("(A) max error over inner edges of dT, dO against sum c_ij dDelta_ij; size of dT:",[("a=%.3f"%a,"%.0e"%e,"%.1e"%M) for a,e,M in (partA(s) for s in range(5))])
    from fock import F,K
    md=lambda x:x-round(x)
    for T,ang,t in ((.5,(0,.25,.5,.75),.13),(.35,(0,.2,.45,.8),.13)):
        f=F(T,ang,t); mean=lambda z:(lambda k,w:(k*w).sum()/w.sum())(np.arange(-20,21),np.exp(-np.pi*(np.arange(-20,21)+z)**2/T))
        for n in (8,12,16):
            z=-t+n*(f.g-f.b); o=delta_gas(f,K,n,[(n if n%2==0 else n-1,n+1)]); A=dict(zip('1234',ang)); best=[]
            for pr in itertools.permutations('1234'):
                as_=dict(zip('LRDU',pr))
                for sg in (1,-1):
                    for s2 in (1,-1): best.append((max(abs(md(v-s2*(mean(z+sg*(A[as_[k[0]]]-A[as_[k[1]]]))-mean(z)))) for (k,_),v in o.items()),as_,sg,s2))
            best.sort(key=lambda q:q[0]); print("genus 1 T",T,"n",n,"Delta LD,LU,RD,RU:",' '.join("%.5f"%v for v in o.values()),"| best match error %.1e"%best[0][0],best[0][1:],"next %.1e %s"%(best[1][0],best[1][1:]),"... %.1e"%best[8][0],flush=True)
